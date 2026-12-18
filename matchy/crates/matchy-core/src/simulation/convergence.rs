/// Three-model ensemble convergence loop.
///
/// Runs 3 independent Monte Carlo models. After each batch, checks whether
/// all 3 model means are within `convergence_criterion` of their grand mean.
/// Keeps running until convergence is reached; there is no trial limit.
///
/// Parallelism: the 3 models within each trial run concurrently via Rayon.
/// Each model gets its own seeded RNG so results are deterministic.
use crate::{MatchyError, Pedigree, SimulationParameters};
use crate::simulation::bias::AdaptiveBiasSchedule;
use crate::simulation::importance::{
    BatchResult,
    simulate_pedigree_probability_batch,
    simulate_matching_haplotypes_batch,
};
use crate::simulation::ProgressEvent;
use crate::{Haplotype, MarkerSet};
use crate::Result;
use rand::SeedableRng;
use rand::rngs::StdRng;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, Ordering};

const NUM_MODELS: usize = 3;

/// SplitMix64 finaliser: spreads nearby inputs over the whole u64 range.
fn mix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Seed of the random stream for one batch of one model in one stage.
///
/// Hashing, rather than adding the parts, keeps every combination apart: with a sum,
/// seed 1 reused most of seed 0's streams, and stages shared streams with each other.
pub(crate) fn stream_seed(seed: u64, stage: crate::simulation::SimulationStage, trial: u32, model: usize) -> u64 {
    [stage as u64, trial as u64, model as u64].iter().fold(mix(seed), |h, &part| mix(h ^ part))
}

// ---------------------------------------------------------------------------
// check_convergence
// ---------------------------------------------------------------------------

/// Check convergence by requiring every per-iteration running mean across all 3
/// models to be within `criterion` of the final grand mean.
///
/// Mirrors Python simulation.py:321–326 exactly:
///   total_mean = mean(model_probabilities[m][-1] for m in range(3))
///   if all(all(abs(prob - total_mean) / total_mean < threshold
///              for prob in model_probabilities[m]) for m in range(3)):
///
/// `BatchResult::running_means` plays the role of Python's `model_probabilities[m]`:
/// it is a list of per-iteration running means, optionally prefixed with the last
/// mean from the previous trial (the `model_probabilities[m][-1:]` carryover).
pub fn check_convergence(results: &[BatchResult; NUM_MODELS], criterion: f64) -> bool {
    let final_means: Vec<f64> = results
        .iter()
        .filter_map(|r| r.running_means.last().copied())
        .collect();
    if final_means.len() < NUM_MODELS {
        return false;
    }
    let grand_mean = final_means.iter().sum::<f64>() / NUM_MODELS as f64;
    if grand_mean == 0.0 {
        return false;
    }
    results.iter().all(|r| {
        r.running_means.iter().all(|&prob| {
            (prob - grand_mean).abs() / grand_mean <= criterion
        })
    })
}

// ---------------------------------------------------------------------------
// EnsembleTrial
// ---------------------------------------------------------------------------

#[derive(Debug)]
pub struct EnsembleTrial {
    pub trial_nr: u32,
    pub model_results: [BatchResult; NUM_MODELS],
    pub converged: bool,
    /// Grand mean after convergence (stored as f64 to support sub-1e-28 probabilities)
    pub grand_mean: Option<f64>,
}

impl EnsembleTrial {
    pub fn new(trial_nr: u32) -> Self {
        Self {
            trial_nr,
            model_results: [
                BatchResult::new(),
                BatchResult::new(),
                BatchResult::new(),
            ],
            converged: false,
            grand_mean: None,
        }
    }

    /// Running means of each model (final weighted mean) as f64.
    pub fn running_means(&self) -> [f64; NUM_MODELS] {
        std::array::from_fn(|i| self.model_results[i].running_mean_f64())
    }

    /// Grand mean computed from the last entry of each model's running_means history.
    pub fn grand_mean(&self) -> f64 {
        let final_means: Vec<f64> = self.model_results.iter()
            .filter_map(|r| r.running_means.last().copied())
            .collect();
        if final_means.len() < NUM_MODELS {
            return 0.0;
        }
        final_means.iter().sum::<f64>() / NUM_MODELS as f64
    }

    /// Extract the last running mean from each model for seeding the next trial.
    /// Mirrors Python: `model_probabilities = {m: model_probabilities[m][-1:] ...}`.
    pub fn last_means(&self) -> [Option<f64>; NUM_MODELS] {
        std::array::from_fn(|i| self.model_results[i].running_means.last().copied())
    }
}

// ---------------------------------------------------------------------------
// run_ensemble  (pedigree probability step — Step 1)
// ---------------------------------------------------------------------------

/// Run the Step 1 ensemble: average pedigree probability.
pub fn run_ensemble_pedigree_probability(
    pedigree: &Pedigree,
    root_id: &str,
    marker_set: &MarkerSet,
    params: &SimulationParameters,
    progress_tx: Option<&std::sync::mpsc::Sender<ProgressEvent>>,
    adaptive_schedule: Option<&mut AdaptiveBiasSchedule>,
    cancel_flag: Option<&AtomicBool>,
    stage: crate::simulation::SimulationStage,
) -> Result<EnsembleTrial> {
    let mut tightening = 0u32;
    let mut current_criterion = params.convergence_criterion;
    let mut adaptive = adaptive_schedule;
    let mut seeds: [Option<f64>; NUM_MODELS] = [None; NUM_MODELS];
    // Cumulative sums carried across trials — mirrors Python where weight_sums /
    // weighted_sums are never reset between trials.
    let mut carry_sums: [(f64, f64, f64); NUM_MODELS] = [(0.0, 0.0, f64::NEG_INFINITY); NUM_MODELS];
    let mut underflow_warning_sent = false;

    for trial_nr in 1u32.. {
        if cancel_flag.map(|f| f.load(Ordering::Relaxed)).unwrap_or(false) {
            return Err(MatchyError::Cancelled);
        }

        let mut trial = EnsembleTrial::new(trial_nr);

        let model_biases: [Option<f64>; NUM_MODELS] = if params.adaptive_bias {
            if let Some(ref sched) = adaptive {
                sched.model_biases.map(Some)
            } else {
                [Some(0.10); NUM_MODELS]
            }
        } else {
            [params.bias; NUM_MODELS]
        };

        let carry = carry_sums;
        let model_batches: Vec<Result<BatchResult>> = (0..NUM_MODELS)
            .into_par_iter()
            .map(|model| {
                let mut model_params = params.clone();
                model_params.bias = model_biases[model];
                let seed = stream_seed(params.seed.unwrap_or(0), stage, trial_nr, model);
                let mut rng = StdRng::seed_from_u64(seed);
                simulate_pedigree_probability_batch(
                    pedigree,
                    root_id,
                    marker_set,
                    &model_params,
                    &mut rng,
                    params.batch_length,
                    Some(carry[model]),
                )
            })
            .collect();

        for (model, batch_result) in model_batches.into_iter().enumerate() {
            let mut batch = batch_result?;
            if let Some(seed) = seeds[model] {
                batch.running_means.insert(0, seed);
            }
            trial.model_results[model] = batch;
        }

        let grand = trial.grand_mean();
        let converged_now = check_convergence(&trial.model_results, current_criterion);

        // A mean above 1 is only meaningful once the models agree; before that it is noise.
        if converged_now && grand > 1.0 {
            tracing::warn!(
                "Trial {}: grand mean {} > 1. Tightening criterion to {}",
                trial_nr,
                grand,
                current_criterion / 1.5
            );
            if let Some(tx) = progress_tx {
                for model in 0..NUM_MODELS {
                    let r = &trial.model_results[model];
                    let _ = tx.send(ProgressEvent {
                        trial: trial_nr,
                        model: model as u8,
                        iteration: r.iterations,
                        current_mean: format!("{:.4E}", r.running_mean_f64()),
                        stage,
                        converged: false,
                        weight_sum: r.weight_sum,
                        weighted_sum: r.weighted_sum,
                        underflow_warning: None,
                    });
                }
            }
            if tightening >= 2 {
                return Err(MatchyError::SimulationFailed(
                    "Average pedigree probability exceeds 1 after max tightening".into(),
                ));
            }
            seeds = trial.last_means();
            for m in 0..NUM_MODELS {
                let r = &trial.model_results[m];
                carry_sums[m] = (r.weighted_sum, r.weight_sum, r.log_scale);
            }
            current_criterion /= 1.5;
            tightening += 1;
            continue;
        }

        // Detect IS degeneracy on the first batch where all 3 models yield zero probability.
        let is_degenerate_now = !underflow_warning_sent
            && trial.model_results.iter().all(|r| r.is_degenerate());

        // Send progress events for all 3 models with the correct converged flag.
        // Doing this after the convergence check ensures all models carry the same
        // converged=true signal in the same batch — no extra event for model 0 only.
        if let Some(tx) = progress_tx {
            let warning = if is_degenerate_now {
                Some(
                    "Probability estimate is 0. This usually means importance sampling \
                     degeneracy: the pedigree contains individuals that must be many mutation \
                     steps apart, making valid configurations extremely rare to sample. \
                     Consider increasing Bias Strength or reducing pedigree complexity.".to_string(),
                )
            } else {
                None
            };
            for model in 0..NUM_MODELS {
                let r = &trial.model_results[model];
                let _ = tx.send(ProgressEvent {
                    trial: trial_nr,
                    model: model as u8,
                    iteration: r.iterations,
                    current_mean: format!("{:.4E}", r.running_mean_f64()),
                    stage,
                    converged: converged_now,
                    weight_sum: r.weight_sum,
                    weighted_sum: r.weighted_sum,
                    underflow_warning: warning.clone(),
                });
            }
        }
        if is_degenerate_now {
            underflow_warning_sent = true;
        }

        if converged_now {
            trial.converged = true;
            trial.grand_mean = Some(grand);
            tracing::info!(
                "Pedigree probability converged after {} trials: {}",
                trial_nr,
                grand
            );

            if let Some(ref mut sched) = adaptive {
                sched.update(trial.running_means());
            }

            return Ok(trial);
        }

        // Update adaptive schedule so next trial uses differentiated model biases.
        // Mirrors Python simulation.py:244-258 where per_model_bias is recomputed
        // at the START of each trial >= 2 based on the previous trial's last means.
        if let Some(ref mut sched) = adaptive {
            sched.update(trial.running_means());
        }

        seeds = trial.last_means();
        for m in 0..NUM_MODELS {
            let r = &trial.model_results[m];
            carry_sums[m] = (r.weighted_sum, r.weight_sum, r.log_scale);
        }
        tracing::info!(
            "Trial {} did not converge. Grand: {}. Adaptive biases: {:?}",
            trial_nr,
            grand,
            adaptive.as_ref().map(|s| s.model_biases)
        );
    }

    unreachable!("unbounded convergence loop exited without returning")
}

// ---------------------------------------------------------------------------
// run_ensemble_matching_haplotypes  (Step 2 / Step 3)
// ---------------------------------------------------------------------------

/// Run the Step 2 (inside) or Step 3 (outside) ensemble: match probabilities.
pub fn run_ensemble_matching_haplotypes(
    pedigree: &Pedigree,
    root_id: &str,
    suspect_haplotype: &Haplotype,
    avg_pedigree_probability: f64,
    marker_set: &MarkerSet,
    params: &SimulationParameters,
    is_outside: bool,
    progress_tx: Option<&std::sync::mpsc::Sender<ProgressEvent>>,
    adaptive_schedule: Option<&mut AdaptiveBiasSchedule>,
    cancel_flag: Option<&AtomicBool>,
) -> Result<EnsembleTrial> {
    use crate::simulation::SimulationStage;

    let stage = if is_outside {
        SimulationStage::OutsideMatchProbability
    } else {
        SimulationStage::InsideMatchProbability
    };

    let mut current_criterion = params.convergence_criterion;
    let mut tightening = 0u32;
    let mut adaptive = adaptive_schedule;
    let mut seeds: [Option<f64>; NUM_MODELS] = [None; NUM_MODELS];
    // Full BatchResult carry across trials — all accumulators (weighted_sum, weight_sum,
    // match_accumulators, per_individual) are cumulative, matching Python where these
    // are never reset between trials.
    let mut carry: [Option<BatchResult>; NUM_MODELS] = [None, None, None];

    for trial_nr in 1u32.. {
        if cancel_flag.map(|f| f.load(Ordering::Relaxed)).unwrap_or(false) {
            return Err(MatchyError::Cancelled);
        }

        let mut trial = EnsembleTrial::new(trial_nr);

        let model_biases: [Option<f64>; NUM_MODELS] = if params.adaptive_bias {
            if let Some(ref sched) = adaptive {
                sched.model_biases.map(Some)
            } else {
                [Some(0.10); NUM_MODELS]
            }
        } else {
            [params.bias; NUM_MODELS]
        };

        let carry_snapshot: [Option<BatchResult>; NUM_MODELS] = std::array::from_fn(|i| carry[i].clone());
        let model_batches: Vec<Result<BatchResult>> = (0..NUM_MODELS)
            .into_par_iter()
            .map(|model| {
                let mut model_params = params.clone();
                model_params.bias = model_biases[model];
                let seed = stream_seed(params.seed.unwrap_or(0), stage, trial_nr, model);
                let mut rng = StdRng::seed_from_u64(seed);
                simulate_matching_haplotypes_batch(
                    pedigree,
                    root_id,
                    suspect_haplotype,
                    avg_pedigree_probability,
                    marker_set,
                    &model_params,
                    is_outside,
                    &mut rng,
                    params.batch_length,
                    carry_snapshot[model].clone(),
                )
            })
            .collect();

        for (model, batch_result) in model_batches.into_iter().enumerate() {
            let mut batch = batch_result?;
            if let Some(seed) = seeds[model] {
                batch.running_means.insert(0, seed);
            }
            trial.model_results[model] = batch;
        }

        let grand = trial.grand_mean();
        let converged_now = check_convergence(&trial.model_results, current_criterion);

        // A mean above 1 is only meaningful once the models agree; before that it is noise.
        if converged_now && grand > 1.0 {
            tracing::warn!(
                "Match trial {}: grand mean {} > 1. Tightening criterion.",
                trial_nr, grand
            );
            if let Some(tx) = progress_tx {
                for model in 0..NUM_MODELS {
                    let r = &trial.model_results[model];
                    let _ = tx.send(ProgressEvent {
                        trial: trial_nr,
                        model: model as u8,
                        iteration: r.iterations,
                        current_mean: format!("{:.4E}", r.running_mean_f64()),
                        stage,
                        converged: false,
                        weight_sum: r.weight_sum,
                        weighted_sum: r.weighted_sum,
                        underflow_warning: None,
                    });
                }
            }
            if tightening >= 2 {
                return Err(MatchyError::SimulationFailed(
                    "Match probability exceeds 1 after max tightening — pedigree likely invalid".into(),
                ));
            }
            seeds = trial.last_means();
            for m in 0..NUM_MODELS {
                carry[m] = Some(trial.model_results[m].clone());
            }
            current_criterion /= 1.5;
            tightening += 1;
            continue;
        }

        if let Some(tx) = progress_tx {
            for model in 0..NUM_MODELS {
                let r = &trial.model_results[model];
                let _ = tx.send(ProgressEvent {
                    trial: trial_nr,
                    model: model as u8,
                    iteration: r.iterations,
                    current_mean: format!("{:.4E}", r.running_mean_f64()),
                    stage,
                    converged: converged_now,
                    weight_sum: r.weight_sum,
                    weighted_sum: r.weighted_sum,
                    underflow_warning: None,
                });
            }
        }

        if converged_now {
            trial.converged = true;
            trial.grand_mean = Some(grand);
            tracing::info!(
                "Match probability converged after {} trials: {}",
                trial_nr, grand
            );

            if let Some(ref mut sched) = adaptive {
                sched.update(trial.running_means());
            }

            return Ok(trial);
        }

        if let Some(ref mut sched) = adaptive {
            sched.update(trial.running_means());
        }

        seeds = trial.last_means();
        for m in 0..NUM_MODELS {
            carry[m] = Some(trial.model_results[m].clone());
        }
        tracing::info!(
            "Match probability trial {} did not converge. Grand: {}. Adaptive biases: {:?}",
            trial_nr, grand,
            adaptive.as_ref().map(|s| s.model_biases)
        );
    }

    unreachable!("unbounded convergence loop exited without returning")
}

// ---------------------------------------------------------------------------
// aggregate helpers
// ---------------------------------------------------------------------------

/// Aggregate per-individual probabilities from 3 models.
pub fn aggregate_per_individual(models: &[BatchResult; NUM_MODELS]) -> HashMap<String, f64> {
    let mut all_ids: std::collections::HashSet<String> = std::collections::HashSet::new();
    for m in models {
        all_ids.extend(m.per_individual.keys().cloned());
    }

    let mut result = HashMap::new();
    for id in all_ids {
        let sum: f64 = models
            .iter()
            .map(|m| {
                let w_sum = m.per_individual.get(&id).copied().unwrap_or(0.0);
                let denom = m.weight_sum;
                if denom == 0.0 { 0.0 } else { w_sum / denom }
            })
            .sum();
        result.insert(id, sum / NUM_MODELS as f64);
    }
    result
}

/// Aggregate per-match-count probabilities from 3 models.
pub fn aggregate_match_counts(models: &[BatchResult; NUM_MODELS]) -> HashMap<u32, f64> {
    let mut all_counts: std::collections::HashSet<u32> = std::collections::HashSet::new();
    for m in models {
        all_counts.extend(m.match_accumulators.keys().copied());
    }

    let mut result = HashMap::new();
    for count in all_counts {
        let sum: f64 = models
            .iter()
            .map(|m| {
                let w_sum = m.match_accumulators.get(&count).copied().unwrap_or(0.0);
                let denom = m.weight_sum;
                if denom == 0.0 { 0.0 } else { w_sum / denom }
            })
            .sum();
        result.insert(count, sum / NUM_MODELS as f64);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::{HaplotypeClass, Individual, Marker, Relationship};

    /// Typed father S with two untyped sons, one marker. P(at least one son
    /// matches) = 1 - 0.1^2 = 0.99, so early noisy means often exceed 1.
    fn inside_match_with(avg_pedigree_probability: f64, seed: u64, batch_length: u64) -> EnsembleTrial {
        inside_match_setup(avg_pedigree_probability, seed, batch_length).unwrap()
    }

    fn inside_match(avg_pedigree_probability: f64, seed: u64) -> Result<EnsembleTrial> {
        inside_match_setup(avg_pedigree_probability, seed, 100)
    }

    fn inside_match_setup(avg_pedigree_probability: f64, seed: u64, batch_length: u64) -> Result<EnsembleTrial> {
        let marker = Marker::new("M1", 0.1);
        let mut set = MarkerSet::new();
        set.add_marker(marker.clone());

        let mut ped = Pedigree::default();
        for id in ["S", "A", "B"] {
            ped.individuals.push(Individual::new(id, id));
        }
        for son in ["A", "B"] {
            ped.relationships.push(Relationship::new("S", son));
            ped.picking_probabilities.insert(son.into(), 0.5);
        }
        ped.individuals[0].haplotype.add_allele(marker, 10, None);
        ped.individuals[0].haplotype_class = HaplotypeClass::Known;
        let suspect = ped.individuals[0].haplotype.clone();

        let params = SimulationParameters {
            batch_length,
            convergence_criterion: 0.02,
            bias: Some(0.3),
            seed: Some(seed),
            ..Default::default()
        };
        run_ensemble_matching_haplotypes(
            &ped, "S", &suspect, avg_pedigree_probability, &set, &params, false, None, None, None,
        )
    }

    #[test]
    fn neighbouring_seeds_and_stages_get_unrelated_streams() {
        use crate::simulation::SimulationStage::*;
        let stages = [PedigreeProbability, ExtendedPedigreeProbability, InsideMatchProbability, OutsideMatchProbability];
        let mut seen = std::collections::HashSet::new();
        for seed in 0..50u64 {
            for stage in stages {
                for trial in 1..=200u32 {
                    for model in 0..NUM_MODELS {
                        assert!(seen.insert(stream_seed(seed, stage, trial, model)), "stream reused");
                    }
                }
            }
        }
        assert_eq!(stream_seed(7, InsideMatchProbability, 3, 1), stream_seed(7, InsideMatchProbability, 3, 1));
    }

    #[test]
    fn result_does_not_depend_on_thread_count() {
        let run = |threads| {
            rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| inside_match_with(1.0, 3, 250))
        };
        let reference = run(1);
        for threads in [2, 3, 7] {
            let other = run(threads);
            assert_eq!(other.trial_nr, reference.trial_nr, "{threads} threads");
            assert_eq!(other.grand_mean, reference.grand_mean, "{threads} threads");
        }
    }

    #[test]
    fn unconverged_mean_above_one_does_not_abort() {
        // Not every seed starts above 1, so try several.
        for seed in 0..20 {
            let trial = inside_match(1.0, seed).unwrap_or_else(|e| panic!("seed {seed}: {e}"));
            let mean = trial.grand_mean.unwrap();
            assert!((mean - 0.99).abs() < 0.05, "seed {seed}: expected about 0.99, got {mean}");
        }
    }

    #[test]
    fn converged_mean_above_one_still_fails() {
        // Halving the denominator doubles the estimate to about 1.98.
        assert!(matches!(inside_match(0.5, 0), Err(MatchyError::SimulationFailed(_))));
    }
}
