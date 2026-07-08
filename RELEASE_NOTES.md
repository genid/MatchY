## macOS note

The macOS DMG is not notarized, so Gatekeeper will block it on first launch. To open it anyway, follow Apple's instructions: [Open a Mac app from an unknown developer](https://support.apple.com/guide/mac-help/open-a-mac-app-from-an-unknown-developer-mh40616/mac)

---

## What's new in v2.0.2

This release builds on v2.0.1 with new input options, clearer reporting, and substantial improvements to numerical robustness.

**New features:**
- **CSV upload for custom marker sets**: load your own marker panels directly from a CSV file
- **Long-format Excel paste**: paste haplotype data in long format straight from Excel
- **Match probabilities as percentages**: inside- and outside-pedigree match probabilities are now reported as percentages for easier interpretation
- **Frozen report provenance**: simulation parameters and the app version are now recorded in generated reports so results stay reproducible
- **Auto-bias tuning controls**: strength, minimum, and maximum auto-bias parameters are now exposed in the UI

**Improvements & fixes:**
- **Numerical stability**: reworked the probability pipeline (f64 throughout) to fix very small probabilities being displayed as zero, including in the convergence chart
- **Importance sampling robustness**: fixed weight underflow on large pedigrees and added a degeneracy warning when sampling becomes unreliable
- **Multi-copy marker bias**: corrected bias handling for multi-copy markers
- **Pedigree editor UX**: improved the select tool (split exclude into two buttons, crosshair cursor), toolbar dismissal, haplotype TRACE/paste, and chart tooltips

The underlying mathematical framework and algorithms are unchanged: Monte Carlo simulation with importance sampling, the same mutation model (step changes with bias), and the same likelihood ratio framework for within- and outside-pedigree hypotheses.
