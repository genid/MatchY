use std::collections::HashMap;

#[tauri::command]
pub fn generate_report(
    result_json: String,
    pedigree_image: Option<String>,
    chart_images: HashMap<String, String>,
    pedigree_json: Option<String>,
    haplotypes_json: Option<String>,
    markers_json: Option<String>,
    report_date: Option<String>,
    progress_events_json: Option<String>,
    lang_json: Option<String>,
) -> Result<String, String> {
    let result: matchy_core::SimulationResult =
        serde_json::from_str(&result_json).map_err(|e| e.to_string())?;

    let html = if result.parameters.trace_mode {
        matchy_report::html::render_trace_report(
            &result,
            pedigree_image.as_deref(),
            &chart_images,
            pedigree_json.as_deref(),
            haplotypes_json.as_deref(),
            markers_json.as_deref(),
            report_date.as_deref(),
            progress_events_json.as_deref(),
            lang_json.as_deref(),
        )
    } else {
        matchy_report::html::render_report(
            &result,
            pedigree_image.as_deref(),
            &chart_images,
            pedigree_json.as_deref(),
            haplotypes_json.as_deref(),
            markers_json.as_deref(),
            report_date.as_deref(),
            progress_events_json.as_deref(),
            lang_json.as_deref(),
        )
    };

    html.map_err(|e| e.to_string())
}

/// Outcome of saving a report: where it landed, and whether a viewer opened.
#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SavedReport {
    pub path: String,
    pub opened: bool,
    /// Why no viewer opened, when that is known.
    pub open_error: Option<String>,
}

#[tauri::command]
pub fn save_and_open_report(
    html: String,
    simulation_name: String,
    folder: Option<String>,
) -> Result<SavedReport, String> {
    use std::io::Write;

    // Prefer a durable folder the user has configured; fall back to the temp
    // directory only when none is set. A report written to /tmp is easy to lose,
    // and on machines where the browser is sandboxed it is not even reachable.
    let dir = match folder.as_deref().map(std::path::PathBuf::from) {
        Some(d) if d.is_dir() => d,
        Some(d) => {
            std::fs::create_dir_all(&d)
                .map_err(|e| format!("Cannot create report folder {}: {e}", d.display()))?;
            d
        }
        None => std::env::temp_dir(),
    };

    let safe_name: String = simulation_name
        .chars()
        .map(|c| if c.is_alphanumeric() || c == '_' || c == '-' { c } else { '_' })
        .collect();
    let stem = if safe_name.trim_matches('_').is_empty() { "report".to_string() } else { safe_name };
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| unix_secs_to_datetime_str(d.as_secs()))
        .unwrap_or_default();
    let file_path = dir.join(format!("matchy_report_{stem}_{stamp}.html"));

    {
        let mut file = std::fs::File::create(&file_path)
            .map_err(|e| format!("Failed to create report file: {e}"))?;
        file.write_all(html.as_bytes())
            .map_err(|e| format!("Failed to write report: {e}"))?;
    }

    let path_str = file_path.to_string_lossy().to_string();

    // Opening a viewer is best-effort. It fails routinely on servers accessed
    // over X11 forwarding, and where the default browser is sandboxed (a snap,
    // for instance) it cannot even see a file written to /tmp. Failing to open
    // must not look like failing to produce the report.
    let open_error = open_in_viewer(&path_str).err();

    Ok(SavedReport { path: path_str, opened: open_error.is_none(), open_error })
}

#[cfg(target_os = "windows")]
fn open_in_viewer(path: &str) -> Result<(), String> {
    std::process::Command::new("cmd")
        .args(["/c", "start", "", path])
        .spawn()
        .map(|_| ())
        .map_err(|e| e.to_string())
}

#[cfg(target_os = "macos")]
fn open_in_viewer(path: &str) -> Result<(), String> {
    std::process::Command::new("open")
        .arg(path)
        .spawn()
        .map(|_| ())
        .map_err(|e| e.to_string())
}

#[cfg(target_os = "linux")]
fn open_in_viewer(path: &str) -> Result<(), String> {
    // file:// so xdg-open routes to a browser rather than a text editor.
    let url = format!("file://{path}");
    let mut tried = Vec::new();
    for (cmd, args) in [
        ("xdg-open", vec![url.clone()]),
        ("gio", vec!["open".to_string(), url.clone()]),
        ("sensible-browser", vec![url.clone()]),
    ] {
        match std::process::Command::new(cmd).args(&args).spawn() {
            Ok(_) => return Ok(()),
            Err(e) => tried.push(format!("{cmd}: {e}")),
        }
    }
    Err(tried.join("; "))
}

fn unix_secs_to_datetime_str(secs: u64) -> String {
    let sec = secs % 60;
    let min = (secs / 60) % 60;
    let hour = (secs / 3600) % 24;
    let days = (secs / 86400) as i64;
    // Civil calendar algorithm (Howard Hinnant)
    let z = days + 719468;
    let era = if z >= 0 { z / 146097 } else { (z - 146096) / 146097 };
    let doe = (z - era * 146097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let mon = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = if mon <= 2 { y + 1 } else { y };
    format!("{:04}-{:02}-{:02}_{:02}-{:02}-{:02}", year, mon, d, hour, min, sec)
}

#[tauri::command]
pub fn save_run(
    folder: String,
    html: String,
    result_json: String,
    simulation_name: String,
) -> Result<String, String> {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();

    let datetime = unix_secs_to_datetime_str(secs);
    let safe_name: String = simulation_name
        .chars()
        .map(|c| if c.is_alphanumeric() || c == '_' || c == '-' { c } else { '_' })
        .collect();
    let dir_name = format!("{}_{}", datetime, safe_name);

    let run_dir = std::path::Path::new(&folder).join(&dir_name);
    std::fs::create_dir_all(&run_dir)
        .map_err(|e| format!("Failed to create run folder: {}", e))?;

    std::fs::write(run_dir.join("report.html"), html.as_bytes())
        .map_err(|e| format!("Failed to write report.html: {}", e))?;

    std::fs::write(run_dir.join("result.json"), result_json.as_bytes())
        .map_err(|e| format!("Failed to write result.json: {}", e))?;

    Ok(run_dir.to_string_lossy().to_string())
}
