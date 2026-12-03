## macOS note

The macOS DMG is not notarized, so Gatekeeper will block it on first launch. To open it anyway, follow Apple's instructions: [Open a Mac app from an unknown developer](https://support.apple.com/guide/mac-help/open-a-mac-app-from-an-unknown-developer-mh40616/mac)

---

## What's new in v2.0.3

This release patches potential security flaws and updates third-party dependencies. Analysis results are unchanged.

- **Download PDF** in the HTML report now opens the browser's print dialog; choose *Save as PDF*.
- **Generate Report** now shows where the report was saved, also when no browser could be opened.
- Fixed PDF report generation in the Python/Streamlit version.
