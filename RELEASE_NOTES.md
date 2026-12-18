## macOS note

The macOS DMG is not notarized, so Gatekeeper will block it on first launch. To open it anyway, follow Apple's instructions: [Open a Mac app from an unknown developer](https://support.apple.com/guide/mac-help/open-a-mac-app-from-an-unknown-developer-mh40616/mac)

---

## What's new in v2.0.4

This release fixes errors in the simulation and in reading command-line settings files, and two security issues in the Python/Streamlit version. **Simulation results can differ slightly from v2.0.2 and v2.0.3, also with the same seed.**

- **Simulations no longer stop too early with "Match probability exceeds 1"**: an average above 1 is now only treated as an error once the three models have converged. Before, valid pedigrees could fail when the match probability was close to 1.
- **All batches now count equally**: since v2.0.2, batches could be weighted unequally in the running average.
- **The same seed now always gives the same result**, whatever the number of threads. Different seeds no longer share random numbers, so runs with neighbouring seeds (1, 2, 3, ...) are independent.
- **Command line: unknown or misplaced settings are now an error**: a misspelt setting, or one in the wrong section (for example `seed` under `[mode]` instead of `[parameters]`), was silently ignored and the default used. The run now stops and names the setting.
- **Command line: the `[parameters]` section is optional again**, as the manual says. Without it the defaults are used; before, the run stopped with "missing field `parameters`".
- **Streamlit/Python**: the simulation name can no longer place result files outside the results folder.
- **Streamlit/Python**: PDF reports only load local files from this computer.
