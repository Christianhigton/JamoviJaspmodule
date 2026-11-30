# Windows build and installation

The 0.3.0 build targets **jamovi 2.7.41, Windows x64, R 4.5.0**. Run these commands from the repository root in PowerShell. Use jamovi's bundled R runtime so dependencies match the application.

```powershell
& 'C:/Program Files/jamovi 2.7.41.0/Frameworks/R/bin/Rscript.exe' scripts/install-dependencies.R
& 'C:/Program Files/jamovi 2.7.41.0/Frameworks/R/bin/Rscript.exe' scripts/test.R
node scripts/test-gui.js
python scripts/build.py
python scripts/check-bundle.py
```

`scripts/build.py` uses the locally installed jamovi compiler. Set `JAMOVI_HOME`, `JAMOVI_NODE`, and `JAMOVI_COMPILER` to override its defaults. The compiler must have its Node dependencies installed. Libraries are staged inside the workspace; this build does not replace the user's installed module.

The output is `jaspEnhancedAnova_0.3.0.jmo`. In jamovi, choose **Modules → Manage installed → Install a module**, then select that file. Restart jamovi if an older version was loaded. This artifact contains Windows binaries; other platforms need their own build.

## Native GUI acceptance

These commands use an isolated profile under `build/gui-profile`, synthetic data, and a local debugging port. They do not modify the normal jamovi profile.

```powershell
python scripts/build.py --test-install
node scripts/bundle-gui.js --test-hooks
python scripts/gui-launch.py --installed --data
python scripts/gui-check.py
python scripts/gui-save-reopen.py
python scripts/gui-launch.py --stop
```

The checks require Playwright's Python package (under `build/python` in this workspace, or installed in the active environment). They exercise factor editing, cell assignment, simple effects, pooling, plots, and both analysis entrypoints. Screenshots and a JSON report are saved in `build/acceptance`.

`--test-hooks` adds inspection hooks only to the isolated profile. Produce the distributable with `python scripts/build.py`; it rebuilds production UI bundles from source without those hooks.

## Numerical references

`scripts/test.R` covers sums of squares, multifactor repeated measures with covariates, pooled simple effects, follow-ups, contrasts, bootstrap reproducibility, order restrictions, and interface bindings. `scripts/smoke.R` invokes the generated public R entrypoints.

The reference bundle URL and checksum are in `jaspEnhancedAnova/docs/jasp-reference.json`. To regenerate golden files, extract that bundle's ANOVA R code database to `temp/reference/exact-release/R` and the specified source revision to `temp/reference`, then run `scripts/generate-jasp-reference.R`. Normal tests use committed fixtures and do not download upstream code.

Run `scripts/generate-ancova-reference.R` to regenerate the dedicated ANCOVA fixtures from the same pinned bundle. ANCOVA acceptance covers its native assignments, slope diagnostics, covariate-axis plots, simple effects, custom output names, and save/reopen with recomputation. The saved synthetic `.omv` stays inside `build/acceptance`.
