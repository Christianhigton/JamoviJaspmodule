# Acceptance record — 30 November 2026

Environment: Windows x64, jamovi 2.7.41, bundled R 4.5.0. Reference: the ANOVA bundle pinned by JASP 0.99.0; see [provenance](jasp-reference.json).

- Source checks for 0.3.0: **879 assertions in 32 test cases passed**, including balanced/unbalanced ANCOVA with two covariates, WLS, all three SS types, adjusted means, slope diagnostics, and legacy term migration, alongside the existing ANOVA/RM checks.
- Design-handler checks: initialization, cell identity after reorder, removed-factor cleanup, and multifactor ordering passed.
- Live native GUI: all three analysis entrypoints, keyboard factor editing, measurement/factor/covariate assignments, simple effects, moderator levels, and pooling passed with **no JavaScript errors**.
- All five requested plots generated actual PNG resources and were inspected in the running application.
- Assignment targets measured **323 pixels wide** and ended inside the 585-pixel options viewport, without clipping.
- Native residual and prediction outputs created dataset columns with the requested custom names.
- The distributable is checked for production UI bundles without test hooks, then its extracted R library is loaded and all three public entrypoints compute results. ANCOVA exported Type I syntax is replayed to verify reproducibility.

ANCOVA native acceptance passed measurement/factor/covariate assignments, 323-pixel unclipped targets, slope diagnostics, adjusted covariate trends, all five plots, simple effects, adjusted means, and custom residual/prediction column names. A synthetic session was saved as `.omv` inside the workspace, reopened, checked for persisted options, and recomputed with Levene's test enabled. Evidence includes `ancova-wider-inputs.png`, `ancova-covariate-plot.png`, `ancova-simple-effects.png`, `ancova-reopened.png`, and `save-reopen.json` under `build/acceptance`.

Local evidence is in `build/acceptance`: `source-checks.csv`, `R-session.txt`, `gui-checks.json`, `bundle-check.json`, and screenshots including `anova-wider-inputs.png`, `rm-wider-inputs.png`, `rm-simple-effects.png`, and `rm-plots.png`. This directory is intentionally excluded from Git.

These checks establish the tested workflows, not exhaustive JASP equivalence. [Feature coverage and remaining verification limits](FEATURE_INVENTORY.md) are documented separately. Reproduction commands are in [DEPLOYMENT.md](../../DEPLOYMENT.md).
