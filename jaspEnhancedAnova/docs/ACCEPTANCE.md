# Acceptance record — 30 November 2026

Environment: Windows x64, jamovi 2.7.41, bundled R 4.5.0. Reference: the ANOVA bundle pinned by JASP 0.99.0; see [provenance](jasp-reference.json).

- Source checks: **586 assertions in 29 test cases passed**, covering statistical models, JASP golden values, multifactor repeated measures with covariates, simple effects, contrasts, bootstrap reproducibility, restrictions, diagnostics, rank follow-ups, row alignment, and interface bindings.
- Design-handler checks: initialization, cell identity after reorder, removed-factor cleanup, and multifactor ordering passed.
- Live native GUI: both analysis entrypoints, keyboard factor editing, three measurement drag-and-drop assignments, virtual-factor simple effects, both moderator levels, and pooling passed with **no JavaScript errors**.
- All five requested plots generated actual PNG resources and were inspected in the running application.
- Assignment targets measured **323 pixels wide** and ended inside the 585-pixel options viewport, without clipping.
- Native residual and prediction outputs created dataset columns with the requested custom names.
- The distributable is checked for production UI bundles without test hooks, then its extracted R library is loaded and both public entrypoints compute simple effects.

Local evidence is in `build/acceptance`: `source-checks.csv`, `R-session.txt`, `gui-checks.json`, `bundle-check.json`, and screenshots including `anova-wider-inputs.png`, `rm-wider-inputs.png`, `rm-simple-effects.png`, and `rm-plots.png`. This directory is intentionally excluded from Git.

These checks establish the tested workflows, not exhaustive JASP equivalence. [Feature coverage and remaining verification limits](FEATURE_INVENTORY.md) are documented separately. Reproduction commands are in [DEPLOYMENT.md](../../DEPLOYMENT.md).
