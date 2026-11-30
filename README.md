# JASP Enhanced ANOVA for jamovi

Version 0.3.0 provides three native jamovi analyses: **ANOVA**, **Repeated Measures ANOVA**, and **ANCOVA**. The interface includes wider assignment targets, a dynamic repeated-measures editor, model terms, contrasts, post hoc tests, marginal means, and simple effects with up to two moderators.

The implementation uses `car`, `afex`, `emmeans`, `effectsize`, and `restriktor`. Regression checks include published JASP reference cases and golden results generated using the ANOVA bundle shipped with JASP 0.99.0. This is an independent adaptation, not an official JASP or jamovi release.

- [Install and build](DEPLOYMENT.md)
- [Supported features and verification limits](jaspEnhancedAnova/docs/FEATURE_INVENTORY.md)
- [Reference release and checksum](jaspEnhancedAnova/docs/jasp-reference.json)

The Windows artifact is `jaspEnhancedAnova_0.3.0.jmo`, built for jamovi 2.7.41 and its R 4.5.0 runtime. Other platforms require a build with their own runtime and binary dependencies. Regression and the other ANOVA-family scaffolds remain outside this release.

## Checks

Run `scripts/test.R` with the target R runtime and `node scripts/test-gui.js`. Native GUI acceptance instructions are in [DEPLOYMENT.md](DEPLOYMENT.md). Local evidence is written under the ignored `build/acceptance/` directory.

## Attribution

License: GPL (>= 2). Fixture provenance is documented in [tests/fixtures/README.md](jaspEnhancedAnova/tests/fixtures/README.md). Please cite [jamovi](https://www.jamovi.org) and [JASP](https://jasp-stats.org). Upstream ANOVA source: [jasp-stats/jaspAnova](https://github.com/jasp-stats/jaspAnova).
