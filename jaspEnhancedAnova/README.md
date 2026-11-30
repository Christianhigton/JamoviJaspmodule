# JASP Enhanced ANOVA 0.3.0

A native jamovi implementation of classical factorial and repeated-measures ANOVA workflows, including covariates, contrasts, marginal means, post hoc tests, simple effects, diagnostics, plots, rank tests, and order restrictions.

Repeated-measures designs use an editable factor/level grid and explicitly assigned measurements. Multiple within-subject and between-subject factors are supported. Simple effects accept a chosen factor and one or two moderators, with separate or pooled errors and optional pairwise comparisons.

See [the feature inventory](docs/FEATURE_INVENTORY.md) for scope and verification limits, and [deployment instructions](../DEPLOYMENT.md) for the Windows build. The three classical ANOVA, RM ANOVA, and ANCOVA entries are enabled; analysis shells in `disabled/` are not shipped as working analyses.

The implementation is checked against the ANOVA bundle supplied with JASP 0.99.0 and published JASP verification fixtures. This does not certify every possible option combination or duplicate JASP's QML interface.

License: GPL (>= 2). Please cite jamovi and JASP. Reference attribution is in [tests/fixtures/README.md](tests/fixtures/README.md).
