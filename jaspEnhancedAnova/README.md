# JASP Enhanced ANOVA for jamovi

This is an independent jamovi module for adapting selected open-source JASP ANOVA functionality into a jamovi-native workflow.

Version 0.3.3 fixes repeated-measures analyses with missing between-subject values, retains covariates in simple main-effect tests, and uses WLS weights in ANOVA and ANCOVA bootstrap effect-size intervals.

Design principle: JASP functionality. jamovi usability.

Current status: focused development build. Only the four active analyses below are exposed in jamovi:

- JASP Enhanced ANOVA
- JASP Enhanced Repeated Measures ANOVA
- JASP Enhanced ANCOVA
- JASP Enhanced MANCOVA

Other analysis shells have been disabled for now and moved to `disabled/` so they can be restored later without cluttering the jamovi menu.

Upstream reference: https://github.com/jasp-stats/jaspAnova

License: GPL (>= 2), matching the upstream JASP module license declared in its DESCRIPTION file.

## Active Analyses

### JASP Enhanced ANOVA

Implemented for the current build:

- classical fixed-effects ANOVA
- WLS weights
- descriptives
- eta/partial eta/omega/partial omega effect sizes
- residual diagnostics
- custom one-factor contrast inference from numeric contrast rows
- post hoc comparisons
- marginal means and simple effects
- Kruskal-Wallis fallback
- Q-Q, residual, and raincloud-style plots
- generated residual and prediction columns
- APA/reproducibility text

### JASP Enhanced Repeated Measures ANOVA

Implemented for the current build:

- wide-format repeated-measures analysis using selected cells as one within-subject factor
- repeated-measures descriptives
- within-factor contrast inference
- post hoc paired comparisons
- marginal means and simple effects by between-subject factor
- Friedman test with Kendall's W and Conover's post hoc comparisons
- Levene's test for each repeated measures cell, and an optional pooled error term for follow-up tests
- Q-Q, residual, and raincloud-style plots
- generated subject-level mean residual and prediction columns
- APA/reproducibility text

### JASP Enhanced ANCOVA

Implemented for the current build:

- classical ANCOVA with fixed factors, covariates, WLS weights and custom model terms
- random factors entered as ordinary model factors (no variance components)
- factor-covariate independence checks alongside the ANOVA diagnostics
- contrasts, post hoc tests, marginal means, simple effects and plots
- APA/reproducibility text

### JASP Enhanced MANCOVA

Implemented for the current build:

- Pillai, Wilks, Hotelling-Lawley and Roy multivariate tests
- univariate follow-up tables
- assumption checks, descriptives and APA/reproducibility text

## Compared with JASP

The four analyses were run beside JASP 0.98 on the same data: balanced and unbalanced groups, missing values, covariates, weights, Type I, II and III sums of squares, every contrast type, and each correction JASP offers. These results agree: the ANOVA, ANCOVA and repeated measures tables, Levene, Welch and Brown-Forsythe, Mauchly and the sphericity corrections, partial effect sizes, contrasts, post hoc tests (including Games-Howell, Dunnett and Dunn), marginal means, simple main effects, Kruskal-Wallis, Friedman and Conover, and the MANOVA tests.

Some results differ on purpose:

- **Repeated measures η² and ω².** These use the total sum of squares. JASP leaves out differences between participants when there is no between-subject factor, and uses another formula for ω². Partial and generalized η², and partial ω², agree.
- **MANOVA.** The default is Type III sums of squares; JASP uses Type I. Choose Type I to match.
- **Post hoc confidence intervals.** Each table's interval goes with its own correction. JASP shows one interval for all corrections.

With a covariate in repeated measures ANOVA, the module follows JASP and does not centre it. The Type III main effect of the repeated measures factor is then tested where the covariate is 0, which is rarely what you want for something like age. Subtract the mean from the covariate first to test it for an average participant. Marginal means and post hoc tests already use the mean.

Not included: letter-based grouping tables, bootstrapped marginal means and post hoc tests, intervals on Q-Q plots, and most of JASP's extra settings for order-restricted hypotheses.

## Disabled Analyses

The following analysis shells are retained in `disabled/` but are not currently built into the jamovi module:

- Bayesian ANOVA
- Bayesian Repeated Measures ANOVA
- Bayesian ANCOVA

To re-enable one later, move its `.a.yaml`, `.u.yaml`, and `.r.yaml` files from `disabled/jamovi/` back into `jamovi/`, and move its `.b.R` implementation from `disabled/R/` back into `R/`. Then run the build command in `DEPLOYMENT.md`.

## Known Limitations

This is not yet full JASP parity. Remaining work includes exact JASP multi-factor custom contrast grammar, full multi-factor/nested repeated-measures construction, Bayesian/order-restricted Bayes factors and the options listed as not included above.

## Attribution

This module adapts functionality from open-source JASP analyses while providing a jamovi-native user experience. Please cite both jamovi and JASP when using this module.

The jamovi project. jamovi [Computer Software]. https://www.jamovi.org

JASP Team. JASP [Computer Software]. https://jasp-stats.org
