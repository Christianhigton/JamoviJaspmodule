# Feature inventory and verification

Scope: the classical ANOVA and repeated-measures analyses, plus the dedicated ANCOVA entry in version 0.3.0. Reference desktop: **JASP 0.99.0**, Windows ANOVA bundle **0.96.6-release.803**. Exact provenance is in [jasp-reference.json](jasp-reference.json). The interface uses native jamovi controls and tables.

“Implemented” describes working code and exposed controls. “Golden” means selected numerical cases were checked against independent upstream results; it does not certify all option combinations.

| Feature | ANOVA | Repeated measures | Verification / behavior |
|---|---|---|---|
| Factors and covariates | Implemented | Implemented | Model tests and generated public-entrypoint checks |
| WLS weights | Implemented | — | Positive weights; weighted lm |
| Automatic/manual model terms | Implemented | Implemented | Explicit terms retained; empty manual models rejected |
| SS types I, II, III | Implemented | Implemented | car checks; exact-bundle mixed RM golden cases including covariates |
| Multiple within-subject factors | — | Implemented | Dynamic Cartesian grid, subject-level strata, multifactor golden cases |
| Incomplete/missing subjects | Implemented | Implemented | Complete cases and omission counts; invalid designs diagnosed |
| Eta, partial eta, omega, partial omega | Implemented | Implemented | effectsize on selected ANOVA table / afex model |
| Generalized eta squared | — | Implemented | afex generalized effect size |
| Effect-size CIs | Implemented | Not exposed, matching reference | Regular-model noncentral-F intervals |
| Vovk–Sellke maximum p-ratio | Implemented | Implemented | Optional omnibus column |
| Welch / Brown–Forsythe | Implemented | — | Supported one-way models; invalid combinations reported |
| Levene / residual Q-Q with CI | Implemented | Implemented | Real statistics and ggplot rendering |
| Mauchly, epsilon, GG/HF correction | — | Implemented | afex/car sphericity results and corrected rows |
| Built-in per-factor contrasts | Implemented | Implemented | Simple, deviation, difference, Helmert, repeated, polynomial; coefficients checked against exact bundle |
| Custom interaction contrasts | Implemented | Implemented | Numeric rows in displayed cell order; finite coefficients must sum to zero |
| Contrast CIs / Cohen's d | Implemented | Implemented | Estimate scale retained; d normalizes weights |
| Post hoc corrections | Implemented | Implemented | Tukey, Scheffé, Holm, Bonferroni, Sidak; FDR where exposed |
| Dunnett / Games–Howell | Implemented | Not exposed | Observed-factor comparisons, group variance checks |
| Conditional comparisons | Implemented | Implemented | Each interaction factor direction |
| Post hoc CIs, d, flags, letter groups | Implemented | Implemented | Letter grouping and correction checks |
| Bootstrap post hoc / marginal means | Implemented | Implemented | Seeded boot, RM subject resampling, BCa intervals, median/SE/bias; model-based tests labeled |
| Estimated marginal means | Implemented | Implemented | Covariates at means; zero and pairwise comparisons |
| Simple effects, one/two moderators | Implemented | Implemented | Selected simple factor honored; within, between, mixed and two-moderator tests |
| Pooled simple-effect errors | Implemented | Implemented | RM pooled strata and Satterthwaite df; golden uses newer upstream pooling correction |
| Simple-effect sizes / pairwise tests | Implemented | Implemented | Optional estimates/comparisons, selected errors honored |
| Descriptive / bar / raincloud plots | Implemented | Implemented | Axes, lines, facets, CI/SE, orientation; RM averaging and normalization where exposed |
| Residual plots | Implemented | Implemented | Fitted values versus residuals |
| Kruskal–Wallis / Dunn | Implemented | — | Rank eta/epsilon and seeded CIs; raw/Bonferroni/Holm p and rank-biserial effects |
| Friedman / Conover | — | Implemented | Optional grouping; unused RM factors require explicit averaging; reference Friedman fixture |
| Order-restricted hypotheses | GORIC | GORICA | Named models, complement/unconstrained references, ratios/matrix, coefficient aliases |
| Restricted summaries / marginal means | Implemented | Implemented | Per-model requests, highlighting, percentile bootstrap CIs |
| Informed tests / HC standard errors | Implemented | Not exposed | restriktor regular-model tests and corrections |
| Residual / prediction dataset columns | Implemented | Implemented | Native Output controls, row mapping, custom names; RM exports subject means |
| APA narrative / R syntax | Implemented | Implemented | Opt-in output; correction choices visible in native tables |
| Wider assignment boxes | Implemented | Implemented | 300px targets, balanced source pane, stacked RM cell labels |
| Legacy RM options | Migration | Migration | Valid complete designs migrate; ambiguous/incomplete inputs diagnosed |

## Limits and alternatives

- This release covers ANOVA, repeated-measures ANOVA, and the dedicated ANCOVA entry. MANOVA/MANCOVA, Bayesian analyses, regression, and arbitrary nested repeated designs are outside this branch; separate upstream MANCOVA work is preserved on main.
- Custom contrasts use explicit numeric rows rather than JASP's QML grammar. An ordering table identifies each coefficient's cell.
- Styling and export use jamovi facilities. There are no placeholder Word/PDF, teaching-mode, clipboard, leverage, Cook's-distance, or Mahalanobis controls. Use jamovi's results copy/export and dedicated diagnostic analyses where needed.
- Rank tests use observed outcomes without adjustment for other factors, covariates, or WLS weights; the results state this.
- The reference uses R 4.5.2; this build uses jamovi's R 4.5.0 and compatible Windows dependencies. Comparisons use numerical tolerances. Pooled simple effects follow the newer upstream correction recorded with the fixture.
- Cross-application GUI certification, every order-restriction geometry, large-data performance, and exhaustive bootstrap/follow-up combinations remain outside the current evidence. Optional-feature errors and warnings are displayed instead of silently substituting a calculation.

## Reproducible checks

`scripts/test.R` writes assertions and runtime versions to `build/acceptance`. `scripts/test-gui.js` checks design initialization, cell identity during reorder, stale selections, and multifactor ordering. `scripts/gui-check.py` checks the isolated running jamovi UI and captures screenshots. See [DEPLOYMENT.md](../../DEPLOYMENT.md).

## Dedicated ANCOVA in 0.3.0

ANCOVA shares the tested regular-model features in the table above: multiple covariates, factors, positive WLS weights, SS I/II/III, custom models including factor–covariate interactions, adjusted means, contrasts, post hoc tests, categorical simple effects with one/two moderators, bootstrap intervals, GORIC restrictions, plots, and dataset outputs. Covariates remain in simple-effect models. Adjusted means use covariate means; main effects with covariate interactions are evaluated at zero unless users center their covariates.

The native GUI uses the same assignment widths as ANOVA. A continuous covariate can be the descriptive plot's horizontal axis, with categorical lines/panels. This is explicitly an adjusted model trend with confidence/SE bands, averaging unused factor levels equally. Bar/raincloud plots retain categorical axes.

The opt-in regression-slope homogeneity diagnostic jointly compares the additive factorial ANCOVA model against all individual factor-by-covariate interactions. It uses the same complete cases and WLS weights. Factor–covariate independence tests use observed covariates. These are supplemental diagnostics; neither automatically changes the chosen model. Welch/Brown–Forsythe controls and experimental random-factor controls are hidden for ANCOVA, following the stable JASP workflow.

The existing enhancedAncova entrypoint and comma-separated modelTerms strings remain accepted; colon-separated interactions are supported. New modelTermsStructured terms and automaticModel provide the native model builder. Valid legacy terms migrate on opening. Unsupported legacy syntax is diagnosed and must be cleared/rebuilt rather than being treated as a full model. Random-factor selections are explicitly rejected, not treated as fixed factors.

Independent golden fixtures execute the pinned JASP bundle's .anovaModel function on balanced/unbalanced two-covariate data, with/without WLS and all three SS types. They also check adjusted means. Type I follows that release's model-term ordering, including its multiple-covariate ordering behavior.
