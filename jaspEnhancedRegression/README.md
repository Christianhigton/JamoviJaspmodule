# JASP Enhanced Regression for jamovi

Regression and correlation analyses for jamovi, in the style of the open-source JASP Regression module: JASP functionality with jamovi usability.

Version 0.2.2 keeps all models on the same complete cases when model transformations introduce missing or infinite values, including bootstrap samples, diagnostics and saved outputs. Bayesian regressions also support making every term mandatory, reporting the single model and its posterior coefficients.

## Analyses

| Analysis | What it gives |
|---|---|
| Correlation | Pearson, Spearman, Kendall and partial correlations; matrix or pairwise table; confidence intervals; normality tests; scatter plot matrix; heatmap |
| Linear Regression | Hierarchical blocks, backward / forward / stepwise selection, WLS weights, R² change, standardised estimates, VIF, part and partial correlations, bootstrap, marginal means, assumption checks, plots, saved residuals |
| Logistic Regression | Binary outcomes: odds ratios, pseudo R², likelihood ratio tests, classification, ROC and AUC, Hosmer-Lemeshow, Box-Tidwell, saved probabilities |
| Generalized Linear Model | Gaussian, binomial, Poisson, negative binomial, Gamma and inverse Gaussian families with a choice of links, offset and overdispersion check |
| Bayesian Correlation | Bayes factors, posterior medians and credible intervals for Pearson and Kendall; robustness check |
| Bayesian Linear Regression | Model comparison, inclusion probabilities and model-averaged coefficients with a JZS or BIC prior |
| Bayesian Logistic Regression | The same for binary outcomes, with the BIC approximation |

Each analysis also writes an APA paragraph and the matching R code or method note.

## Model terms

Left blank, the model holds every covariate and factor as a main effect. To change it, type the terms:

- `Age, Gender, Age:Gender` adds an interaction
- `Age, Gender | Stress` fits two hierarchical blocks and tests the change (linear and logistic regression)

Names with spaces work as they are. `I(Age^2)`, `poly(Age, 2)` and `log(Age)` are also allowed.

## Differences from JASP

- Not included: Spearman's rho in Bayesian Correlation; ordinal, multinomial and Firth models in the Generalized Linear Model; the other coefficient priors of Bayesian Linear Regression; any prior but BIC in Bayesian Logistic Regression.
- Hierarchical models are typed as blocks instead of being built in a list.
- Bootstrap intervals are percentile intervals.
- Bayesian results come from numerical integration, not sampling, and at most 12 (linear) or 10 (logistic) terms can be compared.

- Spearman and Kendall intervals use Fisher's z, and Generalized Linear Model intervals are Wald intervals; JASP's are profile intervals.
- VIF for a factor is reported on its usual scale; JASP reports the square-root type.
- Stepwise logistic regression selects by p-value, so it can stop at a different model from JASP.
- The multivariate normality test is a different statistic.

Results are tested against base R, `car`, `lmtest`, `MASS` and `BayesFactor`, and were run beside JASP 0.98 on the same data. Correlations, coefficients, fit statistics, classification and AUC, and Bayes factors agree. Bayesian averages also agree; their credible intervals differ slightly because JASP simulates them. Bayesian logistic regression with a factor could not be compared, because JASP gave no values.

## Build and test

See [DEPLOYMENT.md](../DEPLOYMENT.md). The module uses only R packages that come with jamovi.

## License and attribution

GPL (>= 2), matching the upstream module. Upstream reference: https://github.com/jasp-stats/jaspRegression

Please cite both jamovi and JASP when using this module.

- The jamovi project. jamovi [Computer Software]. https://www.jamovi.org
- JASP Team. JASP [Computer Software]. https://jasp-stats.org
