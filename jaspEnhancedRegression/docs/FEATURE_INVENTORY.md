# Feature Inventory: JASP Regression

Upstream inspected: `/private/tmp/jaspRegression` cloned from https://github.com/jasp-stats/jaspRegression on 2026-05-31.

License found in upstream DESCRIPTION: GPL (>= 2).

The analyses are new code written for jamovi; no upstream source code has been copied. The README lists the differences from JASP.

| JASP Feature | Included | Notes |
|--------------|----------|-------|
| Correlation | Implemented | Upstream reference: `R/correlation.R`, `R/correlationWrapper.R`, `inst/qml/Correlation.qml`. |
| Linear Regression | Implemented | Upstream reference: `R/regressionlinear.R`, wrapper, QML. |
| Logistic Regression | Implemented | Upstream reference: `R/regressionlogistic.R`, wrapper, QML. |
| Generalized Linear Model | Implemented | Upstream reference: `R/generalizedlinearmodel.R`, wrapper, QML. |
| Bayesian Correlation | Implemented | Upstream reference: `R/correlationbayesian.R`. |
| Bayesian Linear Regression | Implemented | Upstream reference: `R/regressionlinearbayesian.R`. |
| Bayesian Logistic Regression | Implemented | Upstream reference: `R/regressionlogisticbayesian.R`. |
| Model comparison | Implemented | Hierarchical blocks and stepwise selection; Bayesian model comparison and averaging. |
| Diagnostics and residual checks | Implemented | Normality, equal variance, collinearity, casewise, Hosmer-Lemeshow, Box-Tidwell, overdispersion. |
| Plots | Partly | Residual, partial, ROC, predicted value, scatter matrix, heatmap, prior and posterior, robustness and inclusion plots. No sequential analysis plot. |
| APA reporting | Implemented | One paragraph per analysis. |
| About and citation panel | Included | Implemented as static HTML per analysis for now. |

