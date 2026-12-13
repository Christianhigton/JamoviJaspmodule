test_that("transformed linear models share cases, bootstrap outcomes and case labels", {
    set.seed(10)
    d <- data.frame(x = c(-4:-1, 1:36), w = runif(40, .5, 2))
    d$y <- .2 * d$x + rnorm(40)
    run <- function(...) enhancedLinearRegression(data = d, dependent = "y", covariates = "x",
        modelTerms = "x | sqrt(x)", bootstrap = TRUE, bootstrapSamples = 100,
        casewise = TRUE, casewiseCutoff = 1, ...)
    for (weighted in c(FALSE, TRUE)) {
        r <- if (weighted) run(wlsWeights = "w") else run()
        q <- d[d$x >= 0, ]
        m <- if (weighted) lm(y ~ x + sqrt(x), q, weights = w) else lm(y ~ x + sqrt(x), q)
        m1 <- if (weighted) lm(y ~ x, q, weights = w) else lm(y ~ x, q)
        tab <- tables(r$modelSummary)[[1]]
        change <- anova(m1, m)[2, ]
        expect_true(near(c(tab$`F change`[3], tab$df1[3], tab$p[3]), c(change$F, change$Df, change$`Pr(>F)`)))
        expect_true(near(tail(tables(r$coefs)[[1]]$Estimate, 3), coef(m)))
        k <- which(abs(rstandard(m)) >= 1 | cooks.distance(m) > 1)
        cases <- tables(r$assumptions)[[1]]
        expect_true(near(cases$Case, as.integer(rownames(q))[k]))
        expect_true(near(cases$Observed, q$y[k]))
        # Independent case resampling and formula refitting, using the same seed.
        set.seed(1)
        b <- replicate(100, {
            sub <- q[sample.int(nrow(q), replace = TRUE), ]
            coef(if (weighted) lm(y ~ x + sqrt(x), sub, weights = w) else lm(y ~ x + sqrt(x), sub))
        })
        bt <- tables(r$bootstrapSection)[[1]]
        expect_true(near(bt$Lower, apply(b, 1, quantile, .025)))
        expect_true(near(bt$Upper, apply(b, 1, quantile, .975)))
        expect_true(grepl("4 cases", r$status$content))
    }
})

test_that("logistic and GLM transformations use the same complete cases for every fit", {
    set.seed(31)
    d <- data.frame(x = c(-4:-1, 1:56), n = 12, off = rnorm(60, 0, .1))
    d$y <- rbinom(60, 1, plogis(.05 * d$x - 1))
    d$k <- rbinom(60, d$n, plogis(.03 * d$x - 1))
    q <- d[d$x >= 0, ]
    r <- enhancedLogisticRegression(data = d, dependent = "y", covariates = "x", modelTerms = "x | sqrt(x)")
    m <- glm(y ~ x + sqrt(x), binomial, q)
    expect_true(near(tail(tables(r$coefs)[[1]]$Estimate, 3), coef(m)))
    ch <- anova(glm(y ~ x, binomial, q), m, test = "Chisq")[2, ]
    tab <- tables(r$modelSummary)[[1]]
    expect_true(near(c(tab$`chi-sq`[3], tab$`Δdf`[3], tab$p[3]), c(ch$Deviance, ch$Df, ch$`Pr(>Chi)`)))
    r <- enhancedGeneralizedLinearModel(data = d, dependent = "k", covariates = "x", family = "binomial",
        trials = "n", offset = "off", modelTerms = "sqrt(x)")
    m <- glm(cbind(k, n - k) ~ sqrt(x), binomial, q, offset = off)
    expect_true(near(tables(r$coefs)[[1]]$Estimate, coef(m)))
    expect_true(grepl("4 cases", r$status$content))
})

test_that("Bayesian transformed predictors use aligned outcomes", {
    set.seed(22)
    d <- data.frame(x = c(-4:-1, 1:36), y = rnorm(40), z = rbinom(40, 1, .5))
    q <- d[d$x >= 0, ]
    for (linear in c(TRUE, FALSE)) {
        r <- if (linear) enhancedBayesianLinearRegression(data = d, dependent = "y", covariates = "x", modelTerms = "sqrt(x)", prior = "bic") else
            enhancedBayesianLogisticRegression(data = d, dependent = "z", covariates = "x", modelTerms = "sqrt(x)")
        tab <- tables(r$comparison)[[1]]
        m0 <- if (linear) lm(y ~ 1, q) else glm(z ~ 1, binomial, q)
        m1 <- if (linear) lm(y ~ sqrt(x), q) else glm(z ~ sqrt(x), binomial, q)
        expect_true(near(log(tab$BF10[tab$Models == "sqrt(x)"]), (BIC(m0) - BIC(m1)) / 2))
    }
})

test_that("Bayesian regressions fit one model when every term is mandatory", {
    d <- reg_data()
    for (linear in c(TRUE, FALSE)) for (prior in c("uniform", "betaBinomial")) {
        f <- if (linear) enhancedBayesianLinearRegression else enhancedBayesianLogisticRegression
        r <- do.call(f, list(data = d, dependent = if (linear) "Fear" else "Passed",
            covariates = "Age", nullTerms = "Age", modelPrior = prior, posterior = TRUE))
        tab <- tables(r$comparison)[[1]]
        expect_true(nrow(tab) == 1)
        expect_true(near(c(tab$`P(M)`, tab$`P(M|data)`, tab$BF10), c(1, 1, 1)))
        expect_true(all(is.na(tab$BFM)))
        expect_true(nrow(tables(r$coefs)[[1]]) == 2)
        expect_true(grepl("only one model", r$status$content))
    }
})
