COV <- c("Stress (pre)", "Age")

test_that("linear regression matches lm, car and lmtest", {
    d <- reg_data(); q <- plain(d)
    r <- all_on(enhancedLinearRegression, list(data = d, dependent = "Fear", covariates = COV, factors = "Film Type"), bootstrapSamples = 100)
    m <- lm(fear ~ stress + age + film, q); s <- summary(m)
    k <- tables(r$coefs)[[1]]; k <- k[7 - 5:1, ]
    expect_true(near(k$Estimate, coef(m)))
    expect_true(near(k$SE, s$coefficients[, 2]))
    expect_true(near(k$p, s$coefficients[, 4]))
    expect_true(near(c(k$Lower, k$Upper), c(confint(m))))
    expect_true(near(k$VIF[2:3], car::vif(m)[1:2, 1]))
    expect_true(near(k[["β"]][2], coef(lm(scale(fear) ~ scale(stress) + age + film, q))[2]))
    expect_true(near(k$Part[2], cor(q$fear, resid(lm(stress ~ age + film, q)))))
    expect_true(near(k$Partial[2], cor(resid(lm(fear ~ age + film, q)), resid(lm(stress ~ age + film, q)))))
    expect_true(any(grepl("Film Type (Slasher)", k$Term, fixed = TRUE)))
    f <- tables(r$modelSummary)[[1]][2, ]
    expect_true(near(c(f[["R²"]], f[["Adjusted R²"]], f$RMSE, f[["F change"]]), c(s$r.squared, s$adj.r.squared, s$sigma, s$fstatistic[1])))
    expect_true(near(f[["Durbin-Watson"]], lmtest::dwtest(m)$statistic))
    a <- tables(r$assumptions)
    expect_true(near(a[[2]][["chi-sq"]], lmtest::bptest(m)$statistic))
    expect_true(near(a[[1]]$W, shapiro.test(rstandard(m))$statistic))
})

test_that("hierarchical blocks give the right change test", {
    d <- reg_data(); q <- plain(d)
    r <- enhancedLinearRegression(data = d, dependent = "Fear", covariates = c("Stress (pre)", "Age"), factors = c("Film Type", "Gender"),
                                  modelTerms = "Age, Gender | Stress (pre), Film Type | Stress (pre):Film Type")
    t <- tables(r$modelSummary)[[1]]
    a <- anova(lm(fear ~ age + gender, q), lm(fear ~ age + gender + stress + film, q))
    b <- anova(lm(fear ~ age + gender + stress + film, q), lm(fear ~ age + gender + stress * film, q))
    expect_true(nrow(t) == 4)
    expect_true(near(c(t[["F change"]][3:4], t$p[3:4]), c(a$F[2], b$F[2], a$`Pr(>F)`[2], b$`Pr(>F)`[2])))
    expect_true(grepl("Adding block 2", words(r$apa)))
})

test_that("weighted regression matches lm", {
    d <- reg_data(); d$w <- d$Age; q <- plain(d[1:8])
    r <- enhancedLinearRegression(data = d, dependent = "Fear", covariates = "Stress (pre)", wlsWeights = "w")
    s <- summary(lm(fear ~ stress, q, weights = d$w))
    expect_true(near(tables(r$coefs)[[1]]$SE[2:3], s$coefficients[, 2]))
    expect_true(near(tables(r$modelSummary)[[1]][["R²"]][2], s$r.squared))
})

test_that("selection methods find the real predictors and respect blocks", {
    set.seed(3)
    d <- data.frame(matrix(rnorm(600), 100)); d$y <- d$X1 + d$X2 + rnorm(100)
    last <- function(m, terms = "") {
        k <- tables(enhancedLinearRegression(data = d, dependent = "y", covariates = paste0("X", 1:6), method = m, modelTerms = terms)$coefs)[[1]]
        i <- tail(which(!is.na(k$Model)), 1)
        k$Term[i:nrow(k)]
    }
    best <- names(coef(step(lm(y ~ ., d), trace = 0, k = qchisq(.9, 1))))
    for (m in c("backward", "forward", "stepwise")) expect_true(all(c("X1", "X2") %in% last(m)))
    expect_true(setequal(last("backward"), best))
    expect_true("X6" %in% last("stepwise", "X6 | X1, X2, X3"))
})

test_that("logistic regression matches glm", {
    d <- reg_data(); q <- plain(d)
    r <- all_on(enhancedLogisticRegression, list(data = d, dependent = "Passed", covariates = COV, factors = "Gender"), bootstrapSamples = 100)
    m <- glm(passed ~ stress + age + gender, binomial, q); s <- summary(m)$coefficients
    k <- tables(r$coefs)[[1]][2:5, ]
    expect_true(near(k$Estimate, s[, 1])); expect_true(near(k$SE, s[, 2])); expect_true(near(k$p, s[, 4]))
    expect_true(near(c(k[["OR lower"]], k[["OR upper"]]), c(exp(confint.default(m)))))
    o <- tables(r$omnibusSection)[[1]]; a <- car::Anova(m, type = 2)
    expect_true(near(o[["chi-sq"]], a[[1]])); expect_true(near(o$p, a[[3]]))
    f <- tables(r$modelSummary)[[1]][2, ]
    expect_true(near(f[["McFadden R²"]], 1 - m$deviance / m$null.deviance))
    cl <- tables(r$classificationSection)
    tab <- table(q$passed, fitted(m) >= .5)
    expect_true(near(c(cl[[1]]$c0[1:2], cl[[1]]$c1[1:2]), c(tab)))
    w <- wilcox.test(fitted(m)[q$passed == "Yes"], fitted(m)[q$passed == "No"])
    expect_true(near(cl[[2]]$Value[2], w$statistic / prod(table(q$passed))))
})

test_that("the outcome level can be chosen and interactions are tested as Type II", {
    d <- reg_data(); q <- plain(d)
    r <- enhancedLogisticRegression(data = d, dependent = "Passed", covariates = "Age", factors = "Gender", outcomeLevel = "first",
                                    omnibus = TRUE, modelTerms = "Age*Gender")
    m <- glm(passed == "No" ~ age * gender, binomial, q)
    expect_true(near(tables(r$coefs)[[1]]$Estimate[2:5], coef(m)))
    expect_true(near(tables(r$omnibusSection)[[1]][["chi-sq"]], car::Anova(m, type = 2)[[1]], 1e-5))
})

test_that("generalized linear models match glm in every family", {
    d <- reg_data(); q <- plain(d)
    d$Pos <- q$pos <- exp(q$fear / 20 + rnorm(90, 0, .2)); d$n <- q$n <- 12; d$k <- q$k <- rbinom(90, 12, plogis((q$age - 40) / 20))
    check <- function(dep, fam, fit, ...) {
        r <- all_on(enhancedGeneralizedLinearModel, list(data = d, dependent = dep, covariates = COV, factors = "Gender", family = fam), ...)
        k <- tables(r$coefs)[[1]]; s <- summary(fit)$coefficients
        expect_true(near(k$Estimate, s[, 1], 1e-5)); expect_true(near(k$p, s[, 4], 1e-5))
        r
    }
    f <- function(y) stats::as.formula(paste(y, "~ stress + age + gender"))
    check("Fear", "gaussian", glm(f("fear"), gaussian, q))
    check("Passed", "binomial", glm(f("passed"), binomial, q))
    check("Passed", "binomial", glm(f("passed"), binomial("probit"), q), link = "probit")
    check("k", "binomial", glm(f("cbind(k, n - k)"), binomial, q), trials = "n")
    r <- check("Count", "poisson", glm(f("count"), poisson, q))
    a <- car::Anova(glm(f("count"), poisson, q), type = 2)
    expect_true(near(tables(r$omnibusSection)[[1]][["chi-sq"]], a[[1]]))
    check("Pos", "gamma", glm(f("pos"), Gamma("log"), q))
    check("Pos", "inverseGaussian", glm(f("pos"), inverse.gaussian("log"), q))
    set.seed(1); d$Over <- q$over <- MASS::rnegbin(90, 6, 1.2)
    check("Over", "negbin", MASS::glm.nb(f("over"), q))
    r <- enhancedGeneralizedLinearModel(data = d, dependent = "Fear", covariates = c("Stress (pre)", "Age"), family = "poisson")
    expect_true(grepl("whole numbers", words(r$status)))
})

test_that("correlations match cor.test, and partial correlations the residual method", {
    d <- reg_data(); d$Age[c(3, 8)] <- NA; q <- plain(d)
    v <- c("Stress (pre)", "Age", "Fear", "p")
    r <- all_on(enhancedCorrelation, list(data = d, variables = v), layout = "pairwise")
    k <- tables(r$correlations)[[1]]
    for (m in c("pearson", "spearman", "kendall")) {
        t <- suppressWarnings(cor.test(q$stress, q$age, method = m))
        row <- k[match(m, c("pearson", "spearman", "kendall")), ]
        expect_true(near(c(row$Estimate, row$p), c(t$estimate, t$p.value)))
        if (m == "pearson") expect_true(near(c(row$Lower, row$Upper), t$conf.int))
    }
    expect_true(k$N[1] == 88)
    r <- enhancedCorrelation(data = d, variables = c("Stress (pre)", "Fear"), partialOut = c("Age", "p"), layout = "pairwise")
    u <- na.omit(q); t <- summary(lm(fear ~ stress + age + p, u))$coefficients[2, 3:4]
    k <- tables(r$correlations)[[1]]
    expect_true(near(k[["Partial Pearson's r"]], cor(resid(lm(fear ~ age + p, u)), resid(lm(stress ~ age + p, u)))))
    expect_true(near(k$p, t[2]))
    m <- tables(all_on(enhancedCorrelation, list(data = d, variables = v))$correlations)[[1]]
    expect_true(nzchar(m$c1[nrow(m)]) && m$c1[1] == "—")
})

test_that("Bayesian Pearson correlation matches BayesFactor", {
    f <- utils::getFromNamespace(".jr_bayes_cor", "jaspEnhancedRegression")
    q <- plain(reg_data())
    for (w in c(1 / 3, 1)) {
        b <- BayesFactor::extractBF(BayesFactor::correlationBF(q$fear, q$stress, rscale = w))$bf
        expect_true(abs(log(b) - f(cor(q$fear, q$stress), 90, w)$logbf) < 1e-4)
    }
    # One-sided Bayes factors average to the two-sided one
    s <- function(a, m) exp(f(.2, 40, 1, a, m)$logbf)
    for (m in c("pearson", "kendall")) expect_true(near((s("greater", m) + s("less", m)) / 2, s("twoSided", m), 1e-4))
    # A near-perfect correlation and a very large sample still give finite answers
    for (b in list(f(.9999, 30), f(.05, 50000), f(0, 5), f(.9, 8, .05), f(.3, 30, 2)))
        expect_true(all(is.finite(c(b$logbf, b$median, b$lower, b$upper))) && b$lower <= b$median && b$median <= b$upper)
})

test_that("Bayesian linear regression matches BayesFactor and exact enumeration", {
    d <- reg_data(); q <- plain(d)
    r <- all_on(enhancedBayesianLinearRegression, list(data = d, dependent = "Fear", covariates = c(COV, "p")), modelsShown = 20)
    t <- tables(r$comparison)[[1]]
    expect_true(nrow(t) == 8 && near(sum(t[["P(M|data)"]]), 1) && near(sum(t[["P(M)"]]), 1))
    b <- function(f) BayesFactor::linearReg.R2stat(90, length(attr(terms(f), "term.labels")), summary(lm(f, q))$r.squared, .354, simple = TRUE)
    full <- t$BF10[t$Models == "Stress (pre) + Age + p"]
    expect_true(near(log(full), log(b(fear ~ stress + age + p)), 1e-4))
    expect_true(near(log(t$BF10[t$Models == "Stress (pre)"]), log(b(fear ~ stress)), 1e-4))
    expect_true(near(t$BF10[t$Models == "Null model"], 1))
    # Inclusion probability from the model table
    i <- tables(r$inclusionSection)[[1]]
    expect_true(near(i[["P(incl|data)"]][2], sum(t[["P(M|data)"]][grepl("Age", t$Models)])))
    expect_true(near(i[["P(incl)"]], rep(.5, 3)))
})

test_that("posterior summaries agree with simulation", {
    ns <- asNamespace("jaspEnhancedRegression")
    set.seed(8); n <- 25; d <- data.frame(y = rnorm(n), a = rnorm(n)); d$y <- d$y + .5 * d$a
    space <- ns$.jr_model_space("a"); fit <- ns$.jr_bayes_fit(space, d, "y", "linear", "jzs", .354)
    lb <- vapply(fit$models, `[[`, 1, "logbf"); p <- exp(lb) / sum(exp(lb))
    s <- ns$.jr_mix_summary(ns$.jr_mixture(fit, p, 1), .95)
    # Gibbs-free draws: model, then g by rejection-free resampling from its prior, then sigma and beta
    N <- 4e5; g <- 1 / rgamma(N, .5, n * .354^2 / 2)
    y <- d$y - mean(d$y); x <- d$a - mean(d$a); r2 <- cor(x, y)^2; sy <- sum(y^2)
    g <- sample(g, N, TRUE, (1 + g)^((n - 2) / 2) * (1 + g * (1 - r2))^(-(n - 1) / 2))
    sh <- g / (1 + g); sig2 <- sy * (1 - sh * r2) / rchisq(N, n - 1)
    beta <- rnorm(N, sh * sum(x * y) / sum(x^2), sqrt(sh * sig2 / sum(x^2))) * (runif(N) < p[2])
    expect_true(abs(s["mean"] - mean(beta)) < .01 && abs(s["sd"] - sd(beta)) < .01)
    expect_true(abs(s["lower"] - quantile(beta, .025)) < .02 && abs(s["upper"] - quantile(beta, .975)) < .02)
})

test_that("Bayesian logistic regression uses the BIC of glm", {
    d <- reg_data(); q <- plain(d)
    r <- all_on(enhancedBayesianLogisticRegression, list(data = d, dependent = "Passed", covariates = COV, factors = "Gender"), modelPrior = "uniform", posteriorModel = "best")
    t <- tables(r$comparison)[[1]]
    m <- glm(passed ~ stress, binomial, q); m0 <- glm(passed ~ 1, binomial, q)
    expect_true(near(log(t$BF10[t$Models == "Stress (pre)"]), (BIC(m0) - BIC(m)) / 2))
    expect_true(near(t[["P(M)"]], rep(1 / 8, 8)))
})

test_that("interactions keep their main effects, and chosen terms stay in every model", {
    d <- reg_data()
    r <- enhancedBayesianLinearRegression(data = d, dependent = "Fear", covariates = c("Stress (pre)", "Age"), factors = "Film Type",
                                          modelTerms = "Age, Film Type, Age:Film Type, Stress (pre)", nullTerms = "Stress (pre)", modelsShown = 50)
    t <- tables(r$comparison)[[1]]
    expect_true(nrow(t) == 5 && sum(grepl("✻", t$Models)) == 1)
    expect_true(grepl("Stress", t$Models[grepl("Null", t$Models)]))
})

test_that("unsuitable input gives a message and an empty table, never an error", {
    d <- reg_data()
    d$flat <- 1; d$three <- factor(rep(c("a", "b", "c"), 30)); d$same <- d$Fear; d$one <- factor("x")
    funs <- list(enhancedLinearRegression, enhancedLogisticRegression, enhancedGeneralizedLinearModel, enhancedBayesianLinearRegression, enhancedBayesianLogisticRegression)
    for (fun in funs) {
        f <- function(...) do.call(fun, list(...))   # jamovi reads bare argument names as columns
        dep <- if (identical(fun, enhancedLogisticRegression) || identical(fun, enhancedBayesianLogisticRegression)) "Passed" else "Fear"
        expect_true(grepl("Select a dependent", words(f(data = d, dependent = NULL, covariates = "Age")$status)))
        expect_true(grepl("same value", words(f(data = d, dependent = dep, covariates = "flat")$status)))
        expect_true(grepl("one level", words(f(data = d, dependent = dep, factors = "one")$status)))
        expect_true(grepl("not one of", words(f(data = d, dependent = dep, covariates = c("Stress (pre)", "Age"), modelTerms = "Age, Nope")$status)))
        expect_true(grepl("cannot be used", words(f(data = d, dependent = dep, covariates = c("Stress (pre)", "Age"), modelTerms = "system(Age)")$status)))
        expect_true(grepl("could not be read", words(f(data = d, dependent = dep, covariates = c("Stress (pre)", "Age"), modelTerms = "Age + ) x")$status)))
    }
    expect_true(grepl("exactly two", words(enhancedLogisticRegression(data = d, dependent = "three", covariates = "Age")$status)))
    expect_true(grepl("exactly", words(enhancedLinearRegression(data = d, dependent = "Fear", covariates = c("Age", "same"))$status)))
    expect_true(grepl("at least two", words(enhancedCorrelation(data = d, variables = "Age")$status)))
    expect_true(grepl("Blank", words(enhancedCorrelation(data = d, variables = c("Age", "flat"))$status)))
    expect_true(grepl("Blank", words(enhancedBayesianCorrelation(data = d, variables = c("Fear", "same", "flat"))$status)))
})

test_that("empty cells and perfect separation keep their tables", {
    d <- reg_data(); d <- d[!(d$Gender == "Man" & d$`Film Type` == "Slasher"), ]
    r <- all_on(enhancedLinearRegression, list(data = d, dependent = "Fear", covariates = COV, factors = c("Film Type", "Gender"), modelTerms = "Age, Film Type*Gender"), bootstrapSamples = 100)
    expect_true(nrow(tables(r$coefs)[[1]]) == 8 && grepl("could not be estimated", words(r$coefs)))
    d$z <- factor(ifelse(d$Passed == "Yes", "q", "r"))
    r <- enhancedLogisticRegression(data = d, dependent = "Passed", factors = "z")
    expect_true(grepl("separate", words(r$status)) && length(tables(r$coefs)) == 1)
})
