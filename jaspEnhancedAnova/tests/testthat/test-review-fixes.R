test_that("RM missing between-subject values agree with explicit complete-case analysis", {
    set.seed(101)
    d <- data.frame(t1 = rnorm(24), t2 = rnorm(24), t3 = rnorm(24),
        g = factor(rep(c("a", "b"), 12)), age = rnorm(24))
    d$g[2] <- NA; d$age[5] <- NA; d$t1[8] <- NA; d$age[10] <- NA
    run <- function(dat) enhancedRepeatedMeasuresAnova(data = dat, repeatedMeasuresCells = c("t1", "t2", "t3"),
        betweenSubjectFactors = "g", covariates = "age", rmFactorNames = "time", rmFactorLevels = "pre,post,follow")
    r <- run(d)
    q <- d[complete.cases(d) & is.finite(d$age), ]
    expected <- run(q)
    expect_true(grepl("4 cases", r$status$content))
    expect_identical(section(r$modelSummary), section(expected$modelSummary))
    expect_false(grepl("could not be fitted", r$status$content))
})

test_that("ANOVA and ANCOVA bootstrap intervals retain WLS weights", {
    set.seed(12)
    d <- data.frame(g = factor(rep(c("a", "b"), each = 20)),
        y = c(rnorm(20), rnorm(20, 3)), x = rnorm(40), w = 1)
    d$y[c(1, 21)] <- c(30, -30); d$w[c(1, 21)] <- 100
    for (ancova in c(FALSE, TRUE)) {
        f <- if (ancova) enhancedAncova else enhancedAnova
        args <- list(data = d, dependent = "y", fixedFactors = "g", wlsWeights = "w",
            postHocTypeStandardBootstrap = TRUE, postHocTypeStandardBootstrapSamples = 100,
            effectSizeEstimates = TRUE, effectSizePartialEtaSquared = TRUE)
        if (ancova) args$covariates <- "x"
        set.seed(42)
        r <- do.call(f, args)
        tab <- Filter(function(k) inherits(k, "Table"), r$effectSizesSection$items)
        point <- tab[[1]]$asDF; boot <- tab[[2]]$asDF
        expect_true(near(point$`partial eta squared`, boot$`partial eta squared`))
        # Independent weighted lm / car fits on each resampled data set.
        set.seed(42)
        b <- replicate(100, {
            sub <- d[sample.int(nrow(d), replace = TRUE), ]
            form <- if (ancova) y ~ g + x else y ~ g
            fit <- lm(form, sub, weights = w, contrasts = list(g = "contr.sum"))
            ss <- car::Anova(fit, type = 3)$`Sum Sq`
            effects <- ss[seq.int(2, length(ss) - 1)]
            effects / (effects + tail(ss, 1))
        })
        b <- matrix(b, nrow = nrow(boot))
        expect_true(near(boot$`boot lower 2.5%`, apply(b, 1, quantile, .025)))
        expect_true(near(boot$`boot upper 97.5%`, apply(b, 1, quantile, .975)))
    }
})

test_that("RM between-subject simple effects retain covariate adjustment", {
    set.seed(7)
    d <- data.frame(g = factor(rep(c("a", "b"), each = 30)))
    d$x <- 3 * (d$g == "b") + rnorm(60)
    d$t1 <- 4 * d$x + rnorm(60); d$t2 <- 4 * d$x + 1 + rnorm(60)
    r <- enhancedRepeatedMeasuresAnova(data = d, repeatedMeasuresCells = c("t1", "t2"),
        betweenSubjectFactors = "g", covariates = "x", rmFactorNames = "time", rmFactorLevels = "pre,post",
        simpleMainEffectFactor = "g", simpleMainEffectModeratorFactorOne = "time")
    tab <- Filter(function(k) inherits(k, "Table"), r$simpleEffectsSection$items)[[1]]$asDF
    expected <- vapply(c("t1", "t2"), function(y) car::Anova(lm(reformulate(c("g", "x"), y), d), type = 2)["g", "F value"], 1)
    expect_true(near(tab$F, expected))
    expect_true(all(tab$p > .05))
})

test_that("RM within-subject simple effects adjust paired differences for covariates", {
    set.seed(19)
    d <- data.frame(g = factor(rep(c("a", "b"), each = 30)), x = rnorm(60, 2))
    d$t1 <- 2 * d$x + rnorm(60); d$t2 <- 4 * d$x + rnorm(60)
    r <- enhancedRepeatedMeasuresAnova(data = d, repeatedMeasuresCells = c("t1", "t2"),
        betweenSubjectFactors = "g", covariates = "x", rmFactorNames = "time", rmFactorLevels = "pre,post",
        simpleMainEffectFactor = "time", simpleMainEffectModeratorFactorOne = "g")
    tab <- Filter(function(k) inherits(k, "Table"), r$simpleEffectsSection$items)[[1]]$asDF
    expected <- vapply(levels(d$g), function(g) {
        q <- d[d$g == g, ]
        summary(lm(I(t1 - t2) ~ x, q))$coefficients[1, "t value"]^2
    }, 1)
    expect_true(near(tab$F, expected))
})
