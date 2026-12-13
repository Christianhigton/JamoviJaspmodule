# Results checked against JASP 0.98, tested here with the same formulas on R's own data

tables_of <- function(g) Filter(function(k) inherits(k, "Table"), g$items)
column_of <- function(t, name) vapply(seq_along(t$rowKeys), function(i) as.numeric(t$getCell(rowNo = i, col = name)$value), 1)
titled <- function(g, text) Filter(function(t) grepl(text, t$title, fixed = TRUE), tables_of(g))[[1]]
same <- function(x, y, tol = 1e-6) length(x) == length(y) && all(abs(x - y) < tol)

rm_wide <- function() {
    set.seed(11)
    s <- rnorm(30, 10, 2)
    data.frame(t1 = s + rnorm(30), t2 = s + rnorm(30, 1), t3 = s + rnorm(30, 2), g = factor(rep(c("a", "b", "c"), each = 10)))
}
rm_run <- function(d, ...) enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3"), rmFactorSpec = "Time: one, two, three", ...)

test_that("the Vovk-Sellke ratio is the odds in favour of H1, and never below 1", {
    expect_true(same(.je_vovk_sellke(c(.05, .8)), c(1 / (-exp(1) * .05 * log(.05)), 1)))
    expect_true(is.na(.je_vovk_sellke(NA_real_)))
})

test_that("partial omega squared uses the sample size", {
    r <- enhancedAnova(warpbreaks, dependent = "breaks", fixedFactors = c("wool", "tension"), effectSizeEstimates = TRUE, effectSizePartialOmegaSquared = TRUE)
    a <- stats::anova(stats::lm(breaks ~ wool * tension, warpbreaks))
    f <- a$`F value`[1:3]; df <- a$Df[1:3]
    expect_true(grepl(sprintf("%.3f", (df * (f - 1) / (df * (f - 1) + 54))[2]), section(r$effectSizesSection), fixed = TRUE))
})

test_that("simple main effects use the error term of the full model", {
    r <- enhancedAnova(warpbreaks, dependent = "breaks", fixedFactors = c("wool", "tension"),
                       simpleMainEffectFactor = "tension", simpleMainEffectModeratorFactorOne = "wool")
    full <- stats::lm(breaks ~ wool * tension, warpbreaks)
    f <- vapply(c("A", "B"), function(w) stats::anova(stats::lm(breaks ~ tension, warpbreaks[warpbreaks$wool == w, ]))$`Mean Sq`[1] / stats::sigma(full)^2, 1)
    expect_true(same(column_of(tables_of(r$simpleEffectsSection)[[1]], "F"), f))
})

test_that("Dunnett compares each group with the first", {
    r <- enhancedAnova(InsectSprays, dependent = "count", fixedFactors = "spray", postHocTerms = "spray", postHocTypeDunnet = TRUE)
    t <- titled(r$postHocSection, "Dunnett")
    cf <- summary(stats::lm(count ~ spray, InsectSprays))$coefficients[-1, ]
    expect_true(same(column_of(t, "t"), cf[, 3]))
    p <- column_of(t, "p")
    expect_true(all(p >= cf[, 4] - 1e-6 & p <= pmin(1, 5 * cf[, 4]) + 1e-3))
})

test_that("RM reports every ticked correction, and Levene per cell", {
    d <- rm_wide()
    r <- rm_run(d, betweenSubjectFactors = "g", postHocRmTerms = "Time", postHocTerms = "g", postHocCorrectionHolm = TRUE,
                postHocCorrectionBonferroni = TRUE, postHocCorrectionTukey = TRUE, homogeneityTests = TRUE)
    for (x in c("Time (Holm)", "Time (Bonferroni)", "g (Tukey)")) expect_true(inherits(titled(r$postHocSection, x), "Table"))
    f <- vapply(d[1:3], function(y) stats::anova(stats::lm(abs(y - stats::ave(y, d$g)) ~ d$g))$`F value`[1], 1)
    expect_true(same(column_of(titled(r$assumptionsSection, "Levene"), "F"), f))
})

test_that("pooling the RM error term uses the error of the effect", {
    d <- rm_wide()
    long <- data.frame(y = unlist(d[1:3]), time = gl(3, 30), id = factor(rep(1:30, 3)))
    mse <- summary(stats::aov(y ~ time + Error(id / time), long))$`Error: id:time`[[1]]$`Mean Sq`[2]
    t <- tables_of(rm_run(d, postHocRmTerms = "Time", poolErrorTermFollowup = TRUE)$postHocSection)[[1]]
    expect_true(same(column_of(t, "SE"), rep(sqrt(2 * mse / 30), 3)))
    expect_true(same(column_of(t, "df"), rep(58, 3)))
    t <- tables_of(rm_run(d, postHocRmTerms = "Time")$postHocSection)[[1]]
    expect_true(same(column_of(t, "SE")[1], stats::sd(d$t1 - d$t2) / sqrt(30)))
})

test_that("Friedman and Conover run from the tick boxes", {
    d <- rm_wide()
    r <- rm_run(d, friedman = TRUE, conoverTest = TRUE)
    g <- r$nonparametric
    f <- stats::friedman.test(as.matrix(d[1:3]))
    expect_true(same(column_of(titled(g, "Friedman"), "χ²"), f$statistic))
    expect_true(same(column_of(titled(g, "Friedman"), "Kendall's W"), f$statistic / 60))
    expect_true(length(column_of(titled(g, "Conover"), "p")) == 3)
    expect_true(grepl("pvalue", titled(g, "Conover")$columns[["p (Holm)"]]$format))
})

test_that("bootstrap effect sizes do not depend on the effect size boxes", {
    r <- enhancedAnova(InsectSprays, dependent = "count", fixedFactors = "spray", postHocTypeStandardBootstrap = TRUE, postHocTypeStandardBootstrapSamples = 100)
    expect_true(any(vapply(r, function(x) inherits(x, "Group") && grepl("Bootstrap effect-size", section(x)), NA)))
})

test_that("MANOVA APA text follows its tick box", {
    run <- function(on) enhancedManova(iris, dependent = c("Sepal.Length", "Petal.Length"), fixedFactors = "Species", apaReport = on)$apa$visible
    expect_true(run(TRUE)); expect_false(run(FALSE))
})

test_that("RM covariates are not centred, as in JASP", {
    d <- rm_wide(); d$x <- seq(20, 49) + d$t1
    f <- function(d, ...) { t <- tables_of(rm_run(d, covariates = "x", ...)$modelSummary)[[1]]
        column_of(t, "F")[vapply(seq_along(t$rowKeys), function(i) t$getCell(rowNo = i, col = "Term")$value, "") == "Time"] }
    a <- car::Anova(stats::lm(cbind(t1, t2, t3) ~ x, d), idata = data.frame(Time = gl(3, 1)), idesign = ~Time, type = "III")
    expect_true(same(f(d), summary(a, multivariate = FALSE)$univariate.tests["Time", "F value"]))
    centred <- d; centred$x <- d$x - mean(d$x)
    expect_false(same(f(d), f(centred), .01))
    expect_true(same(f(d, sumOfSquares = "type2"), f(centred, sumOfSquares = "type2")))
})
