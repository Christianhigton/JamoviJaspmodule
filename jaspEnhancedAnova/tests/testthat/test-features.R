near <- function(a, b, tol = 1e-6)
    length(a) == length(b) && all(is.finite(c(a, b))) && max(abs(as.numeric(a) - as.numeric(b))) < tol
tabs <- function(g) Filter(function(k) inherits(k, "Table"), g$items)
column <- function(t, n) vapply(seq_along(t$rowKeys), function(i) as.numeric(t$getCell(rowNo = i, col = n)$value), 0)
rm_data <- function() {
    set.seed(8); s <- rnorm(24)
    data.frame(g = factor(rep(c("a", "b"), 12)), t1 = s + rnorm(24), t2 = s + .6 + rnorm(24), t3 = s + 1 + rnorm(24))
}

test_that("contrast weights follow the JASP definitions", {
    w <- function(t) unname(do.call(rbind, .je_contrast_weights(t, c("a", "b", "c"))))
    expect_true(near(w("deviation"),  rbind(c(-1, 2, -1), c(-1, -1, 2)) / 3))
    expect_true(near(w("simple"),     rbind(c(-1, 1, 0), c(-1, 0, 1))))
    expect_true(near(w("difference"), rbind(c(-1, 1, 0), c(-.5, -.5, 1))))
    expect_true(near(w("helmert"),    rbind(c(1, -.5, -.5), c(0, 1, -1))))
    expect_true(near(w("repeated"),   rbind(c(1, -1, 0), c(0, 1, -1))))
    expect_true(near(w("polynomial"), t(stats::contr.poly(3))))
})

test_that("ANOVA contrasts match the linear model", {
    r <- enhancedAnova(InsectSprays, dependent = "count", fixedFactors = "spray",
                       contrastType = "simple", contrastEffectSize = TRUE)
    m <- stats::lm(count ~ spray, InsectSprays)
    cf <- summary(m)$coefficients[-1, ]
    t <- tabs(r$contrasts)[[1]]
    expect_true(near(column(t, "Estimate"), cf[, 1]))
    expect_true(near(column(t, "p"), cf[, 4]))
    expect_true(near(column(t, "Lower"), stats::confint(m)[-1, 1]))
    expect_true(near(column(t, "Cohen's d"), cf[, 1] / stats::sigma(m)))
})

test_that("RM contrasts are paired", {
    d <- rm_data()
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3"),
                                       contrastType = "repeated", contrastEffectSize = TRUE)
    t <- tabs(r$contrasts)[[1]]
    tt <- stats::t.test(d$t1, d$t2, paired = TRUE)
    expect_true(near(column(t, "p")[1], tt$p.value))
    expect_true(near(column(t, "Cohen's d")[1], mean(d$t1 - d$t2) / cell_sd(d[c("t1", "t2", "t3")])))
})

test_that("plots use the chosen factors and correct error bars", {
    d <- warpbreaks
    r <- enhancedAnova(d, dependent = "breaks", fixedFactors = c("wool", "tension"),
                       descriptivePlotHorizontalAxis = "tension", descriptivePlotSeparateLines = "wool",
                       barPlotHorizontalAxis = "tension", rainCloudHorizontalAxis = "tension")
    s <- r$descriptivePlot$state$summary
    expect_true(nrow(s) == 6)
    x <- d$breaks[d$wool == "A" & d$tension == "M"]
    k <- which(s$x == "M" & s$line == "A")
    expect_true(near(c(s$mean[k], s$lower[k]), c(mean(x), stats::t.test(x)$conf.int[1])))
    expect_true(nrow(r$barPlot$state$summary) == 3)
    expect_identical(levels(r$raincloudPlot$state$data$x), levels(d$tension))
    e <- enhancedAnova(d, dependent = "breaks", fixedFactors = "wool")
    expect_false(e$descriptivePlot$visible)
    expect_false(e$barPlot$visible)
})

test_that("RM plots show the repeated factor with Cousineau-Morey bars", {
    d <- rm_data()
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3"), rmFactorLevels = "p,q,r",
                                       descriptivePlotRmAxis = TRUE, descriptivePlotErrorBarType = "se")
    s <- r$descriptivePlot$state$summary
    m <- as.matrix(d[c("t1", "t2", "t3")])
    n <- m - rowMeans(m) + mean(m)
    expect_true(near(s$mean, colMeans(m)))
    expect_true(near(s$upper - s$mean, apply(n, 2, stats::sd) / sqrt(24) * sqrt(3 / 2)))
})

test_that("hypotheses are tested on group means and match bain", {
    d <- ToothGrowth; d$dose <- factor(d$dose, labels = c("low", "mid", "high"))
    f <- stats::lm(len ~ dose - 1, d)
    set.seed(100)
    b <- do.call(bain::bain, list(f, hypothesis = "doselow < dosemid < dosehigh"))
    for (h in c("low < mid < high", "doselow < dosemid < dosehigh")) {
        t <- tabs(enhancedAnova(d, dependent = "len", fixedFactors = "dose", restrictedSyntax = h)$orderRestrictions)
        expect_true(near(column(t[[1]], "BF (vs unconstrained)")[1], b$fit$BF.u[1], .02))
        expect_true(near(column(t[[2]], "Mean"), stats::coef(f)))
    }
    bad <- enhancedAnova(d, dependent = "len", fixedFactors = "dose", restrictedSyntax = "nope > low")
    expect_true(grepl("could not be evaluated", section(bad$orderRestrictions), fixed = TRUE))
})

test_that("hypotheses handle several factors, odd names and repeated measures", {
    d <- warpbreaks; names(d) <- c("my y", "the wool", "ten sion")
    t <- tabs(enhancedAnova(d, dependent = "my y", fixedFactors = c("the wool", "ten sion"),
                            restrictedSyntax = "A:L > A:M; B × L = B × M")$orderRestrictions)
    expect_true(length(t) == 3)
    cell <- tapply(d$`my y`, list(d$`ten sion`, d$`the wool`), mean)
    expect_true(near(column(t[[3]], "Mean"), as.vector(cell)))
    r <- rm_data()
    for (b in list(NULL, "g")) {
        a <- list(r, repeatedMeasuresCells = c("t1", "t2", "t3"), rmFactorLevels = "pre,mid,post",
                  restrictedSyntax = if (is.null(b)) "pre < mid < post" else "pre:a < mid:a < post:a")
        if (!is.null(b)) a$betweenSubjectFactors <- b
        t <- tabs(do.call(enhancedRepeatedMeasuresAnova, a)$orderRestrictions)
        expect_true(column(t[[1]], "BF (vs unconstrained)")[1] > 1)
    }
})
