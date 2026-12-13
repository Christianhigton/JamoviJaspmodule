close_to <- function(a, b, tol = 1e-6)
    length(a) == length(b) && all(is.finite(c(a, b))) && max(abs(as.numeric(a) - as.numeric(b))) < tol
tbls <- function(g) Filter(function(k) inherits(k, "Table"), g$items)
col_values <- function(t, n) sapply(seq_along(t$rowKeys), function(i) t$getCell(rowNo = i, col = n)$value)
four_cells <- function() {
    set.seed(8); s <- rnorm(24)
    d <- data.frame(g = factor(rep(c("a", "b"), 12)), t1 = s + rnorm(24), t2 = s + .6 + rnorm(24),
                    t3 = s + 1 + rnorm(24), t4 = s + rnorm(24))
    d$t4[d$g == "b"] <- d$t4[d$g == "b"] + 1
    d
}

test_that("MANCOVA and ANCOVA fit the factor interaction by default", {
    set.seed(2)
    d <- data.frame(a = factor(rep(c("x", "y"), 20)), b = factor(rep(c("p", "q"), each = 20)), z = rnorm(40))
    d$y1 <- rnorm(40) + (d$a == "x" & d$b == "p")
    d$y2 <- rnorm(40)
    m <- enhancedManova(d, dependent = c("y1", "y2"), fixedFactors = c("a", "b"), covariates = "z")
    expect_true("a ✻ b" %in% col_values(tbls(m$multivariateTests)[[1]], "Term"))
    a <- enhancedAncova(d, dependent = "y1", fixedFactors = c("a", "b"), covariates = "z")
    expect_true("a ✻ b" %in% col_values(tbls(a$modelSummary)[[1]], "Term"))
    # A typed model still wins
    m <- enhancedManova(d, dependent = c("y1", "y2"), fixedFactors = c("a", "b"), covariates = "z", modelTerms = "a, b, z")
    expect_false("a ✻ b" %in% col_values(tbls(m$multivariateTests)[[1]], "Term"))
})

test_that("numbers stored as Nominal are used as numbers", {
    d <- four_cells()
    n <- d
    for (v in c("t1", "t2", "t3")) {
        d[[v]] <- round(d[[v]] * 2)
        x <- factor(d[[v]])
        attr(x, "values") <- as.integer(levels(x))
        n[[v]] <- x
    }
    num <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3"), betweenSubjectFactors = "g")
    nom <- enhancedRepeatedMeasuresAnova(n, repeatedMeasuresCells = c("t1", "t2", "t3"), betweenSubjectFactors = "g")
    expect_identical(section(nom$modelSummary), section(num$modelSummary))
})

test_that("post hoc effect sizes and significance flags are shown", {
    r <- enhancedAnova(InsectSprays, dependent = "count", fixedFactors = "spray", postHocTerms = "spray",
                       postHocTypeStandardEffectSize = TRUE, postHocSignificanceFlag = TRUE)
    t <- tbls(r$postHocSection)[[1]]
    m <- stats::lm(count ~ spray, InsectSprays)
    expect_true(close_to(col_values(t, "Cohen's d")[1], (mean(InsectSprays$count[1:12]) - mean(InsectSprays$count[13:24])) / stats::sigma(m)))
    expect_identical(col_values(t, "Sig.")[1:2], c("", "***"))

    d <- four_cells()
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3", "t4"),
                                       rmFactorSpec = "A: a1, a2; B: b1, b2", postHocRmTerms = "A * B",
                                       postHocEffectSize = TRUE, postHocSignificanceFlag = TRUE)
    t <- tbls(r$postHocSection)[[1]]
    dif <- d$t1 - d$t3  # a1 b1 - a2 b1
    expect_true(close_to(col_values(t, "Cohen's d")[1], mean(dif) / cell_sd(d[c("t1", "t2", "t3", "t4")])))
    expect_true(all(col_values(t, "Sig.") %in% c("", "*", "**", "***")))
})

test_that("Welch and Brown-Forsythe are both reported, with a note when unavailable", {
    r <- enhancedAnova(InsectSprays, dependent = "count", fixedFactors = "spray",
                       homogeneityCorrectionWelch = TRUE, homogeneityCorrectionBrown = TRUE)
    t <- tbls(r$modelSummary)[[2]]
    expect_identical(col_values(t, "Correction"), c("Brown-Forsythe", "Welch"))
    w <- stats::oneway.test(count ~ spray, InsectSprays)
    expect_true(close_to(col_values(t, "F")[2], unname(w$statistic)))
    r <- enhancedAnova(warpbreaks, dependent = "breaks", fixedFactors = c("wool", "tension"),
                       homogeneityCorrectionWelch = TRUE)
    expect_true(grepl("only available for a one-way design", section(r$modelSummary), fixed = TRUE))
})

test_that("RM simple main effects accept repeated measures factors", {
    d <- four_cells()
    run <- function(...) enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3", "t4"),
                                                       rmFactorSpec = "A: a1, a2; B: b1, b2", ...)
    t <- tbls(run(simpleMainEffectFactor = "A", simpleMainEffectModeratorFactorOne = "B")$simpleEffectsSection)[[1]]
    expect_true(close_to(col_values(t, "F"), c(stats::t.test(d$t1, d$t3, paired = TRUE)$statistic^2,
                                           stats::t.test(d$t2, d$t4, paired = TRUE)$statistic^2)))
    t <- tbls(run(betweenSubjectFactors = "g", simpleMainEffectFactor = "g",
                  simpleMainEffectModeratorFactorOne = "A", simpleMainEffectModeratorFactorTwo = "B")$simpleEffectsSection)[[1]]
    expect_true(close_to(col_values(t, "F")[4], summary(stats::lm(t4 ~ g, d))$fstatistic[[1]]))
    r <- run(simpleMainEffectFactor = "Time", simpleMainEffectModeratorFactorOne = "B")
    expect_true(grepl("not a factor", section(r$simpleEffectsSection), fixed = TRUE))
})

test_that("APA text gives whole df as integers and the status box is quiet", {
    r <- enhancedAnova(InsectSprays, dependent = "count", fixedFactors = "spray")
    expect_true(grepl("(5, 66)", r$apa$content, fixed = TRUE))
    expect_false(r$status$visible)
    d <- four_cells()
    m <- enhancedManova(d, dependent = c("t1", "t2"), fixedFactors = "g")
    expect_true(grepl("(2, 21)", m$apa$content, fixed = TRUE))
    expect_false(grepl("Engine|Dependencies", m$status$content))
    expect_identical(.je_fmt_df(c(3, 21.456)), c("3", "21.46"))
})

test_that("RM APA text reports every effect with its df", {
    d <- four_cells()
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3", "t4"),
                                       rmFactorSpec = "Valence: neg, pos; Distraction: lo, hi")
    for (txt in c("main effect of Valence", "main effect of Distraction", "Valence × Distraction interaction"))
        expect_true(grepl(txt, r$apa$content, fixed = TRUE))
    expect_true(length(gregexpr("<em>F</em>(1, 23)", r$apa$content, fixed = TRUE)[[1]]) == 3)
})

test_that("RM conditional comparisons split an RM interaction into families", {
    d <- four_cells()
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3", "t4"),
                                       rmFactorSpec = "A: a1, a2; B: b1, b2", postHocRmTerms = "A * B",
                                       postHocConditionalTable = TRUE, postHocCorrectionBonferroni = TRUE,
                                       postHocEffectSize = TRUE)
    t <- tbls(r$postHocSection)
    expect_true(length(t) == 4 && length(t[[1]]$rowKeys) == 2)  # two families, Holm and Bonferroni
    tt <- stats::t.test(d$t1, d$t3, paired = TRUE)  # A at b1, a family of one
    expect_true(close_to(col_values(t[[1]], "p")[1], tt$p.value))
    expect_true(close_to(col_values(t[[1]], "Cohen's d")[1], mean(d$t1 - d$t3) / cell_sd(d[c("t1", "t2", "t3", "t4")])))
})

test_that("tables use fixed decimals and marginal means have plain titles", {
    d <- four_cells()
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("t1", "t2", "t3"), marginalMeanRmTerms = "RM Factor 1")
    t <- tbls(r$marginalMeansSection)
    expect_identical(t[[1]]$columns$EMM$format, "zto")
    expect_identical(t[[2]]$title, "Pairwise Comparisons — RM Factor 1")
    expect_false(any(grepl("(none)", vapply(t, function(k) k$title, ""), fixed = TRUE)))
})

test_that("ANCOVA homogeneity tests use the model residuals", {
    set.seed(3); w <- warpbreaks; w$x <- stats::rnorm(54)
    a <- enhancedAncova(w, dependent = "breaks", fixedFactors = "tension", covariates = "x")
    k <- Filter(function(k) grepl("Homogeneity", k$title), tbls(a$assumptionsSection))[[1]]
    res <- stats::residuals(stats::lm(breaks ~ tension + x, w))
    z <- abs(res - stats::ave(res, w$tension))
    expect_true(close_to(col_values(k, "F")[1], stats::anova(stats::lm(z ~ w$tension))$`F value`[1]))
})
