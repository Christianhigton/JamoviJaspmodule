table1 <- function(g, i = 1) Filter(function(k) inherits(k, "Table"), g$items)[[i]]

test_that("sections hold native tables with raw numbers", {
    r <- enhancedAnova(ToothGrowth, dependent = "len", fixedFactors = "supp", descriptives = TRUE)
    t <- table1(r$modelSummary)
    m <- stats::anova(stats::lm(len ~ supp, ToothGrowth))
    expect_true(inherits(t, "Table"))
    expect_true(abs(t$getCell(rowNo = 1, col = "F")$value - m$`F value`[1]) < 1e-9)
    expect_true(abs(t$getCell(rowNo = 1, col = "p")$value - m$`Pr(>F)`[1]) < 1e-12)
    expect_identical(t$getCell(rowNo = 2, col = "F")$value, "")
    expect_true(inherits(table1(r$descriptivesSection), "Table"))
})

test_that("nothing is shown for sections that were not requested", {
    r <- enhancedAnova(ToothGrowth, dependent = "len", fixedFactors = "supp")
    for (n in c("postHocSection", "marginalMeansSection", "simpleEffectsSection", "nonparametric", "contrasts"))
        expect_false(r[[n]]$visible)
})

test_that("only assigned factors get follow-up tables", {
    r <- enhancedAnova(warpbreaks, dependent = "breaks", fixedFactors = c("wool", "tension"),
                       postHocTerms = "tension", kruskalWallisFactors = "tension")
    expect_true(length(r$postHocSection$items) == 1)
    expect_true(length(r$nonparametric$items) == 1)
})

test_that("headings and paragraphs become table titles and notes", {
    b <- unclass(.je_c("<p>Intro.</p>", "<h4>A &lt; B</h4><p>Why.</p>", .je_table(data.frame(a = 1, p = .5))))
    expect_identical(b[[1]], "<p>Intro.</p>")
    expect_identical(b[[2]]$title, "A < B")
    expect_identical(b[[2]]$notes, "Why.")
})
