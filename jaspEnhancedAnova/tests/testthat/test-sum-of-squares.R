# Every Type I/II/III choice must reach the output, with III the default.
types <- c(type1 = "I", type2 = "II", type3 = "III")
near <- function(a, b, tol = 1e-6)
    length(a) == length(b) && all(is.finite(c(a, b))) && max(abs(as.numeric(a) - as.numeric(b))) < tol

ss_data <- function() {
    set.seed(7)
    d <- data.frame(g = factor(rep(c("a", "b"), c(12, 24))), h = factor(c(rep(1:2, c(4, 8)), rep(1:2, c(17, 7)))))
    d$x  <- rnorm(36) + as.integer(d$g)
    d$y  <- rnorm(36) + as.integer(d$g) + as.integer(d$h) + d$x
    d$y2 <- rnorm(36) + d$x
    d$y3 <- rnorm(36) + 2 * (d$g == "b")
    d
}

test_that("ANOVA matches car and anova for each type", {
    d <- ss_data()
    f <- lapply(types, function(t) .je_fit_and_anova(y ~ g * h, d, c("g", "h"), NULL, t))
    m <- stats::lm(y ~ g * h, d, contrasts = list(g = "contr.sum", h = "contr.sum"))
    expect_true(near(f$type1$aov_tab$`F value`[1:3], stats::anova(m)$`F value`[1:3]))
    expect_true(near(f$type2$aov_tab$`F value`[1:3], car::Anova(m, type = 2)$`F value`[1:3]))
    expect_true(near(f$type3$aov_tab$`F value`[1:3], car::Anova(m, type = 3)$`F value`[2:4]))
    expect_false(near(f$type1$aov_tab$`F value`[1:3], f$type3$aov_tab$`F value`[1:3]))
})

test_that("each analysis reports the chosen type and defaults to III", {
    d <- ss_data()
    run <- list(
        function(...) enhancedAnova(d, dependent = "y", fixedFactors = c("g", "h"), ...),
        function(...) enhancedAncova(d, dependent = "y", fixedFactors = c("g", "h"), covariates = "x", ...),
        function(...) enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("y", "y2", "y3"),
                                                    betweenSubjectFactors = "g", ...),
        function(...) enhancedManova(d, dependent = c("y", "y2"), fixedFactors = "g", covariates = "x", ...)
    )
    reported <- function(r) {
        txt <- section(if (inherits(r, "enhancedManovaResults")) r$multivariateTests else r$modelSummary)
        txt <- paste(txt, vapply(Filter(function(k) inherits(k, "Table"),
            (if (inherits(r, "enhancedManovaResults")) r$multivariateTests else r$modelSummary)$items),
            function(k) paste(unlist(lapply(k$notes, function(n) n$note)), collapse = " "), character(1)))
        regmatches(txt, regexpr("Type I{1,3} (Sum of Squares|SS)", txt))
    }
    for (f in run) {
        for (t in names(types))
            expect_true(startsWith(reported(f(sumOfSquares = t)), paste0("Type ", types[[t]], " ")))
        expect_true(startsWith(reported(f()), "Type III "))
    }
})

test_that("MANCOVA Type I equals summary.manova; Type III adjusts for covariates", {
    d <- ss_data()
    m <- stats::manova(cbind(y, y2) ~ g + x, d, contrasts = list(g = "contr.sum"))
    one <- .je_manova_stats(m, "Pillai", "I")
    three <- .je_manova_stats(m, "Pillai", "III")
    last <- summary(stats::manova(cbind(y, y2) ~ x + g, d), test = "Pillai")$stats
    expect_true(near(one["g", ], summary(m)$stats["g", ]))
    expect_true(near(three["g", ], last["g", ]))
    expect_false(near(three["g", ], one["g", ]))
})

test_that("empty cells fall back to Type I with a note", {
    d <- ss_data()
    d <- d[!(d$g == "a" & d$h == "1"), ]
    s <- enhancedAnova(d, dependent = "y", fixedFactors = c("g", "h"))$status$content
    expect_true(grepl("Type I is shown instead", s, fixed = TRUE))
})

test_that("factor names with spaces or the letter x work", {
    d <- ss_data()
    d$sex <- d$g
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("y", "y2", "y3"), betweenSubjectFactors = "sex",
                                       rmFactorNames = "RM Factor 1", betweenModelTerms = "sex", sumOfSquares = "type1")
    expect_true(grepl("RM Factor 1 ✻ sex", section(r$modelSummary), fixed = TRUE))
    expect_identical(unname(.je_rm_split_term("sex x time", c("sex", "time"))), c("sex", "time"))
})
