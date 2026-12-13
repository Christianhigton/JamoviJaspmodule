# Several factors with no cases in some combinations: the means involved cannot
# be estimated, but the analysis must still show its tables.
empty_cells <- function() {
    set.seed(21)
    d <- expand.grid(film = c("slasher", "ghost", "psych"), with = c("alone", "together"),
                     sex = c("m", "f", "nb"), i = 1:8)
    d <- d[!(d$sex == "nb" & (d$film == "ghost" | d$with == "together" | d$i > 3)), ]
    d$y   <- stats::rnorm(nrow(d)) + (d$film == "ghost")
    d$y2  <- d$y + stats::rnorm(nrow(d))
    d$age <- stats::rnorm(nrow(d), 30, 5)
    d
}
ec_tables <- function(g) Filter(function(k) inherits(k, "Table"), g$items)
ec_column <- function(t, n) sapply(seq_along(t$rowKeys), function(i) t$getCell(rowNo = i, col = n)$value)
ec_f <- c("film", "with", "sex")

test_that("ANOVA and ANCOVA keep their tables when some cells are empty", {
    d <- empty_cells()
    for (fun in list(enhancedAnova, enhancedAncova)) {
        r <- fun(d, dependent = "y", fixedFactors = c("film", "with", "sex"), covariates = "age", postHocTerms = c("film", "with", "sex"),
                 postHocConditionalTable = TRUE, marginalMeanTerms = "film", marginalMeanComparedToZero = TRUE,
                 contrastType = "simple", contrastCi = TRUE, descriptives = TRUE)
        expect_true(length(ec_tables(r$modelSummary)[[1]]$rowKeys) == 9L)
        expect_true(length(ec_tables(r$postHocSection)) > 3)
        expect_true(length(ec_tables(r$marginalMeansSection)) == 2)
        expect_true(length(ec_tables(r$contrasts)) == 3)
        ph <- ec_tables(r$postHocSection)[[1]]
        expect_true(any(grepl("no cases", unlist(lapply(ph$notes, function(n) n$note)), fixed = TRUE)))
        expect_false(grepl("could not be calculated", section(r$postHocSection), fixed = TRUE))
    }
    for (type in c("deviation", "difference", "helmert", "repeated", "polynomial"))
        expect_true(length(ec_tables(enhancedAnova(d, dependent = "y", fixedFactors = c("film", "with", "sex"), contrastType = type)$contrasts)) == 3)
})

test_that("mixed RM designs run when some between-subject cells are empty", {
    d <- empty_cells()
    r <- enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("y", "y2"), betweenSubjectFactors = c("film", "sex"),
                                       betweenModelTerms = "film, sex, film*sex", contrastType = "simple",
                                       marginalMeanTerms = "film", marginalMeanComparedToZero = TRUE)
    expect_true(length(ec_tables(r$modelSummary)[[1]]$rowKeys) > 5)
    expect_true(length(ec_tables(r$postHocSection)) == 1)
    expect_true(length(ec_tables(r$contrasts)) == 3)
})

test_that("ANOVA model terms can leave the interactions out", {
    d <- empty_cells()
    r <- enhancedAnova(d, dependent = "y", fixedFactors = c("film", "with", "sex"), modelTerms = "film, with, sex", postHocTerms = "film")
    expect_identical(ec_column(ec_tables(r$modelSummary)[[1]], "Term"), c(ec_f, "Residuals"))
    expect_false(r$status$visible)  # Type III is available again
    m <- stats::lm(y ~ film + with + sex, d)
    p <- as.data.frame(graphics::pairs(emmeans::emmeans(m, "film")))$p.value
    expect_true(max(abs(ec_column(ec_tables(r$postHocSection)[[1]], "p") - p)) < 1e-8)
    # By default covariates are main effects only
    r <- enhancedAnova(d, dependent = "y", fixedFactors = "film", covariates = "age")
    expect_identical(ec_column(ec_tables(r$modelSummary)[[1]], "Term"), c("film", "age", "Residuals"))
})

test_that("ANOVA uses factors given only as random factors", {
    d <- empty_cells()
    fix <- enhancedAnova(d, dependent = "y", fixedFactors = "film")
    ran <- enhancedAnova(d, dependent = "y", randomFactors = "film")
    expect_identical(section(ran$modelSummary), section(fix$modelSummary))
    expect_true(grepl("treated as fixed", ran$status$content, fixed = TRUE))
})

test_that("a factor with one level is named in a plain message", {
    d <- empty_cells()
    d$one <- factor("only")
    for (r in list(enhancedAnova(d, dependent = "y", fixedFactors = c("film", "one")),
                   enhancedAncova(d, dependent = "y", fixedFactors = c("film", "one")),
                   enhancedManova(d, dependent = c("y", "y2"), fixedFactors = c("film", "one")),
                   enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("y", "y2"), betweenSubjectFactors = "one")))
        expect_true(grepl("'one' has only one level", r$status$content, fixed = TRUE))
})

test_that("a multi-factor specification that does not fit is reported", {
    d <- empty_cells()
    run <- function(spec) enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = c("y", "y2"), rmFactorSpec = spec)$status$content
    expect_true(grepl("requires 4 cells but 2 are assigned", run("A: a1, a2; B: b1, b2"), fixed = TRUE))
    expect_true(grepl("could not be read", run("A, B"), fixed = TRUE))
    expect_true(grepl("could not be read", run("A: a1, a2; B"), fixed = TRUE))
})

test_that("a failing section becomes a message", {
    expect_identical(.je_try("Contrasts", stop("a < b")), "<p>Contrasts could not be calculated: a &lt; b</p>")
    expect_identical(.je_try("Contrasts", 1), 1)
})
