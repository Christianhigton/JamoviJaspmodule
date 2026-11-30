# Any jamovi column name must work, and give the same numbers as a plain one.
plain <- c("y", "z", "g", "h", "x")
awkward <- list(
    spaces  = c("my score", "other score", "my group", "a factor", "the age"),
    symbols = c("score (%)", "y/2", "a-b", "g+h", "x^2"),
    regex   = c("income $", "y[1", "g (", "h{", "c$v"),
    words   = c("if", "TRUE", "for", "sex", "NULL"),
    overlap = c("age", "age x", "age x 2", "x", "age x 2 b")
)
make <- function(nm) {
    set.seed(5)
    d <- data.frame(y = rnorm(60), z = rnorm(60), g = factor(rep(1:3, 20)),
                    h = factor(rep(c("u", "v"), c(25, 35))), x = rnorm(60))
    d$y <- d$y + as.integer(d$g) + d$x
    stats::setNames(d, nm)
}
cells <- function(r, section) {
    h <- r[[section]]$content
    x <- regmatches(h, gregexpr("<td>[^<]*</td>", h))[[1]]
    grep("^<td>[-0-9.]+</td>$", x, value = TRUE)
}
runs <- list(
    anova = function(d, n) enhancedAnova(d, dependent = n[1], fixedFactors = n[3:4], postHocTerms = n[3],
                                         marginalMeanTerms = n[3], kruskalWallisFactors = n[3]),
    ancova = function(d, n) enhancedAncova(d, dependent = n[1], fixedFactors = n[3:4], covariates = n[5],
                                           postHocTerms = n[3], marginalMeanTerms = n[3],
                                           modelTerms = paste0(n[3], " * ", n[4], ", ", n[5])),
    manova = function(d, n) enhancedManova(d, dependent = n[1:2], fixedFactors = n[3], covariates = n[5]),
    rm = function(d, n) enhancedRepeatedMeasuresAnova(d, repeatedMeasuresCells = n[1:2],
                                                      betweenSubjectFactors = n[3], covariates = n[5],
                                                      postHocRmTerms = "RM Factor 1", marginalMeanTerms = n[3])
)
for (set in names(awkward)) local({
    nm <- awkward[[set]]
    test_that(paste("variable names:", set), {
        for (k in names(runs)) {
            a <- runs[[k]](make(plain), plain)
            b <- runs[[k]](make(nm), nm)
            for (s in intersect(c("modelSummary", "postHocSection", "marginalMeansSection", "nonparametric",
                                  "multivariateTests", "univariateTables"), names(a)))
                expect_identical(cells(a, s), cells(b, s))
        }
    })
})

test_that("labels show real names without backticks", {
    r <- runs$anova(make(awkward$spaces), awkward$spaces)
    expect_true(grepl("<td>my group</td>", r$modelSummary$content, fixed = TRUE))
    expect_true(grepl("main effect of my group", r$apa$content, fixed = TRUE))
    b <- runs$anova(make(awkward$regex), awkward$regex)
    expect_true(grepl("g (1 - g (2", b$postHocSection$content, fixed = TRUE))
})

test_that("a typed hypothesis does not crash the analysis", {
    for (h in c("zzz > 0", "g1 > 0"))
        expect_no_error(enhancedAnova(make(plain), dependent = "y", fixedFactors = "g", restrictedSyntax = h))
})
