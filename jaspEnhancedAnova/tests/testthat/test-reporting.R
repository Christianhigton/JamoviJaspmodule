p_tab <- data.frame(
    Term = c("a", "b", "a:b", "Residuals"), Df = c(1, 2, 2, 54),
    `F value` = c(15.5, 92, 4.1, NA), `Pr(>F)` = c(.0002, 1e-10, .022, NA),
    check.names = FALSE
)

test_that("small p-values are escaped exactly once", {
    html <- .je_table_html(data.frame(p = .je_p(c(.0001, .02))))
    expect_true(grepl("<td>&lt; .001</td>", html, fixed = TRUE))
    expect_false(grepl("&amp;lt;", html, fixed = TRUE))
    expect_identical(.je_p_stat(c(.0001, .02)), c("&lt; .001", "= .020"))
})

test_that("APA text names the design and reports every effect", {
    two <- .je_apa(p_tab, data.frame(), "y", c("a", "b"), character(), "III")
    expect_true(grepl("A two-way ANOVA", two, fixed = TRUE))
    expect_true(grepl("F</em>(1, 54) = 15.500, <em>p</em> &lt; .001", two, fixed = TRUE))
    expect_true(grepl("main effect of b", two, fixed = TRUE))
    expect_true(grepl("a × b interaction", two, fixed = TRUE))

    one <- .je_apa(p_tab[c(1, 4), ], data.frame(), "y", "a", character(), "III")
    expect_true(grepl("A one-way ANOVA", one, fixed = TRUE))

    anc <- .je_apa(p_tab[c(1, 2, 4), ], data.frame(), "y", "a", "b", "III")
    expect_true(grepl("A one-way ANCOVA", anc, fixed = TRUE))
    expect_true(grepl("with b as a covariate", anc, fixed = TRUE))
    expect_true(grepl("effect of the covariate b", anc, fixed = TRUE))
})
