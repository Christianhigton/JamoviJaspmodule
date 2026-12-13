# Checked against JASP 0.98
test_that("the Vovk-Sellke ratio is the odds in favour of H1, and never below 1", {
    expect_true(all(abs(.je_vovk_sellke(c(.05, .8)) - c(1 / (-exp(1) * .05 * log(.05)), 1)) < 1e-9))
})

test_that("a model with no predictors has an R squared of exactly 0", {
    expect_identical(.jr_lm_ss(stats::lm(breaks ~ 1, warpbreaks))$r2, 0)
})
