# Statistics checked against base R or closed-form identities.
near <- function(a, b, tol = 1e-6)
    length(a) == length(b) && all(is.finite(c(a, b))) &&
        max(abs(as.numeric(a) - as.numeric(b))) < tol

rm_fixture <- function() {
    set.seed(42)
    n <- 24
    s <- rnorm(n)
    d <- data.frame(g = factor(rep(c("a", "b"), each = n / 2)),
                    t1 = s + rnorm(n), t2 = s + .6 + rnorm(n, 0, 2), t3 = s + 1 + rnorm(n, 0, .5))
    fl <- list(list(name = "time", levels = c("p", "q", "r")))
    list(d = d, fl = fl,
         fit = .je_rm_fit_multi(d, c("t1", "t2", "t3"), fl, "g", character(), "time", "g"))
}

test_that("sphericity matches stats::mauchly.test and anova.mlm", {
    x <- rm_fixture()
    s <- .je_rm_sphericity_multi(x$fit$mlm_fit, x$fl, "time")[[1]]$sphericity
    m <- stats::mauchly.test(x$fit$mlm_fit, X = ~1)
    expect_true(near(c(s$W, s$p), c(m$statistic, m$p.value)))
    a <- stats::anova(x$fit$mlm_fit, X = ~1, test = "Spherical")
    expect_true(near(s$gg_eps, as.numeric(sub(".*: *", "", grep("Greenhouse", attr(a, "heading"), value = TRUE))), 1e-3))
    expect_true(s$gg_eps < 1)
})

test_that("a correction scales each stratum once", {
    x <- rm_fixture()
    raw <- .je_rm_anova_summary(x$fit, "g")
    sph <- .je_rm_sphericity_multi(x$fit$mlm_fit, x$fl, "time")
    out <- .je_rm_apply_correction(raw, sph, list(sphericityCorrectionGreenhouseGeisser = TRUE))
    w <- raw$Stratum == "Error: Subject:time"
    expect_true(near(out$Df[w], raw$Df[w] * sph[[1]]$sphericity$gg_eps))
    expect_identical(out$Df[!w], raw$Df[!w])
    i <- which(w & raw$Term != "Residuals")
    e <- which(w & raw$Term == "Residuals")
    expect_true(near(out$p[i], stats::pf(raw$F[i], out$Df[i], out$Df[e], lower.tail = FALSE)))
})

test_that("strata match whole effects only", {
    expect_identical(.je_rm_stratum_match(
        c("Error: Subject", "Error: Subject:a", "Error: Subject:a:b", "Error: Subject:ab"), "a"),
        c(FALSE, TRUE, FALSE, FALSE))
})

test_that("post hoc tests respect pairing", {
    x <- rm_fixture()
    fit <- .je_rm_fit_multi(x$d, c("t1", "t2", "t3"), x$fl, character(), character(), "time", character())
    pw <- as.data.frame(emmeans::contrast(.je_rm_emmeans(fit, "time"), "pairwise", adjust = "none"))
    tt <- stats::t.test(x$d$t1, x$d$t2, paired = TRUE)
    expect_true(near(c(pw$df[1], pw$p.value[1]), c(tt$parameter, tt$p.value)))
})

test_that("cells map to the right levels with two factors", {
    d <- as.data.frame(matrix(rnorm(60), 10))
    fl <- list(list(name = "a", levels = c("a1", "a2")), list(name = "b", levels = c("b1", "b2", "b3")))
    fit <- .je_rm_fit_multi(d, names(d), fl, character(), character(), c("a", "b", "a:b"), character())
    e <- as.data.frame(.je_rm_emmeans(fit, c("a", "b")))
    expect_true(near(e$emmean[e$a == "a1" & e$b == "b3"], mean(d[[3]])))
    expect_true(near(e$emmean[e$a == "a2" & e$b == "b1"], mean(d[[4]])))
})

test_that("RM partial eta squared uses each stratum's error", {
    x <- rm_fixture()
    s <- .je_rm_anova_summary(x$fit, "g")
    es <- .je_rm_effect_sizes_tab(s, list(effectSizeEstimates = TRUE, effectSizePartialEtaSquared = TRUE))
    t <- s[s$Term == "time", ]
    e <- s[s$Term == "Residuals" & s$Stratum == t$Stratum, ]
    expect_true(near(as.numeric(es$`partial eta squared`[es$Term == "time"]),
                     t$`Sum Sq` / (t$`Sum Sq` + e$`Sum Sq`), 6e-4))
})

test_that("partial eta squared CI limits solve the noncentral F equations", {
    ci  <- .je_partial_eta_ci(15.5, 1, 54, 60)
    ncp <- 60 * ci / (1 - ci)
    expect_true(near(stats::pf(15.5, 1, 54, ncp = ncp), c(.975, .025), 1e-4))
    expect_true(ci["lower"] > 0 && ci["lower"] < ci["upper"])
    expect_true(.je_partial_eta_ci(.5, 1, 54, 60)["lower"] == 0)
})

test_that("Brown-Forsythe correction tests means", {
    o <- list(homogeneityCorrectionBrown = TRUE)
    b <- .je_welch_correction(InsectSprays, "count", "spray", o)
    expect_true(near(b$F, stats::anova(stats::lm(count ~ spray, InsectSprays))$F[1]))
    d <- droplevels(InsectSprays[InsectSprays$spray %in% c("A", "C"), ])[-(1:3), ]
    b <- .je_welch_correction(d, "count", "spray", o)
    w <- stats::t.test(count ~ spray, d)
    expect_true(near(c(b$F, b$df2, b$p), c(w$statistic^2, w$parameter, w$p.value)))
})

test_that("Sidak is Sidak", {
    expect_identical(.je_adjust_method("sidak"), "sidak")
    expect_identical(.je_posthoc_adjust(list(postHocCorrectionSidak = TRUE)), "sidak")
})

test_that("marginal means and simple effects run", {
    r <- enhancedAnova(data = warpbreaks, dependent = "breaks", fixedFactors = c("wool", "tension"),
                       marginalMeanTerms = "tension", marginalMeanComparedToZero = TRUE,
                       simpleMainEffectFactor = "tension", simpleMainEffectModeratorFactorOne = "wool")
    expect_true(grepl("Comparisons to zero", section(r$marginalMeansSection), fixed = TRUE))
    expect_true(grepl("tension", section(r$simpleEffectsSection), fixed = TRUE))
})
