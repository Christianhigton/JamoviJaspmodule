#' @importFrom jmvcore .
enhancedAnovaClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedAnovaClass",
    inherit = enhancedAnovaBase,
    private = list(
        .plotState = NULL,
        .run = function() {
            self$results$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspAnova"))

            dep     <- .je_chr(self$options$dependent)
            random  <- .je_chr_vec(self$options$randomFactors)
            factors <- unique(c(.je_chr_vec(self$options$fixedFactors), random))
            covs    <- .je_chr_vec(self$options$covariates)
            weights <- .je_chr(self$options$wlsWeights)

            if (is.null(dep) || dep == "" || (length(factors) == 0 && length(covs) == 0)) {
                self$results$status$setContent(
                    "<p>Select a dependent variable and at least one fixed factor, random factor, or covariate to run the analysis.</p>"
                )
                .je_set_pending_outputs(self, "Waiting for required variables.")
                return()
            }

            vars <- unique(c(dep, factors, covs, weights))
            vars <- vars[nzchar(vars)]
            dat  <- .je_numeric_columns(self$data[, vars, drop = FALSE], c(dep, covs, weights))
            dat  <- dat[stats::complete.cases(dat), , drop = FALSE]
            row_nums <- as.integer(rownames(dat))
            if (anyNA(row_nums)) row_nums <- seq_len(nrow(dat))

            if (nrow(dat) < 3) {
                self$results$status$setContent("<p>Not enough complete cases to run ANOVA (need at least 3).</p>")
                .je_set_pending_outputs(self, "Insufficient complete cases.")
                return()
            }

            for (f in factors) dat[[f]] <- droplevels(as.factor(dat[[f]]))

            rhs_terms <- .je_model_terms_from_options(self$options$modelTerms, factors, covs)
            formula   <- stats::as.formula(paste(.je_bq(dep), "~", paste(rhs_terms, collapse = " + ")))

            fitted <- .je_fit_and_anova(formula, dat, factors, weights, .je_ss_type(self$options))
            if (inherits(fitted$fit, "error")) {
                self$results$status$setContent(paste0(
                    "<p>The model could not be fitted: ", .je_escape(fitted$fit$message), "</p>"
                ))
                .je_set_pending_outputs(self, "Model fit failed.")
                return()
            }

            fit      <- fitted$fit
            aov_tab  <- fitted$aov_tab
            ss_type  <- fitted$ss_type
            n        <- nrow(dat)

            # Welch / Brown-Forsythe corrections (one-way only)
            corrections <- .je_homogeneity_corrections(dat, dep, factors, covs, weights, self$options)

            effect_tab  <- .je_effect_sizes(aov_tab, n, self$options)
            assumptions <- .je_try("Assumption checks", .je_assumptions(dat, dep, factors, fit, self$options))
            posthoc     <- .je_try("Post hoc tests", .je_posthoc(dat, dep, factors, fit, self$options))
            kruskal     <- .je_try("Nonparametric tests",
                if (length(.je_chr_vec(self$options$kruskalWallisFactors)) > 0) .je_kruskal(dat, dep, factors, self$options))
            marginal    <- .je_try("Marginal means", .je_marginal_means(dat, dep, factors, covs, fit, self$options))
            simple      <- .je_try("Simple main effects", .je_simple_effects(dat, dep, factors, fit, self$options))
            contrast    <- .je_try("Contrasts", .je_contrasts(dat, dep, factors, fit, self$options))
            bootstrap   <- .je_try("Bootstrap intervals", .je_bootstrap_effects(dat, dep, factors, formula, self$options, weights))
            apa         <- .je_apa(aov_tab, effect_tab, dep, factors, covs, ss_type)

            .je_status(self, if (length(random) > 0) .je_random_note,
                       .je_ss_note(.je_ss_type(self$options), ss_type),
                       .je_missing_html(c(car = "Type II and III sums of squares",
                                          emmeans = "post hoc tests and marginal means")))

            .je_fill(self$results$modelSummary,
                .je_model_html(aov_tab, formula, n, weights, ss_type, corrections, self$options)
            )
            .je_fill(self$results$descriptivesSection, .je_try("Descriptive statistics",
                if (isTRUE(self$options$descriptives)) .je_table(.je_descriptives(dat, dep, factors, self$options))))
            .je_fill(self$results$effectSizesSection,
                     .je_c(if (isTRUE(self$options$effectSizeEstimates)) .je_table(effect_tab), bootstrap))
            .je_fill(self$results$assumptionsSection, assumptions)
            .je_fill(self$results$contrasts, contrast)
            .je_fill(self$results$orderRestrictions,
                .je_try("Hypothesis tests", .je_order_restricted_full(dat, dep, factors, covs, self$options))
            )
            .je_fill(self$results$postHocSection, posthoc)
            .je_fill(self$results$marginalMeansSection, marginal)
            .je_fill(self$results$simpleEffectsSection, simple)
            .je_fill(self$results$nonparametric, kruskal)
            .je_setup_plots(self$results, dat, dep, factors, self$options)
            .je_fill(self$results$savedColumns, .je_saved_columns_html(self$options))
            .je_fill(self$results$apa, apa)
            self$results$teaching$setContent(.je_teaching_html())
            .je_fill(self$results$publication, .je_publication_html(self$options))
            self$results$reproducibility$setContent(.je_repro_html(formula, self$options))

            private$.plotState <- list(data = dat, dep = dep, factors = factors, fit = fit)
            if (isTRUE(self$options$qqPlot))
                self$results$qqPlot$setState(private$.plotState)

            private$.populateOutputs(fit, row_nums)
        },

        .populateOutputs = function(fit, row_nums) {
            .je_save_outputs(self, row_nums, function(type) switch(type,
                student = stats::rstudent(fit), standard = stats::rstandard(fit), stats::residuals(fit)),
                function() stats::fitted(fit))
        },

        .qqPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state) || !requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
            res <- stats::rstandard(image$state$fit)
            df  <- as.data.frame(stats::qqnorm(res, plot.it = FALSE))
            ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
                ggplot2::geom_abline(slope = 1, intercept = 0, colour = theme$color[1]) +
                ggplot2::geom_point(colour = theme$color[1]) +
                ggplot2::labs(x = "Theoretical Quantiles", y = "Standardized Residuals") +
                ggtheme
        },

        .residualPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state) || !requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
            df <- data.frame(Fitted = stats::fitted(image$state$fit),
                             Residuals = stats::rstandard(image$state$fit))
            ggplot2::ggplot(df, ggplot2::aes(x = Fitted, y = Residuals)) +
                ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = theme$color[1]) +
                ggplot2::geom_point(colour = theme$color[1], alpha = 0.75) +
                ggplot2::labs(x = "Fitted Values", y = "Standardized Residuals") +
                ggtheme
        },

        .raincloudPlot = function(image, ggtheme, theme, ...) {
            .je_draw_raincloud(image$state, ggtheme, theme)
        },

        .descriptivePlot = function(image, ggtheme, theme, ...) {
            .je_draw_means(image$state, "line", ggtheme, theme)
        },

        .barPlot = function(image, ggtheme, theme, ...) {
            .je_draw_means(image$state, "bar", ggtheme, theme)
        }
    )
)

# ── Fitting ───────────────────────────────────────────────────────────────────

# Requested sum-of-squares type: "I", "II" or "III" (the default)
.je_ss_type <- function(options) {
    switch(as.character(.je_rm_option(options, "sumOfSquares", NULL) %||% "type3"),
           type1 = "I", type2 = "II", "III")
}

# The status box only shows notes the reader needs; with none it is hidden
.je_status <- function(self, ...) {
    txt <- paste0(..., collapse = "")
    self$results$status$setContent(txt)
    self$results$status$setVisible(nzchar(txt))
}

# Note naming the optional packages that are not installed
.je_missing_html <- function(pkgs) {
    miss <- names(pkgs)[!vapply(names(pkgs), requireNamespace, logical(1), quietly = TRUE)]
    if (length(miss) == 0) return("")
    paste0("<p><strong>Note:</strong> ", paste0("<code>", miss, "</code> (", pkgs[miss], ")", collapse = "; "),
           if (length(miss) == 1) " is" else " are", " not installed, so simpler fallbacks are used.</p>")
}

# Shown when the requested type could not be computed (e.g. empty cells)
.je_ss_note <- function(requested, used) {
    if (identical(requested, used)) return("")
    paste0("<p><strong>Note:</strong> Type ", requested, " sums of squares could not be computed ",
           "for this model (for example, because of empty cells); Type ", used, " is shown instead. ",
           "To keep Type ", requested, ", remove very small groups or leave the interactions out under Model terms.</p>")
}

.je_random_note <- paste0("<p><strong>Note:</strong> Random factors are treated as fixed factors; ",
                          "random variance components are not estimated.</p>")

.je_fit_and_anova <- function(formula, dat, factors, weights, ss = "III") {
    one <- .je_one_level(dat, factors)
    if (!is.null(one)) return(list(fit = simpleError(one), aov_tab = NULL, ss_type = NULL))
    for (f in factors) dat[[f]] <- droplevels(as.factor(dat[[f]]))

    # Fit with sum-to-zero contrasts so car::Anova(type="III") gives correct SS
    contrast_list <- if (length(factors) > 0)
        stats::setNames(lapply(factors, function(f) stats::contr.sum(nlevels(dat[[f]]))), factors)
    else
        list()

    fit <- tryCatch({
        args <- list(formula = formula, data = dat)
        if (length(contrast_list) > 0) args$contrasts <- contrast_list
        if (!is.null(weights) && nzchar(weights) && weights %in% names(dat))
            args$weights <- dat[[weights]]
        do.call(stats::lm, args)
    }, error = function(e) e)

    if (inherits(fit, "error")) return(list(fit = fit, aov_tab = NULL, ss_type = NULL))

    # Type II / III via car; Type I (sequential) is stats::anova
    aov_tab <- NULL
    ss_type <- "I"

    if (ss != "I" && requireNamespace("car", quietly = TRUE)) {
        ct <- tryCatch(car::Anova(fit, type = ss), error = function(e) NULL)
        if (!is.null(ct)) {
            tab <- as.data.frame(ct)
            tab$Term <- .je_unquote(rownames(tab))
            rownames(tab) <- NULL
            tab <- tab[tab$Term != "(Intercept)", , drop = FALSE]
            tab$`Mean Sq` <- tab$`Sum Sq` / tab$Df
            # Normalise column names to match rest of code
            col_map <- c("Sum Sq" = "Sum Sq", "Df" = "Df", "F value" = "F value",
                         "Pr(>F)" = "Pr(>F)", "Mean Sq" = "Mean Sq", "Term" = "Term")
            aov_tab <- tab[, c("Term", "Df", "Sum Sq", "Mean Sq", "F value", "Pr(>F)"), drop = FALSE]
            ss_type <- ss
        }
    }

    if (is.null(aov_tab)) {
        tab <- as.data.frame(stats::anova(fit))
        tab$Term <- .je_unquote(rownames(tab))
        rownames(tab) <- NULL
        aov_tab <- tab[, c("Term", "Df", "Sum Sq", "Mean Sq", "F value", "Pr(>F)"), drop = FALSE]
        ss_type <- "I"
    }

    list(fit = fit, aov_tab = aov_tab, ss_type = ss_type)
}

# ── Welch / Brown-Forsythe omnibus corrections ────────────────────────────────

# One row per selected correction, as a table block; a note when the design
# does not allow them (they are defined for a one-way design only, as in JASP)
.je_homogeneity_corrections <- function(dat, dep, factors, covs, weights, options) {
    welch <- isTRUE(options$homogeneityCorrectionWelch)
    brown <- isTRUE(options$homogeneityCorrectionBrown)
    if (!welch && !brown) return(NULL)
    if (length(factors) != 1 || length(covs) > 0 || (!is.null(weights) && nzchar(weights)))
        return(paste0("<p><strong>Note:</strong> Brown-Forsythe and Welch corrections are only available ",
                      "for a one-way design with a single fixed factor and no covariates or weights.</p>"))

    rows <- list()
    if (brown) {
        res <- .je_brown_forsythe_f(dat[[dep]], dat[[factors]])
        if (!is.null(res)) rows[[length(rows) + 1]] <- data.frame(Correction = "Brown-Forsythe", res)
    }
    if (welch) {
        res <- tryCatch(stats::oneway.test(.je_formula(dep, factors), data = dat, var.equal = FALSE),
                        error = function(e) NULL)
        if (!is.null(res))
            rows[[length(rows) + 1]] <- data.frame(
                Correction = "Welch", df1 = unname(res$parameter[1]), df2 = unname(res$parameter[2]),
                F = unname(res$statistic), p = res$p.value)
    }
    if (length(rows) == 0)
        return("<p>Brown-Forsythe and Welch corrections could not be calculated (each group needs at least two cases).</p>")
    out <- do.call(rbind, rows)
    for (nm in c("df1", "df2", "F", "p")) out[[nm]] <- .je_num(out[[nm]])
    .je_c("<h4>Homogeneity Corrections &mdash; ", .je_escape(factors), "</h4>", .je_table(out))
}

# Brown-Forsythe F* for equality of means under unequal variances
# (not the Brown-Forsythe test of equal variances)
.je_brown_forsythe_f <- function(y, g) {
    g  <- droplevels(as.factor(g))
    ni <- tapply(y, g, length)
    if (length(ni) < 2 || any(ni < 2)) return(NULL)
    mi   <- tapply(y, g, mean)
    part <- (1 - ni / sum(ni)) * tapply(y, g, stats::var)
    df1  <- length(ni) - 1
    df2  <- sum(part)^2 / sum(part^2 / (ni - 1))
    Fbf  <- sum(ni * (mi - mean(y))^2) / sum(part)
    data.frame(df1 = df1, df2 = df2, F = Fbf, p = stats::pf(Fbf, df1, df2, lower.tail = FALSE))
}

# ── Effect sizes ──────────────────────────────────────────────────────────────

.je_effect_sizes <- function(aov_tab, n, options) {
    resid_row <- which(aov_tab$Term == "Residuals")
    if (length(resid_row) == 0) return(data.frame())

    sse      <- aov_tab$`Sum Sq`[resid_row]
    df_err   <- aov_tab$Df[resid_row]
    mse      <- sse / df_err
    ss_total <- sum(aov_tab$`Sum Sq`[aov_tab$Term != "(Intercept)"], na.rm = TRUE)
    terms    <- aov_tab[setdiff(seq_len(nrow(aov_tab)), resid_row), , drop = FALSE]
    if (nrow(terms) == 0) return(data.frame())

    ss  <- terms$`Sum Sq`
    dft <- terms$Df
    fv  <- terms$`F value`

    eta         <- ss / ss_total
    partial_eta <- ss / (ss + sse)
    omega       <- pmax(0, (ss - dft * mse) / (ss_total + mse))
    partial_omega <- pmax(0, (ss - dft * mse) / (ss + (n - dft) * mse))

    out <- data.frame(Term = terms$Term, stringsAsFactors = FALSE)
    es_on <- isTRUE(options$effectSizeEstimates)
    if (es_on && isTRUE(options$effectSizeEtaSquared))          out$`eta squared`          <- .je_num(eta)
    if (es_on && isTRUE(options$effectSizePartialEtaSquared))   out$`partial eta squared`  <- .je_num(partial_eta)
    if (es_on && isTRUE(options$effectSizeOmegaSquared))        out$`omega squared`        <- .je_num(omega)
    if (es_on && isTRUE(options$effectSizePartialOmegaSquared)) out$`partial omega squared` <- .je_num(partial_omega)

    # Confidence intervals for partial eta squared via noncentral F
    if (isTRUE(options$effectSizeCi) && !is.null(fv)) {
        ci_level <- (options$effectSizeCiLevel %||% 95) / 100
        cis <- mapply(.je_partial_eta_ci, fv, dft, df_err,
                      MoreArgs = list(ci_level = ci_level), SIMPLIFY = FALSE)
        out$`peta2 CI lower` <- .je_num(vapply(cis, function(x) x["lower"], numeric(1)))
        out$`peta2 CI upper` <- .je_num(vapply(cis, function(x) x["upper"], numeric(1)))
    }

    out
}

.je_partial_eta_ci <- function(f_val, df1, df2, ci_level = 0.95) {
    if (is.na(f_val) || !is.finite(f_val) || f_val <= 0 || df1 <= 0 || df2 <= 0)
        return(c(lower = NA_real_, upper = NA_real_))
    alpha <- 1 - ci_level

    find_ncp <- function(target_p) {
        if (stats::pf(f_val, df1, df2, lower.tail = FALSE) >= target_p)
            return(0)
        tryCatch(
            stats::uniroot(
                function(ncp) stats::pf(f_val, df1, df2, ncp = ncp, lower.tail = FALSE) - target_p,
                lower = 0, upper = f_val * df1 * 200 + 200, tol = 1e-6
            )$root,
            error = function(e) NA_real_
        )
    }

    # P(F > f_obs) rises with ncp: the lower limit leaves alpha/2 above the
    # observed F, the upper limit leaves 1 - alpha/2.
    ncp_lower <- find_ncp(alpha / 2)
    ncp_upper <- find_ncp(1 - alpha / 2)

    # partial eta² from ncp with the error df, as in effectsize and JASP
    to_eta <- function(ncp) ncp / (ncp + df2)
    c(lower = to_eta(ncp_lower), upper = to_eta(ncp_upper))
}

# ── Vovk-Sellke maximum p-ratio ───────────────────────────────────────────────

.je_vovk_sellke <- function(p) {
    ifelse(p >= 1 / exp(1), 1, 1 / (-exp(1) * p * log(p)))
}

# ── Levene / homogeneity ──────────────────────────────────────────────────────

.je_levene_test <- function(dat, dep, factors, center = "mean", y = dat[[dep]]) {
    if (length(factors) == 0) return(NULL)
    group <- interaction(dat[, factors, drop = FALSE], drop = TRUE)
    z     <- if (center == "mean")
        abs(y - stats::ave(y, group, FUN = mean))
    else
        abs(y - stats::ave(y, group, FUN = stats::median))
    fit <- stats::lm(z ~ group)
    tab <- stats::anova(fit)
    list(F = tab$`F value`[1], df1 = tab$Df[1], df2 = tab$Df[2], p = tab$`Pr(>F)`[1],
         label = if (center == "mean") "Levene" else "Brown-Forsythe")
}

# ── Assumptions ───────────────────────────────────────────────────────────────

# With covariates (ANCOVA) the homogeneity tests use the model residuals, as
# jamovi does, so they test the variances the model actually assumes equal
.je_assumptions <- function(dat, dep, factors, fit, options, use_residuals = FALSE) {
    out <- .je_normality(stats::residuals(fit))
    if (!isTRUE(options$homogeneityTests)) return(out)
    if (length(factors) == 0)
        return(.je_c(out, "<p>Homogeneity test not applicable — no fixed factors.</p>"))

    y <- if (use_residuals) stats::residuals(fit) else dat[[dep]]
    rows <- lapply(list(c("Levene's (mean-based)", "mean"), c("Brown-Forsythe (median-based)", "median")), function(k) {
        l <- .je_levene_test(dat, dep, factors, center = k[2], y = y)
        data.frame(Test = k[1], F = .je_num(l$F), df1 = l$df1, df2 = l$df2, p = .je_num(l$p))
    })
    .je_c(out, "<h4>Homogeneity of Variances</h4>",
          if (use_residuals) "<p>Tests use the residuals of the ANCOVA model.</p>",
          .je_table(do.call(rbind, rows)))
}

.je_normality <- function(res) {
    if (length(res) < 3 || length(res) > 5000)
        return(.je_c("<p>Shapiro-Wilk normality test skipped (n outside 3-5000).</p>"))
    sh <- stats::shapiro.test(res)
    .je_c("<h4>Normality of Residuals (Shapiro-Wilk)</h4>", .je_table(data.frame(
        Test = "Shapiro-Wilk", W = unname(sh$statistic), p = sh$p.value
    )))
}

# ── Descriptive statistics ────────────────────────────────────────────────────

.je_descriptives <- function(dat, dep, factors, options) {
    alpha <- 1 - ((options$effectSizeCiLevel %||% 95) / 100)
    if (length(factors) == 0) {
        x  <- dat[[dep]]
        se <- stats::sd(x) / sqrt(length(x))
        ci <- stats::qt(1 - alpha / 2, df = max(1, length(x) - 1)) * se
        return(data.frame(
            Group = "Overall", N = length(x),
            Mean = .je_num(mean(x)), SD = .je_num(stats::sd(x)),
            SE = .je_num(se),
            `CI lower` = .je_num(mean(x) - ci), `CI upper` = .je_num(mean(x) + ci),
            check.names = FALSE
        ))
    }

    group    <- interaction(dat[, factors, drop = FALSE], drop = TRUE, sep = " × ")
    split_y  <- split(dat[[dep]], group)
    do.call(rbind, lapply(names(split_y), function(g) {
        x  <- split_y[[g]]
        se <- stats::sd(x) / sqrt(length(x))
        ci <- stats::qt(1 - alpha / 2, df = max(1, length(x) - 1)) * se
        data.frame(
            Group = g, N = length(x),
            Mean = .je_num(mean(x)), SD = .je_num(stats::sd(x)),
            SE = .je_num(se),
            `CI lower` = .je_num(mean(x) - ci), `CI upper` = .je_num(mean(x) + ci),
            check.names = FALSE
        )
    }))
}

# ── Post hoc tests ────────────────────────────────────────────────────────────

.je_posthoc <- function(dat, dep, factors, fit, options) {
    if (length(.je_chr_vec(options$postHocTerms)) == 0)
        return(NULL)
    factors <- intersect(.je_chr_vec(options$postHocTerms), factors)
    if (length(factors) == 0) return("<p>Post hoc tests require at least one fixed factor.</p>")

    if (requireNamespace("emmeans", quietly = TRUE))
        return(.je_emmeans_posthoc(dat, dep, fit, factors, options))

    .je_fallback_posthoc(dat, dep, factors, options)
}

.je_emmeans_posthoc <- function(dat, dep, fit, factors, options) {
    chunks <- character()
    for (fac in factors) {
        emm <- tryCatch(.je_emmeans(fit, fac), error = function(e) NULL)
        if (is.null(emm)) next

        methods <- character()
        if (isTRUE(options$postHocCorrectionTukey))    methods <- c(methods, "tukey")
        if (isTRUE(options$postHocCorrectionScheffe))  methods <- c(methods, "scheffe")
        if (isTRUE(options$postHocCorrectionBonferroni)) methods <- c(methods, "bonferroni")
        if (isTRUE(options$postHocCorrectionHolm))     methods <- c(methods, "holm")
        if (isTRUE(options$postHocCorrectionSidak))    methods <- c(methods, "sidak")
        if (isTRUE(options$postHocCorrectionFdr))      methods <- c(methods, "fdr")
        if (length(methods) == 0) methods <- "tukey"
        if (!isTRUE(options$postHocTypeStandard)) methods <- character()

        for (adj in methods) {
            pw <- tryCatch(
                .je_emm_df(emmeans::contrast(emm, method = "pairwise", adjust = adj)),
                error = function(e) NULL
            )
            if (is.null(pw)) next
            ci_level <- (options$postHocCiLevel %||% 95) / 100
            pw_ci <- tryCatch(
                .je_emm_df(stats::confint(emmeans::contrast(emm, method = "pairwise", adjust = adj),
                                             level = ci_level)),
                error = function(e) NULL
            )
            out <- data.frame(
                Comparison = as.character(pw$contrast),
                Estimate   = .je_num(pw$estimate),
                SE         = .je_num(pw$SE),
                df         = .je_num(pw$df),
                t          = .je_num(pw$t.ratio),
                p          = .je_num(pw$p.value),
                check.names = FALSE
            )
            if (isTRUE(options$postHocCi) && !is.null(pw_ci)) {
                out$`lower CI` <- .je_num(pw_ci$lower.CL)
                out$`upper CI` <- .je_num(pw_ci$upper.CL)
            }
            # Cohen's d from the model's residual standard deviation, as in JASP
            if (isTRUE(options$postHocTypeStandardEffectSize))
                out$`Cohen's d` <- .je_num(pw$estimate / stats::sigma(fit))
            if (isTRUE(options$vovkSellke))
                out$`VS-MPR` <- .je_num(.je_vovk_sellke(pw$p.value))
            flag <- isTRUE(options$postHocSignificanceFlag)
            if (flag) out$Sig. <- .je_sig_stars(pw$p.value)

            chunks <- .je_c(chunks, .je_c(
                "<h4>", .je_escape(.je_adjust_label(adj)), " — ", .je_escape(fac), "</h4>",
                if (flag) .je_sig_note,
                .je_table(out)
            ))
        }

        # Games-Howell (unequal variances, requires manual implementation)
        if (isTRUE(options$postHocTypeGames)) {
            gh <- .je_games_howell(dat, dep, fac)
            if (!is.null(gh))
                chunks <- .je_c(chunks, .je_c("<h4>Games-Howell — ", .je_escape(fac), "</h4>", .je_table(gh)))
        }
        if (isTRUE(options$postHocTypeDunnet))
            chunks <- .je_c(chunks, .je_dunnett(dat, dep, fac, options))
    }

    if (length(chunks) == 0) return("<p>No post hoc output could be calculated.</p>")

    # Interaction post hoc (conditional comparisons)
    if (length(factors) >= 2 && isTRUE(options$postHocConditionalTable))
        chunks <- .je_c(chunks, .je_emmeans_interaction_posthoc(fit, factors, options))

    .je_c(chunks)
}

# "Flag significant comparisons": stars, explained in the table note
.je_sig_stars <- function(p)
    ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ""))))
.je_sig_note <- "<p>* p &lt; .05, ** p &lt; .01, *** p &lt; .001</p>"

.je_adjust_label <- function(adj)
    switch(adj, tukey = "Tukey", scheffe = "Scheffé", bonferroni = "Bonferroni", holm = "Holm",
           sidak = "Šidák", fdr = "FDR (Benjamini-Hochberg)", adj)

# Table note saying how the p-values were adjusted
.je_adjust_note <- function(adj)
    if (identical(adj, "none")) "<p>P-values are not adjusted for multiple comparisons.</p>" else
        paste0("<p>P-values are adjusted for multiple comparisons (", .je_escape(.je_adjust_label(adj)), ").</p>")

.je_games_howell <- function(dat, dep, factor) {
    groups  <- levels(as.factor(dat[[factor]]))
    k       <- length(groups)
    if (k < 2) return(NULL)
    stats_list <- lapply(groups, function(g) {
        x <- dat[[dep]][dat[[factor]] == g]
        list(n = length(x), mean = mean(x), var = stats::var(x))
    })
    names(stats_list) <- groups

    rows <- list()
    for (i in seq_len(k - 1)) for (j in (i + 1):k) {
        gi <- stats_list[[groups[i]]]; gj <- stats_list[[groups[j]]]
        ni <- gi$n; nj <- gj$n; vi <- gi$var; vj <- gj$var
        if (ni < 2 || nj < 2) next
        se    <- sqrt(vi / ni + vj / nj)
        t_val <- (gi$mean - gj$mean) / se
        df_w  <- (vi / ni + vj / nj)^2 / ((vi / ni)^2 / (ni - 1) + (vj / nj)^2 / (nj - 1))
        p_val <- 1 - stats::ptukey(abs(t_val) * sqrt(2), nmeans = k, df = df_w)
        rows[[length(rows) + 1]] <- data.frame(
            Comparison = paste0(groups[i], " - ", groups[j]),
            Difference = .je_num(gi$mean - gj$mean),
            SE = .je_num(se),
            df = .je_num(df_w),
            p  = .je_num(p_val),
            check.names = FALSE
        )
    }
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
}

# Dunnett's test of each level against the first, from the observed means of a
# one-way model, as in JASP
.je_dunnett <- function(dat, dep, fac, options) {
    d   <- data.frame(y = dat[[dep]], g = droplevels(as.factor(dat[[fac]])))
    lev <- levels(d$g)
    if (length(lev) < 2) return(NULL)
    emm <- emmeans::emmeans(stats::lm(y ~ g, d), "g", data = d)
    con <- emmeans::contrast(emm, method = "trt.vs.ctrl1", adjust = "mvt")
    # The multivariate t probabilities are simulated, so fix the seed to keep
    # results stable, and leave the user's random numbers as they were
    old <- get0(".Random.seed", globalenv(), inherits = FALSE)
    on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
    set.seed(1)
    res <- .je_emm_df(con)
    out <- data.frame(Comparison = paste(lev[-1], "-", lev[1]), Estimate = .je_num(res$estimate),
                      SE = .je_num(res$SE), df = .je_num(res$df), t = .je_num(res$t.ratio),
                      p = .je_num(res$p.value), check.names = FALSE)
    if (isTRUE(options$postHocCi)) {
        ci <- .je_emm_df(stats::confint(con, level = (options$postHocCiLevel %||% 95) / 100))
        out$`lower CI` <- .je_num(ci$lower.CL)
        out$`upper CI` <- .je_num(ci$upper.CL)
    }
    flag <- isTRUE(options$postHocSignificanceFlag)
    if (flag) out$Sig. <- .je_sig_stars(res$p.value)
    .je_c("<h4>Dunnett — ", .je_escape(fac), "</h4>",
          "<p>Each group is compared with the first group, ", .je_escape(lev[1]),
          ", using the observed means.</p>", if (flag) .je_sig_note, .je_table(out))
}

.je_emmeans_interaction_posthoc <- function(fit, factors, options) {
    if (length(factors) < 2 || !requireNamespace("emmeans", quietly = TRUE)) return("")
    adj <- .je_posthoc_adjust(options)
    chunks <- character()
    for (i in seq_len(length(factors))) {
        simple_fac <- factors[i]
        by_fac     <- factors[-i]
        emm <- tryCatch(
            .je_emmeans(fit, simple_fac, by = by_fac),
            error = function(e) NULL
        )
        if (is.null(emm)) next
        pw <- tryCatch(
            .je_emm_df(emmeans::contrast(emm, method = "pairwise", adjust = adj)),
            error = function(e) NULL
        )
        if (is.null(pw)) next
        out <- data.frame(
            Comparison = as.character(pw$contrast),
            By         = do.call(paste, c(lapply(pw[by_fac], as.character), sep = " × ")),
            Estimate   = .je_num(pw$estimate),
            SE         = .je_num(pw$SE),
            p          = .je_num(pw$p.value),
            check.names = FALSE
        )
        chunks <- .je_c(chunks, .je_c(
            "<h4>Conditional comparisons: ", .je_escape(simple_fac),
            " by ", .je_escape(paste(by_fac, collapse = " × ")), "</h4>",
            .je_table(out)
        ))
    }
    .je_c(chunks)
}

.je_fallback_posthoc <- function(dat, dep, factors, options) {
    chunks <- character()
    for (fac in factors) {
        formula <- .je_formula(dep, fac)
        fit     <- tryCatch(stats::aov(formula, data = dat), error = function(e) NULL)
        if (!is.null(fit) && isTRUE(options$postHocCorrectionTukey)) {
            tk <- tryCatch(stats::TukeyHSD(fit), error = function(e) NULL)
            if (!is.null(tk)) {
                tab <- as.data.frame(tk[[1]])
                tab$Comparison <- rownames(tab)
                rownames(tab) <- NULL
                out <- data.frame(
                    Factor = fac, Comparison = tab$Comparison,
                    Difference = .je_num(tab$diff),
                    Lower = .je_num(tab$lwr), Upper = .je_num(tab$upr),
                    p = .je_num(tab$`p adj`), check.names = FALSE
                )
                chunks <- .je_c(chunks, .je_c("<h4>Tukey HSD: ", .je_escape(fac), "</h4>", .je_table(out)))
            }
        }
        adj <- .je_posthoc_adjust(options)
        pw  <- tryCatch(
            stats::pairwise.t.test(dat[[dep]], dat[[fac]],
                                   p.adjust.method = if (adj == "sidak") "none" else adj),
            error = function(e) NULL
        )
        if (adj == "sidak" && !is.null(pw))
            pw$p.value <- 1 - (1 - pw$p.value)^sum(!is.na(pw$p.value))
        if (!is.null(pw))
            chunks <- .je_c(chunks, .je_c(
                "<h4>Pairwise t (", .je_escape(adj), "): ", .je_escape(fac), "</h4>",
                .je_pairwise(pw$p.value)
            ))
    }
    if (length(chunks) == 0) return("<p>No post hoc output could be calculated.</p>")
    .je_c("<p><em>Install <code>emmeans</code> for full JASP-equivalent post hoc tests.</em></p>",
           .je_c(chunks))
}

# ── Marginal means ────────────────────────────────────────────────────────────

.je_marginal_means <- function(dat, dep, factors, covariates, fit, options) {
    terms <- intersect(.je_chr_vec(options$marginalMeanTerms), factors)
    if (length(terms) == 0) return(NULL)
    if (length(terms) == 0) terms <- factors
    if (length(terms) == 0) return("<p>Estimated marginal means require at least one fixed factor.</p>")

    if (requireNamespace("emmeans", quietly = TRUE)) {
        specs <- if (length(terms) == 1) terms else terms
        emm <- tryCatch(.je_emmeans(fit, terms), error = function(e) NULL)
        if (!is.null(emm)) {
            ci_level <- (options$effectSizeCiLevel %||% 95) / 100
            em_df    <- .je_emm_df(stats::confint(emm, level = ci_level,
                                      adjust = .je_adjust_method(options$marginalMeanCiCorrection)))
            out <- data.frame(
                Term  = paste(terms, collapse = " × "),
                Level = do.call(paste, c(em_df[terms], sep = " × ")),
                EMM   = .je_num(em_df$emmean),
                SE    = .je_num(em_df$SE),
                df    = .je_num(em_df$df),
                Lower = .je_num(em_df$lower.CL),
                Upper = .je_num(em_df$upper.CL),
                check.names = FALSE
            )
            html <- .je_c(
                "<p>Estimated marginal means (covariate-adjusted via <code>emmeans</code>).</p>",
                .je_table(out)
            )

            if (isTRUE(.je_rm_option(options, "marginalMeansPairwise", FALSE)) && length(terms) == 1) {
                adj <- .je_adjust_method(options$marginalMeanCiCorrection)
                pw  <- tryCatch(
                    .je_emm_df(emmeans::contrast(emm, method = "pairwise", adjust = adj)),
                    error = function(e) NULL
                )
                if (!is.null(pw)) {
                    pw_out <- data.frame(
                        Comparison = as.character(pw$contrast),
                        Estimate   = .je_num(pw$estimate),
                        SE         = .je_num(pw$SE),
                        t          = .je_num(pw$t.ratio),
                        p          = .je_num(pw$p.value),
                        check.names = FALSE
                    )
                    if (isTRUE(options$vovkSellke))
                        pw_out$`VS-MPR` <- .je_num(.je_vovk_sellke(pw$p.value))
                    html <- .je_c(html, "<h4>Pairwise Comparisons &mdash; ", .je_escape(paste(terms, collapse = " × ")), "</h4>",
                                   .je_adjust_note(adj),
                                   .je_table(pw_out))
                }
            }

            if (isTRUE(options$marginalMeanComparedToZero) && length(terms) == 1) {
                cz <- tryCatch(
                    .je_emm_df(emmeans::test(emm, null = 0, adjust = "none")),
                    error = function(e) NULL
                )
                if (!is.null(cz)) {
                    cz_out <- data.frame(
                        Level    = as.character(cz[[terms]]),
                        Estimate = .je_num(cz$emmean),
                        SE       = .je_num(cz$SE),
                        t        = .je_num(cz$t.ratio),
                        p        = .je_num(cz$p.value),
                        check.names = FALSE
                    )
                    html <- .je_c(html, "<h4>Comparisons to zero</h4>", .je_table(cz_out))
                }
            }
            return(html)
        }
    }

    # Fallback: observed cell means
    group   <- interaction(dat[, terms, drop = FALSE], drop = TRUE, sep = " × ")
    split_y <- split(dat[[dep]], group)
    alpha   <- 1 - ((options$effectSizeCiLevel %||% 95) / 100)
    out <- do.call(rbind, lapply(names(split_y), function(g) {
        x  <- split_y[[g]]
        se <- stats::sd(x) / sqrt(length(x))
        ci <- stats::qt(1 - alpha / 2, df = max(1, length(x) - 1)) * se
        data.frame(
            Term = paste(terms, collapse = " × "), Level = g, N = length(x),
            Mean = .je_num(mean(x)), SE = .je_num(se),
            Lower = .je_num(mean(x) - ci), Upper = .je_num(mean(x) + ci),
            check.names = FALSE
        )
    }))
    .je_c("<p><em>Estimated marginal means could not be calculated; these are observed cell means, not adjusted for covariates.</em></p>",
           .je_table(out))
}

# ── Simple effects ────────────────────────────────────────────────────────────

.je_simple_effects <- function(dat, dep, factors, fit, options) {
    simple <- .je_chr(options$simpleMainEffectFactor)
    if (is.null(simple) || !nzchar(simple)) return(NULL)
    mod1   <- .je_chr(options$simpleMainEffectModeratorFactorOne)
    mod2   <- .je_chr(options$simpleMainEffectModeratorFactorTwo)
    if (is.null(simple) || !(simple %in% factors))
        return("<p>Select a simple effect factor from the fixed factors.</p>")
    moderators <- intersect(c(mod1, mod2), factors)
    moderators <- setdiff(moderators[nzchar(moderators)], simple)
    if (length(moderators) == 0)
        return("<p>Select at least one moderator factor for simple effects.</p>")

    # The model without the moderators is refitted at each moderator level, and
    # each effect is tested against the error term of the full model, as in JASP
    df_err <- stats::df.residual(fit)
    mse    <- stats::sigma(fit)^2
    labels <- attr(stats::terms(fit), "term.labels")
    parts  <- lapply(labels, function(t) all.vars(stats::as.formula(paste("~", t))))
    keep   <- labels[!vapply(parts, function(v) any(v %in% moderators), logical(1))]
    rhs    <- unique(c(keep, .je_bq(simple)))
    form   <- stats::as.formula(paste(.je_bq(dep), "~", paste(rhs, collapse = " + ")))
    weights <- stats::weights(fit)

    strata <- interaction(dat[, moderators, drop = FALSE], drop = TRUE, sep = " × ", lex.order = TRUE)
    levs   <- nlevels(droplevels(as.factor(dat[[simple]])))
    rows <- lapply(levels(strata), function(level) {
        sub  <- dat[strata == level, , drop = FALSE]
        none <- data.frame(Level = level, `Sum Sq` = NA_real_, df = NA_real_, `Mean Sq` = NA_real_,
                           F = NA_real_, p = NA_real_, check.names = FALSE)
        if (nlevels(droplevels(as.factor(sub[[simple]]))) < levs) return(none)
        if (!is.null(weights)) sub$.je_weights <- weights[strata == level]
        f2 <- .je_fit_and_anova(form, sub, setdiff(intersect(factors, all.vars(form)), moderators),
                                if (!is.null(weights)) ".je_weights", .je_ss_type(options))
        r <- f2$aov_tab[f2$aov_tab$Term == simple, , drop = FALSE]
        if (inherits(f2$fit, "error") || nrow(r) != 1) return(none)
        Fv <- r$`Mean Sq` / mse
        data.frame(Level = level, `Sum Sq` = r$`Sum Sq`, df = r$Df, `Mean Sq` = r$`Mean Sq`, F = Fv,
                   p = stats::pf(Fv, r$Df, df_err, lower.tail = FALSE), check.names = FALSE)
    })
    out <- do.call(rbind, rows)
    names(out)[1] <- paste("Level of", paste(moderators, collapse = " × "))
    .je_c("<h4>Simple Main Effects - ", .je_escape(simple), "</h4>",
          "<p>Each effect is tested against the error term of the full model (MS = ", .je_fmt(mse),
          ", df = ", .je_fmt_df(df_err), ").</p>",
          if (anyNA(out$F)) "<p>Blank rows do not have cases at every level of the factor.</p>",
          .je_table(out))
}

# ── Kruskal-Wallis ────────────────────────────────────────────────────────────

.je_kruskal <- function(dat, dep, factors, options) {
    factors <- intersect(.je_chr_vec(options$kruskalWallisFactors), factors)
    if (length(factors) == 0)
        return("<p>Kruskal-Wallis requires at least one grouping factor.</p>")

    chunks <- character()
    for (fac in factors) {
        kt <- tryCatch(
            stats::kruskal.test(.je_formula(dep, fac), data = dat),
            error = function(e) NULL
        )
        if (is.null(kt)) next
        H <- unname(kt$statistic)
        df <- kt$parameter
        p  <- kt$p.value
        n  <- nrow(dat)

        tab <- data.frame(Factor = fac, `χ²` = .je_num(H), df = unname(df), p = .je_num(p), N = n,
                          check.names = FALSE)
        if (isTRUE(options$kruskalEffectSizeEstimates) && isTRUE(options$kruskalEpsilon)) tab$`ε²` <- H / (n - 1)
        if (isTRUE(options$kruskalEffectSizeEstimates) && isTRUE(options$kruskalEta)) {
            k <- nlevels(as.factor(dat[[fac]]))
            tab$`η² (H-based)` <- max(0, (H - k + 1) / (n - k))
        }
        chunk <- .je_c("<h4>Kruskal-Wallis: ", .je_escape(fac), "</h4>", .je_table(tab))
        if (isTRUE(options$postHocTypeDunn)) {
            chunk <- .je_c(chunk, .je_dunn_posthoc(dat, dep, fac, options))
        }
        chunks <- .je_c(chunks, chunk)
    }
    if (length(chunks) == 0) return("<p>Kruskal-Wallis could not be calculated.</p>")
    .je_c(chunks)
}

.je_dunn_posthoc <- function(dat, dep, fac, options) {
    groups <- split(dat[[dep]], dat[[fac]])
    if (length(groups) < 2) return("")
    n_all  <- nrow(dat)
    ranks  <- rank(dat[[dep]])
    ns     <- vapply(groups, length, integer(1))
    g_names <- names(groups)
    k       <- length(g_names)

    rank_means <- tapply(ranks, dat[[fac]], mean)
    ties    <- table(ranks)
    rank_var <- n_all * (n_all + 1) / 12 - sum(ties^3 - ties) / (12 * (n_all - 1))
    rows <- list()
    for (i in seq_len(k - 1)) for (j in (i + 1):k) {
        ni <- ns[g_names[i]]; nj <- ns[g_names[j]]
        z  <- (rank_means[g_names[i]] - rank_means[g_names[j]]) /
              sqrt(rank_var * (1 / ni + 1 / nj))
        p  <- 2 * stats::pnorm(-abs(z))
        rows[[length(rows) + 1]] <- data.frame(
            Comparison = paste0(g_names[i], " - ", g_names[j]),
            z = .je_num(z), p = .je_num(p), check.names = FALSE
        )
    }
    if (length(rows) == 0) return("")
    .je_c("<h4>Dunn post hoc (uncorrected)</h4>", .je_table(do.call(rbind, rows)))
}

# ── Bootstrap effect-size CIs ─────────────────────────────────────────────────

.je_bootstrap_effects <- function(dat, dep, factors, formula, options, weights = NULL) {
    opt <- function(name, default = NULL)
        .je_rm_option(options, name, default)
    if (!isTRUE(opt("bootstrapCi", FALSE)) && !isTRUE(opt("postHocTypeStandardBootstrap", FALSE))) return("")
    reps    <- max(100L, min(as.integer(opt("postHocTypeStandardBootstrapSamples", 1000)), 2000L))
    es_opt  <- list(effectSizeEstimates = TRUE, effectSizePartialEtaSquared = TRUE)
    obs_eff <- tryCatch({
        f <- .je_fit_and_anova(formula, dat, factors, weights, .je_ss_type(options))
        .je_effect_sizes(f$aov_tab, nrow(dat), es_opt)
    }, error = function(e) data.frame())
    if (nrow(obs_eff) == 0) return("<p>Bootstrap could not start — model failed on observed data.</p>")

    boot_vals <- replicate(reps, {
        idx  <- sample.int(nrow(dat), replace = TRUE)
        bdat <- dat[idx, , drop = FALSE]
        for (f in factors) bdat[[f]] <- factor(bdat[[f]], levels = levels(dat[[f]]))
        tryCatch({
            bf  <- .je_fit_and_anova(formula, bdat, factors, weights, .je_ss_type(options))
            eff <- .je_effect_sizes(bf$aov_tab, nrow(bdat), es_opt)
            if ("partial eta squared" %in% names(eff))
                suppressWarnings(as.numeric(eff$`partial eta squared`))
            else
                rep(NA_real_, nrow(obs_eff))
        }, error = function(e) rep(NA_real_, nrow(obs_eff)))
    })
    if (is.null(dim(boot_vals)))
        boot_vals <- matrix(boot_vals, nrow = nrow(obs_eff))
    ci <- t(apply(boot_vals, 1, stats::quantile, probs = c(.025, .975), na.rm = TRUE))
    out <- data.frame(
        Term = obs_eff$Term,
        `partial eta squared` = if ("partial eta squared" %in% names(obs_eff)) obs_eff$`partial eta squared` else NA,
        `boot lower 2.5%` = .je_num(ci[, 1]),
        `boot upper 97.5%` = .je_num(ci[, 2]),
        Samples = reps,
        check.names = FALSE
    )
    .je_c("<h4>Bootstrap effect-size confidence intervals (", reps, " samples)</h4>",
           .je_table(out))
}

# ── APA text ──────────────────────────────────────────────────────────────────

.je_apa <- function(aov_tab, effect_tab, dep, factors, covs, ss_type) {
    rows <- aov_tab[aov_tab$Term != "Residuals" & !is.na(aov_tab$`F value`), , drop = FALSE]
    if (nrow(rows) == 0) return("<p>No APA text available for this model.</p>")
    df_err <- aov_tab$Df[aov_tab$Term == "Residuals"]
    df_err <- .je_fmt_df(if (length(df_err) > 0) df_err[1] else NA)

    k    <- length(factors)
    ways <- c("one", "two", "three", "four", "five", "six")
    way  <- if (k == 0) "" else if (k <= length(ways)) paste0(ways[k], "-way ") else paste0(k, "-way ")
    design <- paste0(way, if (length(covs) > 0) "ANCOVA" else "ANOVA")
    article <- if (grepl("^(A|8|11-|18-)", design)) "An " else "A "

    effects <- vapply(seq_len(nrow(rows)), function(i) {
        term  <- rows$Term[i]
        parts <- gsub("`", "", strsplit(term, ":", fixed = TRUE)[[1]], fixed = TRUE)
        label <- if (length(parts) > 1)
            paste0(paste(parts, collapse = " × "), " interaction")
        else if (parts %in% covs)
            paste0("effect of the covariate ", parts)
        else if (k > 1)
            paste0("main effect of ", parts)
        else
            paste0("effect of ", parts)

        eta <- ""
        if (nrow(effect_tab) > 0 && "partial eta squared" %in% names(effect_tab)) {
            m <- match(term, effect_tab$Term)
            if (!is.na(m)) eta <- paste0(", partial η² = ", .je_fmt(effect_tab$`partial eta squared`[m]))
        }
        paste0(
            "The ", .je_escape(label), " was <em>F</em>(", .je_fmt_df(rows$Df[i]), ", ", df_err,
            ") = ", .je_fmt(rows$`F value`[i]), ", <em>p</em> ", .je_p_stat(rows$`Pr(>F)`[i]), eta, "."
        )
    }, character(1))

    paste0(
        "<p>", article, design, " (Type ", .je_escape(ss_type), " SS) was conducted to examine the effect of ",
        .je_escape(paste(if (k > 0) factors else covs, collapse = ", ")), " on ", .je_escape(dep),
        if (k > 0 && length(covs) > 0)
            paste0(", with ", .je_escape(paste(covs, collapse = ", ")),
                   if (length(covs) > 1) " as covariates" else " as a covariate")
        else "",
        ". ", paste(effects, collapse = " "), "</p>"
    )
}

# ── HTML helpers ──────────────────────────────────────────────────────────────

.je_model_html <- function(aov_tab, formula, n, weights, ss_type, correction, options) {
    display <- data.frame(
        Term       = aov_tab$Term,
        df         = .je_num(aov_tab$Df),
        `Sum Sq`   = .je_num(aov_tab$`Sum Sq`),
        `Mean Sq`  = .je_num(aov_tab$`Mean Sq`),
        F          = .je_num(aov_tab$`F value`),
        p          = .je_num(aov_tab$`Pr(>F)`),
        check.names = FALSE
    )

    # Vovk-Sellke column
    if (isTRUE(options$vovkSellke)) {
        vs <- .je_vovk_sellke(aov_tab$`Pr(>F)`)
        display$`VS-MPR` <- .je_num(vs)
    }

    wt_note <- if (!is.null(weights) && nzchar(weights))
        paste0("<p>WLS weights: <code>", .je_escape(weights), "</code></p>") else ""

    corr <- correction

    .je_c(
        "<p>Model: <code>", .je_escape(paste(deparse(formula), collapse = " ")), "</code> &mdash; Type ", .je_escape(ss_type), " SS</p>",
        "<p>Complete cases: ", n, "</p>",
        wt_note,
        .je_table(display),
        corr
    )
}

.je_teaching_html <- function() {
    paste0(
        "<p>The ANOVA F-test asks whether the between-group variance is larger than would be expected from residual error alone. ",
        "Partial η² (partial eta squared) describes the fraction of explainable variance attributed to each term after removing other sources of variance.</p>"
    )
}

.je_publication_html <- function(options) {
    opt <- function(name, default = FALSE)
        .je_rm_option(options, name, default)
    requested <- isTRUE(opt("publicationMode")) || isTRUE(opt("publicationTables")) ||
        isTRUE(opt("publicationFigures")) || isTRUE(opt("exportWord")) || isTRUE(opt("exportPdf"))
    if (!requested) return(NULL)
    paste0("<p>Publication mode: result tables are produced as copyable HTML. Word/PDF export is handled at the jamovi application level.</p>")
}

.je_saved_columns_html <- function(options) {
    requested <- c(
        if (isTRUE(options$residsOV) && identical(as.character(options$residualsSavedToDataType %||% "raw"), "raw"))     "raw residuals",
        if (isTRUE(options$residsOV) && identical(as.character(options$residualsSavedToDataType), "student"))  "studentized residuals",
        if (isTRUE(options$residsOV) && identical(as.character(options$residualsSavedToDataType), "standard")) "standardized residuals",
        if (isTRUE(options$predictOV))                                             "predicted values"
    )
    if (length(requested) == 0) return(NULL)
    paste0("<p>Output columns: ", .je_escape(paste(requested, collapse = ", ")), ".</p>")
}

.je_repro_html <- function(formula, options) {
    paste0("<p>Model formula:</p><pre>", .je_escape(paste(deparse(formula), collapse = " ")), "</pre>",
           "<p>Full R syntax export (including all options) is planned for a future build.</p>")
}

# ── Shared utilities (also used by enhancedRepeatedMeasuresAnova.b.R) ─────────

.je_chr <- function(x) {
    if (is.null(x) || length(x) == 0) return(NULL)
    as.character(x[[1]])
}

.je_chr_vec <- function(x) {
    if (is.null(x) || length(x) == 0) return(character())
    x <- as.character(unlist(x, use.names = FALSE))
    x[nzchar(x)]
}

.je_escape <- function(x) {
    x <- as.character(x)
    x <- gsub("&",  "&amp;",  x, fixed = TRUE)
    x <- gsub("<",  "&lt;",   x, fixed = TRUE)
    x <- gsub(">",  "&gt;",   x, fixed = TRUE)
    x
}

.je_fmt <- function(x, digits = 3) {
    ifelse(is.na(x) | !is.finite(x), "", formatC(x, digits = digits, format = "f"))
}

# Degrees of freedom for text: whole numbers as integers, others to 2 decimals
.je_fmt_df <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    ifelse(is.na(x) | !is.finite(x), "?",
           ifelse(abs(x - round(x)) < 1e-8, formatC(round(x), format = "d", big.mark = ""),
                  formatC(x, digits = 2, format = "f")))
}

.je_p <- function(p) {
    ifelse(is.na(p), "",
           ifelse(p < .001, "< .001",
                  sub("^0", "", formatC(p, digits = 3, format = "f"))))
}

# p-value with its relation, escaped for inline HTML: "= .023" or "&lt; .001".
# Tables take raw numbers; jamovi formats them.
.je_p_stat <- function(p) {
    out <- .je_p(p)
    .je_escape(ifelse(startsWith(out, "<"), out, paste("=", out)))
}

.je_pairwise <- function(mat) {
    if (is.null(mat) || length(mat) == 0) return("<p>No pairwise p-values available.</p>")
    dat <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
    names(dat) <- c("Group 1", "Group 2", "p")
    dat <- dat[!is.na(dat$p), , drop = FALSE]
    if (nrow(dat) == 0) return("<p>No pairwise p-values available.</p>")
    dat$p <- .je_num(as.numeric(dat$p))
    .je_table(dat)
}

.je_posthoc_adjust <- function(options) {
    if (isTRUE(options$postHocCorrectionTukey))      return("tukey")
    if (isTRUE(options$postHocCorrectionBonferroni)) return("bonferroni")
    if (isTRUE(options$postHocCorrectionHolm))       return("holm")
    if (isTRUE(options$postHocCorrectionSidak))      return("sidak")
    "holm"
}

.je_adjust_method <- function(x) {
    x <- as.character(x %||% "none")
    switch(x,
        bonferroni = "bonferroni", holm = "holm",
        sidak = "sidak", tukey = "tukey", none = "none", "none"
    )
}

.je_contr_diff <- function(n) {
    if (n < 2) return(matrix(numeric(), nrow = n, ncol = 0))
    mat <- matrix(0, nrow = n, ncol = n - 1)
    for (i in seq_len(n - 1)) { mat[i, i] <- -1; mat[i + 1, i] <- 1 }
    mat
}

`%||%` <- function(x, y) {
    if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) y else x
}

.je_set_pending_outputs <- function(self, reason) {
    for (nm in c("descriptivesSection", "effectSizesSection", "assumptionsSection", "contrasts",
                 "orderRestrictions", "postHocSection", "marginalMeansSection",
                 "simpleEffectsSection", "nonparametric", "plots", "descriptivePlot", "barPlot",
                 "raincloudPlot", "savedColumns", "apa",
                 "teaching", "publication", "reproducibility"))
        self$results[[nm]]$setVisible(FALSE)
    .je_fill(self$results$modelSummary, .je_table(.je_blank_row("Term", c("df", "Sum Sq", "Mean Sq", "F", "p"))))
}
