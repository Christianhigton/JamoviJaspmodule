#' @importFrom jmvcore .
enhancedRepeatedMeasuresAnovaClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedRepeatedMeasuresAnovaClass",
    inherit = enhancedRepeatedMeasuresAnovaBase,
    private = list(
        .plotState = NULL,
        .init = function() {
            for (p in c("descriptivePlot", "barPlot", "rainCloud")) {
                on <- isTRUE(self$options[[paste0(p, "RmAxis")]]) ||
                    !is.null(.je_chr(self$options[[paste0(p, "HorizontalAxis")]]))
                self$results[[if (p == "rainCloud") "raincloudPlot" else p]]$setVisible(on)
            }
        },
        .run = function() {
            self$results$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspAnova"))

            cells    <- .je_chr_vec(self$options$repeatedMeasuresCells)
            between  <- .je_chr_vec(self$options$betweenSubjectFactors)
            covs     <- .je_chr_vec(self$options$covariates)

            if (length(cells) < 2) {
                self$results$status$setContent(
                    "<p>Select at least two repeated-measures cells to run the analysis.</p>"
                )
                .je_rm_set_pending_outputs(self, "Waiting for at least two repeated-measures cells.")
                return()
            }

            all_vars <- unique(c(cells, between, covs))
            all_vars <- all_vars[nzchar(all_vars)]
            wide     <- .je_numeric_columns(self$data[, all_vars, drop = FALSE], c(cells, covs))
            for (v in c(cells, covs)) wide[[v]][!is.finite(wide[[v]])] <- NA
            complete <- stats::complete.cases(wide)
            dropped  <- sum(!complete)
            wide     <- wide[complete, , drop = FALSE]
            row_nums <- as.integer(rownames(wide))
            if (anyNA(row_nums)) row_nums <- seq_len(nrow(wide))

            if (nrow(wide) < 3) {
                self$results$status$setContent("<p>Not enough complete cases (need at least 3).</p>")
                .je_rm_set_pending_outputs(self, "Insufficient complete cases.")
                return()
            }

            # Parse factor structure (single or multi-factor)
            factor_list <- .je_rm_parse_factor_spec(self$options, cells)
            if (length(factor_list) == 0) {
                self$results$status$setContent(paste0(
                    "<p>The multi-factor specification could not be read. Give each factor a name, a colon and ",
                    "at least two levels, with a semicolon between factors, e.g. ",
                    "<code>Valence: Neutral, Negative; Distraction: Quiet, Distracted</code></p>"
                ))
                .je_rm_set_pending_outputs(self, "Factor specification not readable.")
                return()
            }
            factor_names <- vapply(factor_list, function(f) f$name, character(1))
            rm_levels    <- factor_list[[1]]$levels  # backward-compat for single-factor code
            within_model_terms <- .je_rm_parse_model_terms(
                self$options$withinModelTerms, factor_names, full_factorial = TRUE
            )
            between_model_terms <- .je_rm_parse_model_terms(
                self$options$betweenModelTerms, c(between, covs), full_factorial = FALSE
            )

            # Validate cell count
            n_cells_needed <- prod(vapply(factor_list, function(f) length(f$levels), integer(1)))
            if (n_cells_needed != length(cells)) {
                self$results$status$setContent(paste0(
                    "<p>Factor specification requires ", n_cells_needed,
                    " cells but ", length(cells), " are assigned. ",
                    "Check the repeated-measures factor specification.</p>"
                ))
                .je_rm_set_pending_outputs(self, "Cell count mismatch.")
                return()
            }

            for (f in between) wide[[f]] <- as.factor(wide[[f]])

            # Fit RM ANOVA with correct within-subject error structure
            rm_fit <- .je_rm_fit_multi(
                wide, cells, factor_list, between, covs,
                within_model_terms, between_model_terms, self$options
            )

            if (!is.null(rm_fit$error)) {
                self$results$status$setContent(paste0(
                    "<p>Model could not be fitted: ", .je_escape(rm_fit$error), "</p>"
                ))
                .je_rm_set_pending_outputs(self, "Model fit failed.")
                return()
            }

            # ANOVA summary tables (within + between strata)
            rm_summary   <- .je_rm_anova_summary(rm_fit, between, .je_ss_type(self$options))

            # Sphericity — per-effect for multi-factor designs
            sphericity_list <- .je_rm_sphericity_multi(rm_fit$mlm_fit, factor_list, within_model_terms)

            # Effect sizes
            effect_tab   <- .je_rm_effect_sizes_tab(rm_summary, self$options)

            # Descriptives
            long         <- rm_fit$long
            desc         <- .je_try("Descriptive statistics", if (isTRUE(self$options$descriptives))
                .je_table(.je_rm_descriptives_full(long, between, self$options)))

            # Assumptions
            assumptions  <- .je_try("Assumption checks", .je_rm_assumptions_full(long, rm_fit, sphericity_list, self$options))

            # Contrasts
            contrasts_html <- .je_try("Contrasts", .je_rm_contrasts(rm_fit, between, self$options))

            # Post hoc
            posthoc_html <- .je_try("Post hoc tests",
                .je_rm_posthoc(long, rm_fit, between, cells, factor_list, rm_levels, self$options))

            # Marginal means
            marginal_html <- .je_try("Marginal means",
                .je_rm_marginal_means(long, rm_fit, between, factor_list, rm_levels, self$options))

            # Simple effects
            simple_html  <- .je_try("Simple main effects", .je_rm_simple_effects(long, factor_names, between, self$options, covs))

            # Nonparametric
            nonpar_html  <- .je_try("Nonparametric tests", .je_rm_nonparametric(wide, cells, factor_list, self$options))

            # APA
            apa_html     <- .je_rm_apa(structure(.je_rm_apply_correction(rm_summary, sphericity_list, self$options),
                                               ss_type = attr(rm_summary, "ss_type")),
                                     factor_list, sphericity_list, self$options)

            .je_status(self,
                if (dropped > 0) paste0("<p>", dropped, " cases were left out because of missing or non-finite values.</p>"),
                .je_ss_note(.je_ss_type(self$options), attr(rm_summary, "ss_type")),
                if (length(covs) > 0 && identical(attr(rm_summary, "ss_type"), "III")) "<p><strong>Note:</strong> As in JASP, covariates are not centred. With Type III sums of squares, a repeated measures main effect is tested where the covariate is 0. If 0 is not a meaningful value (for example, age), centre the covariate first by subtracting its mean. Marginal means and post hoc tests use the covariate's mean.</p>",
                .je_missing_html(c(car = "Type II and III sums of squares",
                                   emmeans = "post hoc tests and marginal means")))

            self$results$design$setContent(
                .je_rm_design_html(cells, factor_list, between, covs,
                                   within_model_terms, between_model_terms)
            )
            .je_fill(self$results$modelSummary,
                .je_rm_model_html(rm_summary, sphericity_list, self$options)
            )
            .je_fill(self$results$descriptivesSection, desc)
            .je_fill(self$results$effectSizesSection, if (isTRUE(self$options$effectSizeEstimates)) .je_table(effect_tab))
            .je_fill(self$results$assumptionsSection, assumptions)
            .je_fill(self$results$contrasts, contrasts_html)
            .je_fill(self$results$orderRestrictions,
                .je_try("Hypothesis tests", .je_rm_order_restricted_full(rm_fit, between, covs, self$options))
            )
            .je_fill(self$results$postHocSection, posthoc_html)
            .je_fill(self$results$marginalMeansSection, marginal_html)
            .je_fill(self$results$simpleEffectsSection, simple_html)
            .je_fill(self$results$nonparametric, nonpar_html)
            .je_rm_setup_plots(self$results, rm_fit, between, self$options)
            .je_fill(self$results$savedColumns, .je_rm_saved_columns_html(self$options))
            .je_fill(self$results$apa, apa_html)
            self$results$teaching$setContent(.je_rm_teaching_html(self$options))
            .je_fill(self$results$publication, .je_publication_html(self$options))
            self$results$reproducibility$setContent(
                .je_rm_repro_html(cells, factor_list, between, covs,
                                  within_model_terms, between_model_terms)
            )

            private$.plotState <- list(long = long, lm_fit = rm_fit$lm_fit)
            if (isTRUE(self$options$qqPlot))
                self$results$qqPlot$setState(private$.plotState)

            private$.populateOutputs(rm_fit$lm_fit, long, row_nums)
        },

        .populateOutputs = function(fit, long, row_nums) {
            subject_mean <- function(vals) stats::aggregate(vals, list(Subject = long$Subject), mean)$x
            .je_save_outputs(self, row_nums, function(type) subject_mean(switch(type,
                student = stats::rstudent(fit), standard = stats::rstandard(fit), stats::residuals(fit))),
                function() subject_mean(stats::fitted(fit)))
        },

        .qqPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state) || !requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
            df <- as.data.frame(stats::qqnorm(stats::rstandard(image$state$lm_fit), plot.it = FALSE))
            ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
                ggplot2::geom_abline(slope = 1, intercept = 0, colour = theme$color[1]) +
                ggplot2::geom_point(colour = theme$color[1]) +
                ggplot2::labs(x = "Theoretical Quantiles", y = "Standardized Residuals") +
                ggtheme
        },

        .residualPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state) || !requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
            df <- data.frame(
                Fitted    = stats::fitted(image$state$lm_fit),
                Residuals = stats::rstandard(image$state$lm_fit)
            )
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

# ── Design helpers ─────────────────────────────────────────────────────────────

# Parse the factor specification from options.
# Returns a list of lists: list(list(name="Time", levels=c("Pre","Post")), ...)
# Spec format: "FactorA:level1,level2;FactorB:level1,level2,level3"
# With an empty spec, uses rmFactorNames/rmFactorLevels (single factor). Returns an
# empty list when the spec cannot be read. The caller checks the number of cells.
.je_rm_parse_factor_spec <- function(options, cells) {
    spec <- trimws(as.character(options$rmFactorSpec %||% ""))

    if (nzchar(spec)) {
        factor_parts <- trimws(unlist(strsplit(spec, ";", fixed = TRUE)))
        factor_parts <- factor_parts[nzchar(factor_parts)]
        factors <- lapply(factor_parts, function(fp) {
            pos <- regexpr(":", fp, fixed = TRUE)
            if (pos < 0) return(NULL)
            nm  <- trimws(substr(fp, 1, pos - 1))
            lvs <- trimws(unlist(strsplit(substr(fp, pos + 1, nchar(fp)), ",", fixed = TRUE)))
            lvs <- lvs[nzchar(lvs)]
            if (!nzchar(nm) || length(lvs) < 2) return(NULL)
            list(name = nm, levels = lvs)
        })
        if (any(vapply(factors, is.null, logical(1)))) return(list())
        return(factors)
    }

    # Single factor
    nm  <- trimws(as.character(options$rmFactorNames %||% "Within"))
    if (!nzchar(nm)) nm <- "Within"
    lvs_str <- trimws(as.character(options$rmFactorLevels %||% ""))
    lvs <- if (nzchar(lvs_str)) {
        l <- trimws(unlist(strsplit(lvs_str, ",", fixed = TRUE)))
        l[nzchar(l)]
    } else character()
    if (length(lvs) != length(cells)) lvs <- cells
    list(list(name = nm, levels = lvs))
}

.je_rm_split_term <- function(term, available) {
    parts <- trimws(unlist(strsplit(term, "\\*|:|×|\\s[xX]\\s")))
    parts <- parts[nzchar(parts)]
    if (!length(parts))
        return(character())
    matched <- vapply(parts, function(part) {
        hit <- available[tolower(available) == tolower(part)]
        if (length(hit)) hit[[1]] else part
    }, character(1))
    matched[matched %in% available]
}

.je_rm_full_factorial_terms <- function(available) {
    available <- available[nzchar(available)]
    if (!length(available))
        return(character())
    terms <- character()
    for (k in seq_along(available)) {
        combos <- utils::combn(available, k, simplify = FALSE)
        terms <- c(terms, vapply(combos, function(x) paste(x, collapse = ":"), character(1)))
    }
    terms
}

.je_rm_parse_model_terms <- function(value, available, full_factorial = FALSE) {
    available <- unique(available[nzchar(available)])
    if (!length(available))
        return(character())

    raw <- trimws(as.character(value %||% ""))
    if (!nzchar(raw))
        return(if (isTRUE(full_factorial)) .je_rm_full_factorial_terms(available) else available)

    pieces <- trimws(unlist(strsplit(raw, "\\n|,|;")))
    pieces <- pieces[nzchar(pieces)]
    terms <- vapply(pieces, function(piece) {
        components <- .je_rm_split_term(piece, available)
        if (!length(components))
            return("")
        paste(unique(components), collapse = ":")
    }, character(1))
    terms <- unique(terms[nzchar(terms)])
    if (!length(terms))
        return(if (isTRUE(full_factorial)) .je_rm_full_factorial_terms(available) else available)
    terms
}

.je_rm_term_components <- function(terms) {
    unique(unlist(strsplit(terms, ":", fixed = TRUE), use.names = FALSE))
}

.je_rm_terms_formula <- function(terms) {
    terms <- terms[nzchar(terms)]
    if (!length(terms))
        return("1")
    paste(vapply(terms, .je_rm_quote_term, character(1)), collapse = " + ")
}

# Backtick each component, so names with spaces are valid in formulas
.je_rm_quote_term <- function(term) {
    paste0("`", strsplit(term, ":", fixed = TRUE)[[1]], "`", collapse = ":")
}

.je_rm_option <- function(options, name, default = NULL) {
    # A missing option is NULL in jamovi, not an error
    tryCatch(options[[name]], error = function(e) NULL) %||% default
}

.je_rm_term_factor <- function(long, term) {
    components <- trimws(unlist(strsplit(term, ":", fixed = TRUE)))
    components <- components[nzchar(components) & components %in% names(long)]
    if (!length(components))
        return(NULL)
    if (length(components) == 1)
        return(as.factor(long[[components]]))
    interaction(long[, components, drop = FALSE], sep = " × ", drop = TRUE)
}

.je_rm_term_label <- function(term) {
    gsub(":", " × ", term, fixed = TRUE)
}

.je_rm_emmeans_specs <- function(term) {
    components <- trimws(unlist(strsplit(term, ":", fixed = TRUE)))
    components <- components[nzchar(components)]
    if (!length(components))
        return(NULL)
    stats::as.formula(paste("~", paste(components, collapse = "*")))
}

# Build a long-format data frame for any number of within-subject factors.
# factor_list: output of .je_rm_parse_factor_spec()
# Cells are assumed to be in expand.grid order (last factor varies fastest).
.je_rm_wide_to_long_multi <- function(wide, cells, factor_list, between, covs) {
    id          <- seq_len(nrow(wide))
    factor_names <- vapply(factor_list, function(f) f$name, character(1))

    # All factor-level combinations in expand.grid order
    combo_grid <- expand.grid(
        lapply(rev(factor_list), function(f) f$levels),
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    combo_grid <- combo_grid[, rev(seq_len(ncol(combo_grid))), drop = FALSE]
    names(combo_grid) <- factor_names

    pieces <- lapply(seq_along(cells), function(i) {
        out <- data.frame(Subject = factor(id), Value = wide[[cells[i]]])
        for (fn in factor_names)
            out[[fn]] <- factor(combo_grid[i, fn],
                                levels = factor_list[[match(fn, factor_names)]]$levels)
        for (v in c(between, covs)) if (v %in% names(wide)) out[[v]] <- wide[[v]]
        out
    })
    long <- do.call(rbind, pieces)

    # Keep "Within" column for single-factor backward compat and fallback functions
    if (length(factor_names) == 1) {
        long$Within <- long[[factor_names]]
    } else {
        long$Within <- interaction(long[, factor_names, drop = FALSE],
                                   sep = " × ", drop = TRUE)
    }
    long
}

# ── Model fitting ──────────────────────────────────────────────────────────────

.je_rm_fit_multi <- function(wide, cells, factor_list, between, covs,
                             within_model_terms = NULL,
                             between_model_terms = NULL,
                             options = NULL) {
    one <- .je_one_level(wide, between)
    if (!is.null(one)) return(list(error = one))
    long         <- .je_rm_wide_to_long_multi(wide, cells, factor_list, between, covs)
    factor_names <- vapply(factor_list, function(f) f$name, character(1))

    for (fn in factor_names) long[[fn]] <- as.factor(long[[fn]])
    for (f  in between)      long[[f]]  <- as.factor(long[[f]])

    within_model_terms <- within_model_terms %||% .je_rm_full_factorial_terms(factor_names)
    between_model_terms <- between_model_terms %||% c(between, covs)
    within_model_terms <- within_model_terms[nzchar(within_model_terms)]
    between_model_terms <- between_model_terms[nzchar(between_model_terms)]

    crossed_terms <- character()
    if (length(within_model_terms) && length(between_model_terms)) {
        crossed_terms <- as.vector(outer(
            within_model_terms, between_model_terms,
            FUN = function(a, b) paste(a, b, sep = ":")
        ))
    }
    fixed_terms <- unique(c(within_model_terms, between_model_terms, crossed_terms))
    fixed_rhs <- .je_rm_terms_formula(fixed_terms)

    # Error() term follows JASP's Subject/(selected within terms) structure.
    error_within <- .je_rm_terms_formula(within_model_terms)
    error_term <- paste0("Subject/(", error_within, ")")

    aov_form <- stats::as.formula(paste("Value ~", fixed_rhs, "+ Error(", error_term, ")"))
    aov_fit  <- tryCatch(stats::aov(aov_form, data = long), error = function(e) e)
    if (inherits(aov_fit, "error"))
        return(list(error = aov_fit$message))

    # Plain lm, for residual diagnostics only (ignores the repeated structure)
    lm_form <- stats::as.formula(paste("Value ~", fixed_rhs))
    lm_fit  <- tryCatch(stats::lm(lm_form, data = long), error = function(e) NULL)

    # Multivariate fit (one response per cell): keeps the within-subject
    # covariance, so sphericity, marginal means and post hoc tests use the
    # right error terms.
    mlm_rhs <- if (length(between_model_terms))
        paste(vapply(between_model_terms, .je_rm_quote_term, character(1)), collapse = " + ") else "1"
    for (f in between) wide[[f]] <- droplevels(as.factor(wide[[f]]))
    mlm_form <- stats::as.formula(paste0("cbind(", paste0("`", cells, "`", collapse = ", "), ") ~ ", mlm_rhs))
    # Covariates are left as they are, as in JASP: a Type III within-subject main
    # effect is then tested where every covariate is 0.
    f_terms  <- intersect(between, .je_rm_term_components(between_model_terms))
    mlm_args <- list(formula = mlm_form, data = wide)
    if (length(f_terms))
        mlm_args$contrasts <- stats::setNames(rep(list("contr.sum"), length(f_terms)), f_terms)
    mlm_fit <- tryCatch(do.call(stats::lm, mlm_args), error = function(e) NULL)

    list(aov_fit    = aov_fit,
         mlm_fit    = mlm_fit,
         lm_fit     = lm_fit,
         long       = long,
         factor_list  = factor_list,
         factor_names = factor_names,
         within_model_terms = within_model_terms,
         between_model_terms = between_model_terms,
         fixed_terms = fixed_terms,
         formula = aov_form,
         pooled  = isTRUE(options$poolErrorTermFollowup),
         error      = NULL)
}

# ── ANOVA summary (within + between strata) ────────────────────────────────────

# Type II / III come from the multivariate fit via car::Anova() (as in afex);
# Type I from aov() with Error strata. The type used is in attr "ss_type".
.je_rm_anova_summary <- function(rm_fit, between, ss = "III") {
    if (ss != "I") {
        out <- tryCatch(.je_rm_car_summary(rm_fit, ss), error = function(e) NULL)
        if (!is.null(out)) return(structure(out, ss_type = ss))
    }
    structure(.je_rm_aov_summary(rm_fit), ss_type = "I")
}

.je_rm_car_summary <- function(rm_fit, ss) {
    fl  <- rm_fit$factor_list
    nms <- vapply(fl, function(f) f$name, character(1))
    # Cells run with the last factor fastest; expand.grid has the first fastest
    idata <- expand.grid(rev(lapply(fl, function(f) factor(f$levels, levels = f$levels))))
    names(idata) <- rev(nms)
    idata <- idata[, nms, drop = FALSE]
    within <- rm_fit$within_model_terms
    idesign <- stats::as.formula(paste("~", paste(vapply(within, .je_rm_quote_term, character(1)), collapse = " + ")))

    a   <- car::Anova(rm_fit$mlm_fit, idata = idata, idesign = idesign, type = ss)
    tab <- unclass(suppressWarnings(summary(a, multivariate = FALSE))$univariate.tests)
    terms <- strsplit(gsub("`", "", rownames(tab), fixed = TRUE), ":", fixed = TRUE)
    key <- function(x) paste(sort(x), collapse = ":")

    rows <- lapply(c("", within), function(w) {
        wp  <- if (nzchar(w)) strsplit(w, ":", fixed = TRUE)[[1]] else character()
        hit <- which(vapply(terms, function(t) key(intersect(t, nms)) == key(wp), logical(1)))
        if (length(hit) == 0) return(NULL)
        stratum <- paste(c("Error: Subject", wp), collapse = ":")
        err_ss  <- tab[hit[1], "Error SS"]
        err_df  <- tab[hit[1], "den Df"]
        keep <- hit[vapply(terms[hit], function(t) !identical(t, "(Intercept)"), logical(1))]
        df   <- unname(tab[keep, "num Df"])
        ssq  <- unname(tab[keep, "Sum Sq"])
        data.frame(
            Df        = c(df, err_df),
            `Sum Sq`  = c(ssq, err_ss),
            `Mean Sq` = c(ssq / df, err_ss / err_df),
            F         = c(unname(tab[keep, "F value"]), NA),
            p         = c(unname(tab[keep, "Pr(>F)"]), NA),
            Term      = c(vapply(terms[keep], function(t) paste(c(wp, setdiff(t, nms)), collapse = ":"),
                                 character(1)), "Residuals"),
            Stratum   = stratum,
            check.names = FALSE, stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)
    if (anyNA(out$F[out$Term != "Residuals"])) stop("incomplete tests")
    rownames(out) <- NULL
    out
}

.je_rm_aov_summary <- function(rm_fit) {
    s <- summary(rm_fit$aov_fit)
    strata <- names(s)
    rows <- list()
    for (stratum in strata) {
        tables <- s[[stratum]]
        if (inherits(tables, "summary.aov"))
            tables <- unclass(tables)
        for (tab in tables) {
            tab <- as.data.frame(tab)
            if (!nrow(tab))
                next
            tab$Term <- gsub("`", "", trimws(rownames(tab)), fixed = TRUE)
            tab$Stratum <- gsub("`", "", stratum, fixed = TRUE)
            rownames(tab) <- NULL
            rows[[length(rows) + 1]] <- tab
        }
    }
    if (!length(rows))
        return(data.frame())
    result <- do.call(rbind, rows)
    # Normalise column names
    names(result) <- gsub("Pr\\(>F\\)", "p", names(result))
    names(result) <- gsub("F value",   "F", names(result))
    names(result) <- gsub("Mean Sq",   "Mean Sq", names(result))
    names(result) <- gsub("Sum Sq",    "Sum Sq",  names(result))
    result
}

# ── Sphericity ────────────────────────────────────────────────────────────────
# Mauchly's test and GG/HF epsilons from the error SSCP of the orthonormal
# contrasts of one within-subject effect (E) and its error df.
.je_rm_sphericity_core <- function(E, edf) {
    p <- ncol(E)
    if (p < 2 || edf < 1) return(NULL)
    S  <- E / edf
    tr <- sum(diag(S))
    if (!is.finite(tr) || tr <= 0) return(NULL)

    gg_eps <- min(1, tr^2 / (p * sum(S^2)))
    hf_den <- p * (edf - p * gg_eps)
    hf_eps <- if (hf_den > 0) min(1, ((edf + 1) * p * gg_eps - 2) / hf_den) else 1

    W <- chi_sq <- p_mau <- NA_real_
    df_mau <- p * (p + 1) / 2 - 1
    if (edf >= p) {
        W   <- max(0, det(S / (tr / p)))
        rho <- 1 - (2 * p^2 + p + 2) / (6 * p * edf)
        chi_sq <- -edf * rho * log(W)
        # Second-order term (Anderson). stats::mauchly.test() has the number of
        # cells in the 3 * p term, so p can differ from it by about 1e-4.
        w2 <- (p + 2) * (p - 1) * (p - 2) * (2 * p^3 + 6 * p^2 + 3 * p + 2) /
            (288 * (edf * p * rho)^2)
        p1 <- stats::pchisq(chi_sq, df_mau, lower.tail = FALSE)
        p2 <- stats::pchisq(chi_sq, df_mau + 4, lower.tail = FALSE)
        p_mau <- min(1, max(0, p1 + w2 * (p2 - p1)))
    }
    list(W = W, chi_sq = chi_sq, df = df_mau, p = p_mau,
         gg_eps = gg_eps, hf_eps = max(gg_eps, hf_eps), k = p + 1)
}

# Sphericity for every within-subject term in the model, from the residuals of
# the multivariate fit. Cells run with the last factor fastest, so the contrast
# for a term is the Kronecker product over factors in order.
.je_rm_sphericity_multi <- function(mlm_fit, factor_list, within_model_terms) {
    if (is.null(mlm_fit)) return(list())
    res <- as.matrix(stats::residuals(mlm_fit))
    edf <- stats::df.residual(mlm_fit)

    lapply(within_model_terms, function(term) {
        parts <- strsplit(term, ":", fixed = TRUE)[[1]]
        M <- matrix(1, 1, 1)
        for (f in factor_list) {
            k <- length(f$levels)
            M <- kronecker(M, if (f$name %in% parts)
                stats::contr.helmert(k) %*% diag(1 / sqrt(seq_len(k - 1) * seq(2, k)), k - 1)
            else
                matrix(1 / sqrt(k), k, 1))
        }
        list(effect = .je_rm_term_label(term),
             sphericity = .je_rm_sphericity_core(crossprod(res %*% M), edf))
    })
}

# ── Apply sphericity correction to within-subject rows ───────────────────────
# sphericity_list: output of .je_rm_sphericity_multi()

.je_rm_apply_correction <- function(rm_summary, sphericity_list, options) {
    use_gg <- isTRUE(options$sphericityCorrectionGreenhouseGeisser)
    use_hf <- isTRUE(options$sphericityCorrectionHuynhFeldt)
    if ((!use_gg && !use_hf) || length(sphericity_list) == 0) return(rm_summary)
    # GG takes precedence when both selected
    correction <- if (use_gg) "greenhouseGeisser" else "huynhFeldt"

    is_resid <- grepl("Residuals", rm_summary$Term, ignore.case = TRUE)
    for (sph_entry in sphericity_list) {
        sph <- sph_entry$sphericity
        if (is.null(sph)) next
        eps <- if (correction == "greenhouseGeisser") sph$gg_eps else sph$hf_eps

        # All tests in an effect's own error stratum share its epsilon
        in_stratum <- .je_rm_stratum_match(rm_summary$Stratum, sph_entry$effect)
        err_row    <- which(in_stratum & is_resid)
        if (length(err_row) != 1) next
        rm_summary$Df[in_stratum]        <- rm_summary$Df[in_stratum] * eps
        rm_summary$`Mean Sq`[in_stratum] <- rm_summary$`Sum Sq`[in_stratum] / rm_summary$Df[in_stratum]
        tests <- which(in_stratum & !is_resid)
        rm_summary$p[tests] <- stats::pf(rm_summary$F[tests], rm_summary$Df[tests],
                                         rm_summary$Df[err_row], lower.tail = FALSE)
    }
    rm_summary
}

# Does each stratum ("Error: Subject:a:b") belong to this effect ("a × b")?
.je_rm_stratum_match <- function(stratum, effect) {
    key <- function(x) paste(sort(x), collapse = ":")
    target <- key(strsplit(effect, " × ", fixed = TRUE)[[1]])
    vapply(stratum, function(s)
        key(setdiff(strsplit(sub("^Error: ", "", s), ":", fixed = TRUE)[[1]], "Subject")) == target,
        logical(1), USE.NAMES = FALSE)
}

# ── Effect sizes for RM ANOVA ─────────────────────────────────────────────────

.je_rm_effect_sizes_tab <- function(rm_summary, options) {
    if (!isTRUE(options$effectSizeEstimates)) return(data.frame())
    non_resid <- rm_summary[!grepl("Residuals", rm_summary$Term, ignore.case = TRUE), , drop = FALSE]
    resid     <- rm_summary[grepl("Residuals",  rm_summary$Term, ignore.case = TRUE), , drop = FALSE]
    if (nrow(non_resid) == 0 || nrow(resid) == 0) return(data.frame())

    # Each effect is judged against the residual of its own error stratum
    err    <- match(non_resid$Stratum, resid$Stratum)
    ss_e   <- resid$`Sum Sq`[err]
    ms_e   <- resid$`Sum Sq`[err] / resid$Df[err]
    subj   <- which(resid$Stratum == "Error: Subject")[1]
    ss_s   <- resid$`Sum Sq`[subj]
    ms_s   <- ss_s / resid$Df[subj]
    within <- non_resid$Stratum != "Error: Subject"
    ss     <- non_resid$`Sum Sq`
    ss_total <- sum(rm_summary$`Sum Sq`, na.rm = TRUE)

    out <- data.frame(Term = non_resid$Term, Stratum = non_resid$Stratum, stringsAsFactors = FALSE)

    if (isTRUE(options$effectSizeEtaSquared))
        out$`eta squared` <- .je_num(ss / ss_total)

    if (isTRUE(options$effectSizePartialEtaSquared))
        out$`partial eta squared` <- .je_num(ss / (ss + ss_e))

    # Omega squared for repeated measures (Olejnik & Algina, 2003), as in effectsize
    num <- ss - non_resid$Df * ms_e
    if (isTRUE(options$effectSizeOmegaSquared))
        out$`omega squared` <- .je_num(pmax(0, num / (ss_total + ms_s)))

    if (isTRUE(options$effectSizePartialOmegaSquared))
        out$`partial omega squared` <- .je_num(pmax(0,
            num / (ss + ifelse(within, ss_e, 0) + ss_s + ms_s)))

    if (isTRUE(options$effectSizeGeneralEtaSquared))
        out$`generalized eta squared` <- .je_num(ss / (ss + sum(resid$`Sum Sq`)))

    out
}

# ── Descriptives ──────────────────────────────────────────────────────────────

.je_rm_descriptives_full <- function(long, between, options) {
    grp_vars <- c("Within", between)
    grp_vars <- grp_vars[grp_vars %in% names(long)]
    group    <- interaction(long[, grp_vars, drop = FALSE], drop = TRUE, sep = " × ")
    sp       <- split(long$Value, group)
    alpha    <- 1 - ((options$effectSizeCiLevel %||% 95) / 100)

    do.call(rbind, lapply(names(sp), function(g) {
        x  <- sp[[g]]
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

# ── Assumptions ───────────────────────────────────────────────────────────────

.je_rm_assumptions_full <- function(long, rm_fit, sphericity_list, options) {
    out <- character()

    if (!is.null(rm_fit$lm_fit)) out <- .je_normality(stats::residuals(rm_fit$lm_fit))

    if (isTRUE(options$homogeneityTests)) out <- .je_c(out, .je_rm_levene(rm_fit))

    # Sphericity — one block per effect
    corr <- if (isTRUE(options$sphericityCorrectionGreenhouseGeisser)) "greenhouseGeisser"
            else if (isTRUE(options$sphericityCorrectionHuynhFeldt)) "huynhFeldt"
            else "none"
    corr_label <- switch(corr, none = "None",
                         greenhouseGeisser = "Greenhouse-Geisser",
                         huynhFeldt = "Huynh-Feldt", "None")

    if (length(sphericity_list) > 0) {
        tested <- FALSE
        for (e in sphericity_list) {
            sph <- e$sphericity
            if (is.null(sph)) {
                out <- .je_c(out, paste0("<p>Sphericity (", .je_escape(e$effect),
                                     "): not applicable (≤ 2 levels).</p>"))
                next
            }
            tested <- TRUE
        }
        if (isTRUE(options$sphericityTests))
            out <- .je_c(out, .je_rm_sphericity_table(sphericity_list))
        if (tested)
            out <- .je_c(out, paste0("<p>Active correction: <strong>", corr_label, "</strong>.</p>"))
    } else {
        out <- .je_c(out, "<p>Sphericity not tested.</p>")
    }

    .je_c(out)
}

# Levene's test across the between-subject groups for each repeated measures
# cell. With covariates it uses the residuals after removing them, as in JASP.
.je_rm_levene <- function(rm_fit) {
    d  <- rm_fit$mlm_fit$model
    Y  <- as.matrix(stats::model.response(d))
    fs <- names(d)[vapply(d, function(x) is.factor(x) || is.character(x), logical(1))]
    if (length(fs) == 0) return(NULL)
    group <- interaction(d[fs], drop = TRUE)
    covs  <- d[setdiff(names(d), fs)[-1]]
    X     <- stats::model.matrix(~ group)
    if (length(covs)) X <- cbind(X, as.matrix(covs))
    rows <- lapply(colnames(Y), function(cell) {
        tab <- stats::anova(stats::lm(abs(stats::lm.fit(X, Y[, cell])$residuals) ~ group))
        data.frame(Cell = cell, F = .je_num(tab$`F value`[1]), df1 = tab$Df[1], df2 = tab$Df[2], p = .je_num(tab$`Pr(>F)`[1]))
    })
    .je_c("<h4>Homogeneity of Variances (Levene's)</h4>", .je_table(do.call(rbind, rows)))
}

.je_rm_sphericity_table <- function(sphericity_list) {
    rows <- lapply(sphericity_list, function(e) {
        s <- e$sphericity
        if (is.null(s)) return(NULL)
        data.frame(Effect = e$effect, W = .je_num(s$W), `chi-sq` = .je_num(s$chi_sq), df = .je_num(s$df),
                   p = .je_num(s$p), `GG-eps` = s$gg_eps, `HF-eps` = s$hf_eps, check.names = FALSE)
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows) == 0) return(NULL)
    .je_c("<h4>Mauchly's Test of Sphericity</h4>", .je_table(do.call(rbind, rows)))
}

# ── Model summary HTML ────────────────────────────────────────────────────────

.je_rm_model_html <- function(rm_summary, sphericity_list, options) {
    corr_summary <- .je_rm_apply_correction(rm_summary, sphericity_list, options)
    display <- data.frame(
        Term      = corr_summary$Term,
        Stratum   = corr_summary$Stratum,
        df        = .je_num(corr_summary$Df),
        `Sum Sq`  = .je_num(corr_summary$`Sum Sq`),
        `Mean Sq` = .je_num(corr_summary$`Mean Sq`),
        F         = .je_num(corr_summary$F),
        p         = .je_num(corr_summary$p),
        check.names = FALSE
    )

    if (isTRUE(options$vovkSellke)) {
        vs <- .je_vovk_sellke(corr_summary$p)
        display$`VS-MPR` <- .je_num(vs)
    }

    corr_label <- if (isTRUE(options$sphericityCorrectionGreenhouseGeisser))
        " (Greenhouse-Geisser corrected df)"
    else if (isTRUE(options$sphericityCorrectionHuynhFeldt))
        " (Huynh-Feldt corrected df)"
    else ""

    .je_c("<p>Repeated-measures ANOVA summary, Type ", attr(rm_summary, "ss_type"), " Sum of Squares", corr_label, ".</p>",
           .je_table(display))
}

# Marginal means from the multivariate fit. Cells run with the last factor
# fastest; mult.levs expects the first fastest, hence rev().
.je_rm_emmeans <- function(rm_fit, specs, by = NULL) {
    fl   <- rev(rm_fit$factor_list)
    levs <- stats::setNames(lapply(fl, function(f) f$levels), vapply(fl, function(f) f$name, character(1)))
    if (isTRUE(rm_fit$pooled)) return(.je_rm_emmeans_pooled(rm_fit, specs, by))
    .je_emmeans(rm_fit$mlm_fit, specs, by = by, mult.levs = levs)
}

# "Pool error term for follow-up tests": marginal means from the univariate
# model, so comparisons share the error term of their effect instead of each
# using only the cells compared. The model is refitted under safe names.
.je_rm_emmeans_pooled <- function(rm_fit, specs, by = NULL) {
    long <- rm_fit$long
    vars <- setdiff(names(long), c("Subject", "Value"))
    safe <- stats::setNames(paste0("jeVar", seq_along(vars), "x"), vars)
    names(long)[match(vars, names(long))] <- safe
    form <- stats::as.formula(do.call(substitute, list(rm_fit$formula, lapply(safe, as.name))))
    facs <- safe[vapply(long[safe], is.factor, logical(1))]
    fit  <- do.call(stats::aov, list(formula = form, data = long,
                                     contrasts = stats::setNames(rep(list("contr.sum"), length(facs)), facs)))
    emm  <- emmeans::emmeans(fit, specs = unname(safe[specs]), by = if (!is.null(by)) unname(safe[by]), data = long)
    .je_emm_restore(emm, function(x) if (is.null(x)) NULL else {
        hit <- match(x, safe)
        ifelse(is.na(hit), x, vars[hit])
    })
}

# ── Post hoc ──────────────────────────────────────────────────────────────────

.je_rm_posthoc <- function(long, rm_fit, between, cells, factor_list, rm_levels, options) {
    factor_names <- vapply(factor_list, function(f) f$name, character(1))
    rm_terms <- .je_rm_parse_model_terms(
        .je_rm_option(options, "postHocRmTerms", ""), factor_names, full_factorial = FALSE
    )
    between_terms <- .je_chr_vec(options$postHocTerms)
    between_terms <- between_terms[between_terms %in% between]
    if (length(rm_terms) == 0 && length(between_terms) == 0)
        return(NULL)
    chunks  <- character()
    has_emm <- requireNamespace("emmeans", quietly = TRUE) && !is.null(rm_fit$mlm_fit)

    # One table per ticked correction. Tukey and Scheffé assume independent
    # groups, so (as in JASP) they are used for between-subject factors only.
    ticked <- c(
        if (isTRUE(options$postHocCorrectionHolm))       "holm",
        if (isTRUE(options$postHocCorrectionBonferroni)) "bonferroni",
        if (isTRUE(options$postHocCorrectionTukey))      "tukey",
        if (isTRUE(options$postHocCorrectionScheffe))    "scheffe",
        if (isTRUE(options$postHocCorrectionFdr))        "fdr"
    )
    adj_between <- if (length(ticked)) ticked else "holm"
    adj_within  <- setdiff(adj_between, c("tukey", "scheffe"))
    if (length(rm_terms) > 0 && length(adj_within) < length(adj_between))
        chunks <- .je_c("<p>Tukey and Scheffé corrections are not appropriate for repeated measures comparisons",
                        if (length(adj_within) == 0) ", so Holm is used for those.</p>" else " and are not shown for those.</p>")
    if (length(adj_within) == 0) adj_within <- "holm"

    flag <- isTRUE(options$postHocSignificanceFlag)
    # A table for each correction in `adjs`
    blocks <- function(title, adjs, emm, ...) {
        for (adj in adjs) {
            out <- .je_rm_pw_table(emm, adj, options, ..., d_sd = .je_rm_d_sd(rm_fit))
            if (!is.null(out))
                chunks <<- .je_c(chunks, .je_c("<h4>", .je_escape(title), " (", .je_escape(.je_adjust_label(adj)), ")</h4>",
                                               if (flag) .je_sig_note, .je_table(out)))
        }
    }

    # ── Within-subject factor pairwise comparisons ────────────────────────────
    for (term in rm_terms) {
        term_label <- .je_rm_term_label(term)
        comps <- strsplit(term, ":", fixed = TRUE)[[1]]
        if (has_emm && length(comps) > 1 && isTRUE(options$postHocConditionalTable)) {
            # Conditional comparisons: one factor at each level of the others,
            # corrected within each of those families
            for (k in seq_along(comps)) {
                emm <- tryCatch(.je_rm_emmeans(rm_fit, comps[k], by = comps[-k]), error = function(e) NULL)
                blocks(paste0("Conditional comparisons - ", comps[k], " at each level of ",
                              paste(comps[-k], collapse = " × ")), adj_within, emm, by = comps[-k])
            }
        } else if (has_emm) {
            emm <- tryCatch(.je_rm_emmeans(rm_fit, comps), error = function(e) NULL)
            blocks(paste("Within-subject pairwise comparisons -", term_label), adj_within, emm)
        } else {
            group <- .je_rm_term_factor(long, term)
            if (is.null(group))
                next
            adj <- adj_within[1]
            pw <- tryCatch(
                stats::pairwise.t.test(long$Value, group, paired = TRUE, p.adjust.method = adj),
                error = function(e) NULL
            )
            if (!is.null(pw))
                chunks <- .je_c(chunks, .je_c(
                    "<h4>Paired pairwise t-tests - ", .je_escape(term_label),
                    " (", .je_escape(adj), ") - install emmeans for full output</h4>",
                    .je_pairwise(pw$p.value)
                ))
        }
    }

    # ── Between-subject factor pairwise comparisons ───────────────────────────
    if (length(between_terms) > 0 && has_emm) {
        for (f in between_terms) {
            emm <- tryCatch(.je_rm_emmeans(rm_fit, f), error = function(e) NULL)
            blocks(paste("Between-subjects:", f), adj_between, emm)
        }
    }

    # ── Interaction post hoc: Within at each level of Between ─────────────────
    if (length(between_terms) > 0 && has_emm && isTRUE(options$postHocConditionalTable)) {
        for (f in between_terms) {
            # Within-subject comparisons at each level of the between factor
            emm <- tryCatch(.je_rm_emmeans(rm_fit, factor_names, by = f), error = function(e) NULL)
            blocks(paste("Within-subject comparisons by", f), adj_within, emm, by = f)

            # Between-subject comparisons at each level of the within factors
            emm <- tryCatch(.je_rm_emmeans(rm_fit, f, by = factor_names), error = function(e) NULL)
            blocks(paste0("Between-subject comparisons (", f, ") by ", paste(factor_names, collapse = " × ")),
                   adj_between, emm, by = factor_names)
        }
    }

    if (length(chunks) == 0) return("<p>No post hoc output could be calculated.</p>")
    .je_c(chunks)
}

# Pairwise comparisons of an emmeans grid as a display table. `d_sd` is the SD
# for Cohen's d; `by` names the conditioning columns.
.je_rm_pw_table <- function(emm, adj, options, d_sd = NULL, by = NULL) {
    if (is.null(emm)) return(NULL)
    con <- tryCatch(emmeans::contrast(emm, method = "pairwise", adjust = adj), error = function(e) NULL)
    if (is.null(con)) return(NULL)
    pw <- .je_emm_df(con)
    out <- data.frame(
        Comparison = as.character(pw$contrast),
        Estimate   = .je_num(pw$estimate),
        SE         = .je_num(pw$SE),
        df         = .je_num(pw$df),
        t          = .je_num(pw$t.ratio),
        p          = .je_num(pw$p.value),
        check.names = FALSE
    )
    if (!is.null(by))
        out <- cbind(By = do.call(paste, c(lapply(pw[by], as.character), sep = " × ")), out)
    if (isTRUE(options$postHocCi)) {
        ci <- tryCatch(.je_emm_df(stats::confint(con, level = (options$postHocCiLevel %||% 95) / 100)),
                       error = function(e) NULL)
        if (!is.null(ci)) {
            out$`lower CI` <- .je_num(ci$lower.CL)
            out$`upper CI` <- .je_num(ci$upper.CL)
        }
    }
    if (isTRUE(options$postHocEffectSize) && !is.null(d_sd))
        out$`Cohen's d` <- .je_num(pw$estimate / d_sd)
    if (isTRUE(options$vovkSellke))
        out$`VS-MPR` <- .je_num(.je_vovk_sellke(pw$p.value))
    if (isTRUE(options$postHocSignificanceFlag))
        out$Sig. <- .je_sig_stars(pw$p.value)
    out
}

# The SD behind Cohen's d, as in JASP: the residual SDs of the repeated measures
# cells pooled, so d is on the scale of the scores rather than of the differences
.je_rm_d_sd <- function(rm_fit) sqrt(mean(stats::sigma(rm_fit$mlm_fit)^2))

# ── Marginal means ────────────────────────────────────────────────────────────

.je_rm_marginal_means <- function(long, rm_fit, between, factor_list, rm_levels, options) {
    factor_names <- vapply(factor_list, function(f) f$name, character(1))
    rm_terms <- .je_rm_parse_model_terms(
        .je_rm_option(options, "marginalMeanRmTerms", ""), factor_names, full_factorial = FALSE
    )
    between_terms <- .je_chr_vec(options$marginalMeanTerms)
    between_terms <- between_terms[between_terms %in% between]
    terms <- unique(c(rm_terms, between_terms))
    if (length(terms) == 0) return(NULL)

    chunks <- character()

    if (requireNamespace("emmeans", quietly = TRUE) && !is.null(rm_fit$mlm_fit)) {
        for (term in terms) {
        emm <- tryCatch(.je_rm_emmeans(rm_fit, strsplit(term, ":", fixed = TRUE)[[1]]), error = function(e) NULL)
        if (!is.null(emm)) {
            ci_level <- (options$effectSizeCiLevel %||% 95) / 100
            em_df    <- .je_emm_df(stats::confint(emm, level = ci_level,
                                      adjust = .je_adjust_method(options$marginalMeanCiCorrection)))
            level_col <- intersect(strsplit(term, ":", fixed = TRUE)[[1]], names(em_df))
            level_text <- if (length(level_col)) {
                apply(em_df[, level_col, drop = FALSE], 1, paste, collapse = " × ")
            } else seq_len(nrow(em_df))
            out <- data.frame(
                Level = as.character(level_text),
                EMM   = .je_num(em_df$emmean),
                SE    = .je_num(em_df$SE),
                df    = .je_num(em_df$df),
                Lower = .je_num(em_df$lower.CL),
                Upper = .je_num(em_df$upper.CL),
                check.names = FALSE
            )
            adj_ci <- .je_adjust_method(options$marginalMeanCiCorrection)
            html <- .je_c("<h4>Estimated Marginal Means &mdash; ", .je_escape(.je_rm_term_label(term)), "</h4>",
                           if (!identical(adj_ci, "none"))
                               paste0("<p>Confidence intervals are adjusted (", .je_escape(.je_adjust_label(adj_ci)), ").</p>"),
                           .je_table(out))

            if (length(strsplit(term, ":", fixed = TRUE)[[1]]) == 1) {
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
                    html <- .je_c(html, "<h4>Pairwise Comparisons &mdash; ", .je_escape(.je_rm_term_label(term)), "</h4>",
                                   .je_adjust_note(adj),
                                   .je_table(pw_out))
                }
            }
            if (isTRUE(options$marginalMeanComparedToZero)) {
                cz <- .je_emm_df(emmeans::test(emm, null = 0, adjust = "none"))
                html <- .je_c(html, "<h4>Comparisons to zero</h4>", .je_table(data.frame(
                    Level = as.character(level_text), Estimate = .je_num(cz$emmean),
                    SE = .je_num(cz$SE), df = .je_num(cz$df), t = .je_num(cz$t.ratio),
                    p = .je_num(cz$p.value), check.names = FALSE
                )))
            }
            chunks <- .je_c(chunks, html)
        }
        }
        if (length(chunks))
            return(.je_c(chunks))
    }

    # Fallback: observed means per within-level
    desc <- .je_rm_descriptives_full(long, character(), options)
    .je_c("<p><em>Estimated marginal means could not be calculated; these are observed cell means, not adjusted for covariates.</em></p>",
           .je_table(desc))
}

# ── Simple effects ────────────────────────────────────────────────────────────

# Simple main effects: the effect of one factor at each level (combination) of
# one or two moderators. Factors are typed by name and may be repeated measures
# or between-subject factors. Each test is a separate one-way analysis of the
# subjects' means at that moderator level; within-subject effects use the
# subject x effect error term. With "Pool error terms" and between-subject
# moderators, the error term comes from all subjects instead.
.je_rm_simple_effects <- function(long, factor_names, between, options, covs = character()) {
    available <- c(factor_names, between)
    pick <- function(name) {
        v <- trimws(as.character(.je_rm_option(options, name, "")))
        if (!nzchar(v)) return(NULL)
        hit <- available[tolower(available) == tolower(v)]
        if (length(hit)) hit[[1]] else structure(v, unknown = TRUE)
    }
    simple <- pick("simpleMainEffectFactor")
    if (is.null(simple)) return(NULL)
    mods <- list(pick("simpleMainEffectModeratorFactorOne"), pick("simpleMainEffectModeratorFactorTwo"))
    mods <- Filter(Negate(is.null), mods)

    unknown <- Filter(function(x) isTRUE(attr(x, "unknown")), c(list(simple), mods))
    if (length(unknown))
        return(paste0("<p>", .je_escape(paste0("'", unlist(unknown), "'", collapse = ", ")),
                      if (length(unknown) == 1) " is not a factor" else " are not factors",
                      " in this analysis. Available factors: ",
                      .je_escape(paste(available, collapse = ", ")), ".</p>"))
    mods <- unique(as.character(unlist(mods)))
    if (length(mods) == 0)
        return("<p>Simple main effects need a moderator factor.</p>")
    if (simple %in% mods)
        return("<p>The simple effect factor cannot also be a moderator.</p>")

    within <- simple %in% factor_names
    pooled <- isTRUE(options$simpleMainEffectErrorTermPooled)
    notes  <- character()
    if (pooled && any(mods %in% factor_names)) {
        pooled <- FALSE
        notes  <- "<p>Error terms are pooled only across between-subject moderators; separate error terms are used here.</p>"
    }

    # Subjects' means at each level of the simple factor and the moderators,
    # averaged over any other repeated measures factors
    keep <- unique(c("Subject", simple, mods, between))
    agg  <- stats::aggregate(long$Value, long[, setdiff(keep, between), drop = FALSE], mean)
    names(agg)[ncol(agg)] <- "Value"
    for (b in unique(c(intersect(between, keep), covs)))
        agg[[b]] <- long[[b]][match(agg$Subject, long$Subject)]

    one_way <- function(d, terms = simple) {
        if (length(covs)) {
            # Keep subject-level covariates when averaging over other RM cells.
            scores <- stats::aggregate(d$Value, d[, c("Subject", terms), drop = FALSE], mean)
            names(scores)[ncol(scores)] <- "Value"
            for (v in covs) scores[[v]] <- d[[v]][match(scores$Subject, d$Subject)]
            scores <- droplevels(scores)
            if (within) {
                # A multivariate response preserves pairing and adjusts both
                # the between- and within-subject tests for the covariates.
                levs <- levels(scores[[simple]])
                cells <- paste0("jeSimpleCell", seq_along(levs), "_")
                subject_vars <- c("Subject", setdiff(terms, simple), covs)
                wide <- scores[!duplicated(scores$Subject), subject_vars, drop = FALSE]
                for (i in seq_along(levs)) {
                    cell <- scores[scores[[simple]] == levs[i], , drop = FALSE]
                    wide[[cells[i]]] <- cell$Value[match(wide$Subject, cell$Subject)]
                }
                btw <- setdiff(terms, simple)
                fit <- .je_rm_fit_multi(wide, cells, list(list(name = simple, levels = levs)),
                    btw, covs, simple, c(.je_rm_full_factorial_terms(btw), covs), options)
                if (!is.null(fit$error)) stop(fit$error, call. = FALSE)
                tab <- .je_rm_anova_summary(fit, btw, .je_ss_type(options))
                effect <- tab[tab$Term == simple, , drop = FALSE]
                resid <- tab[tab$Term == "Residuals" & tab$Stratum == effect$Stratum[1], , drop = FALSE]
                return(list(ss = effect$`Sum Sq`, df = effect$Df,
                            ss_e = resid$`Sum Sq`, df_e = resid$Df))
            }
            rhs <- c(.je_rm_full_factorial_terms(.je_bq(terms)), .je_bq(covs))
            form <- stats::as.formula(paste("Value ~", paste(rhs, collapse = " + ")))
            fit <- .je_fit_and_anova(form, scores, terms, NULL, .je_ss_type(options))
            if (inherits(fit$fit, "error")) stop(fit$fit)
            tab <- fit$aov_tab
            return(list(ss = tab$`Sum Sq`[tab$Term == simple], df = tab$Df[tab$Term == simple],
                        ss_e = tab$`Sum Sq`[tab$Term == "Residuals"], df_e = tab$Df[tab$Term == "Residuals"]))
        }
        if (within) {
            d <- stats::aggregate(d$Value, d[, c("Subject", terms), drop = FALSE], mean)
            names(d)[ncol(d)] <- "Value"
            d <- droplevels(d)
            form <- stats::as.formula(paste("Value ~", paste(.je_bq(terms), collapse = " * "),
                                            "+ Error(Subject/", .je_bq(simple), ")"))
            tab <- summary(stats::aov(form, data = d))
            tab <- tab[[which(endsWith(gsub("`", "", names(tab)), paste0(":", simple)))[1]]][[1]]
        } else {
            d <- stats::aggregate(d$Value, d[, c("Subject", terms), drop = FALSE], mean)
            names(d)[ncol(d)] <- "Value"
            d <- droplevels(d)
            tab <- stats::anova(stats::lm(stats::as.formula(paste("Value ~", paste(.je_bq(terms), collapse = " * "))), d))
        }
        rn <- gsub("`", "", trimws(rownames(tab)))
        list(ss = tab[rn == simple, "Sum Sq"], df = tab[rn == simple, "Df"],
             ss_e = tab[rn == "Residuals", "Sum Sq"], df_e = tab[rn == "Residuals", "Df"])
    }

    err <- if (pooled) tryCatch(one_way(agg, c(simple, mods)), error = function(e) NULL)
    levels_grid <- expand.grid(lapply(stats::setNames(mods, mods), function(m) levels(droplevels(as.factor(agg[[m]])))),
                               KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    rows <- lapply(seq_len(nrow(levels_grid)), function(i) {
        sel <- Reduce(`&`, lapply(mods, function(m) as.character(agg[[m]]) == levels_grid[i, m]))
        res <- tryCatch(one_way(agg[sel, , drop = FALSE]), error = function(e) NULL)
        out <- levels_grid[i, , drop = FALSE]
        if (is.null(res) || length(res$ss) != 1) {
            out[c("Sum Sq", "df", "Mean Sq", "F", "p")] <- NA_real_
            return(out)
        }
        if (!is.null(err)) { res$ss_e <- err$ss_e; res$df_e <- err$df_e }
        ms <- res$ss / res$df
        f  <- ms / (res$ss_e / res$df_e)
        out$`Sum Sq` <- res$ss
        out$df       <- res$df
        out$`Mean Sq` <- ms
        out$F        <- f
        out$p        <- stats::pf(f, res$df, res$df_e, lower.tail = FALSE)
        out
    })
    tab <- do.call(rbind, rows)
    names(tab)[seq_along(mods)] <- paste("Level of", mods)
    for (nm in c("Sum Sq", "df", "Mean Sq", "F", "p")) tab[[nm]] <- .je_num(tab[[nm]])

    .je_c("<h4>Simple Main Effects - ", .je_escape(simple), "</h4>",
          paste0("<p>", if (within) "Repeated measures" else "Between-subjects", " factor ", .je_escape(simple),
                 if (pooled) ", pooled error term" else "", ".</p>"),
          if (length(covs)) paste0("<p>Adjusted for ", .je_escape(paste(covs, collapse = ", ")), ".</p>"),
          notes, .je_table(tab))
}

# ── Nonparametric ─────────────────────────────────────────────────────────────

.je_rm_nonparametric <- function(wide, cells, factor_list, options) {
    if (!isTRUE(options$friedman)) return(NULL)
    mat <- as.matrix(wide[, cells, drop = FALSE])
    one <- length(factor_list) == 1
    lab <- if (one) factor_list[[1]]$levels else cells
    ft  <- tryCatch(stats::friedman.test(mat), error = function(e) NULL)
    if (is.null(ft)) return("<p>Friedman test could not be run.</p>")
    n <- nrow(mat); k <- ncol(mat)
    chi <- unname(ft$statistic)
    html <- .je_c("<h4>Friedman Test</h4>",
        if (!one) "<p>The Friedman test takes one factor, so all the cells are compared as one set of conditions.</p>",
        .je_table(data.frame(
            Factor = if (one) factor_list[[1]]$name else "All cells", `χ²` = chi, df = unname(ft$parameter),
            p = ft$p.value, `Kendall's W` = chi / (n * (k - 1)), check.names = FALSE)))
    if (!isTRUE(options$conoverTest)) return(html)

    # Conover's comparisons of the rank sums (Conover, 1999), with t from the
    # ranks left unexplained by the Friedman test
    ranks <- t(apply(mat, 1, rank))
    R     <- colSums(ranks)
    df    <- (n - 1) * (k - 1)
    se    <- sqrt(2 * (n * sum(ranks^2) - sum(R^2)) / df)
    pairs <- utils::combn(k, 2)
    tv    <- (R[pairs[1, ]] - R[pairs[2, ]]) / se
    p     <- 2 * stats::pt(abs(tv), df, lower.tail = FALSE)
    rb <- apply(pairs, 2, function(i) {
        d <- mat[, i[1]] - mat[, i[2]]; d <- d[d != 0]
        if (length(d) == 0) NA_real_ else sum(rank(abs(d)) * sign(d)) / sum(seq_along(d))
    })
    .je_c(html, "<h4>Conover's Post Hoc Comparisons</h4>",
          "<p>The rank-biserial correlation comes from the signed ranks of each pair.</p>",
          .je_table(data.frame(
              Comparison = paste(lab[pairs[1, ]], "-", lab[pairs[2, ]]), t = tv, df = df, `rank-biserial r` = rb, p = p,
              `p (Bonferroni)` = stats::p.adjust(p, "bonferroni"), `p (Holm)` = stats::p.adjust(p, "holm"),
              check.names = FALSE)))
}

# ── APA text ──────────────────────────────────────────────────────────────────

# Every effect in the model, each tested against the error term of its own
# stratum, with partial eta squared. Within-subject df carry the chosen
# sphericity correction (rm_summary is already corrected).
.je_rm_apa <- function(rm_summary, factor_list, sphericity_list, options = list()) {
    design_str <- paste(vapply(factor_list, function(f)
        paste0(f$name, " (", length(f$levels), " levels)"), character(1)), collapse = " × ")
    is_resid <- grepl("Residuals", rm_summary$Term, ignore.case = TRUE)
    rows <- rm_summary[!is_resid & !is.na(rm_summary$F), , drop = FALSE]
    if (nrow(rows) == 0)
        return("<p>No APA repeated-measures text available.</p>")
    resid <- rm_summary[is_resid, , drop = FALSE]

    correction <- if (isTRUE(options$sphericityCorrectionGreenhouseGeisser)) "Greenhouse-Geisser"
                  else if (isTRUE(options$sphericityCorrectionHuynhFeldt)) "Huynh-Feldt" else ""

    sph_text <- vapply(sphericity_list, function(e) {
        sph <- e$sphericity
        if (is.null(sph) || is.na(sph$p)) return("")
        paste0(.je_escape(e$effect), ": <em>W</em> = ", .je_fmt(sph$W), ", <em>p</em> ", .je_p_stat(sph$p),
               if (sph$p < .05) " (violated)" else "")
    }, character(1))
    sph_text <- sph_text[nzchar(sph_text)]

    effects <- vapply(seq_len(nrow(rows)), function(i) {
        r   <- rows[i, ]
        err <- resid[resid$Stratum == r$Stratum, , drop = FALSE]
        parts <- strsplit(r$Term, ":", fixed = TRUE)[[1]]
        label <- if (length(parts) > 1) paste0("The ", paste(parts, collapse = " × "), " interaction")
                 else paste0("The main effect of ", parts)
        if (nrow(err) == 0)
            return(paste0(.je_escape(label), ": <em>F</em> = ", .je_fmt(r$F), ", <em>p</em> ", .je_p_stat(r$p), "."))
        peta <- r$`Sum Sq` / (r$`Sum Sq` + err$`Sum Sq`[1])
        paste0(.je_escape(label), " was ", if (!is.na(r$p) && r$p < .05) "significant" else "not significant",
               ", <em>F</em>(", .je_fmt_df(r$Df), ", ", .je_fmt_df(err$Df[1]), ") = ", .je_fmt(r$F),
               ", <em>p</em> ", .je_p_stat(r$p), ", partial η² = ", .je_fmt(peta), ".")
    }, character(1))

    paste0(
        "<p>A ", if (length(factor_list) == 1) "one-factor" else paste0(length(factor_list), "-factor"),
        " repeated-measures ANOVA (Type ", attr(rm_summary, "ss_type") %||% "III", " SS) was conducted: ",
        .je_escape(design_str), ".",
        if (length(sph_text)) paste0(" Mauchly's test of sphericity: ", paste(sph_text, collapse = "; "), ".") else "",
        if (nzchar(correction)) paste0(" Within-subject degrees of freedom are ", correction, " corrected.") else "",
        "</p><p>", paste(effects, collapse = " "), "</p>"
    )
}

# ── HTML helpers specific to RM ───────────────────────────────────────────────

.je_rm_design_html <- function(cells, factor_list, between, covs,
                               within_model_terms = character(),
                               between_model_terms = character()) {
    factor_names <- vapply(factor_list, function(f) f$name, character(1))
    factor_detail <- paste(vapply(factor_list, function(f)
        paste0(f$name, " (", paste(f$levels, collapse = ", "), ")"),
        character(1)), collapse = "; ")
    n_factors_str <- if (length(factor_list) == 1) "1 within-subject factor" else
        paste0(length(factor_list), " within-subject factors")
    paste0(
        "<p>Design: ", .je_escape(n_factors_str), " — ", .je_escape(factor_detail), "</p>",
        "<p>Cells assigned (", length(cells), "): ",
        .je_escape(paste(cells, collapse = ", ")), "</p>",
        "<p>Between-subject factors: ",
        .je_escape(if (length(between) == 0) "none" else paste(between, collapse = ", ")), "</p>",
        "<p>Covariates: ",
        .je_escape(if (length(covs) == 0) "none" else paste(covs, collapse = ", ")), "</p>",
        "<p>Within model terms: <code>",
        .je_escape(if (length(within_model_terms) == 0) "none" else paste(within_model_terms, collapse = ", ")),
        "</code></p>",
        "<p>Between model terms: <code>",
        .je_escape(if (length(between_model_terms) == 0) "none" else paste(between_model_terms, collapse = ", ")),
        "</code></p>"
    )
}

.je_rm_order_status <- function(options) {
    syntax <- .je_rm_option(options, "orderRestrictedSyntax",
                            .je_rm_option(options, "restrictedSyntax", ""))
    has_syntax <- isTRUE(nzchar(trimws(as.character(syntax %||% ""))))
    if (!isTRUE(.je_rm_option(options, "orderRestricted", FALSE)) &&
        !isTRUE(.je_rm_option(options, "modelComparison", FALSE)) &&
        !isTRUE(.je_rm_option(options, "informedHypothesisTests", FALSE)) &&
        !has_syntax)
        return("<p>Bayesian/order-restricted hypothesis testing is disabled.</p>")
    paste0("<p><strong>Syntax captured:</strong></p><pre>",
           .je_escape(syntax),
           "</pre>")
}

.je_rm_saved_columns_html <- function(options) {
    requested <- c(
        if (isTRUE(options$residsOV) && identical(as.character(options$residualsSavedToDataType %||% "raw"), "raw"))      "mean raw residuals",
        if (isTRUE(options$residsOV) && identical(as.character(options$residualsSavedToDataType), "student"))   "mean studentized residuals",
        if (isTRUE(options$residsOV) && identical(as.character(options$residualsSavedToDataType), "standard"))  "mean standardized residuals",
        if (isTRUE(options$predictOV))                                             "mean predicted values"
    )
    if (length(requested) == 0) return(NULL)
    paste0("<p>Output columns (subject-level means): ",
           .je_escape(paste(requested, collapse = ", ")), ".</p>")
}

.je_rm_teaching_html <- function(options) {
    paste0(
        "<p>Repeated-measures ANOVA partitions variance into within-subject and between-subject components. ",
        "The within-subject F-test has higher power than a between-subjects design because stable ",
        "individual differences are removed from the error term.</p>",
        "<p>When sphericity is violated, the F-test is positively biased. ",
        "The Greenhouse-Geisser or Huynh-Feldt correction adjusts the degrees of freedom to compensate.</p>"
    )
}

.je_rm_repro_html <- function(cells, factor_list, between, covs,
                              within_model_terms = character(),
                              between_model_terms = character()) {
    factor_str <- paste(vapply(factor_list, function(f)
        paste0(f$name, ": ", paste(f$levels, collapse = ", ")), character(1)), collapse = "; ")
    paste0(
        "<p>Cells assigned: <code>", .je_escape(paste(cells, collapse = ", ")), "</code></p>",
        "<p>Within-subject factor(s): <code>", .je_escape(factor_str), "</code></p>",
        "<p>Between factors: <code>",
        .je_escape(if (length(between) == 0) "none" else paste(between, collapse = ", ")),
        "</code></p>",
        "<p>Within model terms: <code>",
        .je_escape(if (length(within_model_terms) == 0) "none" else paste(within_model_terms, collapse = ", ")),
        "</code></p>",
        "<p>Between model terms: <code>",
        .je_escape(if (length(between_model_terms) == 0) "none" else paste(between_model_terms, collapse = ", ")),
        "</code></p>"
    )
}

.je_rm_set_pending_outputs <- function(self, reason) {
    self$results$design$setVisible(FALSE)
    .je_set_pending_outputs(self, reason)
}
