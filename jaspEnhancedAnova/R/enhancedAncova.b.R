#' @importFrom jmvcore .
enhancedAncovaClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedAncovaClass",
    inherit = enhancedAncovaBase,
    private = list(
        .plotState = NULL,
        .run = function() {
            self$results$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspAnova"))

            dep     <- .je_chr(self$options$dependent)
            factors <- .je_chr_vec(self$options$fixedFactors)
            random  <- .je_chr_vec(self$options$randomFactors)
            covs    <- .je_chr_vec(self$options$covariates)
            weights <- .je_chr(self$options$wlsWeights)

            if (is.null(dep) || dep == "" || (length(factors) == 0 && length(covs) == 0 && length(random) == 0)) {
                self$results$status$setContent(
                    "<p>Select a dependent variable and at least one fixed factor, random factor, or covariate to run ANCOVA.</p>"
                )
                .je_set_pending_outputs(self, "Waiting for required variables.")
                return()
            }

            vars <- unique(c(dep, factors, random, covs, weights))
            vars <- vars[nzchar(vars)]
            dat  <- .je_numeric_columns(self$data[, vars, drop = FALSE], c(dep, covs, weights))
            dat  <- dat[stats::complete.cases(dat), , drop = FALSE]
            row_nums <- as.integer(rownames(dat))
            if (anyNA(row_nums)) row_nums <- seq_len(nrow(dat))

            if (nrow(dat) < 3) {
                self$results$status$setContent("<p>Not enough complete cases to run ANCOVA (need at least 3).</p>")
                .je_set_pending_outputs(self, "Insufficient complete cases.")
                return()
            }

            all_factors <- unique(c(factors, random))
            for (f in all_factors) dat[[f]] <- droplevels(as.factor(dat[[f]]))

            rhs_terms <- .je_model_terms_from_options(self$options$modelTerms, all_factors, covs)
            formula <- stats::as.formula(paste(.je_bq(dep), "~", paste(rhs_terms, collapse = " + ")))

            fitted <- .je_fit_and_anova(formula, dat, all_factors, weights, .je_ss_type(self$options))
            if (inherits(fitted$fit, "error")) {
                self$results$status$setContent(paste0(
                    "<p>The ANCOVA model could not be fitted: ", .je_escape(fitted$fit$message), "</p>"
                ))
                .je_set_pending_outputs(self, "Model fit failed.")
                return()
            }

            fit      <- fitted$fit
            aov_tab  <- fitted$aov_tab
            ss_type  <- fitted$ss_type
            n        <- nrow(dat)

            effect_tab  <- .je_effect_sizes(aov_tab, n, self$options)
            assumptions <- .je_try("Assumption checks", .je_ancova_assumptions(dat, dep, all_factors, covs, fit, self$options))
            posthoc     <- .je_try("Post hoc tests", .je_posthoc(dat, dep, all_factors, fit, self$options))
            kruskal     <- .je_try("Nonparametric tests",
                if (length(.je_chr_vec(self$options$kruskalWallisFactors)) > 0) .je_kruskal(dat, dep, all_factors, self$options))
            marginal    <- .je_try("Marginal means", .je_marginal_means(dat, dep, all_factors, covs, fit, self$options))
            simple      <- .je_try("Simple main effects", .je_simple_effects(dat, dep, all_factors, fit, self$options))
            contrast    <- .je_try("Contrasts", .je_contrasts(dat, dep, all_factors, fit, self$options))
            bootstrap   <- .je_try("Bootstrap intervals", .je_bootstrap_effects(dat, dep, all_factors, formula, self$options, weights))
            apa         <- .je_apa(aov_tab, effect_tab, dep, all_factors, covs, ss_type)

            .je_status(self,
                if (length(random) > 0)
                    .je_random_note,
                .je_ss_note(.je_ss_type(self$options), ss_type),
                .je_missing_html(c(car = "Type II and III sums of squares",
                                   emmeans = "post hoc tests and marginal means")))

            .je_fill(self$results$modelSummary,
                .je_model_html(aov_tab, formula, n, weights, ss_type,
                               .je_homogeneity_corrections(dat, dep, all_factors, covs, weights, self$options),
                               self$options)
            )
            .je_fill(self$results$descriptivesSection, .je_try("Descriptive statistics",
                if (isTRUE(self$options$descriptives)) .je_table(.je_descriptives(dat, dep, all_factors, self$options))))
            .je_fill(self$results$effectSizesSection,
                     .je_c(if (isTRUE(self$options$effectSizeEstimates)) .je_table(effect_tab), bootstrap))
            .je_fill(self$results$assumptionsSection, assumptions)
            .je_fill(self$results$contrasts, contrast)
            .je_fill(self$results$orderRestrictions,
                .je_try("Hypothesis tests", .je_order_restricted_full(dat, dep, all_factors, covs, self$options))
            )
            .je_fill(self$results$postHocSection, posthoc)
            .je_fill(self$results$marginalMeansSection, marginal)
            .je_fill(self$results$simpleEffectsSection, simple)
            .je_fill(self$results$nonparametric, kruskal)
            .je_setup_plots(self$results, dat, dep, all_factors, self$options)
            .je_fill(self$results$savedColumns, .je_saved_columns_html(self$options))
            .je_fill(self$results$apa, apa)
            self$results$teaching$setContent(.je_teaching_html())
            .je_fill(self$results$publication, .je_publication_html(self$options))
            self$results$reproducibility$setContent(.je_repro_html(formula, self$options))

            private$.plotState <- list(data = dat, dep = dep, factors = all_factors, fit = fit)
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

# Typed model terms, or by default (as in JASP) every factor interaction plus
# the covariates as main effects
.je_model_terms_from_options <- function(model_terms, factors, covariates) {
    vars <- unique(c(factors, covariates))
    default <- c(.je_rm_full_factorial_terms(.je_bq(factors)), .je_bq(setdiff(covariates, factors)))
    raw <- .je_chr(model_terms)
    if (is.null(raw) || !nzchar(trimws(raw)))
        return(default)

    terms <- unlist(strsplit(raw, "[,;\n\r]+"))
    terms <- trimws(terms)
    terms <- terms[nzchar(terms)]
    if (length(terms) == 0) default else
        unique(vapply(terms, .je_quote_term_text, character(1), vars = vars, USE.NAMES = FALSE))
}

.je_ancova_assumptions <- function(dat, dep, factors, covariates, fit, options) {
    out <- .je_assumptions(dat, dep, factors, fit, options, use_residuals = length(covariates) > 0)

    if (length(factors) > 0 && length(covariates) > 0) {
        chunks <- character()
        for (cov in covariates) {
            form <- .je_formula(cov, factors)
            tab <- tryCatch(as.data.frame(stats::anova(stats::lm(form, data = dat))), error = function(e) NULL)
            if (is.null(tab)) next
            tab$Term <- .je_unquote(rownames(tab))
            rownames(tab) <- NULL
            int <- tab[tab$Term != "Residuals", , drop = FALSE]
            if (nrow(int) == 0) next
            res <- data.frame(
                Covariate = cov,
                Term = int$Term,
                df = int$Df,
                F = .je_num(int$`F value`),
                p = .je_num(int$`Pr(>F)`),
                check.names = FALSE
            )
            chunks <- .je_c(chunks, .je_c("<h4>Factor-covariate independence: ", .je_escape(cov), "</h4>", .je_table(res)))
        }
        if (length(chunks) > 0)
            out <- .je_c(out, .je_c(chunks))
    }

    out
}
