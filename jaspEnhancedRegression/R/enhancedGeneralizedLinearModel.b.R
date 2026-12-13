#' @importFrom jmvcore .
enhancedGeneralizedLinearModelClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedGeneralizedLinearModelClass",
    inherit = enhancedGeneralizedLinearModelBase,
    private = list(
        .run = function() {
            o <- self$options
            r <- self$results
            r$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspRegression"))
            wait <- function(msg) .jr_pending(self, msg, "coefs", .je_blank_row("Term", c("Estimate", "SE", "t", "p")))

            dep     <- .je_chr(o$dependent) %||% ""
            factors <- setdiff(.je_chr_vec(o$factors), dep)
            covs    <- setdiff(.je_chr_vec(o$covariates), c(dep, factors))
            preds   <- c(covs, factors)
            fam     <- as.character(o$family)
            off     <- .je_chr(o$offset)
            trials  <- if (fam == "binomial") .je_chr(o$trials)
            if (!nzchar(dep) || length(preds) == 0)
                return(wait("Select a dependent variable and at least one covariate or factor."))

            bern <- fam == "binomial" && is.null(trials)
            prep <- .jr_prepare(self$data, c(if (!bern) dep, covs, off, trials), factors, as_is = if (bern) dep else character())
            prep <- tryCatch(.jr_prepare_model(prep, dep,
                gsub("|", ",", .je_chr(o$modelTerms) %||% "", fixed = TRUE), preds), error = identity)
            if (inherits(prep, "error")) return(wait(.jr_fit_error(prep)))
            dat  <- prep$dat; map <- prep$map; y <- map[[dep]]
            bad  <- .jr_data_problem(prep, c(if (!bern) dep, covs), factors, 5)
            if (!is.null(bad)) return(wait(bad))
            out <- NULL; w <- NULL
            if (bern) {
                out <- .jr_binary(dat[[y]], NULL, dep)
                if (!is.null(out$problem)) return(wait(sub("^Logistic regression", "The binomial family without a trials variable", out$problem)))
                dat[[y]] <- out$y
            } else if (fam == "binomial") {
                w <- dat[[map[[trials]]]]
                if (any(w < 1 | w != round(w) | dat[[y]] < 0 | dat[[y]] > w | dat[[y]] != round(dat[[y]])))
                    return(wait("With a trials variable, the dependent variable must be a count of successes between 0 and the number of trials."))
                dat[[y]] <- dat[[y]] / w
            } else {
                bad <- .jr_family_problem(fam, dat[[y]], dep)
                if (!is.null(bad)) return(wait(bad))
            }
            off_x <- if (!is.null(off)) dat[[map[[off]]]]

            level <- .jr_level(o)
            fit <- tryCatch({
                family <- .jr_family(fam, as.character(o$link))
                terms  <- unlist(prep$blocks)
                refit  <- function(t) .jr_glm(.jr_rhs(y, t), dat, family, w, off_x)
                refit(terms)
            }, error = identity)
            if (inherits(fit, "error")) return(wait(.jr_fit_error(fit)))
            if (fit$df.residual < 1) return(wait("There are too many predictors for the number of complete cases."))

            link <- fit$family$link
            .je_status(self, .jr_dropped_note(prep), .jr_glm_warnings(fit))
            .je_fill(r$modelSummary, if (isTRUE(o$modelFit)) .je_try("Model summary", .jr_glm_summary(fit, refit(character()), fam, link, dep, out)))
            disp <- sum(stats::residuals(fit, "pearson")^2) / fit$df.residual
            .je_fill(r$fitSection, if (isTRUE(o$goodnessOfFit)) .je_try("Goodness of fit", .jr_glm_fit_tests(fit, disp, fam, bern)))
            .je_fill(r$omnibusSection, if (isTRUE(o$omnibus)) .je_try("Tests of model terms", .jr_glm_omnibus(fit, refit, map)))
            .je_fill(r$coefs, if (isTRUE(o$coefficients)) .je_try("Coefficients", .jr_glm_coefs(fit, dat, map, factors, o, level)))
            .je_fill(r$descriptivesSection, if (isTRUE(o$descriptives)) .je_try("Descriptive statistics", {
                d <- dat
                if (bern) d[[y]] <- factor(out$y, 0:1, c(out$other, out$event)) else if (!is.null(w)) d[[y]] <- d[[y]] * w
                .jr_descriptives(d, map, c(if (!bern) dep, covs), c(if (bern) dep, factors))
            }))
            .je_fill(r$emmSection, if (isTRUE(o$emm)) .je_try("Estimated marginal means", .jr_emm(fit, dat, map, factors, level)))
            .je_fill(r$assumptions, if (isTRUE(o$casewise))
                .je_try("Casewise diagnostics", .jr_casewise(fit, prep$rows, fit$y, o$casewiseCutoff, dep)))

            res <- list(std = unname(suppressWarnings(stats::rstandard(fit))), fitted = unname(stats::fitted(fit)), label = "Standardised deviance residuals", xlab = paste("Predicted", dep))
            ok <- is.finite(res$std); res$std <- res$std[ok]; res$fitted <- res$fitted[ok]
            .jr_plot(r$residualPlot, o$diagnostics, res)
            .jr_plot(r$qqPlot, o$diagnostics, res)
            .jr_plot(r$effectPlot, o$effectPlot, {
                if (!is.null(off)) stop("not drawn with an offset")
                .jr_effect_state(fit, dat, map, covs, level, fit$family$linkinv, if (bern) paste0("P(", dep, " = ", out$event, ")") else paste("Predicted", dep))
            })
            .je_fill(r$apa, if (isTRUE(o$apaReport)) .je_try("APA text", .jr_glm_apa(fit, refit(character()), dat, map, dep, fam, level, out)))
            f <- .jr_formula_text(stats::formula(fit), map)
            lhs <- if (bern) paste0("I(", .je_bq(dep), " == ", deparse(out$event), ")") else if (!is.null(w)) paste0(.je_bq(dep), " / ", .je_bq(trials)) else .je_bq(dep)
            f <- paste0(lhs, substring(f, nchar(.je_bq(dep)) + 1))
            extra <- paste0(if (!is.null(w)) paste0(", weights = ", .je_bq(trials)), if (!is.null(off)) paste0(", offset = ", .je_bq(off)))
            r$reproducibility$setContent(.jr_repro_html(c(if (fam == "negbin") paste0("fit <- MASS::glm.nb(", f, extra, ", link = \"", link, "\", data = data)") else
                paste0("fit <- glm(", f, ", family = ", c(gaussian = "gaussian", binomial = "binomial", poisson = "poisson", gamma = "Gamma", inverseGaussian = "inverse.gaussian")[[fam]],
                       "(link = \"", link, "\")", extra, ", data = data)"), "summary(fit)")))
            .jr_save(self, prep$rows, list(residsOV = function() stats::residuals(fit, "deviance"), predictOV = function() stats::fitted(fit)))
        },
        .residualPlot = function(image, ggtheme, theme, ...) .jr_render(image, .jr_resid_fitted, ggtheme, theme),
        .qqPlot       = function(image, ggtheme, theme, ...) .jr_render(image, .jr_qq, ggtheme, theme),
        .effectPlot   = function(image, ggtheme, theme, ...) .jr_render(image, .jr_effect_plot, ggtheme, theme)
    )
)

.jr_family_names <- c(gaussian = "Gaussian", binomial = "Binomial", poisson = "Poisson", negbin = "Negative binomial",
                      gamma = "Gamma", inverseGaussian = "Inverse Gaussian")

.jr_links <- list(gaussian = c("identity", "log", "inverse"), binomial = c("logit", "probit", "cloglog", "log"),
                  poisson = c("log", "identity", "sqrt"), negbin = c("log", "identity", "sqrt"),
                  gamma = c("log", "inverse", "identity"), inverseGaussian = c("log", "inverseSquared", "inverse", "identity"))

.jr_family <- function(fam, link) {
    if (link == "default") link <- .jr_links[[fam]][1]
    if (!link %in% .jr_links[[fam]])
        stop("the ", .jr_family_names[[fam]], " family cannot use this link. Choose ", paste(sub("inverseSquared", "inverse squared", .jr_links[[fam]]), collapse = ", "), call. = FALSE)
    if (link == "inverseSquared") link <- "1/mu^2"
    switch(fam, gaussian = stats::gaussian(link), binomial = stats::binomial(link), poisson = stats::poisson(link),
           gamma = stats::Gamma(link), inverseGaussian = stats::inverse.gaussian(link), negbin = list(name = "negbin", link = link))
}

.jr_family_problem <- function(fam, y, dep) {
    if (fam %in% c("poisson", "negbin") && (any(y < 0) || any(y != round(y))))
        return(paste0("The ", .jr_family_names[[fam]], " family needs counts: whole numbers of 0 or more. '", dep, "' has other values."))
    if (fam %in% c("gamma", "inverseGaussian") && any(y <= 0))
        return(paste0("The ", .jr_family_names[[fam]], " family needs values above zero. '", dep, "' has zero or negative values."))
    NULL
}

# Test of the whole model: F when the dispersion is estimated, else likelihood ratio
.jr_glm_overall <- function(fit, null) {
    d <- null$df.residual - fit$df.residual
    if (!.jr_dispersion_free(fit)) return(c(.jr_compare(null, fit, "Chisq"), free = FALSE))
    phi  <- sum(stats::residuals(fit, "pearson")^2) / fit$df.residual
    stat <- (null$deviance - fit$deviance) / d / phi
    list(stat = stat, df1 = d, df2 = fit$df.residual, p = stats::pf(stat, d, fit$df.residual, lower.tail = FALSE), free = TRUE)
}

.jr_glm_summary <- function(fit, null, fam, link, dep, out) {
    t <- .jr_glm_overall(fit, null)
    tab <- data.frame(Model = c("M0", "M1"), Deviance = c(null$deviance, fit$deviance), AIC = c(stats::AIC(null), stats::AIC(fit)),
                      BIC = c(stats::BIC(null), stats::BIC(fit)), df = c(null$df.residual, fit$df.residual))
    tab[[if (t$free) "F" else "chi-sq"]] <- c(NA, t$stat)
    tab$df1 <- c(NA, t$df1)
    if (t$free) tab$df2 <- c(NA, t$df2)
    tab$p <- c(NA, t$p)
    .je_c(paste0("<p>Family: ", .jr_family_names[[fam]], "; link: ", link, ". M0 is the intercept-only model.</p>",
                 if (!is.null(out)) paste0("<p>The model predicts ", .je_escape(dep), " = ", .je_escape(out$event), ".</p>"),
                 if (!is.null(fit$theta)) paste0("<p>Negative binomial θ = ", .je_fmt(fit$theta), ". The M0 row has its own θ, so compare models by the test or AIC, not by deviance.</p>")), .je_table(tab))
}

.jr_glm_fit_tests <- function(fit, disp, fam, bern) {
    if (bern) return("<p>Deviance and Pearson tests of fit are not valid for a yes/no outcome. Use Logistic Regression for the Hosmer-Lemeshow test.</p>")
    df <- fit$df.residual
    x  <- c(fit$deviance, sum(stats::residuals(fit, "pearson")^2))
    if (.jr_dispersion_free(fit))
        return(.je_c("<p>The dispersion is estimated from the data in this family, so there is no test of fit.</p>",
                     .je_table(data.frame(Measure = c("Deviance", "Pearson χ²", "Dispersion"), Value = c(x, disp), df = c(df, df, NA)))))
    .je_c(paste0("<p>Dispersion is Pearson χ² divided by its df; about 1 is expected.</p>",
                 if (disp > 1.5 && fam != "negbin") paste0("<p>The dispersion is well above 1 (overdispersion), so the standard errors are too small.",
                     if (fam == "poisson") " Consider the negative binomial family.", "</p>")),
          .je_table(data.frame(Measure = c("Deviance", "Pearson χ²"), `chi-sq` = x, df = df, Dispersion = x / df,
                               p = stats::pchisq(x, df, lower.tail = FALSE), check.names = FALSE)))
}

.jr_glm_coefs <- function(fit, dat, map, factors, o, level) {
    k <- .jr_glm_coef_table(fit, level)
    d <- data.frame(Term = .jr_label(k$coef, map, dat), Estimate = k$b, SE = k$se)
    ex <- isTRUE(o$exponentiate)
    if (ex) d$`exp(B)` <- .je_num(exp(k$b))
    d[[if (.jr_dispersion_free(fit)) "t" else "z"]] <- k$stat
    d$p <- k$p
    if (isTRUE(o$vovkSellke)) d$`VS-MPR` <- .je_num(.je_vovk_sellke(k$p))
    if (isTRUE(o$ci)) {
        d$Lower <- k$lo; d$Upper <- k$hi
        if (ex) { d$`exp lower` <- .je_num(exp(k$lo)); d$`exp upper` <- .je_num(exp(k$hi)) }
    }
    if (isTRUE(o$collinearity)) { d$Tolerance <- 1 / k$vif; d$VIF <- k$vif }
    used <- Filter(function(f) map[[f]] %in% all.vars(stats::formula(fit)[[3]]), factors)
    .je_c(.jr_na_note(d), .jr_reference_note(dat, map, used),
          if (isTRUE(o$ci)) paste0("<p>Confidence intervals are ", .jr_pct(level), " (Wald).</p>"),
          if (ex && !fit$family$link %in% c("log", "logit")) paste0("<p>exp(B) is a ratio only with a log or logit link; this model uses ", fit$family$link, ".</p>"),
          if (isTRUE(o$vovkSellke)) .jr_vs_note, if (isTRUE(o$collinearity)) .jr_vif_note(k$vif), .je_table(d))
}

.jr_glm_apa <- function(fit, null, dat, map, dep, fam, level, out) {
    e <- .je_escape
    t <- .jr_glm_overall(fit, null)
    k <- .jr_glm_coef_table(fit, level)
    k <- k[k$coef != "(Intercept)" & !is.na(k$b), ]
    lab <- .jr_label(attr(stats::terms(fit), "term.labels"), map, sep = " × ")
    s <- if (t$free) paste0("<em>t</em>(", fit$df.residual, ")") else "<em>z</em>"
    coefs <- vapply(seq_len(nrow(k)), function(i) paste0(e(.jr_label(k$coef[i], map, dat, " × ")), if (k$p[i] < .05) " was a significant predictor" else " was not a significant predictor",
        ", <em>B</em> = ", .je_fmt(k$b[i], 2), ", ", .jr_pct(level), " CI [", .je_fmt(k$lo[i], 2), ", ", .je_fmt(k$hi[i], 2), "], ", s, " = ", .je_fmt(k$stat[i], 2), ", <em>p</em> ", .je_p_stat(k$p[i]), "."), "")
    paste0("<p>A generalized linear model with a ", e(if (fam %in% c("gaussian", "gamma", "inverseGaussian", "poisson")) .jr_family_names[[fam]] else tolower(.jr_family_names[[fam]])), " distribution and ", e(fit$family$link), " link was fitted to predict ",
           e(dep), if (!is.null(out)) paste0(" (", e(out$event), " vs ", e(out$other), ")"), " from ", e(paste(lab, collapse = ", ")), ". The model fitted ",
           if (isTRUE(t$p < .05)) "significantly better" else "no better", " than the intercept-only model, ",
           if (t$free) paste0("<em>F</em>(", t$df1, ", ", t$df2, ")") else paste0("χ²(", t$df1, ")"), " = ", .je_fmt(t$stat, 2), ", <em>p</em> ", .je_p_stat(t$p), ". ", paste(coefs, collapse = " "), "</p>")
}
