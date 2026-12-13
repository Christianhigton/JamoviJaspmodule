#' @importFrom jmvcore .
enhancedLinearRegressionClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedLinearRegressionClass",
    inherit = enhancedLinearRegressionBase,
    private = list(
        .run = function() {
            o <- self$options
            r <- self$results
            r$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspRegression"))
            wait <- function(msg) .jr_pending(self, msg, "coefs", .je_blank_row(c("Model", "Term"), c("Estimate", "SE", "t", "p")))

            dep     <- .je_chr(o$dependent) %||% ""
            factors <- setdiff(.je_chr_vec(o$factors), dep)
            covs    <- setdiff(.je_chr_vec(o$covariates), c(dep, factors))
            weights <- .je_chr(o$wlsWeights)
            preds   <- c(covs, factors)
            if (!nzchar(dep) || length(preds) == 0)
                return(wait("Select a dependent variable and at least one covariate or factor."))

            prep <- .jr_prepare(self$data, c(dep, covs, weights), factors)
            prep <- tryCatch(.jr_prepare_model(prep, dep, o$modelTerms, preds), error = identity)
            if (inherits(prep, "error")) return(wait(.jr_fit_error(prep)))
            dat  <- prep$dat; map <- prep$map
            bad  <- .jr_data_problem(prep, c(dep, covs), factors)
            if (!is.null(bad)) return(wait(bad))
            w <- if (!is.null(weights)) dat[[map[[weights]]]]
            if (!is.null(w) && any(w <= 0)) return(wait("The WLS weights must all be above zero."))

            y    <- map[[dep]]
            fits <- tryCatch({
                blocks <- prep$blocks
                path   <- .jr_model_path(blocks, as.character(o$method), function(t) .jr_lm(.jr_rhs(y, t), dat, w), "F")
                lapply(path, function(t) .jr_lm(.jr_rhs(y, t), dat, w))
            }, error = identity)
            if (inherits(fits, "error")) return(wait(.jr_fit_error(fits)))
            fit <- fits[[length(fits)]]
            if (stats::df.residual(fit) < 1)
                return(wait("There are too many predictors for the number of complete cases."))

            level <- .jr_level(o)
            notes <- .jr_path_notes(path, map, as.character(o$method))
            .je_status(self, .jr_dropped_note(prep),
                if (.jr_perfect(fit)) "<p>The predictors reproduce the dependent variable exactly, so the tests mean nothing. Check for a duplicated variable.</p>")

            .je_fill(r$modelSummary, if (isTRUE(o$modelFit)) .je_try("Model summary", .je_c(notes, .je_table(.jr_lm_summary(fits, o)))))
            .je_fill(r$anova, if (isTRUE(o$anovaTable)) .je_try("ANOVA", .je_table(.jr_lm_anova(fits))))
            .je_fill(r$coefs, if (isTRUE(o$coefficients)) .je_try("Coefficients", .jr_lm_coefs(fits, dat, map, y, factors, o, level)))
            .je_fill(r$descriptivesSection, if (isTRUE(o$descriptives))
                .je_try("Descriptive statistics", .jr_descriptives(dat, map, c(dep, covs), factors)))
            .je_fill(r$emmSection, if (isTRUE(o$emm)) .je_try("Estimated marginal means", .jr_emm(fit, dat, map, factors, level)))
            .je_fill(r$bootstrapSection, if (isTRUE(o$bootstrap)) .je_try("Bootstrap", {
                X <- stats::model.matrix(fit)
                b <- .jr_bootstrap(X, dat[[y]], w %||% rep(1, nrow(X)), stats::coef(fit), function(X, y, w)
                    (if (is.null(weights)) stats::lm.fit(X, y) else stats::lm.wfit(X, y, w))$coefficients, o$bootstrapSamples, level)
                .jr_boot_blocks(b, map, dat, level)
            }))
            .je_fill(r$assumptions, .je_c(
                if (isTRUE(o$normality)) .je_try("Normality test", .je_normality(stats::rstandard(fit))),
                if (isTRUE(o$heteroscedasticity)) .je_try("Breusch-Pagan test", .jr_breusch_pagan(fit)),
                if (isTRUE(o$collinearityDiagnostics)) .je_try("Collinearity diagnostics", .jr_collinearity(fit, map, dat)),
                if (isTRUE(o$casewise)) .je_try("Casewise diagnostics", .jr_casewise(fit, prep$rows, dat[[y]], o$casewiseCutoff, dep))))

            res <- list(std = unname(stats::rstandard(fit)), fitted = unname(stats::fitted(fit)),
                        label = "Standardised residuals", xlab = paste("Predicted", dep))
            .jr_plot(r$qqPlot, o$qqPlot, res)
            .jr_plot(r$residualPlot, o$residualPlot, res)
            .jr_plot(r$histPlot, o$histPlot, res)
            .jr_plot(r$partialPlot, o$partialPlot, .jr_partial_state(fit, map, dat, dep))

            .je_fill(r$apa, if (isTRUE(o$apaReport)) .je_try("APA text", .jr_lm_apa(fits, dat, map, dep, level, as.character(o$method))))
            r$reproducibility$setContent(.jr_repro_html(c(paste0("fit <- lm(", .jr_formula_text(stats::formula(fit), map), ", data = data",
                if (!is.null(weights)) paste0(", weights = ", .je_bq(weights)), ")"), "summary(fit)", "confint(fit)")))
            .jr_save(self, prep$rows, list(residsOV = function() stats::residuals(fit), predictOV = function() stats::fitted(fit),
                                           cooksOV = function() stats::cooks.distance(fit)))
        },
        .qqPlot       = function(image, ggtheme, theme, ...) .jr_render(image, .jr_qq, ggtheme, theme),
        .residualPlot = function(image, ggtheme, theme, ...) .jr_render(image, .jr_resid_fitted, ggtheme, theme),
        .histPlot     = function(image, ggtheme, theme, ...) .jr_render(image, .jr_hist, ggtheme, theme),
        .partialPlot  = function(image, ggtheme, theme, ...) .jr_render(image, .jr_partial_plot, ggtheme, theme)
    )
)

.jr_lm <- function(formula, dat, weights = NULL) {
    args <- list(formula, data = dat)
    if (!is.null(weights)) args$weights <- weights
    do.call(stats::lm, args)
}

.jr_lm_ss <- function(fit) {
    w   <- fit$weights %||% rep(1, length(fit$residuals))
    yy  <- fit$fitted.values + fit$residuals
    tot <- sum(w * (yy - stats::weighted.mean(yy, w))^2)
    err <- sum(w * fit$residuals^2)
    list(total = tot, error = err, r2 = if (err >= tot * (1 - 1e-12)) 0 else 1 - err / tot, df1 = fit$rank - 1, df2 = fit$df.residual)
}

.jr_perfect <- function(fit) .jr_lm_ss(fit)$r2 > 1 - 1e-10

.jr_lm_summary <- function(fits, o) {
    ss <- lapply(fits, .jr_lm_ss)
    g  <- function(f) vapply(ss, f, 1)
    out <- data.frame(Model = .jr_model_name(seq_along(fits)), R = sqrt(g(function(s) s$r2)), `R²` = g(function(s) s$r2),
        `Adjusted R²` = g(function(s) 1 - (1 - s$r2) * (s$df1 + s$df2) / s$df2), RMSE = g(function(s) sqrt(s$error / s$df2)), check.names = FALSE)
    if (isTRUE(o$infoCriteria)) { out$AIC <- vapply(fits, stats::AIC, 1); out$BIC <- vapply(fits, stats::BIC, 1) }
    if (isTRUE(o$rChange)) {
        ch <- lapply(seq_along(fits), function(i) if (i == 1) list(stat = NA, df1 = NA, df2 = NA, p = NA) else
            .jr_compare(fits[[i - 1]], fits[[i]], "F"))
        out$`R² change` <- c(NA, diff(out$`R²`))
        out$`F change`  <- vapply(ch, function(x) as.numeric(x$stat), 1)
        out$df1 <- vapply(ch, function(x) as.numeric(x$df1), 1)
        out$df2 <- vapply(ch, function(x) as.numeric(x$df2), 1)
        out$p   <- vapply(ch, function(x) as.numeric(x$p), 1)
    }
    if (isTRUE(o$durbinWatson)) {
        out$`Durbin-Watson` <- vapply(fits, function(f) { e <- stats::residuals(f); sum(diff(e)^2) / sum(e^2) }, 1)
        out$`Autocorrelation` <- vapply(fits, function(f) { e <- stats::residuals(f); sum(e[-1] * e[-length(e)]) / sum(e^2) }, 1)
    }
    out
}

.jr_lm_anova <- function(fits) do.call(rbind, lapply(seq_along(fits)[-1], function(i) {
    s <- .jr_lm_ss(fits[[i]])
    if (s$df1 < 1) return(NULL)
    reg <- s$total - s$error
    Fv  <- (reg / s$df1) / (s$error / s$df2)
    data.frame(Model = c(.jr_model_name(i), "", ""), Source = c("Regression", "Residual", "Total"), `Sum Sq` = c(reg, s$error, s$total),
               df = c(s$df1, s$df2, s$df1 + s$df2), `Mean Sq` = c(reg / s$df1, s$error / s$df2, NA), F = c(Fv, NA, NA),
               p = c(stats::pf(Fv, s$df1, s$df2, lower.tail = FALSE), NA, NA), check.names = FALSE)
}))

.jr_lm_coef_table <- function(fit, dat, y, level) {
    b  <- stats::coef(fit)
    sm <- suppressWarnings(stats::coef(summary(fit)))
    s  <- sm[match(names(b), rownames(sm)), , drop = FALSE]
    df <- fit$df.residual
    h  <- stats::qt(.5 + level / 2, df) * s[, 2]
    X  <- stats::model.matrix(fit)
    num  <- .jr_numeric_coefs(fit)
    beta <- ifelse(names(b) %in% num & is.null(fit$weights), b * apply(X, 2, stats::sd) / stats::sd(dat[[y]]), NA)
    r2   <- .jr_lm_ss(fit)$r2
    slope <- names(b) != "(Intercept)"
    vif   <- .jr_vif(fit)
    data.frame(coef = names(b), b = unname(b), se = s[, 2], beta = beta, t = s[, 3], p = s[, 4], lo = b - h, hi = b + h,
               partial = ifelse(slope, s[, 3] / sqrt(s[, 3]^2 + df), NA), part = ifelse(slope, s[, 3] * sqrt((1 - r2) / df), NA),
               vif = vif[names(b)], row.names = NULL)
}

.jr_lm_coefs <- function(fits, dat, map, y, factors, o, level) {
    tab <- do.call(rbind, lapply(seq_along(fits), function(i) {
        k <- .jr_lm_coef_table(fits[[i]], dat, y, level)
        out <- data.frame(Model = c(.jr_model_name(i), rep("", nrow(k) - 1)), Term = .jr_label(k$coef, map, dat),
                          Estimate = k$b, SE = k$se, check.names = FALSE)
        if (isTRUE(o$standardized)) out$`β` <- k$beta
        out$t <- k$t; out$p <- k$p
        if (isTRUE(o$vovkSellke)) out$`VS-MPR` <- .je_num(.je_vovk_sellke(k$p))
        if (isTRUE(o$ci)) { out$Lower <- k$lo; out$Upper <- k$hi }
        if (isTRUE(o$partCorrelations)) { out$Partial <- k$partial; out$Part <- k$part }
        if (isTRUE(o$collinearity)) { out$Tolerance <- 1 / k$vif; out$VIF <- k$vif }
        out
    }))
    last <- .jr_lm_coef_table(fits[[length(fits)]], dat, y, level)
    used <- Filter(function(f) map[[f]] %in% all.vars(stats::formula(fits[[length(fits)]])[[3]]), factors)
    .je_c(.jr_na_note(tab), .jr_reference_note(dat, map, used),
          if (isTRUE(o$ci)) paste0("<p>Confidence intervals are ", .jr_pct(level), ".</p>"),
          if (isTRUE(o$standardized) && length(used)) "<p>β is given for numeric predictors only.</p>",
          if (isTRUE(o$vovkSellke)) .jr_vs_note,
          if (isTRUE(o$collinearity)) .jr_vif_note(last$vif), .je_table(tab))
}

.jr_vs_note <- "<p>VS-MPR: the largest possible odds in favour of H1 over H0 given the p-value.</p>"

.jr_breusch_pagan <- function(fit) {
    X  <- stats::model.matrix(fit)
    w  <- fit$weights %||% rep(1, nrow(X))
    e2 <- w * fit$residuals^2
    a  <- stats::lm.fit(X, e2)
    df <- a$rank - 1
    bp <- nrow(X) * (1 - sum(a$residuals^2) / sum((e2 - mean(e2))^2))
    .je_c("<h4>Equal Variance of Residuals (Breusch-Pagan)</h4>", .je_table(data.frame(
        Test = "Studentised Breusch-Pagan", `chi-sq` = bp, df = df, p = stats::pchisq(bp, df, lower.tail = FALSE), check.names = FALSE)))
}

# Condition indices and variance proportions (Belsley, Kuh & Welsch)
.jr_collinearity <- function(fit, map, dat) {
    X <- stats::model.matrix(fit)[, !is.na(stats::coef(fit)), drop = FALSE]
    if (!is.null(fit$weights)) X <- X * sqrt(fit$weights)
    X <- sweep(X, 2, sqrt(colSums(X^2)), "/")
    s <- svd(X)
    phi  <- sweep(s$v^2, 2, s$d^2, "/")
    prop <- t(phi / rowSums(phi))
    out  <- data.frame(Dimension = seq_along(s$d), Eigenvalue = s$d^2, `Condition index` = s$d[1] / s$d, check.names = FALSE)
    cols <- paste0("v", seq_len(ncol(X)))
    out[cols] <- as.data.frame(prop)
    attr(out, "titles") <- as.list(stats::setNames(.jr_label(colnames(X), map, dat), cols))
    .je_c("<h4>Collinearity Diagnostics</h4><p>The last columns are variance proportions. A condition index above 30 with two or more proportions over .5 suggests a problem.</p>",
          .je_table(out))
}

.jr_partial_state <- function(fit, map, dat, dep) {
    X   <- stats::model.matrix(fit)
    X   <- X[, !is.na(stats::coef(fit)), drop = FALSE]
    num <- intersect(.jr_numeric_coefs(fit), colnames(X))
    if (length(num) == 0) return(NULL)
    yy <- fit$fitted.values + fit$residuals
    w  <- fit$weights %||% rep(1, nrow(X))
    d  <- do.call(rbind, lapply(num, function(v) {
        Z <- X[, colnames(X) != v, drop = FALSE]
        data.frame(x = stats::lm.wfit(Z, X[, v], w)$residuals, y = stats::lm.wfit(Z, yy, w)$residuals,
                   panel = .jr_label(v, map, dat))
    }))
    d$panel <- factor(d$panel, levels = unique(d$panel))
    list(data = d, dep = dep)
}

.jr_apa_num <- function(x) sub("^(-?)0\\.", "\\1.", .je_fmt(x, 2))

.jr_lm_apa <- function(fits, dat, map, dep, level, method) {
    n_mod <- length(fits)
    fit   <- fits[[n_mod]]
    s     <- .jr_lm_ss(fit)
    if (s$df1 < 1) return("<p>No predictor was kept in the model, so there is nothing to report.</p>")
    e    <- .je_escape
    Fv   <- ((s$total - s$error) / s$df1) / (s$error / s$df2)
    p    <- stats::pf(Fv, s$df1, s$df2, lower.tail = FALSE)
    lab  <- .jr_label(attr(stats::terms(fit), "term.labels"), map, sep = " × ")
    adj  <- 1 - (1 - s$r2) * (s$df1 + s$df2) / s$df2
    kind <- if (length(lab) == 1) "simple linear regression" else "multiple linear regression"
    if (method != "enter") kind <- paste(tolower(.jr_methods[[method]]), "linear regression") else if (n_mod > 2) kind <- "hierarchical linear regression"
    k    <- .jr_lm_coef_table(fit, dat, map[[dep]], level)
    k    <- k[k$coef != "(Intercept)" & !is.na(k$b), ]
    coefs <- vapply(seq_len(nrow(k)), function(i) paste0(e(.jr_label(k$coef[i], map, dat, " × ")),
        if (k$p[i] < .05) " was a significant predictor" else " was not a significant predictor", ", <em>B</em> = ", .je_fmt(k$b[i], 2), ", ", .jr_pct(level), " CI [",
        .je_fmt(k$lo[i], 2), ", ", .je_fmt(k$hi[i], 2), "]", if (!is.na(k$beta[i])) paste0(", β = ", .jr_apa_num(k$beta[i])),
        ", <em>t</em>(", s$df2, ") = ", .je_fmt(k$t[i], 2), ", <em>p</em> ", .je_p_stat(k$p[i]), "."), "")
    steps <- if (method == "enter" && n_mod > 2) paste(vapply(3:n_mod, function(i) {
        ch <- .jr_compare(fits[[i - 1]], fits[[i]], "F")
        paste0("Adding block ", i - 1, if (isTRUE(ch$p < .05)) " significantly improved" else " did not significantly improve",
               " the model, Δ<em>R</em>² = ", .jr_apa_num(.jr_lm_ss(fits[[i]])$r2 - .jr_lm_ss(fits[[i - 1]])$r2), ", <em>F</em>(",
               ch$df1, ", ", ch$df2, ") = ", .je_fmt(ch$stat, 2), ", <em>p</em> ", .je_p_stat(ch$p), ".")
    }, ""), collapse = " ")
    paste0("<p>A ", kind, " was conducted to predict ", e(dep), " from ", e(paste(lab, collapse = ", ")), ". The ",
           if (n_mod > 2) "final ", "model was ", if (p < .05) "significant" else "not significant", ", <em>F</em>(", s$df1, ", ", s$df2, ") = ", .je_fmt(Fv, 2),
           ", <em>p</em> ", .je_p_stat(p), ", <em>R</em>² = ", .jr_apa_num(s$r2), ", adjusted <em>R</em>² = ", .jr_apa_num(adj), ". ",
           steps, if (length(steps)) " ", paste(coefs, collapse = " "), "</p>")
}
