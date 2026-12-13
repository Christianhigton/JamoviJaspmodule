#' @importFrom jmvcore .
enhancedLogisticRegressionClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedLogisticRegressionClass",
    inherit = enhancedLogisticRegressionBase,
    private = list(
        .run = function() {
            o <- self$options
            r <- self$results
            r$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspRegression"))
            wait <- function(msg) .jr_pending(self, msg, "coefs", .je_blank_row(c("Model", "Term"), c("Estimate", "SE", "Odds ratio", "z", "p")))

            dep     <- .je_chr(o$dependent) %||% ""
            factors <- setdiff(.je_chr_vec(o$factors), dep)
            covs    <- setdiff(.je_chr_vec(o$covariates), c(dep, factors))
            preds   <- c(covs, factors)
            if (!nzchar(dep) || length(preds) == 0)
                return(wait("Select a dependent variable with two groups and at least one covariate or factor."))

            prep <- .jr_prepare(self$data, covs, factors, as_is = dep)
            prep <- tryCatch(.jr_prepare_model(prep, dep, o$modelTerms, preds), error = identity)
            if (inherits(prep, "error")) return(wait(.jr_fit_error(prep)))
            dat  <- prep$dat; map <- prep$map; y <- map[[dep]]
            bad  <- .jr_data_problem(prep, covs, factors, 5)
            out  <- if (is.null(bad)) .jr_binary(dat[[y]], .je_chr(o$outcomeLevel), dep)
            bad  <- bad %||% out$problem
            if (!is.null(bad)) return(wait(bad))
            dat[[y]] <- out$y

            refit <- function(t) .jr_glm(.jr_rhs(y, t), dat, stats::binomial())
            fits <- tryCatch({
                path <- .jr_model_path(prep$blocks, as.character(o$method), refit, "Chisq")
                lapply(path, refit)
            }, error = identity)
            if (inherits(fits, "error")) return(wait(.jr_fit_error(fits)))
            fit <- fits[[length(fits)]]
            if (fit$df.residual < 1) return(wait("There are too many predictors for the number of complete cases."))

            level <- .jr_level(o)
            .je_status(self, .jr_dropped_note(prep), .jr_glm_warnings(fit))
            .je_fill(r$modelSummary, if (isTRUE(o$modelFit)) .je_try("Model summary",
                .je_c(.jr_path_notes(path, map, as.character(o$method)),
                      "<p>χ² compares each model with the one above it.</p>", .je_table(.jr_logit_summary(fits)))))
            .je_fill(r$omnibusSection, if (isTRUE(o$omnibus)) .je_try("Likelihood ratio tests", .jr_glm_omnibus(fit, refit, map)))
            .je_fill(r$coefs, if (isTRUE(o$coefficients)) .je_try("Coefficients", .jr_logit_coefs(fits, dat, map, factors, o, level, dep, out)))
            .je_fill(r$descriptivesSection, if (isTRUE(o$descriptives)) .je_try("Descriptive statistics", {
                d <- dat; d[[y]] <- factor(out$y, 0:1, c(out$other, out$event))
                .jr_descriptives(d, map, covs, c(dep, factors))
            }))
            .je_fill(r$classificationSection, .je_try("Classification", .jr_classify(out$y, stats::fitted(fit), out, o)))
            .je_fill(r$emmSection, if (isTRUE(o$emm)) .je_try("Estimated probabilities", .jr_emm(fit, dat, map, factors, level)))
            .je_fill(r$bootstrapSection, if (isTRUE(o$bootstrap)) .je_try("Bootstrap", {
                X <- stats::model.matrix(fit)
                .jr_boot_blocks(.jr_bootstrap(X, out$y, rep(1, nrow(X)), stats::coef(fit), function(X, y, w) {
                    m <- stats::glm.fit(X, y, family = stats::binomial())
                    if (m$converged && !m$boundary && max(abs(m$coefficients), na.rm = TRUE) < 1e4) m$coefficients else rep(NA, ncol(X))
                }, o$bootstrapSamples, level), map, dat, level)
            }))
            .je_fill(r$assumptions, .je_c(
                if (isTRUE(o$hosmerLemeshow)) .je_try("Hosmer-Lemeshow test", .jr_hosmer_lemeshow(out$y, stats::fitted(fit))),
                if (isTRUE(o$boxTidwell)) .je_try("Box-Tidwell test", .jr_box_tidwell(fit, dat, map, covs)),
                if (isTRUE(o$casewise)) .je_try("Casewise diagnostics", .jr_casewise(fit, prep$rows, out$y, o$casewiseCutoff, dep))))

            .jr_plot(r$rocPlot, o$rocPlot, c(.jr_roc(out$y, stats::fitted(fit))))
            .jr_plot(r$effectPlot, o$effectPlot, .jr_effect_state(fit, dat, map, covs, level, stats::plogis, paste0("P(", dep, " = ", out$event, ")")))
            .je_fill(r$apa, if (isTRUE(o$apaReport)) .je_try("APA text", .jr_logit_apa(fits, dat, map, dep, out, level, as.character(o$method))))
            f <- .jr_formula_text(stats::formula(fit), map)
            r$reproducibility$setContent(.jr_repro_html(c(
                paste0("fit <- glm(I(", .je_bq(dep), " == ", deparse(out$event), ")", sub("^.*? ~", " ~", substring(f, nchar(.je_bq(dep)) + 1)), ", family = binomial, data = data)"),
                "summary(fit)", "exp(cbind(OR = coef(fit), confint.default(fit)))")))
            .jr_save(self, prep$rows, list(predictOV = function() stats::fitted(fit),
                                           residsOV = function() stats::residuals(fit, "response")))
        },
        .rocPlot    = function(image, ggtheme, theme, ...) .jr_render(image, .jr_draw_roc, ggtheme, theme),
        .effectPlot = function(image, ggtheme, theme, ...) .jr_render(image, function(...) .jr_effect_plot(...) +
            ggplot2::coord_cartesian(ylim = c(0, 1)), ggtheme, theme)
    )
)

# The outcome as 0/1; event is "last" (the default) or "first"
.jr_binary <- function(x, event, dep) {
    f  <- if (is.factor(x)) droplevels(x) else factor(x)
    lv <- levels(f)
    if (length(lv) != 2)
        return(list(problem = paste0("Logistic regression needs a dependent variable with exactly two groups; '", dep, "' has ", length(lv), ".")))
    event <- if (identical(event, "first")) lv[1] else lv[2]
    list(y = as.numeric(f == event), event = event, other = setdiff(lv, event), problem = NULL)
}

.jr_logit_summary <- function(fits) {
    null <- fits[[1]]
    n    <- length(null$y)
    out  <- do.call(rbind, lapply(seq_along(fits), function(i) {
        f  <- fits[[i]]
        ch <- if (i > 1) .jr_compare(fits[[i - 1]], f, "Chisq")
        cs <- 1 - exp((f$deviance - null$deviance) / n)
        p  <- stats::fitted(f)
        data.frame(Model = .jr_model_name(i), Deviance = f$deviance, AIC = stats::AIC(f), BIC = stats::BIC(f), df = f$df.residual,
                   `chi-sq` = ch$stat %||% NA_real_, `Δdf` = as.numeric(ch$df1 %||% NA), p = ch$p %||% NA_real_,
                   `McFadden R²` = 1 - f$deviance / null$deviance, `Cox & Snell R²` = cs,
                   `Nagelkerke R²` = cs / (1 - exp(-null$deviance / n)),
                   `Tjur R²` = mean(p[f$y == 1]) - mean(p[f$y == 0]), check.names = FALSE)
    }))
    out[1, 9:12] <- NA
    out
}

.jr_logit_coefs <- function(fits, dat, map, factors, o, level, dep, out) {
    tab <- do.call(rbind, lapply(seq_along(fits), function(i) {
        f <- fits[[i]]
        k <- .jr_glm_coef_table(f, level)
        d <- data.frame(Model = c(.jr_model_name(i), rep("", nrow(k) - 1)), Term = .jr_label(k$coef, map, dat), Estimate = k$b, SE = k$se)
        if (isTRUE(o$standardized)) d$Standardised <- ifelse(k$coef %in% .jr_numeric_coefs(f), k$b * apply(stats::model.matrix(f), 2, stats::sd), NA)
        if (isTRUE(o$oddsRatio)) d$`Odds ratio` <- .je_num(exp(k$b))
        d$z <- k$stat; d$p <- k$p
        if (isTRUE(o$vovkSellke)) d$`VS-MPR` <- .je_num(.je_vovk_sellke(k$p))
        if (isTRUE(o$ci)) {
            d$Lower <- k$lo; d$Upper <- k$hi
            if (isTRUE(o$oddsRatio)) { d$`OR lower` <- .je_num(exp(k$lo)); d$`OR upper` <- .je_num(exp(k$hi)) }
        }
        if (isTRUE(o$collinearity)) { d$Tolerance <- 1 / k$vif; d$VIF <- k$vif }
        d
    }))
    last <- fits[[length(fits)]]
    used <- Filter(function(f) map[[f]] %in% all.vars(stats::formula(last)[[3]]), factors)
    .je_c(paste0("<p>Estimates are the log odds of ", .je_escape(dep), " = ", .je_escape(out$event), " rather than ", .je_escape(out$other), ".</p>"),
          .jr_na_note(tab), .jr_reference_note(dat, map, used),
          if (isTRUE(o$ci)) paste0("<p>Confidence intervals are ", .jr_pct(level), " (Wald).</p>"),
          if (isTRUE(o$standardized)) "<p>Standardised: change in log odds for one standard deviation of a numeric predictor.</p>",
          if (isTRUE(o$vovkSellke)) .jr_vs_note, if (isTRUE(o$collinearity)) .jr_vif_note(.jr_vif(last)), .je_table(tab))
}

# Area under the curve from ranks, and the curve itself
.jr_auc <- function(y, p) {
    n1 <- sum(y == 1); n0 <- sum(y == 0)
    (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

.jr_roc <- function(y, p) {
    p   <- round(p, 12)
    cut <- sort(unique(p), decreasing = TRUE)
    list(fpr = c(0, vapply(cut, function(k) mean(p[y == 0] >= k), 1)), tpr = c(0, vapply(cut, function(k) mean(p[y == 1] >= k), 1)), auc = .jr_auc(y, p))
}

.jr_draw_roc <- function(state, ggtheme, theme) {
    ggplot2::ggplot(data.frame(x = state$fpr, y = state$tpr), ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = theme$color[1]) +
        ggplot2::geom_step(colour = theme$color[1], linewidth = .9) +
        ggplot2::annotate("text", x = .98, y = .04, hjust = 1, label = paste("AUC =", .je_fmt(state$auc))) +
        ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
        ggplot2::labs(x = "False positive rate (1 - specificity)", y = "True positive rate (sensitivity)") + ggtheme
}

.jr_classify <- function(y, p, out, o) {
    if (!isTRUE(o$classification) && !isTRUE(o$performance)) return(NULL)
    k    <- o$cutoff %||% .5
    pred <- as.numeric(p >= k)
    n    <- function(a, b) sum(y == a & pred == b)
    tn <- n(0, 0); fp <- n(0, 1); fn <- n(1, 0); tp <- n(1, 1)
    tab <- data.frame(Observed = c(out$other, out$event, "Overall"), c0 = c(tn, fn, NA), c1 = c(fp, tp, NA),
                      `% correct` = 100 * c(tn / (tn + fp), tp / (tp + fn), (tn + tp) / length(y)), check.names = FALSE)
    attr(tab, "titles") <- list(c0 = paste("Predicted", out$other), c1 = paste("Predicted", out$event))
    perf <- data.frame(Measure = c("Accuracy", "AUC", "Sensitivity", "Specificity", "Precision", "F-measure", "Brier score"),
                       Value = .je_num(c((tn + tp) / length(y), .jr_auc(y, p), tp / (tp + fn), tn / (tn + fp), tp / (tp + fp), 2 * tp / (2 * tp + fp + fn), mean((y - p)^2))))
    .je_c(if (isTRUE(o$classification)) .je_c(paste0("<h5>Classification Table</h5><p>The cut-off is ", k, ".</p>"), .je_table(tab)),
          if (isTRUE(o$performance)) .je_c(paste0("<h5>Performance</h5><p>", .je_escape(out$event), " counts as the positive outcome; the cut-off is ", k,
              ". The model is judged on the cases it was fitted to, so new cases will do worse.</p>"), .je_table(perf)))
}

.jr_hosmer_lemeshow <- function(y, p, g = 10) {
    br  <- unique(stats::quantile(p, seq(0, 1, length.out = g + 1), names = FALSE))
    if (length(br) < 4) return("<p>The Hosmer-Lemeshow test needs more distinct predicted values.</p>")
    grp <- cut(p, br, include.lowest = TRUE)
    O <- tapply(y, grp, sum); E <- tapply(p, grp, sum); N <- tapply(y, grp, length)
    x2 <- sum((O - E)^2 / (E * (1 - E / N)), na.rm = TRUE)
    df <- length(br) - 3
    .je_c(paste0("<h4>Hosmer-Lemeshow Goodness of Fit</h4><p>", length(br) - 1, " groups of predicted values. A small p suggests poor fit.</p>"),
          .je_table(data.frame(Test = "Hosmer-Lemeshow", `chi-sq` = x2, df = df, p = stats::pchisq(x2, df, lower.tail = FALSE), check.names = FALSE)))
}

.jr_box_tidwell <- function(fit, dat, map, covs) {
    used <- Filter(function(v) map[[v]] %in% all.vars(stats::formula(fit)[[3]]), covs)
    pos  <- Filter(function(v) all(dat[[map[[v]]]] > 0) && length(unique(dat[[map[[v]]]])) > 2, used)
    head <- "<h4>Linearity of the Logit (Box-Tidwell)</h4>"
    skip <- setdiff(used, pos)
    if (length(pos) == 0) return(paste0(head, "<p>The test needs a covariate with only positive values.</p>"))
    extra <- paste0("I(", map[pos], " * log(", map[pos], "))")
    big <- .jr_glm(stats::update(stats::formula(fit), paste("~ . +", paste(extra, collapse = " + "))), dat, stats::binomial())
    s   <- stats::coef(summary(big))
    s   <- s[match(extra, rownames(s)), , drop = FALSE]
    .je_c(paste0(head, "<p>Each covariate times its own logarithm is added to the model. A small p suggests the effect is not linear in the logit.</p>",
                 if (length(skip)) paste0("<p>Not tested because of zero or negative values, or only two values: ", .je_escape(paste(skip, collapse = ", ")), ".</p>")),
          .je_table(data.frame(Covariate = pos, Estimate = s[, 1], SE = s[, 2], z = s[, 3], p = s[, 4])))
}

.jr_logit_apa <- function(fits, dat, map, dep, out, level, method) {
    e <- .je_escape
    fit <- fits[[length(fits)]]; null <- fits[[1]]
    lab <- .jr_label(attr(stats::terms(fit), "term.labels"), map, sep = " × ")
    if (length(lab) == 0) return("<p>No predictor was kept in the model, so there is nothing to report.</p>")
    ch <- .jr_compare(null, fit, "Chisq")
    s  <- .jr_logit_summary(list(null, fit))[2, ]
    k  <- .jr_glm_coef_table(fit, level)
    k  <- k[k$coef != "(Intercept)" & !is.na(k$b), ]
    coefs <- vapply(seq_len(nrow(k)), function(i) paste0(e(.jr_label(k$coef[i], map, dat, " × ")),
        if (k$p[i] < .05) paste0(" significantly predicted ", if (k$b[i] > 0) "higher" else "lower", " odds") else " was not a significant predictor",
        ", <em>OR</em> = ", .je_fmt(exp(k$b[i]), 2), ", ", .jr_pct(level), " CI [", .je_fmt(exp(k$lo[i]), 2), ", ", .je_fmt(exp(k$hi[i]), 2), "], Wald χ²(1) = ",
        .je_fmt(k$stat[i]^2, 2), ", <em>p</em> ", .je_p_stat(k$p[i]), "."), "")
    paste0("<p>A ", if (method != "enter") paste0(tolower(.jr_methods[[method]]), " ") else if (length(fits) > 2) "hierarchical ", "binary logistic regression was conducted to predict ",
           e(dep), " (", e(out$event), " vs ", e(out$other), ") from ", e(paste(lab, collapse = ", ")), ". The model was ",
           if (isTRUE(ch$p < .05)) "significantly better" else "not significantly better", " than the intercept-only model, χ²(", ch$df1, ", <em>N</em> = ", length(fit$y), ") = ",
           .je_fmt(ch$stat, 2), ", <em>p</em> ", .je_p_stat(ch$p), ", Nagelkerke <em>R</em>² = ", .jr_apa_num(s$`Nagelkerke R²`), ". ", paste(coefs, collapse = " "), "</p>")
}
