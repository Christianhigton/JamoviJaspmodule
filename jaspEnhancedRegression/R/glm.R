# ── Shared by logistic regression and the generalized linear model ────────────

# Fit and collect the warnings worth showing
.jr_glm <- function(formula, dat, family, weights = NULL, offset = NULL) {
    warn <- character()
    args <- list(formula, data = dat)
    if (!is.null(weights)) args$weights <- weights
    if (!is.null(offset))  args$offset  <- offset
    fit <- withCallingHandlers(
        if (identical(family, "negbin") || is.list(family) && identical(family$name, "negbin")) {
            args$link <- family$link
            do.call(MASS::glm.nb, args)
        } else do.call(stats::glm, c(args, list(family = family, control = list(maxit = 100)))),
        warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
    attr(fit, "je_warnings") <- unique(warn)
    fit
}

.jr_glm_warnings <- function(fit) {
    w <- attr(fit, "je_warnings")
    # R's own warning needs values closer to 0 or 1 than a separated model often reaches
    edge <- fit$family$family == "binomial" && any(fit$fitted.values < 1e-8 | fit$fitted.values > 1 - 1e-8)
    paste0(if (edge || any(grepl("0 or 1 occurred", w))) paste0("<p><strong>Note:</strong> Some predicted probabilities are 0 or 1 (or extremely close). A predictor may ",
               "separate the groups perfectly, which makes its estimate and standard error unreliable.</p>"),
           if (any(grepl("did not converge|iteration limit|step size", w)) || isFALSE(fit$converged))
               "<p><strong>Note:</strong> The model did not converge, so the estimates are unreliable. Try a simpler model.</p>")
}

# Does the model estimate its dispersion (t and F tests) or fix it (z and chi-square)?
.jr_dispersion_free <- function(fit) fit$family$family %in% c("gaussian", "Gamma", "inverse.gaussian")

.jr_glm_coef_table <- function(fit, level) {
    b  <- stats::coef(fit)
    sm <- stats::coef(summary(fit))
    s  <- sm[match(names(b), rownames(sm)), , drop = FALSE]
    q  <- if (.jr_dispersion_free(fit)) stats::qt(.5 + level / 2, fit$df.residual) else stats::qnorm(.5 + level / 2)
    data.frame(coef = names(b), b = unname(b), se = s[, 2], stat = s[, 3], p = s[, 4],
               lo = b - q * s[, 2], hi = b + q * s[, 2], vif = .jr_vif(fit)[names(b)], row.names = NULL)
}

# Each term against the model without it, keeping interactions for their own test
# (Type II), by likelihood ratio, or F when the dispersion is estimated
.jr_glm_omnibus <- function(fit, refit, map) {
    trm <- attr(stats::terms(fit), "term.labels")
    if (length(trm) == 0) return(NULL)
    key <- function(x) strsplit(x, ":", fixed = TRUE)[[1]]
    above <- function(t) trm[vapply(trm, function(o) o != t && all(key(t) %in% key(o)), NA)]
    f   <- .jr_dispersion_free(fit)
    phi <- if (f) sum(stats::residuals(fit, "pearson")^2) / fit$df.residual
    rows <- lapply(trm, function(t) {
        big   <- if (length(above(t))) refit(setdiff(trm, above(t))) else fit
        small <- refit(setdiff(trm, c(above(t), t)))
        df <- small$df.residual - big$df.residual
        if (f) {
            stat <- if (df > 0) (small$deviance - big$deviance) / df / phi else NA_real_
            data.frame(Term = t, F = stat, df1 = df, df2 = fit$df.residual, p = stats::pf(stat, df, fit$df.residual, lower.tail = FALSE))
        } else {
            stat <- if (df > 0) .jr_compare(small, big, "Chisq")$stat else NA_real_
            data.frame(Term = t, `chi-sq` = stat, df = df, p = stats::pchisq(stat, df, lower.tail = FALSE), check.names = FALSE)
        }
    })
    out <- do.call(rbind, rows)
    out$Term <- .jr_label(out$Term, map)
    .je_c(if (any(grepl("✻", out$Term, fixed = TRUE))) "<p>Main effects are tested without the interactions that contain them (Type II).</p>",
          .je_table(out))
}
