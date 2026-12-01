# ── Contrasts (JASP definitions) ──────────────────────────────────────────────

# Named list of weights over the levels of one factor
.je_contrast_weights <- function(type, levs) {
    k <- length(levs)
    if (k < 2) return(list())
    unit <- function(i) as.numeric(seq_len(k) == i)
    avg  <- function(i) as.numeric(seq_len(k) %in% i) / length(i)
    lab  <- function(i) paste(levs[i], collapse = ", ")
    make <- function(idx, w, l) stats::setNames(lapply(idx, w), vapply(idx, l, character(1)))
    switch(type,
        # each level (after the first) against the grand mean
        deviation  = make(2:k, function(i) unit(i) - avg(1:k), function(i) paste(lab(i), "-", lab(1:k))),
        # each level against the first
        simple     = make(2:k, function(i) unit(i) - unit(1), function(i) paste(lab(i), "-", lab(1))),
        # each level against the mean of the previous levels
        difference = make(2:k, function(i) unit(i) - avg(1:(i - 1)), function(i) paste(lab(i), "-", lab(1:(i - 1)))),
        # each level against the mean of the following levels
        helmert    = make(1:(k - 1), function(i) unit(i) - avg((i + 1):k), function(i) paste(lab(i), "-", lab((i + 1):k))),
        # each level against the next
        repeated   = make(1:(k - 1), function(i) unit(i) - unit(i + 1), function(i) paste(lab(i), "-", lab(i + 1))),
        polynomial = {
            m <- stats::contr.poly(k)
            nm <- c("linear", "quadratic", "cubic", "quartic", "quintic")
            stats::setNames(lapply(seq_len(k - 1), function(i) m[, i]),
                            ifelse(seq_len(k - 1) <= 5, nm[seq_len(k - 1)], paste0("degree ", seq_len(k - 1))))
        },
        list()
    )
}

# d_sd: function(weights) giving the SD that standardises each contrast
.je_contrast_table <- function(emm, fac, levs, options, d_sd = NULL) {
    type <- as.character(options$contrastType)
    w    <- .je_contrast_weights(type, levs)
    if (length(w) == 0) return(NULL)
    ct  <- emmeans::contrast(emm, method = w, adjust = "none")
    res <- as.data.frame(ct)
    out <- data.frame(Comparison = names(w), Estimate = res$estimate, SE = res$SE, df = res$df,
                      t = res$t.ratio, p = res$p.value, check.names = FALSE)
    if (isTRUE(options$contrastCi)) {
        ci <- as.data.frame(stats::confint(ct, level = (options$contrastCiLevel %||% 95) / 100, adjust = "none"))
        out$Lower <- ci$lower.CL
        out$Upper <- ci$upper.CL
    }
    if (isTRUE(options$contrastEffectSize) && !is.null(d_sd))
        out$`Cohen's d` <- out$Estimate / vapply(w, d_sd, numeric(1))
    .je_c("<h4>", .je_escape(paste0(toupper(substr(type, 1, 1)), substr(type, 2, nchar(type)))),
          " contrasts: ", .je_escape(fac), "</h4>", .je_table(out))
}

.je_contrasts <- function(dat, dep, factors, fit, options) {
    if (as.character(options$contrastType %||% "none") == "none") return(NULL)
    if (length(factors) == 0) return("<p>Contrasts require at least one fixed factor.</p>")
    chunks <- character()
    for (fac in factors) {
        tab <- tryCatch(
            .je_contrast_table(.je_emmeans(fit, fac), fac, levels(droplevels(dat[[fac]])), options,
                               d_sd = function(w) stats::sigma(fit)),
            error = function(e) paste0("<p>Contrasts for ", .je_escape(fac), " could not be calculated.</p>"))
        chunks <- .je_c(chunks, tab)
    }
    chunks
}

# Within-subject contrasts are standardised by the SD of the subjects' contrast
# scores (dz), between-subject contrasts by the SD of the subjects' means.
.je_rm_contrasts <- function(rm_fit, between, options) {
    if (as.character(options$contrastType %||% "none") == "none") return(NULL)
    res <- as.matrix(stats::residuals(rm_fit$mlm_fit))
    sd_of <- function(v) sqrt(sum((res %*% v)^2) / stats::df.residual(rm_fit$mlm_fit))
    chunks <- character()
    for (f in rm_fit$factor_list) {
        d_sd <- function(w) {
            v <- 1
            for (g in rm_fit$factor_list)
                v <- kronecker(v, if (g$name == f$name) w else rep(1 / length(g$levels), length(g$levels)))
            sd_of(v)
        }
        chunks <- .je_c(chunks, .je_contrast_table(.je_rm_emmeans(rm_fit, f$name), f$name, f$levels, options, d_sd))
    }
    for (b in between) {
        levs <- levels(rm_fit$mlm_fit$model[[b]])
        if (is.null(levs)) next
        chunks <- .je_c(chunks, .je_contrast_table(
            .je_rm_emmeans(rm_fit, b), b, levs, options,
            d_sd = function(w) sd_of(rep(1 / ncol(res), ncol(res)))))
    }
    chunks
}
