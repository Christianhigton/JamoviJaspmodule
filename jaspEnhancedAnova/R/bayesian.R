# Bayesian ANOVA (BayesFactor). Not connected to any option in this build.

# ── Item 1: Bayesian ANOVA via BayesFactor ────────────────────────────────────

.je_bayesian_anova <- function(dat, dep, factors, covs, options) {
    if (!requireNamespace("BayesFactor", quietly = TRUE))
        return(paste0(
            "<p><strong>BayesFactor not installed.</strong> Install it with ",
            "<code>install.packages('BayesFactor')</code> to run Bayesian ANOVA.</p>"
        ))

    if (length(factors) == 0)
        return("<p>Bayesian ANOVA requires at least one fixed factor.</p>")

    rhs_terms <- c(factors, covs)
    formula   <- .je_formula(dep, rhs_terms)

    bf_result <- tryCatch(
        BayesFactor::anovaBF(
            formula       = formula,
            data          = dat,
            whichModels   = "withmain",
            progress      = FALSE
        ),
        error = function(e) e
    )

    if (inherits(bf_result, "error"))
        return(paste0(
            "<p>BayesFactor::anovaBF failed: <em>", .je_escape(bf_result$message), "</em></p>"
        ))

    .je_bayesian_anova_html(bf_result, dep)
}

.je_bayesian_anova_html <- function(bf_result, dep) {
    tab <- tryCatch({
        s  <- summary(bf_result)
        # BayesFactor summary returns a data.frame with rownames = model names
        df <- as.data.frame(s)
        df$Model <- rownames(df)
        rownames(df) <- NULL
        df
    }, error = function(e) NULL)

    if (is.null(tab)) {
        # Fallback: extract from the BFBayesFactor object directly
        tab <- tryCatch({
            bfs   <- as.vector(bf_result)
            nms   <- names(bf_result)
            errs  <- attr(bf_result, "error") %||% rep(NA_real_, length(bfs))
            data.frame(
                Model    = nms,
                `BF10`   = .je_num(bfs),
                `log(BF)`= .je_num(log(bfs)),
                `±Error%`= .je_num(errs * 100),
                check.names = FALSE
            )
        }, error = function(e) NULL)
    } else {
        # Normalise column names from summary output
        col_bf  <- intersect(c("bf", "BF", "Bayes factor", "bayes.factor"), names(tab))[1]
        col_err <- intersect(c("error", "Error", "error%"), names(tab))[1]
        out <- data.frame(Model = tab$Model, check.names = FALSE)
        if (!is.na(col_bf))  out$BF10     <- .je_num(as.numeric(tab[[col_bf]]))
        if (!is.na(col_bf))  out$`log(BF)`<- .je_num(log(pmax(1e-300, as.numeric(tab[[col_bf]]))))
        if (!is.na(col_err)) out$`±Error%`<- .je_num(as.numeric(tab[[col_err]]) * 100)
        tab <- out
    }

    # Best model BF against null
    best_note <- tryCatch({
        bfs <- as.vector(bf_result)
        best_idx <- which.max(bfs)
        paste0("<p>Best model: <strong>", .je_escape(names(bf_result)[best_idx]),
               "</strong> — BF<sub>10</sub> = ", .je_fmt(bfs[best_idx]),
               " (vs null model).</p>")
    }, error = function(e) "")

    # Inclusion BFs (averaging over models that include each predictor)
    inclusion_note <- tryCatch({
        inc <- BayesFactor::generalTestBF(bf_result)
        inc_df <- as.data.frame(inc)
        inc_df$Predictor <- rownames(inc_df)
        rownames(inc_df) <- NULL
        col_bf <- intersect(c("bf", "BF", "Bayes factor"), names(inc_df))[1]
        if (!is.na(col_bf)) {
            out <- data.frame(
                Predictor = inc_df$Predictor,
                `Incl BF` = .je_num(as.numeric(inc_df[[col_bf]])),
                check.names = FALSE
            )
            .je_c("<h5>Inclusion Bayes Factors</h5>", .je_table(out))
        } else ""
    }, error = function(e) "")

    .je_c(
        "<h4>Bayesian ANOVA (BayesFactor)</h4>",
        "<p>All BF values are relative to the null model (intercept only).</p>",
        best_note,
        if (!is.null(tab) && nrow(tab) > 0) .je_table(tab) else "",
        inclusion_note
    )
}

.je_bayesian_rm_anova <- function(long, factor_list, between, options) {
    if (!requireNamespace("BayesFactor", quietly = TRUE))
        return(paste0(
            "<p><strong>BayesFactor not installed.</strong> ",
            "Install with <code>install.packages('BayesFactor')</code>.</p>"
        ))

    factor_names <- vapply(factor_list, function(f) f$name, character(1))
    rhs_terms    <- c(factor_names, between, "Subject")
    formula      <- .je_formula("Value", rhs_terms)

    bf_result <- tryCatch(
        BayesFactor::anovaBF(
            formula       = formula,
            data          = long,
            whichRandom   = "Subject",
            whichModels   = "withmain",
            progress      = FALSE
        ),
        error = function(e) e
    )

    if (inherits(bf_result, "error"))
        return(paste0("<p>BayesFactor::anovaBF failed: <em>",
                      .je_escape(bf_result$message), "</em></p>"))

    .je_bayesian_anova_html(bf_result, "Value")
}

