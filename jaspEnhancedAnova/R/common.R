#' @importFrom jmvcore .
.je_about_html <- function(source_repo) {
    paste0(
        "<h3>JASP Enhanced for jamovi</h3>",
        "<p>This module adapts functionality from open-source JASP analyses ",
        "while providing a jamovi-native user experience.</p>",
        "<p>Designed for users who prefer the workflow and usability of jamovi ",
        "while retaining the extensive analytical capabilities available in JASP.</p>",
        "<p>Please cite both jamovi and JASP when using this module.</p>",
        "<h4>References</h4>",
        "<p>The jamovi project. jamovi [Computer Software]. ",
        "https://www.jamovi.org</p>",
        "<p>JASP Team. JASP [Computer Software]. https://jasp-stats.org</p>",
        "<p>Adapted from: ", source_repo, "</p>"
    )
}

.je_pending_html <- function(analysis, upstream) {
    paste0(
        "<p><strong>", analysis, " is scaffolded but not implemented yet.</strong></p>",
        "<p>The upstream JASP implementation has been identified at <code>",
        upstream, "</code>. The next step is to port options, calculations, ",
        "tables, plots, diagnostics, Bayesian behavior where applicable, and ",
        "verification tests without dropping functionality.</p>"
    )
}


# Columns used as numbers. A column of whole numbers set to Nominal or Ordinal
# in jamovi arrives as a factor; use its values rather than failing.
.je_numeric_columns <- function(dat, cols) {
    for (v in intersect(cols, names(dat)))
        if (!is.numeric(dat[[v]])) dat[[v]] <- jmvcore::toNumeric(dat[[v]])
    dat
}

# ── Variable names in formulas ────────────────────────────────────────────────
# jamovi column names may hold spaces or symbols, so never paste them into a
# formula unquoted.

# Quote names for use in a formula, only where R needs it
.je_bq <- function(x) {
    vapply(x, function(n) paste(deparse(as.name(n), backtick = TRUE), collapse = ""),
           character(1), USE.NAMES = FALSE)
}

# dep ~ a <sep> b <sep> ...
.je_formula <- function(dep, rhs, sep = " + ") {
    stats::as.formula(paste(.je_bq(dep), "~", paste(.je_bq(rhs), collapse = sep)))
}

# Remove the quoting again from model term labels
.je_unquote <- function(x) gsub("`", "", trimws(x), fixed = TRUE)

# Quote the variable names inside a typed model term such as "my factor * age"
.je_quote_term_text <- function(term, vars) {
    if (term %in% vars) return(.je_bq(term))
    esc <- gsub("([][{}()+*^$|\\\\?.-])", "\\\\\\1", vars[order(-nchar(vars))])
    pat <- paste0("`[^`]*`|(?<![\\w.])(?:", paste(esc, collapse = "|"), ")(?![\\w.])")
    m <- gregexpr(pat, term, perl = TRUE)
    regmatches(term, m) <- lapply(regmatches(term, m), function(hits)
        ifelse(startsWith(hits, "`"), hits, if (length(hits)) .je_bq(hits) else hits))
    term
}

# emmeans() that copes with any variable name. emmeans treats names as regular
# expressions and "$" / "[[" as extraction, so when a name has such characters
# the model is refitted under safe names and the real names are put back.
.je_emmeans <- function(fit, specs, by = NULL, mult.levs = NULL) {
    run <- function(fit, specs, by, mult.levs) {
        args <- list(fit, specs = specs, by = by, data = fit$call$data)
        if (!is.null(mult.levs)) args$mult.levs <- mult.levs
        do.call(emmeans::emmeans, args)
    }
    data <- fit$call$data
    vars <- unique(c(all.vars(stats::formula(fit)), names(mult.levs)))
    if (!any(grepl("[][$(){}|*+?^\\\\]", vars)))
        return(run(fit, specs, by, mult.levs))

    safe   <- stats::setNames(paste0("jeVar", seq_along(vars), "x"), vars)
    rename <- function(x) if (is.null(x)) NULL else unname(ifelse(x %in% vars, safe[x], x))
    restore <- function(x) if (is.null(x)) NULL else {
        hit <- match(x, safe)
        ifelse(is.na(hit), x, vars[hit])
    }
    args <- list(formula = do.call(substitute, list(stats::formula(fit), lapply(safe, as.name))))
    args$formula <- stats::as.formula(args$formula)
    names(data) <- rename(names(data))
    args$data <- data
    if (!is.null(fit$call$weights)) args$weights <- fit$call$weights
    if (!is.null(fit$contrasts) && length(fit$call$contrasts))
        args$contrasts <- stats::setNames(fit$call$contrasts, rename(names(fit$call$contrasts)))
    if (!is.null(mult.levs)) names(mult.levs) <- rename(names(mult.levs))
    .je_emm_restore(run(do.call(stats::lm, args), rename(specs), rename(by), mult.levs), restore)
}

# Put the real variable names back into an emmeans grid
.je_emm_restore <- function(emm, restore) {
    names(emm@grid)    <- restore(names(emm@grid))
    names(emm@levels)  <- restore(names(emm@levels))
    emm@misc$pri.vars  <- restore(emm@misc$pri.vars)
    emm@misc$by.vars   <- restore(emm@misc$by.vars)
    emm
}

# An emmeans result as a data frame. When no mean in it can be estimated (empty
# cells) emmeans names the columns z.ratio and asymp.LCL instead of t.ratio and
# lower.CL, so give them one set of names.
.je_emm_df <- function(x) {
    d   <- as.data.frame(x)
    map <- c(z.ratio = "t.ratio", asymp.LCL = "lower.CL", asymp.UCL = "upper.CL")
    hit <- names(d) %in% names(map)
    names(d)[hit] <- map[names(d)[hit]]
    d
}

.je_empty_cells_note <- paste0(
    "Blank rows could not be estimated because some combinations of factor levels have no cases. ",
    "Remove very small groups, or leave the interactions out under Model terms.")

# ── Keeping one failed section from losing the rest ───────────────────────────
# An uncaught error makes jamovi drop every table of the analysis, so an
# optional section that fails is replaced by a short message.
.je_try <- function(label, expr) {
    tryCatch(expr, error = function(e)
        paste0("<p>", .je_escape(label), " could not be calculated: ", .je_escape(conditionMessage(e)), "</p>"))
}

# Message when a factor has fewer than two levels among the cases used, else NULL
.je_one_level <- function(dat, factors) {
    bad <- Filter(function(f) nlevels(droplevels(as.factor(dat[[f]]))) < 2, factors)
    if (length(bad) == 0) return(NULL)
    paste0(paste0("'", bad, "'", collapse = ", "), if (length(bad) == 1) " has" else " have",
           " only one level among the complete cases. A factor needs at least two.")
}

# ── Saving residuals and predictions to the data ──────────────────────────────
# The Output ticks in the Export section decide what is saved; `residuals` takes
# the residual type ("raw", "standard" or "student").
.je_save_outputs <- function(self, row_nums, residuals, predictions) {
    o <- self$options
    r <- self$results
    if (isTRUE(o$residsOV) && r$residsOV$isNotFilled()) {
        r$residsOV$setRowNums(row_nums)
        r$residsOV$setValues(residuals(as.character(o$residualsSavedToDataType %||% "raw")))
    }
    if (isTRUE(o$predictOV) && r$predictOV$isNotFilled()) {
        r$predictOV$setRowNums(row_nums)
        r$predictOV$setValues(predictions())
    }
}
