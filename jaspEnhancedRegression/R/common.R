#' @importFrom jmvcore .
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

.je_vovk_sellke <- function(p) {
    ifelse(p >= 1 / exp(1), 1, 1 / (-exp(1) * p * log(p)))
}

`%||%` <- function(x, y) {
    if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) y else x
}

# The status box only shows notes the reader needs; with none it is hidden
.je_status <- function(self, ...) {
    txt <- paste0(..., collapse = "")
    self$results$status$setContent(txt)
    self$results$status$setVisible(nzchar(txt))
}

.je_normality <- function(res) {
    if (length(res) < 3 || length(res) > 5000)
        return(.je_c("<p>Shapiro-Wilk normality test skipped (n outside 3-5000).</p>"))
    sh <- stats::shapiro.test(res)
    .je_c("<h4>Normality of Residuals (Shapiro-Wilk)</h4>", .je_table(data.frame(
        Test = "Shapiro-Wilk", W = unname(sh$statistic), p = sh$p.value
    )))
}

