#' @importFrom jmvcore .
enhancedCorrelationClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedCorrelationClass",
    inherit = enhancedCorrelationBase,
    private = list(
        .run = function() {
            o <- self$options
            r <- self$results
            r$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspRegression"))
            wait <- function(msg) .jr_pending(self, msg, "correlations", .je_blank_row(c("Variable 1", "Variable 2"), c("r", "p")))

            vars <- unique(.je_chr_vec(o$variables))
            ctrl <- setdiff(.je_chr_vec(o$partialOut), vars)
            if (length(vars) < 2) return(wait("Select at least two variables."))
            methods <- c("pearson", "spearman", "kendall")
            methods <- methods[vapply(methods, function(m) isTRUE(o[[m]]), NA)]
            if (length(methods) == 0) return(wait("Tick at least one correlation coefficient."))

            dat <- .jr_corr_data(self$data, c(vars, ctrl), o$missing == "listwise")
            level <- .jr_level(o)
            alt   <- as.character(o$alternative)
            pairs <- utils::combn(length(vars), 2)
            rows  <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
                a <- vars[pairs[1, k]]; b <- vars[pairs[2, k]]
                d <- dat[stats::complete.cases(dat[c(a, b, ctrl)]), , drop = FALSE]
                do.call(rbind, lapply(methods, function(m)
                    data.frame(i = pairs[1, k], j = pairs[2, k], v1 = a, v2 = b, method = m,
                               .jr_cor(d[[a]], d[[b]], d[ctrl], m, alt, level))))
            }))

            undefined <- any(is.na(rows$r))
            .je_status(self,
                if (o$missing == "listwise" && nrow(dat) < nrow(self$data)) paste0("<p>", nrow(self$data) - nrow(dat), " cases were left out because of missing values.</p>"),
                if (undefined) "<p>Blank correlations could not be computed: there are too few cases, or a variable does not vary.</p>")
            notes <- .jr_corr_notes(o, alt, ctrl, level)
            .je_fill(r$correlations, .je_try("Correlations", .je_c(notes, .je_table(
                if (o$layout == "matrix") .jr_corr_matrix(rows, vars, methods, o, alt) else .jr_corr_pairs(rows, methods, o, length(ctrl) > 0)))))
            .je_fill(r$descriptivesSection, if (isTRUE(o$descriptives)) .je_try("Descriptive statistics", .je_table(do.call(rbind, lapply(c(vars, ctrl), function(v) {
                x <- dat[[v]][!is.na(dat[[v]])]
                data.frame(Variable = v, N = length(x), Missing = sum(is.na(dat[[v]])), Mean = mean(x), SD = stats::sd(x), Median = stats::median(x), Minimum = .je_num(min(x)), Maximum = .je_num(max(x)))
            })))))
            .je_fill(r$assumptions, .je_c(
                if (isTRUE(o$normality)) .je_try("Normality tests", .jr_corr_normality(dat, vars)),
                if (isTRUE(o$multivariateNormality)) .je_try("Multivariate normality test", .jr_corr_mv_normality(dat, vars))))
            .jr_plot(r$plots, o$plots, list(data = dat[vars], method = methods[1]))
            .jr_plot(r$heatmap, o$heatmap, list(vars = vars, rows = rows[rows$method == methods[1], c("v1", "v2", "r", "p")], label = .jr_corr_symbol(methods[1], length(ctrl) > 0)))
            .je_fill(r$apa, if (isTRUE(o$apaReport)) .je_try("APA text", .jr_corr_apa(rows, methods, ctrl, alt, level)))
            f <- paste0("data[[", deparse(vars[1]), "]], data[[", deparse(vars[2]), "]]")
            r$reproducibility$setContent(paste0(sub("the final model", "the first correlation", .jr_repro_html(
                if (length(ctrl)) c("# partial correlation from the residuals", paste0("z <- as.matrix(data[", paste(deparse(ctrl), collapse = ""), "])"),
                    paste0("cor(resid(lm(data[[", deparse(vars[1]), "]] ~ z)), resid(lm(data[[", deparse(vars[2]), "]] ~ z)))")) else
                paste0("cor.test(", f, ", method = \"", methods[1], "\", alternative = \"", c(twoSided = "two.sided", greater = "greater", less = "less")[[alt]], "\")")))))
        },
        .plots   = function(image, ggtheme, theme, ...) .jr_render(image, .jr_draw_pairs, ggtheme, theme),
        .heatmap = function(image, ggtheme, theme, ...) .jr_render(image, .jr_draw_heatmap, ggtheme, theme)
    )
)

.jr_corr_data <- function(data, vars, listwise) {
    dat <- .je_numeric_columns(as.data.frame(data)[, vars, drop = FALSE], vars)
    for (v in vars) { dat[[v]] <- as.numeric(dat[[v]]); dat[[v]][!is.finite(dat[[v]])] <- NA }
    if (listwise) dat <- dat[stats::complete.cases(dat), , drop = FALSE]
    dat
}

# One correlation, partial when z has columns
.jr_cor <- function(x, y, z, method, alt, level) {
    n <- length(x); g <- ncol(z)
    none <- data.frame(n = n, r = NA_real_, p = NA_real_, lo = NA_real_, hi = NA_real_, z = NA_real_, cov = NA_real_)
    if (n < g + 3 || stats::sd(x) == 0 || stats::sd(y) == 0) return(none)
    side <- c(twoSided = "two.sided", greater = "greater", less = "less")[[alt]]
    if (g > 0) {
        m <- as.matrix(cbind(x, y, z))
        R <- suppressWarnings(stats::cor(m, method = method))
        if (anyNA(R) || rcond(R) < 1e-12) return(none)
        P <- solve(R)
        r <- -P[1, 2] / sqrt(P[1, 1] * P[2, 2])
    } else r <- stats::cor(x, y, method = method)
    r <- max(-1, min(1, r))
    ne <- n - g
    if (g == 0) p <- suppressWarnings(stats::cor.test(x, y, method = method, alternative = side)$p.value) else {
        stat <- if (method == "kendall") r / sqrt(2 * (2 * ne + 5) / (9 * ne * (ne - 1))) else r * sqrt((ne - 2) / (1 - r^2))
        cdf  <- if (method == "kendall") stats::pnorm else function(q, ...) stats::pt(q, ne - 2, ...)
        p <- switch(side, two.sided = 2 * cdf(-abs(stat)), greater = cdf(stat, lower.tail = FALSE), less = cdf(stat))
    }
    # Fisher's z with the standard error suited to each coefficient
    v <- switch(method, pearson = 1 / (ne - 3), spearman = (1 + r^2 / 2) / (ne - 3), kendall = .437 / (ne - 4))
    lo <- hi <- NA_real_
    if (is.finite(v) && v > 0 && abs(r) < 1) {
        q <- stats::qnorm(if (side == "two.sided") .5 + level / 2 else level) * sqrt(v)
        lo <- if (side == "less") -1 else tanh(atanh(r) - q)
        hi <- if (side == "greater") 1 else tanh(atanh(r) + q)
    }
    data.frame(n = n, r = r, p = p, lo = lo, hi = hi, z = .je_num(atanh(r)), cov = if (g == 0 && method == "pearson") stats::cov(x, y) else NA_real_)
}

.jr_corr_symbol <- function(m, partial = FALSE)
    paste0(if (partial) "Partial ", unname(c(pearson = "Pearson's r", spearman = "Spearman's rho", kendall = "Kendall's tau-b")[m]))

.jr_corr_notes <- function(o, alt, ctrl, level) paste0(
    if (length(ctrl)) paste0("<p>Controlling for ", .je_escape(paste(ctrl, collapse = ", ")), ".</p>"),
    if (alt != "twoSided") paste0("<p>All tests are one-tailed, for ", if (alt == "greater") "positive" else "negative", " correlation.</p>"),
    if (isTRUE(o$flag)) "<p>* p &lt; .05, ** p &lt; .01, *** p &lt; .001. The p-values are not corrected for the number of correlations.</p>",
    if (isTRUE(o$ci)) paste0("<p>Confidence intervals are ", .jr_pct(level), ", from Fisher's z", if (isTRUE(o$spearman) || isTRUE(o$kendall)) " (approximate for rho and tau)", ".</p>"),
    if (isTRUE(o$covariance) && (!isTRUE(o$pearson) || length(ctrl))) "<p>Covariance is shown with Pearson's r, without control variables.</p>",
    if (isTRUE(o$vovkSellke)) .jr_vs_note)

.jr_stars <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ""))))

.jr_corr_pairs <- function(rows, methods, o, partial) {
    d <- data.frame(`Variable 1` = rows$v1, `Variable 2` = rows$v2, check.names = FALSE)
    if (length(methods) > 1) d$Coefficient <- .jr_corr_symbol(rows$method, partial)
    if (isTRUE(o$n)) d$N <- rows$n
    d[[if (length(methods) == 1) .jr_corr_symbol(methods, partial) else "Estimate"]] <- rows$r
    if (isTRUE(o$flag)) d$`Sig.` <- .jr_stars(rows$p)
    if (isTRUE(o$sig)) d$p <- rows$p
    if (isTRUE(o$vovkSellke)) d$`VS-MPR` <- .je_num(.je_vovk_sellke(rows$p))
    if (isTRUE(o$ci)) { d$Lower <- rows$lo; d$Upper <- rows$hi }
    if (isTRUE(o$fisherZ)) d$`Fisher's z` <- rows$z
    if (isTRUE(o$covariance)) d$Covariance <- rows$cov
    d
}

# Lower triangle, one line per statistic. Cells are text so that the lines can
# hold different things.
.jr_corr_matrix <- function(rows, vars, methods, o, alt) {
    stats <- list()
    for (m in methods) {
        s <- .jr_corr_symbol(m, FALSE)
        add <- function(label, f) stats[[length(stats) + 1]] <<- list(m = m, label = label, f = f)
        add(s, function(d) paste0(.je_fmt(d$r), if (isTRUE(o$flag)) .jr_stars(d$p)))
        if (isTRUE(o$sig)) add("p-value", function(d) .je_p(d$p))
        if (isTRUE(o$vovkSellke)) add("VS-MPR", function(d) .je_fmt(.je_vovk_sellke(d$p)))
        if (isTRUE(o$ci)) { add("Upper CI", function(d) .je_fmt(d$hi)); add("Lower CI", function(d) .je_fmt(d$lo)) }
        if (isTRUE(o$fisherZ)) add("Fisher's z", function(d) .je_fmt(d$z))
        if (isTRUE(o$covariance) && m == "pearson") add("Covariance", function(d) .je_fmt(d$cov))
    }
    if (isTRUE(o$n)) stats <- c(stats, list(list(m = methods[1], label = "N", f = function(d) as.character(d$n))))
    cols <- paste0("c", seq_along(vars))
    out <- do.call(rbind, lapply(seq_along(vars), function(a) {
        cells <- lapply(seq_along(vars), function(b) vapply(stats, function(s) {
            if (b == a) return("—")
            if (b > a) return("")
            s$f(rows[rows$i == b & rows$j == a & rows$method == s$m, ])
        }, ""))
        data.frame(Variable = c(vars[a], rep("", length(stats) - 1)), Statistic = vapply(stats, `[[`, "", "label"),
                   stats::setNames(cells, cols))
    }))
    attr(out, "titles") <- c(as.list(stats::setNames(vars, cols)), Statistic = "")
    out
}

.jr_corr_normality <- function(dat, vars) .je_c("<h4>Normality of Each Variable (Shapiro-Wilk)</h4>", .je_table(do.call(rbind, lapply(vars, function(v) {
    x  <- dat[[v]][!is.na(dat[[v]])]
    ok <- length(x) >= 3 && length(x) <= 5000 && stats::sd(x) > 0
    s  <- if (ok) stats::shapiro.test(x)
    data.frame(Variable = v, N = length(x), W = if (ok) unname(s$statistic) else NA_real_, p = if (ok) s$p.value else NA_real_)
}))))

# Royston's multivariate form: Shapiro-Wilk on the cases' distances
.jr_corr_mv_normality <- function(dat, vars) {
    m <- t(as.matrix(dat[stats::complete.cases(dat[vars]), vars]))
    head <- "<h4>Multivariate Normality (Shapiro-Wilk)</h4>"
    if (ncol(m) < 4 || ncol(m) > 5000) return(paste0(head, "<p>The test needs 4 to 5000 complete cases.</p>"))
    s <- mvnormtest::mshapiro.test(m)
    .je_c(head, .je_table(data.frame(Test = "Shapiro-Wilk", N = ncol(m), W = unname(s$statistic), p = s$p.value)))
}

.jr_draw_pairs <- function(state, ggtheme, theme) {
    d <- state$data
    if (ncol(d) > 8) d <- d[1:8]
    labs <- names(d)
    names(d) <- paste0("v", seq_along(d))
    panel <- function(data, mapping, ...) ggplot2::ggplot(data, mapping) +
        ggplot2::geom_point(colour = theme$color[1], alpha = .5, size = 1.2, na.rm = TRUE) +
        ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = theme$color[2], linewidth = .7, na.rm = TRUE)
    dens <- function(data, mapping, ...) ggplot2::ggplot(data, mapping) +
        ggplot2::geom_density(fill = theme$fill[2], colour = theme$color[1], na.rm = TRUE)
    txt <- function(data, mapping, ...) {
        r <- suppressWarnings(stats::cor(rlang::eval_tidy(mapping$x, data), rlang::eval_tidy(mapping$y, data), use = "complete.obs", method = state$method))
        ggplot2::ggplot() + ggplot2::annotate("text", x = .5, y = .5, size = 5, label = sub("NA", "", .je_fmt(r))) + ggplot2::theme_void()
    }
    print(GGally::ggpairs(d, columnLabels = labs, lower = list(continuous = panel), diag = list(continuous = dens),
                          upper = list(continuous = txt), progress = FALSE) + ggtheme)
    TRUE
}

.jr_draw_heatmap <- function(state, ggtheme, theme) {
    d <- rbind(state$rows[c("v1", "v2", "r")], stats::setNames(state$rows[c("v2", "v1", "r")], c("v1", "v2", "r")))
    d$v1 <- factor(d$v1, levels = state$vars)
    d$v2 <- factor(d$v2, levels = rev(state$vars))
    ggplot2::ggplot(d, ggplot2::aes(x = v1, y = v2, fill = r)) + ggplot2::geom_tile(colour = "white") +
        ggtheme +    # first, as jamovi's theme brings its own discrete fill scale
        ggplot2::geom_text(ggplot2::aes(label = .je_fmt(r, 2)), colour = ifelse(is.na(d$r) | abs(d$r) < .6, "black", "white")) +
        ggplot2::scale_fill_gradient2(limits = c(-1, 1), low = "#B2452F", mid = "#F4F4F2", high = "#2B6CA3", na.value = "grey85") +
        ggplot2::scale_x_discrete(drop = FALSE) + ggplot2::scale_y_discrete(drop = FALSE) +
        ggplot2::labs(x = NULL, y = NULL, fill = state$label) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
}

.jr_corr_apa <- function(rows, methods, ctrl, alt, level) {
    d <- rows[!is.na(rows$p), ]
    if (nrow(d) == 0) return("<p>No correlation could be computed.</p>")
    e <- .je_escape
    shown <- utils::head(d, 15)
    txt <- vapply(seq_len(nrow(shown)), function(i) {
        s  <- shown[i, ]
        sz <- if (abs(s$r) >= .5) "strong" else if (abs(s$r) >= .3) "moderate" else "weak"
        st <- if (s$method == "pearson") paste0("<em>r</em>(", s$n - 2 - length(ctrl), ")") else if (s$method == "spearman") paste0("<em>r</em><sub>s</sub>(", s$n - 2 - length(ctrl), ")") else "<em>τ</em><sub>b</sub>"
        paste0("There was a ", if (s$p < .05) paste0("significant ", sz, if (s$r > 0) " positive" else " negative") else "non-significant",
               if (length(ctrl)) " partial", " correlation between ", e(s$v1), " and ", e(s$v2), ", ", st, " = ", .jr_apa_num(s$r),
               if (!is.na(s$lo)) paste0(", ", .jr_pct(level), " CI [", .jr_apa_num(s$lo), ", ", .jr_apa_num(s$hi), "]"), ", <em>p</em> ", .je_p_stat(s$p), ".")
    }, "")
    paste0("<p>", paste(.jr_corr_symbol(methods), collapse = ", "), if (length(ctrl)) " partial", " correlations were computed",
           if (length(ctrl)) paste0(", controlling for ", e(paste(ctrl, collapse = ", "))), if (alt != "twoSided") " (one-tailed)", ". ", paste(txt, collapse = " "),
           if (nrow(d) > 15) paste0(" The first 15 of ", nrow(d), " correlations are described; see the table for the rest."), "</p>",
           "<p>Strength uses Cohen's guidelines: .10 weak, .30 moderate, .50 strong.</p>")
}
