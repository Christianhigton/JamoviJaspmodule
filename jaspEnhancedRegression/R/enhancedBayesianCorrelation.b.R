#' @importFrom jmvcore .
enhancedBayesianCorrelationClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedBayesianCorrelationClass",
    inherit = enhancedBayesianCorrelationBase,
    private = list(
        .run = function() {
            o <- self$options
            r <- self$results
            r$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspRegression"))
            wait <- function(msg) .jr_pending(self, msg, "correlations", .je_blank_row(c("Variable 1", "Variable 2"), c("r", "BF10")))
            vars <- unique(.je_chr_vec(o$variables))
            if (length(vars) < 2) return(wait("Select at least two variables."))
            methods <- c("pearson", "kendall")
            methods <- methods[vapply(methods, function(m) isTRUE(o[[m]]), NA)]
            if (length(methods) == 0) return(wait("Tick at least one correlation coefficient."))

            bf    <- as.character(o$bfType)
            alt   <- as.character(o$alternative)
            level <- .jr_level(o)
            dat   <- .jr_corr_data(self$data, vars, o$missing == "listwise")
            pairs <- utils::combn(vars, 2)
            fits  <- unlist(lapply(seq_len(ncol(pairs)), function(k) lapply(methods, function(m) {
                d <- dat[stats::complete.cases(dat[pairs[, k]]), pairs[, k]]
                e <- .jr_cor(d[[1]], d[[2]], d[character()], m, "twoSided", .95)
                b <- if (!is.na(e$r) && nrow(d) > 3 && abs(e$r) < 1 - 1e-10) .jr_bayes_cor(e$r, nrow(d), o$priorWidth, alt, m, level)
                list(v1 = pairs[1, k], v2 = pairs[2, k], method = m, n = nrow(d), r = e$r, b = b)
            })), recursive = FALSE)
            get <- function(f) vapply(fits, f, 1)
            num <- function(nm) get(function(f) f$b[[nm]] %||% NA_real_)

            tab <- data.frame(`Variable 1` = vapply(fits, `[[`, "", "v1"), `Variable 2` = vapply(fits, `[[`, "", "v2"), check.names = FALSE)
            if (length(methods) > 1) tab$Coefficient <- .jr_corr_symbol(vapply(fits, `[[`, "", "method"))
            if (isTRUE(o$n)) tab$N <- get(function(f) f$n)
            tab[[if (length(methods) == 1) .jr_corr_symbol(methods) else "Estimate"]] <- get(function(f) f$r)
            tab$BF10 <- .jr_bf_show(num("logbf"), bf)
            if (isTRUE(o$posterior)) { tab$`Posterior median` <- num("median"); tab$Lower <- num("lower"); tab$Upper <- num("upper") }
            attr(tab, "bayes") <- TRUE
            side <- c(twoSided = "", greater = "₊", less = "₋")[[alt]]
            attr(tab, "titles") <- list(BF10 = if (nzchar(side)) c(bf10 = paste0("BF", side, "₀"), bf01 = paste0("BF₀", side), logbf10 = paste0("Log(BF", side, "₀)"))[[bf]] else .jr_bf_title[[bf]])
            .je_status(self, if (anyNA(num("logbf"))) "<p>Blank rows could not be computed: there are too few cases, a variable does not vary, or the correlation is exactly 1 or -1.</p>")
            .je_fill(r$correlations, .je_try("Correlations", .je_c(paste0(
                "<p>Stretched beta prior, width ", o$priorWidth, ".</p>",
                if (alt != "twoSided") paste0("<p>The alternative hypothesis is a ", if (alt == "greater") "positive" else "negative", " correlation.</p>"),
                if (isTRUE(o$posterior)) paste0("<p>", .jr_pct(level), " credible intervals.</p>")), .je_table(tab))))
            .je_fill(r$descriptivesSection, if (isTRUE(o$descriptives)) .je_try("Descriptive statistics", .je_table(do.call(rbind, lapply(vars, function(v) {
                x <- dat[[v]][!is.na(dat[[v]])]
                data.frame(Variable = v, N = length(x), Mean = mean(x), SD = stats::sd(x), Median = stats::median(x))
            })))))

            ok <- utils::head(Filter(function(f) !is.null(f$b), fits), 9)
            panel <- function(f) paste0(f$v1, " - ", f$v2, if (length(methods) > 1) paste0("\n", .jr_corr_symbol(f$method)))
            .jr_plot(r$posteriorPlot, o$posteriorPlot && length(ok) > 0, do.call(rbind, lapply(ok, function(f) {
                x <- seq(if (alt == "greater") 0 else -.998, if (alt == "less") 0 else .998, length.out = 400)
                rbind(data.frame(x = x, y = stats::approx(f$b$x, f$b$density, x, ties = "ordered", rule = 2)$y, Curve = "Posterior", panel = panel(f)),
                      data.frame(x = x, y = exp(.jr_cor_prior(x, o$priorWidth, alt, f$method)), Curve = "Prior", panel = panel(f)))
            })))
            .jr_plot(r$robustnessPlot, o$prior && length(ok) > 0, {
                w <- seq(.05, 2, length.out = 40)
                list(width = o$priorWidth, data = do.call(rbind, lapply(ok, function(f) data.frame(x = w,
                    y = vapply(w, function(k) .jr_bayes_cor(f$r, f$n, k, alt, f$method, level)$logbf, 1), at = f$b$logbf, panel = panel(f)))))
            })

            .je_fill(r$apa, if (isTRUE(o$apaReport)) .je_try("APA text", {
                use <- utils::head(Filter(function(f) !is.null(f$b), fits), 15)
                if (length(use) == 0) "<p>No correlation could be computed.</p>" else paste0("<p>Bayesian correlations used a stretched beta prior of width ", o$priorWidth,
                    if (alt != "twoSided") paste0(", testing for a ", if (alt == "greater") "positive" else "negative", " correlation"), ". ",
                    paste(vapply(use, function(f) paste0("For ", .je_escape(f$v1), " and ", .je_escape(f$v2), " there was ", .jr_bf_words(f$b$logbf), ", ",
                        if (f$method == "pearson") "<em>r</em>" else "<em>τ</em><sub>b</sub>", " = ", .jr_apa_num(f$r), ", ", .jr_bf_text(f$b$logbf), ", ", .jr_pct(level), " credible interval [",
                        .jr_apa_num(f$b$lower), ", ", .jr_apa_num(f$b$upper), "]."), ""), collapse = " "), "</p>")
            }))
            r$reproducibility$setContent("<p>Pearson: exact likelihood of r, as in Ly, Verhagen and Wagenmakers (2016). Kendall: normal approximation, as in van Doorn, Ly, Marsman and Wagenmakers (2018). Both are computed by numerical integration; no random sampling is used.</p>")
        },
        .posteriorPlot = function(image, ggtheme, theme, ...) .jr_render(image, function(s, ggtheme, theme) {
            s$panel <- factor(s$panel, levels = unique(s$panel))
            ggplot2::ggplot(s, ggplot2::aes(x = x, y = y, linetype = Curve)) + ggplot2::geom_line(colour = theme$color[1]) +
                ggplot2::facet_wrap(~panel, scales = "free_y") + ggplot2::labs(x = "Population correlation", y = "Density", linetype = NULL) + ggtheme
        }, ggtheme, theme),
        .robustnessPlot = function(image, ggtheme, theme, ...) .jr_render(image, function(s, ggtheme, theme) {
            d <- s$data; d$panel <- factor(d$panel, levels = unique(d$panel))
            ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = theme$color[1]) +
                ggplot2::geom_line(colour = theme$color[1]) +
                ggplot2::geom_point(data = unique(d[c("at", "panel")]), ggplot2::aes(x = s$width, y = at), size = 2.5, colour = theme$color[1]) +
                ggplot2::facet_wrap(~panel, scales = "free_y") +
                ggplot2::labs(x = "Stretched beta prior width", y = "Log(BF10)", caption = "The dot marks the chosen width. Above 0 favours H1.") + ggtheme
        }, ggtheme, theme)
    )
)
