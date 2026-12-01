# ── Descriptive, bar and raincloud plots ──────────────────────────────────────

# Cell means with error bars. `d` has y, x, optional line and panel. For repeated
# measures it also has Subject, and `within` names the columns that vary within
# subjects.
.je_mean_summary <- function(d, bars, level, within = character(), normalize = FALSE) {
    keys <- intersect(c("x", "line", "panel"), names(d))
    if ("Subject" %in% names(d)) {
        # One score per subject per plotted cell, averaging over unplotted factors
        d <- stats::aggregate(d["y"], d[c("Subject", keys)], mean)
        if (normalize && length(within)) {
            # Cousineau-Morey: remove subject means, rescale by M / (M - 1)
            other <- setdiff(keys, within)
            grp <- if (length(other)) interaction(d[other], drop = TRUE) else rep(1, nrow(d))
            m   <- nrow(unique(d[within]))
            d$yn <- d$y - stats::ave(d$y, d$Subject) + stats::ave(d$y, grp)
            mu   <- stats::ave(d$yn, interaction(d[keys], drop = TRUE))
            d$yn <- mu + (d$yn - mu) * sqrt(m / (m - 1))
        }
    }
    if (is.null(d$yn)) d$yn <- d$y
    cell <- interaction(d[keys], drop = TRUE, lex.order = TRUE)
    rows <- lapply(split(d, cell), function(s) {
        n  <- nrow(s)
        se <- if (n > 1) stats::sd(s$yn) / sqrt(n) else NA_real_
        h  <- if (bars == "none") NA_real_ else if (bars == "se") se else stats::qt(.5 + level / 200, max(1, n - 1)) * se
        data.frame(s[1, keys, drop = FALSE], mean = mean(s$y), n = n, lower = mean(s$y) - h, upper = mean(s$y) + h)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

# Settings for one plot: list(summary, labels) or NULL when not requested
.je_mean_state <- function(d, labels, bars, level, zero = TRUE, ...) {
    list(summary = .je_mean_summary(d, bars, level, ...), labels = labels, zero = zero)
}

.je_plot_bars <- function(on, type) if (!isTRUE(on)) "none" else as.character(type %||% "ci")

.je_draw_means <- function(state, kind, ggtheme, theme) {
    if (is.null(state) || !requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
    s   <- state$summary
    lab <- state$labels
    has <- function(v) v %in% names(s)
    dodge <- ggplot2::position_dodge(if (kind == "bar") 0.9 else 0.2)
    if (kind == "bar") {
        p <- ggplot2::ggplot(s, ggplot2::aes(x = x, y = mean)) +
            ggplot2::geom_col(fill = theme$fill[2], colour = theme$color[1], width = 0.7)
    } else {
        p <- if (has("line"))
            ggplot2::ggplot(s, ggplot2::aes(x = x, y = mean, colour = line, group = line))
        else
            ggplot2::ggplot(s, ggplot2::aes(x = x, y = mean, group = 1))
        p <- p + ggplot2::geom_line(position = dodge) + ggplot2::geom_point(position = dodge, size = 2.5)
    }
    if (!all(is.na(s$lower)))
        p <- p + ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0.12,
                                        position = dodge, na.rm = TRUE)
    if (has("panel")) p <- p + ggplot2::facet_wrap(~panel)
    if (kind == "bar" && !isTRUE(state$zero)) {
        r <- range(c(s$mean, s$lower, s$upper), na.rm = TRUE)
        p <- p + ggplot2::coord_cartesian(ylim = r + c(-.08, .08) * max(diff(r), 1e-8))
    }
    p + ggplot2::labs(x = lab$x, y = lab$y, colour = lab$line) + ggtheme
}

# Between-subjects plots (ANOVA, ANCOVA)
.je_setup_plots <- function(results, dat, dep, factors, options) {
    pick <- function(name) {
        v <- .je_chr(.je_rm_option(options, name))
        if (is.null(v) || !nzchar(v)) NULL else v
    }
    asked <- unique(unlist(lapply(c("descriptivePlotHorizontalAxis", "descriptivePlotSeparateLines",
        "descriptivePlotSeparatePlot", "barPlotHorizontalAxis", "barPlotSeparatePlots",
        "rainCloudHorizontalAxis", "rainCloudSeparatePlots"), pick)))
    frame <- function(x, line = NULL, panel = NULL) {
        d <- data.frame(y = dat[[dep]], x = dat[[x]])
        if (!is.null(line) && line %in% factors) d$line <- dat[[line]]
        if (!is.null(panel) && panel %in% factors) d$panel <- dat[[panel]]
        d
    }
    x <- pick("descriptivePlotHorizontalAxis")
    if (!is.null(x) && x %in% factors) {
        line <- pick("descriptivePlotSeparateLines")
        results$descriptivePlot$setState(.je_mean_state(
            frame(x, line, pick("descriptivePlotSeparatePlot")), list(x = x, y = dep, line = line),
            .je_plot_bars(options$descriptivePlotErrorBar, options$descriptivePlotErrorBarType),
            options$descriptivePlotCiLevel %||% 95))
    } else results$descriptivePlot$setVisible(FALSE)

    x <- pick("barPlotHorizontalAxis")
    if (!is.null(x) && x %in% factors) {
        results$barPlot$setState(.je_mean_state(
            frame(x, NULL, pick("barPlotSeparatePlots")), list(x = x, y = dep),
            .je_plot_bars(options$barPlotErrorBars, options$barPlotErrorBarType),
            options$barPlotCiInterval %||% 95, zero = isTRUE(options$barPlotHorizontalZeroFix)))
    } else results$barPlot$setVisible(FALSE)

    x <- pick("rainCloudHorizontalAxis")
    if (!is.null(x) && x %in% factors) {
        results$raincloudPlot$setState(list(data = frame(x, NULL, pick("rainCloudSeparatePlots")),
            labels = list(x = x, y = dep), flip = isTRUE(options$rainCloudHorizontalDisplay)))
    } else results$raincloudPlot$setVisible(FALSE)

    bad <- setdiff(asked, factors)
    if (length(bad)) .je_fill(results$plots, paste0("<p>Plots can only use factors that are in the model. Not plotted: ",
                                                    .je_escape(paste(bad, collapse = ", ")), ".</p>"))
    else results$plots$setVisible(FALSE)
}

.je_draw_raincloud <- function(state, ggtheme, theme) {
    if (is.null(state) || !requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
    p <- ggplot2::ggplot(state$data, ggplot2::aes(x = x, y = y, fill = x)) +
        ggplot2::geom_violin(trim = FALSE, alpha = 0.35, colour = NA) +
        ggplot2::geom_boxplot(width = 0.16, outlier.shape = NA, alpha = 0.65) +
        ggplot2::geom_jitter(width = 0.08, height = 0, alpha = 0.55, size = 1.6) +
        ggplot2::labs(x = state$labels$x, y = state$labels$y) +
        ggplot2::guides(fill = "none")
    if ("panel" %in% names(state$data)) p <- p + ggplot2::facet_wrap(~panel)
    if (isTRUE(state$flip)) p <- p + ggplot2::coord_flip()
    p + ggtheme
}

# Repeated-measures plots. The within-subject factor is not a data column, so a
# tick box puts it on the axis; a second one, or a between factor, splits lines.
.je_rm_setup_plots <- function(results, rm_fit, between, options) {
    long   <- rm_fit$long
    fnames <- rm_fit$factor_names
    pick <- function(name) {
        v <- .je_chr(.je_rm_option(options, name))
        if (!is.null(v) && v %in% between) v else NULL
    }
    build <- function(vars) {
        d <- data.frame(y = long$Value, Subject = long$Subject)
        for (k in names(vars)) if (!is.null(vars[[k]])) d[[k]] <- long[[vars[[k]]]]
        d[stats::complete.cases(d), , drop = FALSE]
    }
    within_keys <- function(vars) names(vars)[vapply(vars, function(v) !is.null(v) && v %in% fnames, logical(1))]
    ylab <- function(name) {
        v <- trimws(as.character(.je_rm_option(options, name, "")))
        if (nzchar(v)) v else "Mean"
    }

    h <- pick("descriptivePlotHorizontalAxis")
    rmx <- isTRUE(.je_rm_option(options, "descriptivePlotRmAxis", FALSE))
    if (rmx || !is.null(h)) {
        vars <- list(x = if (rmx) fnames[1] else h,
                     line = pick("descriptivePlotSeparateLines") %||% (if (rmx) h %||% (if (length(fnames) > 1) fnames[2])),
                     panel = pick("descriptivePlotSeparatePlot"))
        results$descriptivePlot$setVisible(TRUE)
        results$descriptivePlot$setState(.je_mean_state(build(vars),
            list(x = vars$x, y = ylab("descriptivePlotYAxisLabel"), line = vars$line),
            .je_plot_bars(options$descriptivePlotErrorBar, options$descriptivePlotErrorBarType),
            options$descriptivePlotCiLevel %||% 95,
            within = within_keys(vars), normalize = isTRUE(options$normalizeErrorBarsDescriptives)))
    } else results$descriptivePlot$setVisible(FALSE)

    h <- pick("barPlotHorizontalAxis")
    rmx <- isTRUE(.je_rm_option(options, "barPlotRmAxis", FALSE))
    if (rmx || !is.null(h)) {
        vars <- list(x = if (rmx) fnames[1] else h,
                     panel = pick("barPlotSeparatePlots") %||% (if (rmx) h %||% (if (length(fnames) > 1) fnames[2])))
        results$barPlot$setVisible(TRUE)
        results$barPlot$setState(.je_mean_state(build(vars), list(x = vars$x, y = ylab("labelYAxisTwo")),
            .je_plot_bars(options$barPlotErrorBars, options$barPlotErrorBarType),
            options$barPlotCiInterval %||% 95, zero = isTRUE(options$barPlotHorizontalZeroFix),
            within = within_keys(vars), normalize = isTRUE(options$normalizeErrorBarsBarplot)))
    } else results$barPlot$setVisible(FALSE)

    h <- pick("rainCloudHorizontalAxis")
    rmx <- isTRUE(.je_rm_option(options, "rainCloudRmAxis", FALSE))
    if (rmx || !is.null(h)) {
        vars <- list(x = if (rmx) fnames[1] else h, panel = pick("rainCloudSeparatePlots") %||% (if (rmx) h))
        d <- build(vars)
        d <- stats::aggregate(d["y"], d[c("Subject", intersect(c("x", "panel"), names(d)))], mean)
        results$raincloudPlot$setVisible(TRUE)
        results$raincloudPlot$setState(list(data = d, labels = list(x = vars$x, y = sub("^Mean$", "Value", ylab("rainCloudYAxisLabel"))),
                                            flip = isTRUE(.je_rm_option(options, "rainCloudHorizontalDisplay", FALSE))))
    } else results$raincloudPlot$setVisible(FALSE)
    results$plots$setVisible(FALSE)
}
