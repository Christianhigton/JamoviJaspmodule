# ── Plots ─────────────────────────────────────────────────────────────────────
# Plot states hold plain data frames, not models, so saved files stay small.

.jr_qq <- function(state, ggtheme, theme) {
    d <- as.data.frame(stats::qqnorm(state$std, plot.it = FALSE))
    ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_abline(slope = 1, intercept = 0, colour = theme$color[1]) +
        ggplot2::geom_point(colour = theme$color[1], alpha = .7) +
        ggplot2::labs(x = "Theoretical quantiles", y = state$label) + ggtheme
}

.jr_resid_fitted <- function(state, ggtheme, theme) {
    d <- data.frame(x = state$fitted, y = state$std)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = theme$color[1]) +
        ggplot2::geom_point(colour = theme$color[1], alpha = .7) +
        ggplot2::labs(x = state$xlab, y = state$label) + ggtheme
    if (length(unique(d$x)) > 5) p <- p + ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                                                              colour = theme$color[2], linewidth = .7)
    p
}

.jr_hist <- function(state, ggtheme, theme) {
    d <- data.frame(x = state$std)
    ggplot2::ggplot(d, ggplot2::aes(x = x)) +
        ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = max(8, min(30, grDevices::nclass.Sturges(d$x) + 2)),
                                fill = theme$fill[2], colour = theme$color[1]) +
        ggplot2::stat_function(fun = stats::dnorm, args = list(mean = mean(d$x), sd = stats::sd(d$x)), colour = theme$color[1]) +
        ggplot2::labs(x = state$label, y = "Density") + ggtheme
}

# Scatter panels with a fitted line: d has x, y, panel
.jr_partial_plot <- function(state, ggtheme, theme) {
    ggplot2::ggplot(state$data, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(colour = theme$color[1], alpha = .6) +
        ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = theme$color[2], linewidth = .8) +
        ggplot2::facet_wrap(~panel, scales = "free_x") +
        ggplot2::labs(x = "Residual of predictor (given the others)", y = paste("Residual of", state$dep)) + ggtheme
}

# Predicted values over each covariate, the rest held at the mean or reference
.jr_effect_state <- function(fit, dat, map, covs, level, inverse = identity, ylab) {
    used <- Filter(function(v) map[[v]] %in% all.vars(stats::formula(fit)[[3]]), covs)
    if (length(used) == 0) return(NULL)
    base <- as.data.frame(lapply(dat, function(x) if (is.factor(x)) factor(levels(x)[1], levels = levels(x)) else mean(x)))
    z <- stats::qnorm(.5 + level / 2)
    d <- do.call(rbind, lapply(used, function(v) {
        x   <- dat[[map[[v]]]]
        new <- base[rep(1, 80), , drop = FALSE]
        new[[map[[v]]]] <- seq(min(x), max(x), length.out = 80)
        p <- suppressWarnings(stats::predict(fit, new, type = "link", se.fit = TRUE))
        a <- inverse(p$fit - z * p$se.fit); b <- inverse(p$fit + z * p$se.fit)
        data.frame(x = new[[map[[v]]]], y = inverse(p$fit), lower = pmin(a, b), upper = pmax(a, b), panel = v)
    }))
    d$panel <- factor(d$panel, levels = used)
    list(data = d, ylab = ylab)
}

.jr_effect_plot <- function(state, ggtheme, theme) {
    ggplot2::ggplot(state$data, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = theme$fill[2], alpha = .5) +
        ggplot2::geom_line(colour = theme$color[1], linewidth = .9) +
        ggplot2::facet_wrap(~panel, scales = "free_x") +
        ggplot2::labs(x = NULL, y = state$ylab) + ggtheme
}

.jr_render <- function(image, draw, ggtheme, theme) {
    if (is.null(image$state) || !requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
    draw(image$state, ggtheme, theme)
}

# Give a plot its data, or hide it
.jr_plot <- function(image, on, state) {
    s <- if (isTRUE(on)) tryCatch(state, error = function(e) NULL)
    if (is.null(s)) image$setVisible(FALSE) else image$setState(s)
}
