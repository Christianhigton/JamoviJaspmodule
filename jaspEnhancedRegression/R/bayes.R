# ── Bayesian calculations ─────────────────────────────────────────────────────
# Everything here is numerical integration, so results do not change from run to
# run and need no sampling.

.jr_bf_title <- c(bf10 = "BF₁₀", bf01 = "BF₀₁", logbf10 = "Log(BF₁₀)")
.jr_bf_show  <- function(logbf, type) .je_num(switch(type, bf01 = exp(-logbf), logbf10 = logbf, exp(logbf)))

.jr_log_sum <- function(x) { m <- max(x); if (!is.finite(m)) m else m + log(sum(exp(x - m))) }

# Words for the strength of evidence (Jeffreys; Lee & Wagenmakers)
.jr_bf_words <- function(logbf) {
    b <- exp(abs(logbf))
    s <- if (b < 3) "anecdotal" else if (b < 10) "moderate" else if (b < 30) "strong" else if (b < 100) "very strong" else "extreme"
    paste(s, "evidence for", if (logbf >= 0) "H₁" else "H₀")
}
.jr_bf_text <- function(logbf) {
    f <- function(x) if (x >= 1e4) formatC(x, digits = 2, format = "e") else .je_fmt(x, 2)
    if (logbf >= 0) paste0("BF<sub>10</sub> = ", f(exp(logbf))) else paste0("BF<sub>01</sub> = ", f(exp(-logbf)))
}

# ── Correlation ───────────────────────────────────────────────────────────────

# log 2F1(1/2, 1/2; c; z) for 0 <= z <= 1 and c > 1
.jr_log_hyp <- function(c, z) {
    term <- rep(1, length(z)); tot <- term
    for (k in 0:5000) {
        term <- term * (k + .5)^2 / ((c + k) * (k + 1)) * z
        tot  <- tot + term
        if (max(term / tot) < 1e-13) break
    }
    log(tot)
}

# log likelihood of rho up to a constant. Pearson: exact sampling density of r
# (Ly, Verhagen & Wagenmakers, 2016). Kendall: the normal approximation to the
# standardised tau (van Doorn, Ly, Marsman & Wagenmakers, 2018).
.jr_cor_loglik <- function(rho, r, n, method) {
    if (method == "kendall") {
        tstar <- r * sqrt(9 * n * (n - 1) / (4 * n + 10))
        return(stats::dnorm(tstar, 1.5 * rho * sqrt(n), 1, log = TRUE))
    }
    (n - 1) / 2 * log1p(-rho^2) - (n - 1.5) * log1p(-rho * r) + .jr_log_hyp(n - .5, (1 + rho * r) / 2)
}

# Stretched beta(1/k, 1/k) prior on rho, carried over to tau by Greiner's relation
.jr_cor_prior <- function(x, width, alt, method) {
    j <- 0
    rho <- x
    if (method == "kendall") { rho <- sin(pi * x / 2); j <- log(pi / 2) + log(cos(pi * x / 2)) }
    d <- stats::dbeta((rho + 1) / 2, 1 / width, 1 / width, log = TRUE) - log(2) + j
    if (alt == "greater") ifelse(x < 0, -Inf, d + log(2)) else if (alt == "less") ifelse(x > 0, -Inf, d + log(2)) else d
}

.jr_bayes_cor <- function(r, n, width = 1, alt = "twoSided", method = "pearson", level = .95) {
    # A grid even in Fisher's z reaches the ends of the scale, where the beta
    # prior can be steep, and is centred on the data
    zmax <- 12 * max(1, width)
    z <- sort(unique(c(seq(-zmax, zmax, length.out = 6001), atanh(max(-.9999999, min(.9999999, r))) + seq(-12, 12, length.out = 6001) / sqrt(n))))
    z <- if (alt == "greater") c(0, z[z > 0]) else if (alt == "less") c(z[z < 0], 0) else z
    x <- tanh(z)
    ok <- abs(x) < 1
    z <- z[ok]; x <- x[ok]
    lp <- .jr_cor_loglik(x, r, n, method) + .jr_cor_prior(x, width, alt, method) + log1p(-x^2)
    dz <- diff(z)
    wt <- c(dz / 2, 0) + c(0, dz / 2)
    lw <- lp + log(wt)
    lw[!is.finite(lw)] <- -Inf
    total <- .jr_log_sum(lw)
    post  <- exp(lw - total)
    cdf   <- cumsum(post) - post / 2
    q <- function(p) stats::approx(cdf, x, p, ties = "ordered", rule = 2)$y
    list(logbf = total - .jr_cor_loglik(0, r, n, method), median = q(.5), lower = q((1 - level) / 2), upper = q((1 + level) / 2),
         x = x, density = exp(lp - total - log1p(-x^2)))
}

# ── Linear and logistic models ────────────────────────────────────────────────

# All models made from the terms. Interactions only appear with their main
# effects; `always` terms are in every model.
.jr_model_space <- function(terms, always = character()) {
    free <- setdiff(terms, always)
    k    <- length(free)
    grid <- if (k == 0) matrix(logical(), nrow = 1, ncol = 0) else
        as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k)))
    colnames(grid) <- free
    key  <- lapply(strsplit(terms, ":", fixed = TRUE), identity); names(key) <- terms
    full <- cbind(matrix(TRUE, nrow(grid), length(always), dimnames = list(NULL, always)), grid)
    ok <- rep(TRUE, nrow(grid))
    for (a in free) for (b in setdiff(terms, a))
        if (all(key[[b]] %in% key[[a]]) && length(key[[b]]) < length(key[[a]])) ok <- ok & (!full[, a] | full[, b])
    full[ok, , drop = FALSE]
}

.jr_model_prior <- function(space, always, type) {
    size <- rowSums(space) - length(always)
    k <- ncol(space) - length(always)
    lp <- if (type == "uniform") rep(0, nrow(space)) else -lchoose(k, size) - log(k + 1)
    exp(lp - .jr_log_sum(lp))
}

# Posterior of g on a log grid under the JZS prior, g ~ inverse gamma(1/2, n r^2/2).
# Returns the log Bayes factor against the intercept-only model and grid weights.
.jr_jzs <- function(r2, n, p, rscale) {
    if (p == 0) return(list(logbf = 0))
    r2  <- min(r2, 1 - 1e-14)
    mid <- c(log(n * rscale^2), log(max(r2 / (1 - r2) * n / p, 1e-8)))
    u   <- seq(min(mid) - 12, max(mid) + 45, length.out = 1500)
    g   <- exp(u)
    a   <- n * rscale^2 / 2
    lf  <- (n - 1 - p) / 2 * log1p(g) - (n - 1) / 2 * log1p(g * (1 - r2)) +
        .5 * log(a) - lgamma(.5) - 1.5 * u - a / g + u
    lw  <- lf + log(u[2] - u[1])
    tot <- .jr_log_sum(lw)
    list(logbf = tot, g = g, w = exp(lw - tot))
}

# Fit every model. Each element: logbf (against the intercept-only model),
# R2, and a mixture of scaled t distributions for each coefficient.
.jr_bayes_fit <- function(space, dat, y, type, prior, rscale) {
    full  <- .jr_rhs(y, colnames(space))
    X     <- stats::model.matrix(full, dat)
    assign <- attr(X, "assign")[-1]
    X     <- X[, -1, drop = FALSE]
    # Interaction columns must be coded the same in every model, so take them from
    # the full model; the space always holds the main effects with them
    labels <- attr(stats::terms(full), "term.labels")
    col_term <- colnames(space)[match(vapply(labels, .jr_term_key, ""), vapply(colnames(space), .jr_term_key, ""))][assign]
    if (qr(scale(X, scale = FALSE))$rank < ncol(X))
        stop("some predictors are a combination of the others, or a combination of groups has no cases. Remove a predictor or an interaction", call. = FALSE)
    yy <- dat[[y]]
    n  <- length(yy)
    if (n <= ncol(X) + 2) stop("there are too many predictors for the number of complete cases", call. = FALSE)
    Xc <- sweep(X, 2, colMeans(X))
    models <- lapply(seq_len(nrow(space)), function(i) {
        use <- which(col_term %in% colnames(space)[space[i, ]])
        p   <- length(use)
        if (type == "linear") {
            yc  <- yy - mean(yy); ssy <- sum(yc^2)
            if (p == 0) return(list(logbf = 0, r2 = 0, cols = use))
            q  <- qr(Xc[, use, drop = FALSE])
            b  <- qr.coef(q, yc)
            r2 <- min(1 - sum(qr.resid(q, yc)^2) / ssy, 1 - 1e-14)
            V  <- diag(chol2inv(qr.R(q)))[order(q$pivot)]
            if (prior == "bic") return(list(logbf = -(n * log1p(-r2) + p * log(n)) / 2, r2 = r2, cols = use,
                mean = b, se = matrix(sqrt(ssy * (1 - r2) / (n - 1 - p) * V), nrow = 1), shrink = 1, w = 1, df = n - 1 - p))
            j <- .jr_jzs(r2, n, p, rscale)
            # A few hundred grid points carry all the weight
            keep <- j$w > max(j$w) * 1e-9
            s <- (j$g / (1 + j$g))[keep]; w <- j$w[keep] / sum(j$w[keep])
            list(logbf = j$logbf, r2 = r2, cols = use, mean = b, shrink = s, w = w, df = n - 1,
                 se = sqrt(outer(s * (1 - s * r2) * ssy / (n - 1), V)))
        } else {
            m <- suppressWarnings(stats::glm.fit(cbind(1, Xc[, use, drop = FALSE]), yy, family = stats::binomial()))
            sep <- any(m$fitted.values < 1e-8 | m$fitted.values > 1 - 1e-8)
            V <- chol2inv(m$qr$qr[seq_len(p + 1), seq_len(p + 1), drop = FALSE])
            list(logbf = (m$null.deviance - m$deviance - p * log(n)) / 2, r2 = 1 - m$deviance / m$null.deviance, cols = use,
                 mean = m$coefficients[-1], se = matrix(sqrt(diag(V)[-1]), nrow = 1), shrink = 1, w = 1, df = Inf,
                 b0 = m$coefficients[1], se0 = sqrt(V[1, 1]), sep = sep)
        }
    })
    list(models = models, coefs = colnames(X), col_term = col_term, n = n, y = yy, separated = any(vapply(models, function(m) isTRUE(m$sep), NA)))
}

# Posterior of one coefficient: a list of components (weight, centre, scale, df)
# over the chosen models, with the rest of the weight at exactly zero
.jr_mixture <- function(fits, prob, col) {
    parts <- lapply(which(prob > max(prob) * 1e-7), function(i) {
        m <- fits$models[[i]]
        k <- match(col, m$cols)
        if (is.na(k)) return(NULL)
        data.frame(w = prob[i] * m$w, mu = m$mean[k] * m$shrink, s = m$se[, k], df = m$df)
    })
    d <- do.call(rbind, parts)
    if (is.null(d)) data.frame(w = 0, mu = 0, s = 1, df = Inf) else d[d$w > 0, , drop = FALSE]
}

.jr_mix_summary <- function(d, level) {
    incl <- min(1, sum(d$w))
    mean <- sum(d$w * d$mu)
    v    <- sum(d$w * (d$s^2 * ifelse(is.finite(d$df), d$df / (d$df - 2), 1) + d$mu^2)) - mean^2
    # Joining near-identical components keeps the search for quantiles quick
    if (nrow(d) > 3000) d <- d[order(-d$w)[1:3000], ]
    below <- function(x, zero) sum(d$w * stats::pt((x - d$mu) / d$s, d$df)) / sum(d$w) * incl + if (zero) 1 - incl else 0
    q <- function(p) {
        if (below(0, FALSE) <= p && below(0, TRUE) >= p && incl < 1) return(0)
        r <- range(c(d$mu - 60 * d$s, d$mu + 60 * d$s, 0))
        tryCatch(stats::uniroot(function(x) below(x, x >= 0) - p, r, tol = diff(r) * 1e-10)$root, error = function(e) NA_real_)
    }
    c(mean = mean, sd = sqrt(max(v, 0)), lower = q((1 - level) / 2), upper = q((1 + level) / 2))
}

# The shared run of both Bayesian regressions
.jr_bayes_run <- function(self, type) {
    o <- self$options
    r <- self$results
    r$about$setContent(.je_about_html("https://github.com/jasp-stats/jaspRegression"))
    bf    <- as.character(o$bfType)
    wait  <- function(msg) .jr_pending(self, msg, "comparison", .je_blank_row("Models", c("P(M)", "P(M|data)", "BF10")))
    dep     <- .je_chr(o$dependent) %||% ""
    factors <- setdiff(.je_chr_vec(o$factors), dep)
    covs    <- setdiff(.je_chr_vec(o$covariates), c(dep, factors))
    preds   <- c(covs, factors)
    if (!nzchar(dep) || length(preds) == 0)
        return(wait(if (type == "linear") "Select a dependent variable and at least one covariate or factor." else
            "Select a dependent variable with two groups and at least one covariate or factor."))
    linear <- type == "linear"
    prep <- .jr_prepare(self$data, c(if (linear) dep, covs), factors, as_is = if (linear) character() else dep)
    parsed <- tryCatch({
        flat <- function(x) gsub("|", ",", .je_chr(x) %||% "", fixed = TRUE)
        always <- if (nzchar(trimws(flat(o$nullTerms)))) unlist(.jr_blocks(flat(o$nullTerms), preds, prep$map)) else character()
        terms <- unlist(.jr_blocks(flat(o$modelTerms), preds, prep$map))
        terms <- c(always, terms[!vapply(terms, .jr_term_key, "") %in% vapply(always, .jr_term_key, "")])
        list(prep = .jr_model_cases(prep, dep, terms), always = always, terms = terms)
    }, error = identity)
    if (inherits(parsed, "error")) return(wait(.jr_fit_error(parsed)))
    prep <- parsed$prep
    dat  <- prep$dat; map <- prep$map; y <- map[[dep]]
    bad  <- .jr_data_problem(prep, c(if (linear) dep, covs), factors, 5)
    if (!is.null(bad)) return(wait(bad))
    out <- NULL
    if (!linear) {
        out <- .jr_binary(dat[[y]], .je_chr(o$outcomeLevel), dep)
        if (!is.null(out$problem)) return(wait(out$problem))
        dat[[y]] <- out$y
    }
    prior <- if (linear) as.character(o$prior) else "bic"
    limit <- if (linear) 12 else 10
    res <- tryCatch({
        always <- parsed$always
        terms  <- parsed$terms
        if (length(terms) - length(always) > limit)
            stop("there are ", length(terms) - length(always), " terms to compare; the most allowed is ", limit, ". Move some to 'Terms in every model'", call. = FALSE)
        space <- .jr_model_space(terms, always)
        list(space = space, always = always, terms = terms, fits = .jr_bayes_fit(space, dat, y, type, prior, o$rScale %||% .354))
    }, error = identity)
    if (inherits(res, "error")) return(wait(.jr_fit_error(res)))
    space <- res$space; fits <- res$fits; always <- res$always

    logbf <- vapply(fits$models, `[[`, 1, "logbf")
    null  <- which(rowSums(space) == length(always))[1]
    logbf <- logbf - logbf[null]
    pm    <- .jr_model_prior(space, always, as.character(o$modelPrior))
    lpost <- log(pm) + logbf
    post  <- exp(lpost - .jr_log_sum(lpost))
    best  <- which.max(post)
    name  <- function(i) {
        t <- colnames(space)[space[i, ]]
        t <- if (length(always)) setdiff(t, always) else t
        if (length(t)) paste(.jr_label(t, map), collapse = " + ") else if (length(always)) paste0("Null model (incl. ", paste(.jr_label(always, map), collapse = ", "), ")") else "Null model"
    }
    level <- .jr_level(o)
    .je_status(self, .jr_dropped_note(prep),
        if (nrow(space) == 1) "<p>Every term is required, so only one model is fitted. Model inclusion comparisons are not applicable.</p>",
        if (fits$separated) "<p><strong>Note:</strong> In some models a predictor separates the two groups perfectly, so those results are unreliable.</p>")

    prior_note <- if (prior == "jzs") paste0("<p>JZS prior on the coefficients, r scale = ", o$rScale, ".</p>") else
        "<p>Bayes factors use the BIC approximation; coefficient intervals use the normal approximation around the maximum likelihood estimate.</p>"
    if (linear && prior == "bic") prior_note <- "<p>Bayes factors use the BIC approximation, with flat priors on the coefficients within each model.</p>"
    .je_fill(r$comparison, if (isTRUE(o$modelComparison)) .je_try("Model comparison", {
        ord  <- order(-post)
        show <- unique(c(utils::head(ord, max(1, o$modelsShown)), null))
        tab  <- data.frame(Models = vapply(show, name, ""), `P(M)` = pm[show], `P(M|data)` = post[show],
                           BFM = if (nrow(space) == 1) NA_real_ else .je_num(post[show] / (1 - post[show]) / (pm[show] / (1 - pm[show]))),
                           BF10 = .jr_bf_show(logbf[show], bf), `R²` = vapply(fits$models[show], `[[`, 1, "r2"), check.names = FALSE)
        if (!linear) names(tab)[6] <- "McFadden R²"
        attr(tab, "titles") <- list(BFM = "BFᴍ", BF10 = .jr_bf_title[[bf]])
        .je_c(paste0(prior_note, "<p>Each model is compared with the null model", if (length(always)) paste0(", which includes ", .je_escape(paste(.jr_label(always, map), collapse = ", "))), ".</p>",
                     if (nrow(space) > length(show)) paste0("<p>The best ", length(show) - !(null %in% utils::head(ord, max(1, o$modelsShown))), " of ", nrow(space), " models, and the null model.</p>")), .je_table(tab))
    }))

    free <- setdiff(colnames(space), always)
    incl <- data.frame(term = free, prior = vapply(free, function(t) sum(pm[space[, t]]), 1), post = vapply(free, function(t) sum(post[space[, t]]), 1),
                       lin = vapply(free, function(t) .jr_log_sum(lpost[space[, t]]) - .jr_log_sum(lpost[!space[, t]]), 1), row.names = NULL)
    incl$logbf <- incl$lin - log(incl$prior / (1 - incl$prior))
    .je_fill(r$inclusionSection, if (isTRUE(o$inclusion)) .je_try("Inclusion probabilities", {
        tab <- data.frame(Term = .jr_label(incl$term, map), `P(incl)` = incl$prior, `P(incl|data)` = incl$post, BFi = .jr_bf_show(incl$logbf, bf), check.names = FALSE)
        attr(tab, "titles") <- list(BFi = c(bf10 = "BF inclusion", bf01 = "BF exclusion", logbf10 = "Log(BF inclusion)")[[bf]])
        .je_c("<p>The probability that a term belongs in the model, over all models.</p>", .je_table(tab))
    }))

    w <- if (o$posteriorModel == "best") as.numeric(seq_along(post) == best) else post
    mixes <- if (isTRUE(o$posterior) || isTRUE(o$posteriorPlot)) lapply(seq_along(fits$coefs), function(j) .jr_mixture(fits, w, j))
    .je_fill(r$coefs, if (isTRUE(o$posterior)) .je_try("Posterior summaries", {
        inside <- which(vapply(mixes, function(d) sum(d$w) > 0, NA))
        s <- lapply(mixes[inside], .jr_mix_summary, level = level)
        int <- if (linear) {
            ok <- which(w > 1e-9)
            v  <- sum(w[ok] * vapply(fits$models[ok], function(m) {
                e <- stats::var(fits$y) * (if (length(m$cols) == 0) 1 else if (prior == "bic") (1 - m$r2) * (fits$n - 1) / m$df else sum(m$w * (1 - m$shrink * m$r2)))
                e / fits$n
            }, 1))
            h <- stats::qt(.5 + level / 2, fits$n - 1) * sqrt(v)
            c(mean = mean(fits$y), sd = sqrt(v * (fits$n - 1) / (fits$n - 3)), lower = mean(fits$y) - h, upper = mean(fits$y) + h)
        } else {
            ok <- which(w > 1e-9)
            .jr_mix_summary(data.frame(w = w[ok], mu = vapply(fits$models[ok], `[[`, 1, "b0"), s = vapply(fits$models[ok], `[[`, 1, "se0"), df = Inf), level)
        }
        M <- do.call(rbind, c(list(int), s))
        tab <- data.frame(Term = c("Intercept", .jr_label(fits$coefs[inside], map, dat)),
                          `P(incl|data)` = c(1, vapply(mixes[inside], function(d) min(1, sum(d$w)), 1)), Mean = M[, 1], SD = M[, 2],
                          Lower = M[, 3], Upper = M[, 4], check.names = FALSE)
        if (!linear) tab$`Odds ratio` <- .je_num(exp(tab$Mean))
        if (o$posteriorModel == "best") tab$`P(incl|data)` <- NULL
        attr(tab, "bayes") <- TRUE
        .je_c(paste0(if (o$posteriorModel == "best") paste0("<p>Best model: ", .je_escape(name(best)), ".</p>") else
                "<p>Averaged over all models; a model without the term counts as a coefficient of 0.</p>",
                "<p>", .jr_pct(level), " credible intervals. The intercept is for average values of the predictors.</p>",
                if (!linear) paste0("<p>Estimates are the log odds of ", .je_escape(dep), " = ", .je_escape(out$event), " rather than ", .je_escape(out$other), ".</p>")),
              .jr_reference_note(dat, map, factors), .je_table(tab))
    }))
    .je_fill(r$descriptivesSection, if (isTRUE(o$descriptives)) .je_try("Descriptive statistics", {
        d <- dat
        if (!linear) d[[y]] <- factor(out$y, 0:1, c(out$other, out$event))
        .jr_descriptives(d, map, c(if (linear) dep, covs), c(if (!linear) dep, factors))
    }))

    .jr_plot(r$inclusionPlot, o$inclusionPlot, data.frame(term = .jr_label(incl$term, map), prior = incl$prior, post = incl$post))
    .jr_plot(r$posteriorPlot, o$posteriorPlot, {
        k <- which(vapply(mixes, function(d) sum(d$w) > 1e-6, NA))
        if (length(k) == 0) stop("none")
        k <- utils::head(k, 12)
        do.call(rbind, lapply(k, function(j) {
            d <- mixes[[j]]
            if (nrow(d) > 2000) d <- d[order(-d$w)[1:2000], ]
            p  <- sum(d$w)
            mu <- sum(d$w * d$mu) / p
            s  <- sqrt(sum(d$w * (d$s^2 + d$mu^2)) / p - mu^2)
            x  <- seq(mu - 4.5 * s, mu + 4.5 * s, length.out = 200)
            data.frame(x = x, y = vapply(x, function(q) sum(d$w / d$s * stats::dt((q - d$mu) / d$s, d$df)) / p, 1),
                       panel = paste0(.jr_label(fits$coefs[j], map, dat), if (o$posteriorModel != "best") paste0("\nP(incl|data) = ", .je_fmt(min(p, 1)))))
        }))
    })

    .je_fill(r$apa, if (isTRUE(o$apaReport)) .je_try("APA text", {
        e <- .je_escape
        sup <- incl[order(-incl$post), ]
        paste0("<p>A Bayesian ", if (linear) "linear" else "logistic", " regression ", if (prior == "jzs") paste0("with a JZS prior (<em>r</em> = ", o$rScale, ")") else "using the BIC approximation",
               " compared ", nrow(space), " models of ", e(dep), if (!linear) paste0(" (", e(out$event), " vs ", e(out$other), ")"), ". The best model was ",
               if (best == null) "the null model" else paste0("the one with ", e(name(best))), ", <em>P</em>(M|data) = ", .jr_apa_num(post[best]),
               if (best != null) paste0(", ", .jr_bf_text(logbf[best]), " compared with the null model (", .jr_bf_words(logbf[best]), ")"), ". ",
               paste(vapply(seq_len(nrow(sup)), function(i) paste0("For ", e(.jr_label(sup$term[i], map, sep = " × ")), ", the data gave ", sub("H₁", "including it", sub("H₀", "leaving it out", .jr_bf_words(sup$logbf[i]))),
                   ", ", sub("10</sub>", "incl</sub>", sub("01</sub>", "excl</sub>", .jr_bf_text(sup$logbf[i]))), "."), ""), collapse = " "), "</p>")
    }))
    r$reproducibility$setContent(paste0("<p>Full model:</p><pre>", .je_escape(.jr_formula_text(.jr_rhs(y, colnames(space)), map)), "</pre><p>",
        if (prior == "jzs") "Bayes factors integrate over g ~ inverse-gamma(1/2, n r²/2), as in BayesFactor::linearReg.R2stat() and the JZS prior of the BAS package. " else "BF₁₀ = exp((BIC₀ − BIC₁) / 2). ",
        "Factors enter through indicator columns. No random sampling is used.</p>"))
}

.jr_draw_inclusion <- function(state, ggtheme, theme) {
    state$term <- factor(state$term, levels = rev(state$term[order(-state$post)]))
    ggplot2::ggplot(state, ggplot2::aes(x = term, y = post)) +
        ggplot2::geom_col(fill = theme$fill[2], colour = theme$color[1], width = .65) +
        ggplot2::geom_point(ggplot2::aes(y = prior), shape = 124, size = 8, colour = theme$color[1]) +
        ggplot2::coord_flip(ylim = c(0, 1)) +
        ggplot2::labs(x = NULL, y = "P(incl|data)", caption = "The line marks the prior probability") + ggtheme
}

.jr_draw_posterior <- function(state, ggtheme, theme) {
    state$panel <- factor(state$panel, levels = unique(state$panel))
    ggplot2::ggplot(state, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_area(fill = theme$fill[2], alpha = .5) + ggplot2::geom_line(colour = theme$color[1]) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = theme$color[1]) +
        ggplot2::facet_wrap(~panel, scales = "free") +
        ggplot2::labs(x = "Coefficient, when in the model", y = "Density") + ggtheme
}
