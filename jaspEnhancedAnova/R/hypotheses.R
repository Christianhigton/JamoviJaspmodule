# ── Informative hypotheses (bain) ─────────────────────────────────────────────
# Hypotheses are about group means. Parameters get names bain can parse, and the
# level labels people see are accepted as aliases.

.je_safe_name <- function(x) {
    x <- gsub(" × ", "_", x, fixed = TRUE)
    x <- gsub("[^A-Za-z0-9]+", "_", iconv(x, to = "ASCII//TRANSLIT", sub = "_"))
    x <- gsub("^_|_$", "", x)
    x <- ifelse(grepl("^[A-Za-z]", x), x, paste0("g", x))
    make.unique(x, sep = "_")
}

# Replace level labels typed by the user with the parameter names
.je_hypothesis_text <- function(text, params, aliases) {
    from <- c(params, unlist(aliases))
    to   <- c(params, rep(params, lengths(aliases)))
    ok   <- nzchar(from) & !grepl("^[0-9.]+$", from)
    from <- from[ok]; to <- to[ok]
    first <- !duplicated(from)
    from <- from[first]; to <- to[first]
    o   <- order(-nchar(from))
    esc <- gsub("([][{}()+*^$|\\\\?.-])", "\\\\\\1", from[o])
    m   <- gregexpr(paste0("(?<![\\w.])(?:", paste(esc, collapse = "|"), ")(?![\\w.])"), text, perl = TRUE)
    regmatches(text, m) <- lapply(regmatches(text, m), function(h) to[match(h, from)])
    text
}

.je_hypothesis_request <- function(options) {
    list(text = trimws(as.character(.je_rm_option(options, "restrictedSyntax", ""))),
         list = isTRUE(.je_rm_option(options, "restrictedAvailableCoefficients", FALSE)))
}

.je_bain_run <- function(text, params, aliases, labels, means, call, notes = character()) {
    ptab <- .je_c("<h4>Parameters available in hypotheses</h4>", .je_table(data.frame(
        Parameter = params, Group = labels, Mean = as.numeric(means), check.names = FALSE)))
    if (!nzchar(text)) return(ptab)
    if (!requireNamespace("bain", quietly = TRUE))
        return("<p>The <code>bain</code> package is needed for hypothesis tests.</p>")

    hyp <- .je_hypothesis_text(text, params, aliases)
    old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
    on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
    set.seed(100)
    br <- tryCatch(suppressWarnings(call(hyp)), error = function(e) e)
    if (inherits(br, "error"))
        return(.je_c("<p>The hypothesis could not be evaluated: ", .je_escape(conditionMessage(br)), "</p>",
                     "<p>Use the parameter names below with &lt;, &gt;, = and &amp;; ",
                     "separate several hypotheses with a semicolon.</p>", ptab))

    fit <- as.data.frame(br$fit)
    n   <- length(br$hypotheses)
    row <- c(paste0("H", seq_len(n), ": ", br$hypotheses), "Unconstrained", "Complement")
    tab <- data.frame(Hypothesis = row[seq_len(nrow(fit))], check.names = FALSE)
    for (x in list(c("Fit", "Fit"), c("Com", "Complexity"), c("BF.u", "BF (vs unconstrained)"),
                   c("BF.c", "BF (vs complement)"), c("PMPb", "Posterior probability")))
        if (x[1] %in% names(fit)) tab[[x[2]]] <- .je_num(fit[[x[1]]])
    tab <- tab[!(tab$Hypothesis == "Complement" & is.na(tab$`Posterior probability`)), , drop = FALSE]
    out <- .je_c("<h4>Informative hypothesis tests (bain)</h4>",
                 "<p>Posterior probabilities give equal prior weight to each hypothesis and the unconstrained hypothesis.</p>",
                 paste0(sprintf("<p>%s</p>", notes), collapse = ""), .je_table(tab))
    if (n > 1) {
        m <- as.data.frame(br$BFmatrix)
        names(m) <- paste0("H", seq_len(n))
        out <- .je_c(out, "<h4>Bayes factors between hypotheses</h4>",
                     .je_table(cbind(data.frame(Hypothesis = paste0("H", seq_len(n))), m)))
    }
    .je_c(out, ptab)
}

.je_order_restricted_full <- function(dat, dep, factors, covs, options) {
    req <- .je_hypothesis_request(options)
    if (!nzchar(req$text) && !req$list) return(NULL)
    if (length(factors) == 0) return("<p>Hypothesis tests require at least one fixed factor.</p>")

    cell <- interaction(lapply(dat[factors], droplevels), drop = TRUE, sep = " × ", lex.order = TRUE)
    labs <- levels(cell)
    one  <- length(factors) == 1
    # bain names a parameter factor + level
    prefix <- if (one) .je_safe_name(factors) else "cell_"
    levs   <- .je_safe_name(labs)
    params <- paste0(prefix, levs)
    d <- data.frame(y = dat[[dep]], G = factor(levs[as.integer(cell)], levels = levs))
    names(d)[2] <- prefix
    xs <- sprintf("jex%d", seq_along(covs))
    for (i in seq_along(covs)) d[[xs[i]]] <- as.numeric(dat[[covs[i]]])
    fit <- do.call(stats::lm, list(formula = stats::as.formula(paste("y ~", paste(c(prefix, xs), collapse = " + "))), data = d))
    at_mean <- d[match(levs, as.character(d[[2]])), , drop = FALSE]
    for (x in xs) at_mean[[x]] <- mean(d[[x]])

    aliases <- lapply(labs, function(l) c(l, if (one) paste0(factors, l), gsub(" × ", ":", l, fixed = TRUE), .je_safe_name(l)))
    notes <- c(if (length(covs) > 0) "Means are adjusted for the covariates.",
               if (!one) "Parameters are the cell means of all fixed factors.",
               if (!is.null(.je_chr(.je_rm_option(options, "wlsWeights")))) "WLS weights are not used in hypothesis tests.")
    .je_bain_run(req$text, params, aliases, labs, stats::predict(fit, at_mean),
                 function(h) do.call(bain::bain, list(fit, hypothesis = h)), notes)
}

.je_rm_order_restricted_full <- function(rm_fit, between, covs, options) {
    req <- .je_hypothesis_request(options)
    if (!nzchar(req$text) && !req$list) return(NULL)
    if (length(covs) > 0)
        return("<p>Hypothesis tests with covariates are not available for repeated measures.</p>")

    # Cells run with the last factor fastest
    fl <- rm_fit$factor_list
    wl <- Reduce(function(a, b) as.vector(t(outer(a, b, paste, sep = " × "))), lapply(fl, function(f) f$levels))
    Y  <- as.matrix(stats::model.response(stats::model.frame(rm_fit$mlm_fit)))
    k  <- ncol(Y)
    grp <- if (length(between)) interaction(rm_fit$mlm_fit$model[between], drop = TRUE, sep = " × ", lex.order = TRUE)
           else factor(rep("", nrow(Y)))
    ng  <- table(grp)
    mu  <- as.vector(vapply(levels(grp), function(g) colMeans(Y[grp == g, , drop = FALSE]), numeric(k)))
    # Pooled within-group covariance of the repeated measures
    E   <- Y - do.call(cbind, lapply(seq_len(k), function(j) stats::ave(Y[, j], grp)))
    S   <- crossprod(E) / (nrow(Y) - nlevels(grp))
    labs   <- if (length(between)) as.vector(outer(wl, levels(grp), paste, sep = " × ")) else wl
    params <- .je_safe_name(labs)
    names(mu) <- params
    aliases <- lapply(labs, function(l) c(l, gsub(" × ", ":", l, fixed = TRUE)))
    .je_bain_run(req$text, params, aliases, labs, mu, function(h) {
        if (nlevels(grp) > 1)
            do.call(bain::bain, list(mu, hypothesis = h, n = as.numeric(ng), Sigma = lapply(as.numeric(ng), function(n) S / n),
                                     group_parameters = k, joint_parameters = 0))
        else
            do.call(bain::bain, list(mu, hypothesis = h, n = nrow(Y), Sigma = S / nrow(Y),
                                     group_parameters = 0, joint_parameters = k))
    })
}
