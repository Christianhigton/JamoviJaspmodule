# ── Data and model terms shared by the regression analyses ────────────────────
# Models are fitted under safe column names (jeV1_, jeV2_, ...) so that any
# jamovi column name works, and the real names are put back for display.

# Complete cases with safe names. `numeric` and `factors` are variable names;
# returns list(dat, map, rows, dropped) where names(map) are the real names.
.jr_prepare <- function(data, numeric = character(), factors = character(), as_is = character()) {
    vars <- unique(c(as_is, numeric, factors))
    dat  <- as.data.frame(data)[, vars, drop = FALSE]
    dat  <- .je_numeric_columns(dat, numeric)
    n0   <- nrow(dat)
    for (v in numeric) dat[[v]][!is.finite(dat[[v]])] <- NA
    rows <- suppressWarnings(as.integer(rownames(dat)))
    if (anyNA(rows)) rows <- seq_len(n0)
    ok   <- stats::complete.cases(dat)
    dat  <- dat[ok, , drop = FALSE]
    # Ordinal factors get ordinary indicator coding, not polynomial contrasts
    for (f in factors) dat[[f]] <- factor(as.character(dat[[f]]),
        levels = intersect(levels(as.factor(dat[[f]])), unique(as.character(dat[[f]]))))
    map <- stats::setNames(paste0("jeV", seq_along(vars), "_"), vars)
    names(dat) <- unname(map[names(dat)])
    rownames(dat) <- NULL
    list(dat = dat, map = map, rows = rows[ok], dropped = n0 - nrow(dat))
}

# Evaluate every candidate term before fitting any model. Transformations can
# introduce missing or infinite values even when the raw columns are complete.
# All blocks, selection steps, diagnostics and saved outputs need the same rows.
.jr_model_cases <- function(prep, dep, terms) {
    frame <- suppressWarnings(stats::model.frame(.jr_rhs(prep$map[[dep]], terms),
        data = prep$dat, na.action = stats::na.pass))
    ok <- stats::complete.cases(frame)
    for (x in frame) if (is.numeric(x)) {
        finite <- is.finite(x)
        ok <- ok & if (is.matrix(x)) rowSums(!finite) == 0 else finite
    }
    prep$dat <- droplevels(prep$dat[ok, , drop = FALSE])
    prep$rows <- prep$rows[ok]
    prep$dropped <- prep$dropped + sum(!ok)
    prep
}

.jr_prepare_model <- function(prep, dep, typed, predictors) {
    blocks <- .jr_blocks(typed, predictors, prep$map)
    prep <- .jr_model_cases(prep, dep, unlist(blocks))
    prep$blocks <- blocks
    prep
}

# A reason the data cannot be used, or NULL
.jr_data_problem <- function(prep, numeric, factors, min_n = 3) {
    if (nrow(prep$dat) < min_n)
        return(paste0("Not enough complete cases (", nrow(prep$dat), "; at least ", min_n, " are needed)."))
    real <- prep$dat
    names(real) <- names(prep$map)[match(names(real), prep$map)]
    one <- .je_one_level(real, factors)
    if (!is.null(one)) return(one)
    flat <- Filter(function(v) length(unique(real[[v]])) < 2, numeric)
    if (length(flat))
        return(paste0(paste0("'", flat, "'", collapse = ", "), if (length(flat) > 1) " have" else " has",
                      " the same value for every complete case."))
    NULL
}

.jr_dropped_note <- function(prep)
    if (prep$dropped > 0) paste0("<p>", prep$dropped, if (prep$dropped == 1) " case was" else " cases were",
                                 " left out because of missing or non-finite values, including model transformations.</p>") else ""

# Safe names back to real ones; "jeV2_Slasher" becomes "Film Type (Slasher)"
.jr_label <- function(x, map, dat = NULL, sep = " ✻ ") {
    x <- gsub(":", "\r", x, fixed = TRUE)   # keep the interaction signs apart from level text
    if (!is.null(dat)) for (v in names(map)) {
        col <- dat[[map[[v]]]]
        if (!is.factor(col)) next
        lv <- levels(col)
        for (l in lv[order(-nchar(lv))])
            x <- gsub(paste0(map[[v]], gsub(":", "\r", l, fixed = TRUE)), paste0("\a", match(v, names(map)), "\a (", l, ")"), x, fixed = TRUE)
    }
    for (i in rev(seq_along(map))) {
        x <- gsub(paste0("\a", i, "\a"), names(map)[i], x, fixed = TRUE)
        x <- gsub(map[[i]], names(map)[i], x, fixed = TRUE)
    }
    gsub("\r", sep, x, fixed = TRUE)
}

.jr_formula_text <- function(f, map) {
    txt <- paste(trimws(deparse(f, width.cutoff = 500)), collapse = " ")
    for (i in rev(seq_along(map))) txt <- gsub(map[[i]], .je_bq(names(map)[i]), txt, fixed = TRUE)
    txt
}

# Typed names become safe names; `backticked` or bare, longest name first
.jr_safe_text <- function(text, map) {
    vars <- names(map)
    if (text %in% vars) return(unname(map[text]))
    esc <- gsub("([][{}()+*^$|\\\\?.-])", "\\\\\\1", vars[order(-nchar(vars))])
    pat <- paste0("`[^`]*`|(?<![\\w.])(?:", paste(esc, collapse = "|"), ")(?![\\w.])")
    m   <- gregexpr(pat, text, perl = TRUE)
    regmatches(text, m) <- lapply(regmatches(text, m), function(h) {
        k <- gsub("`", "", h, fixed = TRUE)
        ifelse(k %in% vars, unname(map[k]), h)
    })
    text
}

.jr_term_functions <- c("+", ":", "*", "^", "(", "~", "I", "poly", "log", "log10", "log2", "sqrt", "exp", "-", "/")

# The typed terms as a list of blocks, each a character vector of term labels
# under safe names. Blank means one block with every predictor as a main effect.
# "Age | Age:Sex, Sex" is two blocks. Stops with a message a user can act on.
.jr_blocks <- function(typed, predictors, map, factors = character()) {
    raw <- trimws(.je_chr(typed) %||% "")
    if (!nzchar(raw)) return(list(unname(map[predictors])))
    use   <- map[predictors]
    # Names holding a separator must be replaced before the text is split
    raw   <- .jr_safe_text(raw, use)
    parts <- strsplit(raw, "|", fixed = TRUE)[[1]]
    blocks <- lapply(parts, function(b) {
        terms <- trimws(.jr_split_terms(b))
        terms <- terms[nzchar(terms)]
        if (length(terms) == 0) return(NULL)
        f <- tryCatch(stats::as.formula(paste("~", paste(terms, collapse = " + "))), error = function(e)
            stop("the model terms '", .jr_label(b, map), "' could not be read. Separate terms with commas, e.g. A, B, A:B", call. = FALSE))
        bad <- setdiff(all.vars(f), use)
        if (length(bad))
            stop("the model terms name ", paste0("'", .jr_label(bad, map), "'", collapse = ", "),
                 ", which is not one of the covariates or factors", call. = FALSE)
        fun <- setdiff(setdiff(all.names(f), all.vars(f)), .jr_term_functions)
        if (length(fun)) stop("'", fun[1], "' cannot be used in the model terms", call. = FALSE)
        attr(stats::terms(f), "term.labels")
    })
    blocks <- blocks[lengths(blocks) > 0]
    if (length(blocks) == 0) return(list(unname(use)))
    seen <- character()
    out  <- list()
    for (b in blocks) {
        # "B:A" and "A:B" are the same term
        new <- b[!vapply(b, .jr_term_key, "") %in% seen]
        seen <- c(seen, vapply(new, .jr_term_key, ""))
        if (length(new)) out <- c(out, list(unname(new)))
    }
    out
}

.jr_term_key <- function(t) paste(sort(strsplit(t, ":", fixed = TRUE)[[1]]), collapse = ":")

# Split on commas and semicolons outside brackets, so poly(Age, 2) survives
.jr_split_terms <- function(x) {
    ch    <- strsplit(x, "")[[1]]
    depth <- cumsum((ch == "(") - (ch == ")"))
    cut   <- ch %in% c(",", ";", "\n", "\r") & depth == 0
    vapply(split(ch[!cut], cumsum(cut)[!cut]), paste, "", collapse = "", USE.NAMES = FALSE)
}

.jr_rhs <- function(dep, terms)
    stats::as.formula(paste(dep, "~", if (length(terms)) paste(terms, collapse = " + ") else "1"), env = baseenv())

# The sequence of models to report: the intercept-only model, then one per block
# or, with a stepwise method, one per step within the last block.
# fit(terms) returns a model; test is "F" (linear) or "Chisq" (likelihood ratio).
.jr_model_path <- function(blocks, method, fit, test, p_enter = .05, p_remove = .10) {
    start <- unlist(blocks[-length(blocks)])
    last  <- blocks[[length(blocks)]]
    path  <- c(list(character()), lapply(seq_along(blocks[-length(blocks)]), function(i) unlist(blocks[seq_len(i)])))
    if (method == "enter") return(c(path, list(c(start, last))))

    pcol <- function(tab) { p <- tab[[ncol(tab)]]; names(p) <- rownames(tab); p[rownames(tab) != "<none>"] }
    # p of each term that may be dropped, or added, keeping interactions with their main effects
    pvals <- function(terms, candidates, add) {
        key   <- function(x) strsplit(x, ":", fixed = TRUE)[[1]]
        part  <- function(a, b) a != b && all(key(a) %in% key(b))
        allowed <- Filter(function(t) if (add)
            !any(vapply(setdiff(c(start, last), terms), part, NA, b = t)) else
            !any(vapply(terms, function(o) part(t, o), NA)), candidates)
        base <- fit(terms)
        vapply(allowed, function(t) {
            other <- fit(if (add) c(terms, t) else setdiff(terms, t))
            small <- if (add) base else other
            big   <- if (add) other else base
            p <- .jr_compare(small, big, test)$p
            if (is.finite(p)) p else if (add) 1 else 1
        }, 1)
    }
    now <- if (method == "backward") c(start, last) else start
    if (method == "backward") path <- c(path, list(now))
    seen <- paste(sort(now), collapse = "|")
    repeat {
        moved <- FALSE
        if (method != "backward") {
            p <- pvals(now, setdiff(last, now), TRUE)
            if (length(p) && min(p) < p_enter) { now <- c(now, names(which.min(p))); moved <- TRUE }
        }
        if (method != "forward") {
            p <- pvals(now, intersect(last, now), FALSE)
            if (length(p) && max(p) > p_remove) { now <- setdiff(now, names(which.max(p))); moved <- TRUE }
        }
        id <- paste(sort(now), collapse = "|")
        if (!moved || id %in% seen) break
        seen <- c(seen, id)
        path <- c(path, list(now))
    }
    path
}

# Test of the larger of two nested models
.jr_compare <- function(small, big, test) {
    if (test == "F") {
        r1 <- stats::deviance(small); r2 <- stats::deviance(big)
        d1 <- abs(stats::df.residual(small) - stats::df.residual(big)); d2 <- min(stats::df.residual(big), stats::df.residual(small))
        Fv <- if (d1 > 0 && d2 > 0) (abs(r1 - r2) / d1) / (min(r1, r2) / d2) else NA_real_
        return(list(stat = Fv, df1 = d1, df2 = d2, p = stats::pf(Fv, d1, d2, lower.tail = FALSE)))
    }
    d  <- abs(stats::df.residual(small) - stats::df.residual(big))
    x2 <- abs(2 * as.numeric(stats::logLik(big) - stats::logLik(small)))
    list(stat = x2, df1 = d, df2 = NA, p = if (d > 0) stats::pchisq(x2, d, lower.tail = FALSE) else NA_real_)
}

.jr_methods <- c(enter = "Enter", backward = "Backward", forward = "Forward", stepwise = "Stepwise")
.jr_model_name <- function(i) paste0("M", i - 1)    # M0 is the intercept-only model

# Which terms each model holds, as notes under the summary table
.jr_path_notes <- function(path, map, method, first = 1) {
    txt <- vapply(seq_along(path), function(i) paste0("<p>", .jr_model_name(i), ": ", .je_escape(
        if (length(path[[i]])) paste(c(.jr_label(path[[i]], map)), collapse = ", ") else "intercept only"), "</p>"), "")
    paste0(paste(txt, collapse = ""), if (method != "enter") paste0("<p>", .jr_methods[[method]],
        " selection (entry p &lt; .05, removal p &gt; .10). p-values and intervals after selection are too optimistic.</p>"))
}

# ── Coefficients ──────────────────────────────────────────────────────────────

# Variance inflation from the correlations among the estimates
.jr_vif <- function(fit) {
    V <- stats::vcov(fit)
    b <- stats::coef(fit)
    ok <- names(b)[!is.na(b)]
    ok <- intersect(setdiff(ok, "(Intercept)"), rownames(V))
    out <- stats::setNames(rep(NA_real_, length(b)), names(b))
    if (length(ok) == 0) return(out)
    if (length(ok) == 1) out[ok] <- 1 else
        out[ok] <- tryCatch(diag(solve(stats::cov2cor(V[ok, ok]))) , error = function(e) NA_real_)
    out
}

# Names of the coefficients made only from numeric predictors
.jr_numeric_coefs <- function(fit) {
    X   <- stats::model.matrix(fit)
    trm <- attr(stats::terms(fit), "term.labels")[pmax(attr(X, "assign"), 1)]
    cls <- attr(stats::terms(fit), "dataClasses")
    fac <- names(cls)[cls %in% c("factor", "ordered", "character")]
    colnames(X)[attr(X, "assign") > 0 & !vapply(trm, function(t) any(strsplit(t, ":", fixed = TRUE)[[1]] %in% fac), NA)]
}

.jr_na_note <- function(tab) if (anyNA(tab$Estimate))
    "<p>Blank rows could not be estimated: the predictor is a combination of the others, or a group has no cases.</p>" else ""

# Reference level of each factor in the model
.jr_reference_note <- function(dat, map, vars) {
    f <- Filter(function(v) is.factor(dat[[map[[v]]]]) , vars)
    if (length(f) == 0) return("")
    paste0("<p>Factor levels are compared with the reference level: ", .je_escape(paste0(f, " = ",
        vapply(f, function(v) levels(dat[[map[[v]]]])[1], ""), collapse = "; ")), ".</p>")
}

# Estimated marginal means of every factor in the model
.jr_emm <- function(fit, dat, map, factors, level, response = NULL) {
    used <- Filter(function(f) map[[f]] %in% all.vars(stats::formula(fit)[[3]]), factors)
    if (length(used) == 0) return("<p>Estimated marginal means need a factor in the model.</p>")
    if (!requireNamespace("emmeans", quietly = TRUE)) return("<p>Estimated marginal means need the emmeans package.</p>")
    out <- lapply(used, function(f) {
        d <- suppressMessages(as.data.frame(summary(emmeans::emmeans(fit, map[[f]], data = dat),
                                                    type = "response", level = level)))
        pick <- function(...) d[[intersect(c(...), names(d))[1]]]
        .je_c(paste0("<h5>", .je_escape(f), "</h5>",
                     "<p>Covariates are held at their means and other factors are averaged equally.</p>"),
              .je_table(data.frame(Level = as.character(d[[1]]), Mean = .je_num(pick("response", "prob", "rate", "emmean")),
                                   SE = .je_num(d$SE), Lower = .je_num(pick("lower.CL", "asymp.LCL")),
                                   Upper = .je_num(pick("upper.CL", "asymp.UCL")))))
    })
    do.call(.je_c, out)
}

.jr_descriptives <- function(dat, map, numeric, factors) {
    num <- do.call(rbind, lapply(numeric, function(v) {
        x <- dat[[map[[v]]]]
        data.frame(Variable = v, N = length(x), Mean = mean(x), SD = stats::sd(x), SE = stats::sd(x) / sqrt(length(x)),
                   Minimum = min(x), Maximum = max(x))
    }))
    cat <- do.call(rbind, lapply(factors, function(v) {
        t <- table(dat[[map[[v]]]])
        data.frame(Variable = v, Level = names(t), Count = as.numeric(t), Percent = 100 * as.numeric(t) / sum(t))
    }))
    .je_c(if (!is.null(num)) .je_c("<h5>Numeric variables</h5>", .je_table(num)),
          if (!is.null(cat)) .je_c("<h5>Categorical variables</h5>", .je_table(cat)))
}

# Run `expr` with a fixed seed, leaving the user's random numbers alone
.jr_seeded <- function(seed, expr) {
    old <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
    on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else
        assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
    expr
}

# Case-resampling bootstrap of the coefficients, percentile intervals.
# refit(X, y, w) returns a coefficient vector.
.jr_bootstrap <- function(X, y, w, est, refit, samples, level) {
    samples <- max(100, min(as.integer(samples %||% 1000), 10000))
    boot <- .jr_seeded(1, vapply(seq_len(samples), function(i) {
        k <- sample.int(nrow(X), replace = TRUE)
        b <- tryCatch(suppressWarnings(refit(X[k, , drop = FALSE], if (is.matrix(y)) y[k, , drop = FALSE] else y[k], w[k])),
                      error = function(e) rep(NA_real_, ncol(X)))
        if (length(b) == ncol(X)) as.numeric(b) else rep(NA_real_, ncol(X))
    }, numeric(ncol(X))))
    boot <- matrix(boot, nrow = ncol(X))
    a <- (1 - level) / 2
    q <- function(p) apply(boot, 1, stats::quantile, probs = p, na.rm = TRUE, names = FALSE)
    list(table = data.frame(Term = colnames(X), Estimate = as.numeric(est), Bias = rowMeans(boot, na.rm = TRUE) - as.numeric(est),
                            SE = apply(boot, 1, stats::sd, na.rm = TRUE), Lower = q(a), Upper = q(1 - a)),
         samples = samples, failed = sum(colSums(is.na(boot)) > 0))
}

.jr_boot_blocks <- function(b, map, dat, level) {
    b$table$Term <- .jr_label(b$table$Term, map, dat)
    .je_c(paste0("<h4>Bootstrap Coefficients</h4><p>", b$samples, " samples of cases with replacement; ",
                 .jr_pct(level), " percentile intervals.</p>",
                 if (b$failed > 0) paste0("<p>", b$failed, " samples could not estimate every coefficient.</p>")),
          .je_table(b$table))
}

.jr_pct   <- function(level) paste0(format(100 * level), "%")
.jr_level <- function(options) (options$ciLevel %||% 95) / 100

# Cases with a large standardised residual or Cook's distance over 1
.jr_casewise <- function(fit, rows, y, cutoff, dep) {
    r <- suppressWarnings(stats::rstandard(fit))
    d <- stats::cooks.distance(fit)
    k <- which(abs(r) >= cutoff | d > 1)
    head <- paste0("<h4>Casewise Diagnostics</h4>")
    if (length(k) == 0)
        return(paste0(head, "<p>No case has a standardised residual beyond ±", cutoff, " or a Cook's distance over 1.</p>"))
    note <- if (length(k) > 100) paste0("<p>First 100 of ", length(k), " cases.</p>") else ""
    k <- utils::head(k, 100)
    .je_c(paste0(head, "<p>Case is the row number in the data.</p>", note),
          .je_table(data.frame(Case = rows[k], Observed = as.numeric(y[k]), Predicted = as.numeric(stats::fitted(fit))[k],
              Residual = as.numeric(stats::residuals(fit, type = "response"))[k], `Std. residual` = as.numeric(r)[k],
              `Cook's distance` = as.numeric(d)[k], check.names = FALSE)))
}

.jr_vif_note <- function(v) if (any(v > 10, na.rm = TRUE))
    "<p>A VIF above 10 suggests that predictors overlap too much to separate their effects.</p>" else ""

# ── Running an analysis ───────────────────────────────────────────────────────

# Show only the empty main table until the variables are in place
.jr_pending <- function(self, message, main, blank) {
    self$results$status$setContent(paste0("<p>", .je_escape(message), "</p>"))
    self$results$status$setVisible(TRUE)
    for (item in self$results$items)
        if (!item$name %in% c("status", "about", main) && !inherits(item, "Output")) item$setVisible(FALSE)
    .je_fill(self$results[[main]], .je_table(blank))
}

.jr_fit_error <- function(e) paste0("The model could not be fitted: ", conditionMessage(e))

# Save model values to the data. `values` is a named list of functions.
.jr_save <- function(self, rows, values) {
    for (nm in names(values)) {
        out <- self$results[[nm]]
        if (isTRUE(self$options[[nm]]) && out$isNotFilled()) {
            out$setRowNums(rows)
            out$setValues(as.numeric(values[[nm]]()))
        }
    }
}

.jr_repro_html <- function(lines) paste0("<p>R code for the final model:</p><pre>", .je_escape(paste(lines, collapse = "\n")), "</pre>")
