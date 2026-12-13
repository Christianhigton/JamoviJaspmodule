# ── Native jamovi tables ──────────────────────────────────────────────────────
# Analyses build each section as a list of blocks: HTML text and tables holding
# raw numbers. .je_fill() turns those into jamovi Html and Table elements.

.je_num <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    x[!is.finite(x)] <- NA
    x
}

# A table block
.je_table <- function(dat) {
    if (is.null(dat) || nrow(dat) == 0 || ncol(dat) < 2) return(NULL)
    rownames(dat) <- NULL
    structure(list(list(data = dat, title = NULL, notes = character())), class = "je_blocks")
}

.je_blank_row <- function(text, number) {
    vals <- c(lapply(text, function(x) ""), lapply(number, function(x) NA_real_))
    as.data.frame(stats::setNames(vals, c(text, number)), check.names = FALSE, optional = TRUE)
}

# Join text and tables. A heading just before a table becomes its title, and
# paragraphs just before it become its notes.
.je_c <- function(...) {
    out <- list()
    for (x in list(...)) {
        if (inherits(x, "je_blocks")) {
            for (b in unclass(x)) {
                n <- length(out)
                if (!is.character(b) && is.null(b$title) && n > 0 && is.character(out[[n]])) {
                    lead <- .je_lead_in(out[[n]])
                    b$title <- lead$title
                    b$notes <- c(lead$notes, b$notes)
                    out[[n]] <- NULL
                    if (nzchar(lead$before)) out <- c(out, list(lead$before))
                }
                out <- .je_append(out, b)
            }
        } else {
            txt <- paste(as.character(unlist(x)), collapse = "")
            if (nzchar(txt)) out <- .je_append(out, txt)
        }
    }
    structure(out, class = "je_blocks")
}

.je_append <- function(out, b) {
    n <- length(out)
    if (is.character(b) && n > 0 && is.character(out[[n]]))
        out[[n]] <- paste0(out[[n]], b)
    else
        out <- c(out, list(b))
    out
}

.je_lead_in <- function(html) {
    pat <- "(?s)(?:<h[45]>((?:(?!</h[45]>).)*)</h[45]>)?((?:\\s*<p>(?:(?!</p>).)*</p>)*)\\s*$"
    m <- regexpr(pat, html, perl = TRUE)
    cap <- function(i) {
        st <- attr(m, "capture.start")[i]
        if (st < 1) "" else substr(html, st, st + attr(m, "capture.length")[i] - 1)
    }
    title <- cap(1)
    notes <- regmatches(cap(2), gregexpr("(?s)<p>.*?</p>", cap(2), perl = TRUE))[[1]]
    list(before = substr(html, 1, m - 1),
         title  = if (nzchar(title)) .je_plain(title) else NULL,
         notes  = .je_plain(notes))
}

# Titles and headers are plain text in jamovi
.je_plain <- function(x) {
    x <- gsub("<[^>]+>", "", x)
    for (e in list(c("&mdash;", "—"), c("&lt;", "<"), c("&gt;", ">"), c("&amp;", "&")))
        x <- gsub(e[1], e[2], x, fixed = TRUE)
    trimws(x)
}

.je_column_titles <- c(
    "eta squared" = "η²", "partial eta squared" = "partial η²", "omega squared" = "ω²",
    "partial omega squared" = "partial ω²", "generalized eta squared" = "generalized η²",
    "Sum Sq" = "Sum of Squares", "Mean Sq" = "Mean Square", "F value" = "F", "Pr(>F)" = "p",
    "chi-sq" = "χ²", "GG-eps" = "Greenhouse-Geisser ε", "HF-eps" = "Huynh-Feldt ε", "Df" = "df",
    "num Df" = "df1", "den Df" = "df2", "approx F" = "F", "By" = "Level", "Sig." = "Sig.",
    "peta2 CI lower" = "Lower", "peta2 CI upper" = "Upper",
    "CI lower" = "Lower", "CI upper" = "Upper", "lower CI" = "Lower", "upper CI" = "Upper",
    "OR lower" = "Lower", "OR upper" = "Upper", "exp lower" = "Lower", "exp upper" = "Upper",
    "Model AIC" = "AIC"
)
.je_column_super <- c(
    "peta2 CI lower" = "Confidence Interval (partial η²)", "peta2 CI upper" = "Confidence Interval (partial η²)",
    "CI lower" = "Confidence Interval", "CI upper" = "Confidence Interval",
    "lower CI" = "Confidence Interval", "upper CI" = "Confidence Interval",
    "OR lower" = "CI (odds ratio)", "OR upper" = "CI (odds ratio)",
    "exp lower" = "CI (exp(B))", "exp upper" = "CI (exp(B))",
    "Lower" = "Confidence Interval", "Upper" = "Confidence Interval"
)

# Show blocks in a results element; with nothing to show the element is hidden
.je_fill <- function(element, blocks) {
    if (!inherits(element, "Group")) {
        txt <- paste(as.character(unlist(blocks)), collapse = "")
        element$setContent(txt)
        if (!nzchar(txt)) element$setVisible(FALSE)
        return(invisible())
    }
    blocks <- unclass(.je_c(blocks))
    if (length(blocks) == 0) {
        element$setVisible(FALSE)
        return(invisible())
    }
    # A lone table carries the section title itself, so drop the group heading
    if (length(blocks) == 1 && !is.character(blocks[[1]]) && is.null(blocks[[1]]$title)) {
        blocks[[1]]$title <- element$title
        element$setTitle("")
    }
    for (i in seq_along(blocks)) {
        b <- blocks[[i]]
        if (is.character(b)) {
            h <- jmvcore::Html$new(options = element$options, name = paste0("text", i), title = "")
            element$add(h)
            h$setContent(b)
        } else {
            t <- jmvcore::Table$new(options = element$options, name = paste0("table", i),
                                    title = b$title %||% element$title)
            element$add(t)
            .je_fill_table(t, b)
        }
    }
    invisible()
}

.je_fill_table <- function(t, b) {
    dat <- b$data
    # Columns named after the user's variables carry their titles separately, so
    # a variable called "p" or "N" is not mistaken for a statistic
    own <- attr(dat, "titles")
    for (nm in names(dat)) {
        x     <- dat[[nm]]
        title <- if (nm %in% names(own)) own[[nm]] else unname(.je_column_titles[nm])
        super <- unname(.je_column_super[nm])
        if (isTRUE(attr(dat, "bayes"))) super <- sub("Confidence", "Credible", super)
        isp   <- nm %in% c("p", "Pr(>F)")
        whole <- is.numeric(x) && !isp && grepl("^(N|n|Missing|Case|Dimension|Count|df[12]?|Δdf|c[01])$", nm) &&
            any(!is.na(x)) && all(is.na(x) | x == round(x))
        t$addColumn(
            name       = nm,
            title      = if (is.na(title)) nm else title,
            superTitle = if (is.na(super)) NULL else super,
            type       = if (!is.numeric(x)) "text" else if (whole) "integer" else "number",
            # "zto" makes jamovi use fixed decimals (3 by default) rather than
            # 3 significant figures, so columns line up and never turn into
            # scientific notation, as in JASP. Bayes factors can be huge, so
            # those keep jamovi's own format.
            format     = if (isp) "zto,pvalue" else if (grepl("^BF", nm)) "" else
                             if (is.numeric(x) && !whole) "zto" else ""
        )
    }
    for (i in seq_len(nrow(dat)))
        t$addRow(rowKey = i, values = lapply(as.list(dat[i, , drop = FALSE]), function(v)
            if (is.factor(v)) as.character(v) else if (is.na(v)) "" else if (is.numeric(v)) as.numeric(v) else v))
    for (i in seq_along(b$notes))
        t$setNote(paste0("note", i), gsub("`", "", b$notes[i], fixed = TRUE))
}
