# Text and tables of a results section as a single string, numbers to 3 decimals
section <- function(element) {
    if (inherits(element, "Html")) return(element$content)
    paste(vapply(element$items, function(k) {
        if (inherits(k, "Html")) return(k$content)
        rows <- vapply(seq_along(k$rowKeys), function(i) paste(vapply(names(k$columns), function(n) {
            v <- k$getCell(rowNo = i, col = n)$value
            paste0("<td>", if (is.numeric(v)) sprintf("%.3f", v) else v, "</td>")
        }, character(1)), collapse = ""), character(1))
        paste0("<h4>", k$title, "</h4>", paste(rows, collapse = ""))
    }, character(1)), collapse = "")
}

# The SD JASP divides by for Cohen's d in repeated measures designs
cell_sd <- function(cells) sqrt(mean(vapply(cells, stats::var, 1)))
