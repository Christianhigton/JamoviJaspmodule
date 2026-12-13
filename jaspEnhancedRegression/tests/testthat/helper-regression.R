# Tables of a results section as data frames
tables <- function(element) {
    Filter(Negate(is.null), lapply(element$items, function(k) if (inherits(k, "Table")) k$asDF))
}
words <- function(element) {
    if (inherits(element, "Html")) return(element$content)
    if (!inherits(element, "Group")) return("")
    paste(unlist(lapply(element$items, function(k) if (inherits(k, "Html")) k$content else
        c(k$title, vapply(k$notes, function(n) n$note, "")))), collapse = " ")
}
near <- function(a, b, tol = 1e-6) {
    a <- as.numeric(a); b <- as.numeric(b)
    length(a) == length(b) && all(is.finite(a)) && all(abs(a - b) <= tol * pmax(1, abs(b)))
}

# Awkward names and an unbalanced design, as users really have
reg_data <- function(n = 90) {
    set.seed(42)
    d <- data.frame(`Stress (pre)` = rnorm(n, 50, 10), Age = round(runif(n, 18, 60)), p = rnorm(n),
                    `Film Type` = factor(sample(c("Slasher", "Psychological", "A: Other"), n, TRUE, c(.5, .3, .2))),
                    Gender = factor(sample(c("Man", "Woman"), n, TRUE)), check.names = FALSE)
    d$Fear <- 10 + .4 * d$`Stress (pre)` - .1 * d$Age + 3 * (d$`Film Type` == "Slasher") + rnorm(n, 0, 5)
    d$Passed <- factor(ifelse(runif(n) < plogis((d$Fear - 28) / 5), "Yes", "No"), levels = c("No", "Yes"))
    d$Count <- rpois(n, exp(.5 + .02 * d$`Stress (pre)`))
    d
}
plain <- function(d) stats::setNames(d, c("stress", "age", "p", "film", "gender", "fear", "passed", "count"))

# Set every yes/no option to TRUE
all_on <- function(fun, args, ...) {
    f <- formals(fun)
    b <- names(f)[vapply(f, is.logical, NA)]
    do.call(fun, utils::modifyList(c(args, as.list(stats::setNames(rep(TRUE, length(b)), b))), list(...)))
}
