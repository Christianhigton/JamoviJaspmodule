# Runs the tests against a built module, using only jamovi's own libraries.
# Usage: R --file=run-tests.R --args <module dir> <tests dir> <jamovi modules dir>
a <- normalizePath(commandArgs(TRUE), winslash = "/", mustWork = TRUE)
.libPaths(c(file.path(a[1], "R"), file.path(a[3], "jmv/R"), file.path(a[3], "base/R")))
options(warn = 1)
cat(R.version.string, R.version$platform, "\n")

module <- basename(a[1])
needs <- list(
    jaspEnhancedAnova = list(tests = 66L, packages = c("car", "emmeans", "bain", "biotools", "mvnormtest", "effectsize", "rstatix", "ggplot2")),
    jaspEnhancedRegression = list(tests = 18L, packages = c("car", "emmeans", "MASS", "lmtest", "BayesFactor", "GGally", "mvnormtest", "ggplot2"))
)[[module]]
ns <- loadNamespace(module)
cat(module, as.character(packageVersion(module)), "\n")
missing <- Filter(function(p) !requireNamespace(p, quietly = TRUE), needs$packages)
if (length(missing)) stop("packages missing from the build: ", paste(missing, collapse = ", "))

env <- new.env(parent = ns)
passed <- 0L
failed <- character()
env$test_that <- function(name, code) {
    res <- tryCatch({ force(code); NULL }, error = function(e) conditionMessage(e))
    if (is.null(res)) passed <<- passed + 1L else failed <<- c(failed, name)
    cat(if (is.null(res)) "PASS" else "FAIL", "-", name, if (!is.null(res)) paste(":", res), "\n")
}
env$expect_true <- function(x) stopifnot(isTRUE(x))
env$expect_false <- function(x) stopifnot(isFALSE(x))
env$expect_identical <- function(x, y) stopifnot(identical(x, y))
env$expect_no_error <- function(x) invisible(utils::capture.output(print(force(x))))

for (f in sort(list.files(a[2], "^(helper|test).*[.]R$", full.names = TRUE)))
    for (e in parse(f, encoding = "UTF-8")) eval(e, env)

cat(passed, "passed,", length(failed), "failed\n")
if (length(failed) || passed < needs$tests) quit(status = 1L)
