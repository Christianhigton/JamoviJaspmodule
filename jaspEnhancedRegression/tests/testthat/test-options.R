# Every option of every analysis, switched one at a time and all together, with
# the results printed and the plots drawn. A failing section shows a message
# instead of an error, so those messages count as failures too.
test_that("every option works in every analysis", {
    d <- reg_data()
    d$Age[5] <- NA
    reg <- list(covariates = c("Stress (pre)", "Age"), factors = c("Film Type", "Gender"))
    cases <- list(
        enhancedLinearRegression = c(reg, dependent = "Fear"), enhancedLogisticRegression = c(reg, dependent = "Passed"),
        enhancedGeneralizedLinearModel = c(reg, dependent = "Count", family = "poisson"),
        enhancedCorrelation = list(variables = c("Stress (pre)", "Age", "Fear", "p")),
        enhancedBayesianCorrelation = list(variables = c("Stress (pre)", "Age", "Fear", "p")),
        enhancedBayesianLinearRegression = c(reg, dependent = "Fear"), enhancedBayesianLogisticRegression = c(reg, dependent = "Passed"))
    lists <- list(method = c("backward", "forward", "stepwise"), alternative = c("greater", "less"), layout = "pairwise", missing = "listwise",
                  bfType = c("bf01", "logbf10"), prior = "bic", modelPrior = "uniform", posteriorModel = "best", partialOut = "Age", modelTerms = "Age, Gender, Age:Gender")
    pdf <- tempfile(fileext = ".pdf"); grDevices::pdf(pdf); on.exit({ grDevices::dev.off(); unlink(pdf) })
    bad <- character()
    run <- function(nm, change) {
        f <- get(nm); fm <- formals(f)
        args <- utils::modifyList(c(list(data = d), cases[[nm]]), change)
        if ("bootstrapSamples" %in% names(fm)) args$bootstrapSamples <- 100
        txt <- tryCatch({
            r <- if (isTRUE(change$all)) all_on(f, args[names(args) != "all"]) else do.call(f, args)
            c(utils::capture.output(print(r)), unlist(lapply(r$items, function(k) if (inherits(k, "Image") || k$name == "status") "" else words(k))))
        }, error = function(e) paste("ERROR", conditionMessage(e)), warning = function(w) paste("ERROR warning:", conditionMessage(w)))
        hit <- grep("ERROR|could not be calculated|NaN", txt, value = TRUE)
        if (length(hit)) bad <<- c(bad, paste(nm, paste(names(change), change, collapse = " "), hit[1]))
    }
    for (nm in names(cases)) {
        fm <- formals(get(nm))
        run(nm, list()); run(nm, list(all = TRUE))
        for (b in names(fm)[vapply(fm, is.logical, NA)]) run(nm, stats::setNames(list(!fm[[b]]), b))
        for (l in intersect(names(lists), names(fm))) for (v in lists[[l]]) if (!(l == "prior" && is.logical(fm[[l]]))) run(nm, stats::setNames(list(v), l))
    }
    if (length(bad)) stop(paste(bad, collapse = "\n"))
})
