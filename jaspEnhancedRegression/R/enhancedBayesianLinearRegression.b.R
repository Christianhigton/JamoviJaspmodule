#' @importFrom jmvcore .
enhancedBayesianLinearRegressionClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedBayesianLinearRegressionClass",
    inherit = enhancedBayesianLinearRegressionBase,
    private = list(
        .run = function() .jr_bayes_run(self, "linear"),
        .inclusionPlot = function(image, ggtheme, theme, ...) .jr_render(image, .jr_draw_inclusion, ggtheme, theme),
        .posteriorPlot = function(image, ggtheme, theme, ...) .jr_render(image, .jr_draw_posterior, ggtheme, theme)
    )
)
