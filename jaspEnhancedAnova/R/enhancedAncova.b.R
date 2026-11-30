#' @importFrom jmvcore .
enhancedAncovaClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
    "enhancedAncovaClass", inherit = enhancedAncovaBase,
    private = list(
        .run = function() .je_run(self, repeated = FALSE, ancova = TRUE),
        .qqPlot = function(image, ggtheme, theme, ...) .je_draw(image$state, "qq", ggtheme),
        .residualPlot = function(image, ggtheme, theme, ...) .je_draw(image$state, "residual", ggtheme),
        .descriptivePlot = function(image, ggtheme, theme, ...) .je_draw(image$state, "descriptive", ggtheme),
        .barPlot = function(image, ggtheme, theme, ...) .je_draw(image$state, "bar", ggtheme),
        .raincloudPlot = function(image, ggtheme, theme, ...) .je_draw(image$state, "raincloud", ggtheme)
    )
)
