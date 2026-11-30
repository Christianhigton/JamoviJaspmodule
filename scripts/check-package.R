# Verify the library extracted from the deliverable, without sourcing module R.
Sys.setlocale('LC_CTYPE','English_United Kingdom.utf8')
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
home<-Sys.getenv('JAMOVI_HOME','C:/Program Files/jamovi 2.7.41.0')
.libPaths(c(args[[1]],file.path(home,'Resources/modules/base/R'),.libPaths()))
library(jaspEnhancedAnova)
stopifnot(as.character(utils::packageVersion('jaspEnhancedAnova'))=='0.2.0')
source('jaspEnhancedAnova/tests/testthat/helper-options.R',encoding='UTF-8')
for(repeated in c(FALSE,TRUE)) {
    options<-if(repeated) rm_options() else regular_options()
    options$simpleMainEffectFactor<-if(repeated) 'Time' else 'Group'
    options$simpleMainEffectModeratorFactorOne<-if(repeated) 'Group' else 'Context'
    options$simpleEffectSizeEstimates<-TRUE
    fn<-if(repeated) enhancedRepeatedMeasuresAnova else enhancedAnova
    result<-do.call(fn,c(list(data=fixture()),options[!names(options) %in% c('data','residsOV','predictOV')]))
    stopifnot(!nzchar(result$status$content),length(result$simpleEffectsSection$getRows())==2L)
    cat(if(repeated) 'Repeated measures' else 'ANOVA','loaded and computed from packaged library.\n')
}
