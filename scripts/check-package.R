# Verify the library extracted from the deliverable, without sourcing module R.
Sys.setlocale('LC_CTYPE','English_United Kingdom.utf8')
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
home<-Sys.getenv('JAMOVI_HOME','C:/Program Files/jamovi 2.7.41.0')
.libPaths(c(args[[1]],file.path(home,'Resources/modules/base/R'),.libPaths()))
library(jaspEnhancedAnova)
stopifnot(as.character(utils::packageVersion('jaspEnhancedAnova'))=='0.3.0')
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
result<-enhancedAncova(data=fixture(),dependent='Outcome',fixedFactors=c('Group','Context'),covariates='Age',
    slopeHomogeneity=TRUE,showSyntax=TRUE,modelTerms='Group, Context, Age, Group:Context')
stopifnot(!nzchar(result$status$content),length(result$covariateChecks$getRows())==1L,
    grepl('enhancedAncova',result$reproducibility$content,fixed=TRUE))
cat('ANCOVA loaded and computed from packaged library.\n')
data<-read.csv('jaspEnhancedAnova/tests/fixtures/ancova-balanced.csv')
original<-enhancedAncova(data=data,dependent='Outcome',fixedFactors=c('Group','Context'),covariates=c('Age','Baseline'),sumOfSquares='type1',showSyntax=TRUE)
syntax<-sub('</pre>$','',sub('^<pre>','',original$reproducibility$content))
syntax<-gsub('&lt;','<',gsub('&gt;','>',gsub('&amp;','&',syntax,fixed=TRUE),fixed=TRUE),fixed=TRUE)
replayed<-eval(parse(text=syntax))
stopifnot(isTRUE(all.equal(original$modelSummary$getRows(),replayed$modelSummary$getRows())))
cat('ANCOVA Type I exported syntax reproduces the packaged result.\n')
