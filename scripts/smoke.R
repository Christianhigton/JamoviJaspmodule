Sys.setlocale('LC_CTYPE','English_United Kingdom.utf8')
.libPaths(c('build/rlib','C:/Program Files/jamovi 2.7.41.0/Resources/modules/base/R',.libPaths()))
for(pat in c('(?<![.][bh])[.]R$','[.]h[.]R$','[.]b[.]R$'))
    for(f in list.files('jaspEnhancedAnova/R',full.names=TRUE)) if(grepl(pat,f,perl=TRUE)) source(f,encoding='UTF-8')
source('jaspEnhancedAnova/tests/testthat/helper-options.R',encoding='UTF-8')
run<-function(repeated,options) {
    fn<-if(repeated) enhancedRepeatedMeasuresAnova else enhancedAnova
    r<-do.call(fn,c(list(data=fixture()),options[!names(options) %in% c('data','residsOV','predictOV')]))
    if(nzchar(r$status$content)) stop(r$status$content)
    cat(if(repeated) 'RM' else 'ANOVA','completed; omnibus rows:',length(r$modelSummary$getRows()),'\n')
    r
}
o<-regular_options();o$descriptives<-TRUE;o$effectSizeEstimates<-TRUE;o$effectSizeCi<-TRUE
o$postHocTerms<-list('Group');o$marginalMeanTerms<-list('Group');o$contrastType<-'repeated';o$homogeneityTests<-TRUE
o$showSyntax<-TRUE;o$apaReport<-TRUE
a<-run(FALSE,o)
stopifnot(grepl('list\\(',a$reproducibility$content))
o<-rm_options();o$postHocTerms<-list('Time');o$marginalMeanTerms<-list('Time');o$contrastType<-'repeated'
o$simpleMainEffectFactor<-'Time';o$simpleMainEffectModeratorFactorOne<-'Group'
b<-run(TRUE,o)
