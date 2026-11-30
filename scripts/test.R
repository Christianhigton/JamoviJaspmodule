Sys.setlocale('LC_CTYPE','English_United Kingdom.utf8')
.libPaths(c('build/rlib','C:/Program Files/jamovi 2.7.41.0/Resources/modules/base/R',.libPaths()))
for(f in list.files('jaspEnhancedAnova/R',full.names=TRUE,pattern='[.]R$')) {
    if(!grepl('[.][bh][.]R$',f)) source(f,encoding='UTF-8')
}
results<-testthat::test_dir('jaspEnhancedAnova/tests/testthat',reporter='summary',stop_on_failure=TRUE)
dir.create('build/acceptance',recursive=TRUE,showWarnings=FALSE)
report<-as.data.frame(results)
utils::write.csv(report[,intersect(c('file','context','test','nb','failed','skipped','error','warning','passed'),names(report))],
    'build/acceptance/source-checks.csv',row.names=FALSE)
writeLines(capture.output(sessionInfo()),'build/acceptance/R-session.txt')
cat(sum(report$passed),'assertions passed in',nrow(report),'test cases.\n')
