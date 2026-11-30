Sys.setlocale('LC_CTYPE','English_United Kingdom.utf8')
source('jaspEnhancedAnova/tests/testthat/helper-options.R',encoding='UTF-8')
dir.create('build',showWarnings=FALSE)
utils::write.csv(fixture(),'build/gui-data.csv',row.names=FALSE)
