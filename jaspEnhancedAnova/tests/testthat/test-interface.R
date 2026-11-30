testthat::test_that('GUI resource names are unique and bound options exist', {
    for(stem in c('enhancedAnova','enhancedRepeatedMeasuresAnova','enhancedAncova')) {
        read<-function(suffix) yaml::yaml.load(paste(readLines(file.path(module_root,'jamovi',paste0(stem,suffix)),encoding='UTF-8'),collapse='\n'))
        a<-read('.a.yaml');u<-read('.u.yaml')
        options<-vapply(a$options,`[[`,character(1),'name');seen<-character()
        walk<-function(nodes) for(n in nodes) {
            if(!is.null(n$name)) {
                testthat::expect_false(n$name %in% seen,info=paste(stem,n$name,'duplicate GUI resource'))
                seen<<-c(seen,n$name)
                if(n$type %in% c('CheckBox','ComboBox','TextBox','ListBox','VariablesListBox','Output','RMAnovaFactorsBox'))
                    testthat::expect_true((n$optionName %||% n$name) %in% options,info=paste(stem,n$name,'missing option'))
            }
            if(!is.null(n$children)) walk(n$children)
        }
        walk(u$children)
    }
})
