ancova_options<-function() {
    a<-yaml::read_yaml(file.path(module_root,'jamovi/enhancedAncova.a.yaml'))
    o<-stats::setNames(lapply(a$options,function(x)x$default),vapply(a$options,`[[`,character(1),'name'))
    o$dependent<-'Outcome';o$fixedFactors<-c('Group','Context');o$covariates<-c('Age','Baseline');o
}
testthat::test_that('ANCOVA matches pinned JASP SS types, WLS, and adjusted means', {
    for(key in c('balanced','unbalanced')) for(weighted in c(FALSE,TRUE)) for(type in 1:3) {
        o<-ancova_options();o$sumOfSquares<-paste0('type',type);if(weighted)o$wlsWeights<-'Weights'
        m<-.je_prepare(reference_data(paste0('ancova-',key,'.csv')),.je_ancova_options(o));m$ancova<-TRUE
        golden<-reference_data(paste0('jasp-ancova-',key,'.csv'))
        golden<-golden[golden$weighted==weighted & golden$type==type,]
        terms<-vapply(strsplit(golden$term,':',fixed=TRUE),function(t)paste(.je_encode(t,m),collapse=':'),character(1))
        actual<-m$raw[match(terms,m$raw$term),]
        testthat::expect_equal(actual$ss,golden$ss,tolerance=1e-7)
        testthat::expect_equal(actual$F,golden$F,tolerance=1e-7)
        testthat::expect_equal(actual$p,golden$p,tolerance=1e-7)
        means<-as.data.frame(.je_emm(m,m$factors))
        ref<-reference_data(paste0('jasp-ancova-',key,if(weighted)'-weighted' else '', '-means.csv'))
        testthat::expect_equal(means$emmean,ref$emmean,tolerance=1e-7)
    }
})
testthat::test_that('legacy ANCOVA terms migrate and invalid syntax is diagnosed', {
    o<-ancova_options();o$modelTerms<-'Group, Age, Group:Age';a<-.je_ancova_options(o)
    testthat::expect_false(a$automaticModel)
    testthat::expect_equal(a$modelTerms,list('Group','Age',c('Group','Age')))
    o$modelTerms<-'Group + unknown';testthat::expect_error(.je_ancova_options(o),'Unrecognized legacy')
    o$modelTerms<-'';o$automaticModel<-FALSE;o$modelTermsStructured<-list('Group','Age',c('Group','Age'))
    m<-.je_prepare(reference_data('ancova-balanced.csv'),.je_ancova_options(o))
    testthat::expect_true(any(grepl(':',m$raw$term,fixed=TRUE)))
})
testthat::test_that('ANCOVA slope tests and simple effects preserve adjustment', {
    d<-reference_data('ancova-balanced.csv');o<-ancova_options();o$slopeHomogeneity<-TRUE;o$factorCovariateIndependenceCheck<-TRUE
    m<-.je_prepare(d,.je_ancova_options(o));a<-.je_covariate_checks(m)
    ref<-anova(lm(Outcome~Group*Context+Age+Baseline,d),lm(Outcome~Group*Context+Age+Baseline+Group:Age+Context:Age+Group:Baseline+Context:Baseline,d))
    testthat::expect_equal(a$F[1],ref$F[2],tolerance=1e-7);testthat::expect_equal(nrow(a),7L)
    m$options$simpleMainEffectFactor<-'Group';m$options$simpleMainEffectModeratorFactorOne<-'Context'
    m$options$simpleMainEffectErrorTermPooled<-FALSE;result<-.je_simple(m)$tests
    for(i in 1:2) {
        sub<-d[d$Context==c('A','B')[i],];fit<-lm(Outcome~Group+Age+Baseline,sub)
        testthat::expect_equal(result$F[i],car::Anova(fit,type=2)$'F value'[1],tolerance=1e-7)
    }
    m$ancova<-TRUE;m$options$descriptivePlotHorizontalAxis<-'Age';m$options$descriptivePlotSeparateLines<-'Group'
    state<-.je_plot_state(m,'descriptivePlot')
    testthat::expect_true(state$trend);testthat::expect_equal(nrow(state$data),120L)
    testthat::expect_s3_class(.je_render(state,'descriptive'),'ggplot')
})
