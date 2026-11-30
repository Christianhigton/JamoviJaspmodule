testthat::test_that('contrast scaling affects estimates but not standardized effects', {
    o<-regular_options();o$contrasts<-list(list(factor='Group',type='custom',syntax='-1 1'))
    o$contrastEffectSize<-TRUE;m<-.je_prepare(fixture(),o)
    a<-.je_contrasts(m);m$options$contrasts[[1]]$syntax<-'-2 2';b<-.je_contrasts(m)
    testthat::expect_equal(b$estimate,2*a$estimate,tolerance=1e-6)
    testthat::expect_equal(b$d,a$d,tolerance=1e-6)
    testthat::expect_true(all(is.finite(c(a$dLower,a$dUpper))))
})
testthat::test_that('per-factor contrast methods and interaction contrasts are independent', {
    o<-regular_options();o$contrasts<-list(list(factor='Group',type='simple',syntax=''),list(factor='Context',type='deviation',syntax=''))
    m<-.je_prepare(fixture(),o);testthat::expect_equal(nrow(.je_contrasts(m)),2L)
    m$options$contrasts<-list();m$options$customContrastTerms<-list(c('Group','Context'));m$options$contrastSyntax<-'-1 1 0 0'
    r<-.je_contrasts(m);grid<-.je_emm(m,.je_encode(c('Group','Context'),m))
    ref<-as.data.frame(emmeans::contrast(grid,list(custom=c(-1,1,0,0))))
    testthat::expect_equal(r$estimate,ref$estimate,tolerance=1e-6)
    testthat::expect_equal(nrow(.je_contrast_order(m)),4L)
})
testthat::test_that('post hoc letter groups respect the selected correction', {
    o<-regular_options();o$postHocTerms<-list(c('Group','Context'));o$postHocLetterTable<-TRUE
    m<-.je_prepare(fixture(),o);groups<-.je_letter_groups(m)
    testthat::expect_equal(nrow(groups),4L);testthat::expect_true(all(nzchar(groups$group)))
    testthat::expect_true(all(groups$adjustment=='tukey'))
})
testthat::test_that('bootstrap resampling is reproducible and preserves the caller RNG', {
    o<-rm_options();m<-.je_prepare(fixture(),o,TRUE)
    statistic<-function(m) as.data.frame(.je_emm(m,'W1'))$emmean
    set.seed(123);before<-.Random.seed
    a<-.je_bootstrap(m,statistic,100);testthat::expect_identical(.Random.seed,before)
    b<-.je_bootstrap(m,statistic,100);testthat::expect_equal(a,b)
    testthat::expect_true(all(a[,1]<a[,2]))
})
testthat::test_that('restricted summaries and marginal means can be requested per model', {
    o<-defaults();o$dependent<-'Outcome';o$fixedFactors<-'Group'
    o$restrictedModels<-list(list(label='Ordered',syntax='GroupControl < GroupTreatment',summary=TRUE,marginalMean=TRUE))
    o$restrictedMarginalMeanTerms<-list('Group')
    r<-.je_restricted(.je_prepare(fixture(),o))
    testthat::expect_match(r,'Ordered',fixed=TRUE);testthat::expect_match(r,'emmean',fixed=TRUE)
})
testthat::test_that('manual model terms do not silently revert to the full model', {
    o<-regular_options();o$automaticModel<-FALSE;o$modelTerms<-list('Group')
    m<-.je_prepare(fixture(),o);testthat::expect_equal(setdiff(m$raw$term,'Residuals'),.je_encode('Group',m))
    o$modelTerms<-list();testthat::expect_error(.je_prepare(fixture(),o),'Select at least one model term')
})
testthat::test_that('one-way and repeated effect-size selections produce finite estimates', {
    for(repeated in c(FALSE,TRUE)) {
        o<-if(repeated) rm_options() else defaults()
        if(!repeated) {o$dependent<-'Outcome';o$fixedFactors<-'Group';o$effectSizeCi<-TRUE}
        o$effectSizeEstimates<-TRUE;o$effectSizeEtaSquared<-TRUE;o$effectSizePartialEtaSquared<-TRUE
        o$effectSizePartialOmegaSquared<-TRUE;o$effectSizeGeneralEtaSquared<-repeated
        es<-.je_effects(.je_prepare(fixture(),o,repeated))
        testthat::expect_true(nrow(es)>0)
        testthat::expect_true(all(is.finite(es$estimate)))
    }
})
testthat::test_that('restricted bootstrap intervals reach model summaries and marginal means', {
    o<-defaults();o$dependent<-'Outcome';o$fixedFactors<-'Group';o$restrictedSyntax<-'GroupControl < GroupTreatment'
    o$restrictedModelSummaryForAllModels<-TRUE;o$restrictedMarginalMeanForAllModels<-TRUE
    o$restrictedMarginalMeanTerms<-list('Group');o$restrictedBootstrap<-TRUE;o$restrictedBootstrapSamples<-100
    result<-.je_restricted(.je_prepare(fixture(),o))
    testthat::expect_match(result,'lower.CL',fixed=TRUE)
    testthat::expect_match(result,'Lower',fixed=TRUE)
    testthat::expect_match(result,'SE',fixed=TRUE)
})
testthat::test_that('restricted models accept intercept constraints and named reference models', {
    o<-defaults();o$dependent<-'Outcome';o$fixedFactors<-'Group';o$restrictedInterceptInclusion<-TRUE
    o$restrictedSyntax<-'.Intercept. > 0'
    testthat::expect_match(.je_restricted(.je_prepare(fixture(),o)),'GORIC model comparison',fixed=TRUE)
    o$restrictedInterceptInclusion<-FALSE;o$restrictedSyntax<-''
    o$restrictedModels<-list(list(label='Ordered',syntax='GroupControl < GroupTreatment'),list(label='Reverse',syntax='GroupControl > GroupTreatment'))
    o$restrictedModelComparison<-'unconstrained';o$restrictedModelComparisonReference<-'Ordered'
    testthat::expect_match(.je_restricted(.je_prepare(fixture(),o)),'Weight ratio',fixed=TRUE)
})

testthat::test_that('interaction restrictions use safe coefficient names', {
    o<-regular_options();o$restrictedSyntax<-'GroupTreatment.ContextB > 0'
    o$restrictedModelSummaryForAllModels<-TRUE;o$restrictedMarginalMeanForAllModels<-TRUE
    o$restrictedMarginalMeanTerms<-list(c('Group','Context'))
    testthat::expect_no_warning(result<-.je_restricted(.je_prepare(fixture(),o)))
    testthat::expect_match(result,'GroupTreatment.ContextB',fixed=TRUE)
    testthat::expect_match(result,'emmean',fixed=TRUE)
})
