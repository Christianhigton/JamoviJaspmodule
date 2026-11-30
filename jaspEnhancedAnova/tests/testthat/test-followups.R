testthat::test_that('marginal means, contrasts, and plot states use requested factors', {
    o<-rm_options();o$covariates<-'Age';o$marginalMeanTerms<-list('Time');o$marginalMeansPairwise<-TRUE
    o$contrastType<-'repeated';o$contrastFactors<-'Time'
    m<-.je_prepare(fixture(),o,TRUE)
    a<-.je_marginal(m);testthat::expect_equal(nrow(a$means),3L);testthat::expect_equal(nrow(a$pairs),3L)
    c<-.je_contrasts(m);testthat::expect_equal(nrow(c),2L);testthat::expect_true(all(is.finite(c$se)))
    m$options$descriptivePlotHorizontalAxis<-'Time';m$options$descriptivePlotSeparateLines<-'Group'
    p<-.je_plot_state(m,'descriptivePlot')
    testthat::expect_equal(nrow(p$data),6L)
    testthat::expect_s3_class(.je_render(p,'descriptive'),'ggplot')
})
testthat::test_that('invalid custom contrasts fail explicitly', {
    o<-regular_options();o$contrastType<-'custom';o$contrastFactors<-'Group';o$contrastSyntax<-'1 1'
    m<-.je_prepare(fixture(),o)
    testthat::expect_error(.je_contrasts(m),'summing to zero')
})
testthat::test_that('restricted hypotheses use the actual interface options', {
    o<-defaults();o$dependent<-'Outcome';o$fixedFactors<-'Group';o$restrictedAvailableCoefficients<-TRUE
    m<-.je_prepare(fixture(),o)
    available<-.je_restricted(m)
    testthat::expect_match(available,'GroupControl',fixed=TRUE)
    m$options$restrictedSyntax<-'GroupControl < GroupTreatment'
    result<-.je_restricted(m)
    testthat::expect_match(result,'GORIC model comparison',fixed=TRUE)
    o<-rm_options();o$betweenSubjectFactors<-character();o$restrictedSyntax<-'Pre.score < Middle.score < Post.score'
    m<-.je_prepare(fixture(),o,TRUE)
    testthat::expect_match(.je_restricted(m),'GORICA model comparison',fixed=TRUE)
})
