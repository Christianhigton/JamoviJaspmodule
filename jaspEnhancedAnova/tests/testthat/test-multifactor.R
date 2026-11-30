mixed_options<-function() {
    o<-defaults(TRUE);o$rmFactorSpec<-'Time:Pre,Middle,Post;Condition:A,B'
    o$repeatedMeasuresCells<-paste0('c',1:6);o$betweenSubjectFactors<-'Group';o$covariates<-'Age';o
}
canonical_term<-function(x) vapply(strsplit(gsub(' × ',':',x,fixed=TRUE),':',fixed=TRUE),function(t) paste(sort(t),collapse=':'),character(1))
testthat::test_that('multifactor mixed RM results match execution of pinned JASP code', {
    d<-reference_data('mixed-covariate.csv');o<-mixed_options()
    for(kind in c('type1','type2','type3')) {
        o$sumOfSquares<-kind;m<-.je_prepare(d,o,TRUE)
        ref<-reference_data(paste0('jasp-mixed-',kind,'.csv'))
        actual<-m$raw
        pos<-match(canonical_term(.je_label(actual$term,m)),canonical_term(ref$term))
        testthat::expect_false(anyNA(pos))
        testthat::expect_equal(actual$ss,ref$Sum.Sq[pos],tolerance=1e-6)
        testthat::expect_equal(actual$F,ref$F.value[pos],tolerance=1e-6)
        testthat::expect_equal(actual$dfError,ref$den.Df[pos],tolerance=1e-6)
    }
})
testthat::test_that('pooled simple-effect errors match the JASP pooling algorithm', {
    m<-.je_prepare(reference_data('mixed-covariate.csv'),mixed_options(),TRUE)
    refs<-reference_data('jasp-pooled-simple-errors.csv')
    for(i in seq_len(nrow(refs))) {
        r<-.je_simple_pooled_error(m,.je_encode(refs$simple[i],m),.je_encode(strsplit(refs$moderators[i],',',fixed=TRUE)[[1]],m))
        testthat::expect_equal(unname(r['ms']),refs$ms[i],tolerance=1e-6)
        testthat::expect_equal(unname(r['df']),refs$df[i],tolerance=1e-6)
    }
})
testthat::test_that('within-only and mixed simple effects support two moderators', {
    o<-mixed_options();o$simpleMainEffectFactor<-'Time';o$simpleMainEffectModeratorFactorOne<-'Condition';o$simpleMainEffectModeratorFactorTwo<-'Group'
    m<-.je_prepare(reference_data('mixed-covariate.csv'),o,TRUE)
    testthat::expect_equal(nrow(.je_simple(m)$tests),4L)
    m$options$simpleMainEffectFactor<-'Group';m$options$simpleMainEffectModeratorFactorOne<-'Time';m$options$simpleMainEffectModeratorFactorTwo<-'Condition'
    r<-.je_simple(m)$tests
    testthat::expect_equal(nrow(r),6L);testthat::expect_true(all(is.finite(r$F)))
})
