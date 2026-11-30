testthat::test_that('selected sums of squares match car and sequential ANOVA', {
    d<-fixture()[-c(1:4,34:39),];o<-regular_options()
    for(kind in c('type1','type2','type3')) {
        o$sumOfSquares<-kind;m<-.je_prepare(d,o)
        ref<-if(kind=='type1') stats::anova(m$fit) else car::Anova(m$fit,type=if(kind=='type2')2 else 3)
        keep<-rownames(ref)!='(Intercept)'
        testthat::expect_equal(m$raw$ss,unname(ref[['Sum Sq']][keep]),tolerance=1e-6)
    }
})
testthat::test_that('RM covariates and subject dependence reach the fit and followups', {
    d<-fixture();o<-rm_options();a<-.je_prepare(d,o,TRUE)
    o$covariates<-'Age';b<-.je_prepare(d,o,TRUE)
    testthat::expect_false(isTRUE(all.equal(stats::fitted(a$fit$lm),stats::fitted(b$fit$lm))))
    testthat::expect_true('V5' %in% all.vars(formula(b$fit$lm)))
    e<-.je_emm(b,'W1');ref<-emmeans::emmeans(b$fit,'W1',model='multivariate')
    testthat::expect_equal(as.data.frame(e)$SE,as.data.frame(ref)$SE,tolerance=1e-6)
    testthat::expect_equal(max(as.data.frame(e)$df),stats::df.residual(b$fit$lm))
})
testthat::test_that('simple effects honor the selected moderators and retain covariates', {
    d<-fixture();o<-rm_options();o$betweenSubjectFactors<-c('Group','Context');o$covariates<-'Age'
    o$simpleMainEffectFactor<-'Time';o$simpleMainEffectModeratorFactorOne<-'Context'
    m<-.je_prepare(d,o,TRUE);a<-.je_simple(m)
    testthat::expect_equal(nrow(a$tests),2L)
    testthat::expect_true(all(grepl('Context =',a$tests$stratum,fixed=TRUE)))
    o$simpleMainEffectModeratorFactorTwo<-'Group';m$options<-o;b<-.je_simple(m)
    testthat::expect_equal(nrow(b$tests),4L)
    testthat::expect_true(all(is.finite(b$tests$F)))
})
testthat::test_that('structured and legacy designs map the same measurement order', {
    d<-fixture();o<-rm_options();legacy<-.je_prepare(d,o,TRUE)
    o$rmCells<-lapply(1:3,function(i) list(measure=o$repeatedMeasuresCells[i],cell=paste('Time =',c('Pre','Middle','Post')[i])))
    o$repeatedMeasuresFactors<-list(list(label='Time',levels=c('Pre','Middle','Post')))
    structured<-.je_prepare(d,o,TRUE)
    testthat::expect_equal(structured$raw,legacy$raw,tolerance=1e-6)
    o$rmCells[[2]]$measure<-NULL
    testthat::expect_error(.je_prepare(d,o,TRUE),'every repeated-measures cell')
    o<-rm_options();o$rmFactorSpec<-'A:a,b;B:c,d'
    testthat::expect_error(.je_prepare(d,o,TRUE),'every combination')
})
testthat::test_that('output alignment supports custom labels and filtered jamovi row IDs', {
    d<-fixture();rownames(d)<-paste0('id',seq_len(nrow(d)));d$Age[c(2,8)]<-NA
    m<-.je_prepare(d,regular_options())
    testthat::expect_equal(m$rows,setdiff(seq_len(nrow(d)),c(2L,8L)))
    rownames(d)<-as.character(2*seq_len(nrow(d)))
    m<-.je_prepare(d,regular_options())
    testthat::expect_equal(m$rows,2L*setdiff(seq_len(nrow(d)),c(2L,8L)))
    o<-regular_options();o$wlsWeights<-'Weights';d$Weights[1]<-0
    testthat::expect_error(.je_prepare(d,o),'strictly positive')
})
