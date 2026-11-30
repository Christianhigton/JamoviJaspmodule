testthat::test_that('Mauchly degrees of freedom and epsilons are reported', {
    m<-.je_prepare(fixture(),rm_options(),TRUE)
    a<-.je_assumptions(m)
    testthat::expect_true(nrow(a)>0)
    testthat::expect_equal(a$df[a$test=='Mauchly'],rep(2,sum(a$test=='Mauchly')))
    testthat::expect_true(all(is.finite(a$gg)))
    testthat::expect_true(all(a$hf<=1))
})

testthat::test_that('dataset outputs retain original row IDs and omit incomplete subjects', {
    d<-fixture();rownames(d)<-as.character(seq(2,128,by=2));d$Outcome[3]<-NA
    o<-regular_options();o$residsOV<-TRUE;o$predictOV<-TRUE
    m<-.je_prepare(d,o)
    output<-function() {
        e<-new.env();e$setTitle<-function(x)e$title<-x
        e$setRowNums<-function(x)e$rows<-x;e$setValues<-function(x)e$values<-x;e
    }
    res<-output();pred<-output();saved<-new.env();saved$setContent<-function(x)NULL
    .je_save_columns(list(results=list(residsOV=res,predictOV=pred,savedColumns=saved)),m)
    testthat::expect_equal(res$rows,as.integer(rownames(d)[-3]))
    testthat::expect_equal(pred$rows,res$rows)
    testthat::expect_equal(as.vector(pred$values+res$values),d$Outcome[-3])
})

testthat::test_that('rank follow-ups retain correction columns and grouped Friedman sample size', {
    o<-defaults();o$dependent<-'Outcome';o$fixedFactors<-'Group';o$kruskalWallisFactors<-'Group';o$postHocTypeDunn<-TRUE
    a<-.je_nonparametric(.je_prepare(fixture(),o))
    testthat::expect_true(all(c('p','pBonf','pHolm','rankA','rankB','rb') %in% names(a$pairs)))
    o<-rm_options();o$friedmanWithinFactor<-'Time';o$friedmanBetweenFactor<-'Group';o$conoverTest<-TRUE
    a<-.je_nonparametric(.je_prepare(fixture(),o,TRUE))
    testthat::expect_equal(nrow(a$tests),2L)
    testthat::expect_equal(a$tests$eta,a$tests$statistic/(32*2))
    testthat::expect_equal(nrow(a$pairs),6L)
    testthat::expect_true(all(a$pairs$pHolm>=a$pairs$p))
})
