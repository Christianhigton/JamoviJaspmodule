# Values published in JASP's independent verification tests at the revision
# recorded in tests/fixtures/README.md. Expected values are not produced by
# calling the implementation being tested.
testthat::test_that('one-way and factorial ANOVA match published JASP reference results', {
    o<-defaults();o$dependent<-'Score';o$fixedFactors<-'Group'
    m<-.je_prepare(reference_data('ANOVA.csv'),o)
    testthat::expect_equal(m$raw$ss[1],22.5718170718171,tolerance=1e-6)
    testthat::expect_equal(m$raw$F[1],.308172852029183,tolerance=1e-6)
    testthat::expect_equal(m$raw$p[1],.81930549448023,tolerance=1e-6)
    o$fixedFactors<-c('Norms','Standing');m<-.je_prepare(reference_data('FIanova.csv'),o)
    testthat::expect_equal(m$raw$ss[1:3],c(4.26666666666665,4994.13333333333,810.133333333333),tolerance=1e-6)
    testthat::expect_equal(m$raw$F[1:3],c(.35820895522388,209.641791044776,34.0074626865672),tolerance=1e-6)
})
testthat::test_that('repeated-measures ANOVA matches published JASP reference results', {
    o<-defaults(TRUE);o$repeatedMeasuresCells<-c('A2.control.','A1.experimental.')
    o$rmFactorNames<-'Condition';o$rmFactorLevels<-'control,experimental'
    m<-.je_prepare(reference_data('Ranova.csv'),o,TRUE)
    r<-m$raw[m$raw$term=='W1',]
    testthat::expect_equal(r$ss,20,tolerance=1e-6)
    testthat::expect_equal(r$F,22.5,tolerance=1e-6)
    testthat::expect_equal(r$p,.00105387125701656,tolerance=1e-6)
})
testthat::test_that('Friedman and Kruskal-Wallis match published JASP reference results', {
    o<-defaults(TRUE);o$repeatedMeasuresCells<-c('Treatment.I','Treatment.II','Treatment.III','Treatment.IV')
    o$rmFactorNames<-'Treatment';o$rmFactorLevels<-'I,II,III,IV';o$friedmanWithinFactor<-'Treatment';o$conoverTest<-TRUE
    m<-.je_prepare(reference_data('Friedman.csv'),o,TRUE);r<-.je_nonparametric(m)
    testthat::expect_equal(r$tests$statistic,11.9454545454546,tolerance=1e-6)
    testthat::expect_equal(r$tests$p,.00757236506542182,tolerance=1e-6)
    testthat::expect_equal(nrow(r$pairs),6L)
    o<-defaults();o$dependent<-'Score';o$fixedFactors<-'Treatment';o$kruskalWallisFactors<-'Treatment'
    r<-.je_nonparametric(.je_prepare(reference_data('KWanova.csv'),o))
    testthat::expect_equal(r$tests$statistic,13.844384244926,tolerance=1e-6)
    testthat::expect_equal(r$tests$p,.00098566686805503,tolerance=1e-6)
})
testthat::test_that('every built-in contrast matches coefficients from the exact JASP release', {
    o<-defaults();o$dependent<-'Score';o$fixedFactors<-'Group';o$contrastFactors<-'Group'
    m<-.je_prepare(reference_data('ANOVA.csv'),o)
    golden<-reference_data('jasp-contrast-coefficients.csv')
    for(kind in unique(golden$type)) {
        m$options$contrastType<-kind;r<-.je_contrasts(m)
        rows<-golden[golden$type==kind,,drop=FALSE]
        methods<-lapply(seq_len(nrow(rows)),function(i) as.numeric(rows[i,3:6]))
        ref<-as.data.frame(emmeans::contrast(.je_emm(m,m$factors),methods))
        testthat::expect_equal(r$estimate,ref$estimate,tolerance=1e-6)
        testthat::expect_equal(r$se,ref$SE,tolerance=1e-6)
    }
})
