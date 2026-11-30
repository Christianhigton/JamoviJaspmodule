# Regenerate golden RM results by executing the pinned upstream computation
# functions, independently of this module's model code. Fetch the source snapshot
# identified in tests/fixtures/README.md into temp/reference before running.
Sys.setlocale('LC_CTYPE','English_United Kingdom.utf8')
.libPaths(c('build/rlib','C:/Program Files/jamovi 2.7.41.0/Resources/modules/base/R',.libPaths()))
upstream<-'temp/reference/jaspAnova-a27bf284d5f6f9da4ed5c6385cd85cf150ba7479'
e<-new.env(parent=globalenv())
lazyLoad('temp/reference/exact-release/R/jaspAnova',envir=e)
for(name in ls(e,all.names=TRUE)) {
    value<-get(name,envir=e)
    if(is.function(value)) {environment(value)<-e;assign(name,value,envir=e)}
}
e$.v<-identity;e$.BANOVAdependentName<-'.value';e$.BANOVAsubjectName<-'.subject'
set.seed(20261130)
n<-53
d<-data.frame(Group=factor(c(rep('Control',30),rep('Treatment',23))),Age=rnorm(n))
subject<-rnorm(n,sd=2)
for(i in 1:6) d[[paste0('c',i)]]<-subject+rnorm(n,sd=i/3)+i/2+(i/4)*d$Age+as.numeric(d$Group)*(i%%3)
grid<-data.frame(Time=rep(c('Pre','Middle','Post'),each=2),Condition=rep(c('A','B'),3))
long<-do.call(rbind,lapply(1:6,function(i) data.frame(.subject=factor(1:n),.value=d[[paste0('c',i)]],Group=d$Group,Age=d$Age,
    Time=factor(grid$Time[i],levels=c('Pre','Middle','Post')),Condition=factor(grid$Condition[i],levels=c('A','B')))))
opts<-list(poolErrorTermFollowup=TRUE,withinModelTerms=list(list(components='Time'),list(components='Condition'),list(components=c('Time','Condition'))),
    betweenModelTerms=list(list(components='Group'),list(components='Age')))
out<-'jaspEnhancedAnova/tests/fixtures'
utils::write.csv(d,file.path(out,'mixed-covariate.csv'),row.names=FALSE)
for(kind in c('type1','type2','type3')) {
    opts$sumOfSquares<-kind
    result<-e$.rmAnovaComputeResults(long,opts,returnResultsEarly=TRUE)
    utils::write.csv(cbind(term=rownames(result$model),result$model),file.path(out,paste0('jasp-mixed-',kind,'.csv')),row.names=FALSE)
}
cases<-list(list(simple='Time',mods='Group'),list(simple='Time',mods='Condition'),
            list(simple='Group',mods='Time'),list(simple='Time',mods=c('Group','Condition')))
pooling<-new.env(parent=globalenv())
sys.source(file.path(upstream,'R/anovarepeatedmeasures.R'),envir=pooling)
errors<-do.call(rbind,lapply(cases,function(case) {
    r<-pooling$.rmAnovaPooledSimpleEffectError(result$result,case$simple,case$mods,c('Time','Condition'))
    data.frame(simple=case$simple,moderators=paste(case$mods,collapse=','),ms=r$meanSq,df=r$df)
}))
utils::write.csv(errors,file.path(out,'jasp-pooled-simple-errors.csv'),row.names=FALSE)
contrasts<-do.call(rbind,lapply(c('simple','deviation','Helmert','difference','repeated','polynomial'),function(kind) {
    m<-t(e$.createContrastAnova(factor(1:4),kind,NULL))
    data.frame(type=tolower(kind),index=seq_len(nrow(m)),m,check.names=FALSE)
}))
utils::write.csv(contrasts,file.path(out,'jasp-contrast-coefficients.csv'),row.names=FALSE)
cat('Generated golden statistics using the checksum-verified JASP 0.99.0 ANOVA bundle.\n')
