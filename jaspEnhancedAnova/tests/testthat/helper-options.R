module_root <- if (dir.exists('jaspEnhancedAnova')) 'jaspEnhancedAnova' else '../..'
reference_data<-function(name) utils::read.csv(file.path(module_root,'tests/fixtures',name))
defaults <- function(repeated=FALSE) {
    stem <- if(repeated) 'enhancedRepeatedMeasuresAnova' else 'enhancedAnova'
    a <- yaml::yaml.load(paste(readLines(file.path(module_root,'jamovi',paste0(stem,'.a.yaml')),encoding='UTF-8'),collapse='\n'))
    stats::setNames(lapply(a$options,function(o)o$default),vapply(a$options,`[[`,character(1),'name'))
}
fixture <- function() {
    set.seed(101)
    n<-64
    d<-data.frame('Group'=factor(rep(c('Control','Treatment'),each=n/2)),
        'Context'=factor(rep(c('A','B'),n/2)),Age=rnorm(n,40,8),check.names=FALSE)
    subject<-rnorm(n,sd=3)
    d[['Pre score']]<-subject+.2*d$Age+rnorm(n)
    d[['Middle score']]<-subject+.4*d$Age+as.numeric(d$Group)+rnorm(n)
    d[['Post score']]<-subject+.7*d$Age+2*as.numeric(d$Group)+rnorm(n)
    d$Outcome<-subject+.5*d$Age+as.numeric(d$Group)*as.numeric(d$Context)+rnorm(n)
    d$Weights<-seq(.5,2,length.out=n)
    d
}
regular_options <- function() {
    o<-defaults();o$dependent<-'Outcome';o$fixedFactors<-c('Group','Context');o$covariates<-'Age';o
}
rm_options <- function() {
    o<-defaults(TRUE);o$rmFactorNames<-'Time';o$rmFactorLevels<-'Pre,Middle,Post';
    o$repeatedMeasuresCells<-c('Pre score','Middle score','Post score');o$betweenSubjectFactors<-'Group';o
}
