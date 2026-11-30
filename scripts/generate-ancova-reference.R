# Execute the checksum-pinned JASP bundle's model constructor independently.
Sys.setlocale('LC_CTYPE','English_United Kingdom.utf8')
.libPaths(c('build/rlib','C:/Program Files/jamovi 2.7.41.0/Resources/modules/base/R',.libPaths()))
e<-new.env(parent=globalenv());lazyLoad('temp/reference/exact-release/R/jaspAnova',e)
for(n in ls(e,all.names=TRUE)) {f<-get(n,e);if(is.function(f)){environment(f)<-e;assign(n,f,e)}}
e$.v<-identity;e$isTryError<-function(x)inherits(x,'try-error')
set.seed(20261201)
out<-'jaspEnhancedAnova/tests/fixtures'
for(balanced in c(TRUE,FALSE)) {
    n<-if(balanced) 64 else 53
    d<-data.frame(Group=factor(rep(c('Control','Treatment'),length.out=n)),Context=factor(rep(c('A','A','B','B'),length.out=n)),Age=rnorm(n,40,8),Baseline=rnorm(n),Weights=runif(n,.5,2))
    d$Outcome<-.5*d$Age+2*d$Baseline+as.numeric(d$Group)*as.numeric(d$Context)+rnorm(n,sd=2)
    key<-if(balanced)'balanced' else 'unbalanced'
    write.csv(d,file.path(out,paste0('ancova-',key,'.csv')),row.names=FALSE)
    opts<-list(dependent='Outcome',fixedFactors=c('Group','Context'),covariates=c('Age','Baseline'),
        modelTerms=lapply(list('Group','Context',c('Group','Context'),'Age','Baseline'),function(t)list(components=t)))
    rows<-list()
    for(weighted in c(FALSE,TRUE)) {
        opts$wlsWeights<-if(weighted)'Weights' else NULL
        fitted<-local({old<-options(contrasts=c('contr.sum','contr.poly'));on.exit(options(old));e$.anovaModel(d,opts)})$model
        for(type in 1:3) {
            a<-if(type==1)stats::anova(fitted) else car::Anova(fitted,type=type)
            a<-a[!rownames(a)%in%c('(Intercept)','Residuals'),,drop=FALSE]
            rows[[length(rows)+1]]<-data.frame(weighted=weighted,type=type,term=rownames(a),ss=a[['Sum Sq']],df=a$Df,F=a[['F value']],p=a[['Pr(>F)']])
        }
        emm<-as.data.frame(emmeans::emmeans(fitted,~Group*Context))
        write.csv(emm,file.path(out,paste0('jasp-ancova-',key,if(weighted)'-weighted' else '', '-means.csv')),row.names=FALSE)
    }
    write.csv(do.call(rbind,rows),file.path(out,paste0('jasp-ancova-',key,'.csv')),row.names=FALSE)
}
