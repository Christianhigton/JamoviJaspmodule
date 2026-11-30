.je_observations <- function(model) {
    if(model$repeated) model$long else {
        d<-model$data;d$.value<-d[[model$dep]];d$.subject<-factor(seq_len(nrow(d)));d
    }
}
.je_descriptive <- function(model) {
    d<-.je_observations(model);f<-c(model$factors,model$within)
    groups<-if(length(f)) split(seq_len(nrow(d)),interaction(d[,f,drop=FALSE],drop=TRUE)) else list(All=seq_len(nrow(d)))
    do.call(rbind,lapply(groups,function(rows) {
        y<-d$.value[rows];n<-length(y);sd<-stats::sd(y);se<-sd/sqrt(n);ci<-stats::qt(.975,n-1)*se
        label<-if(length(f)) paste(paste(.je_label(f,model),vapply(d[rows[1],f,drop=FALSE],function(x) as.character(x[[1]]),character(1)),sep=' = '),collapse='; ') else 'All'
        data.frame(term=label,n=n,mean=mean(y),sd=sd,se=se,lower=mean(y)-ci,upper=mean(y)+ci)
    }))
}
.je_assumptions <- function(model) {
    o<-model$options;out<-list()
    if(isTRUE(o$homogeneityTests) && length(model$factors)) {
        d<-.je_observations(model)
        groups<-if(model$repeated) split(seq_len(nrow(d)),interaction(d[,model$within,drop=FALSE],drop=TRUE)) else list(All=seq_len(nrow(d)))
        for(label in names(groups)) {
            s<-d[groups[[label]],,drop=FALSE];g<-interaction(s[,model$factors,drop=FALSE],drop=TRUE)
            lev<-car::leveneTest(s$.value,g,center=mean)
            out[[length(out)+1]]<-data.frame(test='Levene',term=label,statistic=lev[['F value']][1],df=lev$Df[1],p=lev[['Pr(>F)']][1],gg=NA_real_,hf=NA_real_)
        }
    }
    if(model$repeated && isTRUE(o$sphericityTests)) {
        sph<-model$summary$sphericity.tests;adj<-model$summary$pval.adjustments
        if(!is.null(sph)) for(term in rownames(sph)) {
            ws<-intersect(strsplit(term,':',fixed=TRUE)[[1]],model$within)
            q<-prod(vapply(model$long[,ws,drop=FALSE],function(x)nlevels(x)-1L,integer(1)))
            out[[length(out)+1]]<-data.frame(test='Mauchly',term=.je_label(term,model),statistic=sph[term,1],df=q*(q+1)/2-1,p=sph[term,2],
                gg=adj[term,'GG eps'],hf=pmin(1,adj[term,'HF eps']))
        }
    }
    if(length(out)) do.call(rbind,out) else data.frame()
}
.je_plot_state <- function(model,name) {
    o<-model$options
    fit<-if(model$repeated) model$fit$lm else model$fit
    if(name %in% c('qqPlot','residualPlot')) {
        r<-stats::residuals(fit)
        if(model$repeated) {
            sigma<-sqrt(colSums(r^2)/stats::df.residual(fit))
            r<-as.vector(sweep(r,2,sigma,'/'))
        } else r<-stats::rstandard(fit)
        return(list(data=data.frame(residual=r,fitted=as.vector(stats::fitted(fit))),ci=isTRUE(o$qqPlotCi),level=(o$qqPlotCiLevel %||% 95)/100))
    }
    prefix<-switch(name,descriptivePlot='descriptivePlot',barPlot='barPlot',raincloudPlot='rainCloud')
    x<-.je_chr(o[[paste0(prefix,'HorizontalAxis')]])
    line<-if(name=='descriptivePlot') .je_chr(o$descriptivePlotSeparateLines) else ''
    facet<-.je_chr(o[[paste0(prefix,if(name=='descriptivePlot') 'SeparatePlot' else 'SeparatePlots')]])
    fs<-c(x,line,facet);fs<-fs[nzchar(fs)]
    if(anyDuplicated(fs)) stop('Use different factors for the horizontal axis, lines, and panels.',call.=FALSE)
    ids<-.je_encode(fs,model)
    if(name=='descriptivePlot' && isTRUE(model$ancova) && ids[1] %in% model$covs)
        return(.je_covariate_plot(model,ids,x,line,facet))
    if(!all(ids %in% c(model$factors,model$within))) stop('Plot assignments must be factors from the current design.',call.=FALSE)
    d<-.je_observations(model)
    # JASP distinguishes averaging unused RM cells from concatenating them for
    # descriptive plots. Inferential followups always retain subject dependence.
    keep<-unique(c('.subject',ids))
    average<-if(name=='descriptivePlot') isTRUE(o$descriptivePlotErrorBarPooled) else if(name=='barPlot') isTRUE(o$usePooledStandErrorCITwo) else FALSE
    if(model$repeated && average) {
        d<-stats::aggregate(d$.value,d[,keep,drop=FALSE],mean);names(d)[ncol(d)]<-'.value'
    }
    state<-list(data=d,x=ids[1],line=if(nzchar(line)) ids[2] else NULL,
        facet=if(nzchar(facet)) tail(ids,1) else NULL,
        xLabel=x,lineLabel=line,facetLabel=facet,
        yLabel=if(model$repeated) .je_chr(o[[switch(name,descriptivePlot='descriptivePlotYAxisLabel',barPlot='labelYAxisTwo',raincloudPlot='rainCloudYAxisLabel')]]) else unname(model$names[model$dep]),
        flip=isTRUE(o$rainCloudHorizontalDisplay) && name=='raincloudPlot',zero=isTRUE(o$barPlotHorizontalZeroFix))
    if(!nzchar(state$yLabel)) state$yLabel<-'Outcome'
    if(name=='raincloudPlot') return(state)
    normal<-if(name=='descriptivePlot') isTRUE(o$normalizeErrorBarsDescriptives) else isTRUE(o$normalizeErrorBarsBarplot)
    d$.errorValue<-d$.value
    correction<-1
    w<-intersect(ids,model$within)
    if(model$repeated && normal && length(w)) {
        subjectMean<-stats::ave(d$.value,d$.subject,FUN=mean)
        between<-intersect(ids,model$factors)
        grand<-if(length(between)) stats::ave(d$.value,interaction(d[,between,drop=FALSE]),FUN=mean) else mean(d$.value)
        d$.errorValue<-d$.value-subjectMean+grand
        k<-prod(vapply(d[,w,drop=FALSE],nlevels,integer(1)))
        if(k>1) correction<-sqrt(k/(k-1))
    }
    chunks<-split(seq_len(nrow(d)),interaction(d[,ids,drop=FALSE],drop=TRUE))
    lev<-(o[[if(name=='barPlot') 'barPlotCiInterval' else 'descriptivePlotCiLevel']] %||% 95)/100
    kind<-.je_chr(o[[paste0(prefix,'ErrorBarType')]])
    state$error<-isTRUE(o[[if(name=='barPlot') 'barPlotErrorBars' else 'descriptivePlotErrorBar']])
    state$data<-do.call(rbind,lapply(chunks,function(rows) {
        r<-d[rows[1],ids,drop=FALSE];n<-length(rows);r$.mean<-mean(d$.value[rows])
        se<-stats::sd(d$.errorValue[rows])/sqrt(n)*correction
        delta<-if(kind=='se') se else stats::qt(1-(1-lev)/2,n-1)*se
        r$.lower<-r$.mean-delta;r$.upper<-r$.mean+delta;r
    }))
    state
}
.je_draw <- function(state,kind,ggtheme=NULL) {
    plot<-.je_render(state,kind,ggtheme)
    if(!inherits(plot,'ggplot')) return(FALSE)
    print(plot)
    TRUE
}
.je_render <- function(state,kind,ggtheme=NULL) {
    if(is.null(state)) return(FALSE)
    d<-state$data
    theme<-if(is.null(ggtheme)) ggplot2::theme_minimal(base_size=12) else ggtheme
    if(kind=='qq') {
        y<-sort(d$residual[is.finite(d$residual)]);n<-length(y)
        if(n<3) return(FALSE)
        q<-data.frame(x=stats::qnorm(stats::ppoints(n)),y=y)
        p<-ggplot2::ggplot(q,ggplot2::aes(x=x,y=y))
        if(state$ci) {
            a<-(1-state$level)/2;i<-seq_len(n)
            q$lower<-stats::qnorm(stats::qbeta(a,i,n+1-i));q$upper<-stats::qnorm(stats::qbeta(1-a,i,n+1-i))
            p<-ggplot2::ggplot(q,ggplot2::aes(x=x,y=y))+ggplot2::geom_ribbon(ggplot2::aes(ymin=lower,ymax=upper),fill='#D9E7F3',alpha=.65)
        }
        return(p+ggplot2::geom_abline(slope=1,intercept=0,colour='#778899',linetype='dashed')+
            ggplot2::geom_point(colour='#286595',size=1.8)+ggplot2::labs(x='Theoretical quantiles',y='Standardized residuals')+theme)
    }
    if(kind=='residual') return(ggplot2::ggplot(d,ggplot2::aes(x=fitted,y=residual))+
        ggplot2::geom_hline(yintercept=0,colour='#778899',linetype='dashed')+
        ggplot2::geom_point(colour='#286595',alpha=.65,size=1.8)+ggplot2::labs(x='Fitted value',y='Standardized residual')+theme)
    if(kind=='raincloud') {
        p<-ggplot2::ggplot(d,ggplot2::aes(x=.data[[state$x]],y=.data[['.value']],fill=.data[[state$x]]))+
            ggplot2::geom_violin(trim=FALSE,alpha=.25,colour=NA)+
            ggplot2::geom_boxplot(width=.13,outlier.shape=NA,alpha=.65)+
            ggplot2::geom_point(position=ggplot2::position_jitter(width=.07,seed=120),alpha=.4,size=1.4)+ggplot2::guides(fill='none')
        if(state$flip) p<-p+ggplot2::coord_flip()
    } else if(kind=='bar') {
        p<-ggplot2::ggplot(d,ggplot2::aes(x=.data[[state$x]],y=.data[['.mean']],fill=.data[[state$x]]))+
            ggplot2::geom_col(width=.65,alpha=.85)+ggplot2::guides(fill='none')
        if(state$error) p<-p+ggplot2::geom_errorbar(ggplot2::aes(ymin=.lower,ymax=.upper),width=.13)
        if(!state$zero) p<-p+ggplot2::coord_cartesian(ylim=range(c(d$.lower,d$.upper),na.rm=TRUE))
    } else {
        p<-if(is.null(state$line)) ggplot2::ggplot(d,ggplot2::aes(x=.data[[state$x]],y=.data[['.mean']],group=1)) else
            ggplot2::ggplot(d,ggplot2::aes(x=.data[[state$x]],y=.data[['.mean']],colour=.data[[state$line]],group=.data[[state$line]]))
        p<-p+ggplot2::geom_line(linewidth=.6)
        if(!isTRUE(state$trend)) p<-p+ggplot2::geom_point(size=2.5)
        if(state$error) {
            if(isTRUE(state$trend)) p<-p+ggplot2::geom_ribbon(ggplot2::aes(ymin=.lower,ymax=.upper),alpha=.15,colour=NA)
            else p<-p+ggplot2::geom_errorbar(ggplot2::aes(ymin=.lower,ymax=.upper),width=.1)
        }
    }
    if(!is.null(state$facet)) p<-p+ggplot2::facet_wrap(stats::reformulate(state$facet),labeller='label_both')
    p+ggplot2::labs(x=state$xLabel,y=state$yLabel,colour=state$lineLabel)+
        ggplot2::scale_fill_brewer(palette='Set2')+theme
}
