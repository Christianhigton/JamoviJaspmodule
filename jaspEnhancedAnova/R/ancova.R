# Legacy ANCOVA used comma-separated strings. Parse terms without evaluating
# expressions, and keep unknown variables out of the model formula.
.je_ancova_options <- function(o) {
    structured<-.je_terms(o$modelTermsStructured)
    legacy<-trimws(.je_chr(o$modelTerms))
    if(nzchar(legacy)) {
        known<-c(.je_vec(o$fixedFactors),.je_vec(o$covariates))
        parsed<-lapply(strsplit(legacy,'[,;\n\r]+')[[1]],function(term) {
            components<-trimws(strsplit(trimws(term),':',fixed=TRUE)[[1]])
            components<-gsub('`','',components,fixed=TRUE)
            if(!length(components) || any(!components %in% known))
                stop('Unrecognized legacy ANCOVA model terms. Use comma-separated names and colon-separated interactions, or rebuild the model in the Model panel.',call.=FALSE)
            components
        })
        if(!length(structured)) {structured<-parsed;o$automaticModel<-FALSE}
    }
    terms<-if(isTRUE(o$automaticModel)) c(.je_combinations(.je_vec(o$fixedFactors)),as.list(.je_vec(o$covariates))) else structured
    ordered<-terms[order(lengths(terms))]
    covariate<-vapply(ordered,function(t)any(t %in% .je_vec(o$covariates)),logical(1))
    if(sum(covariate)<=length(.je_vec(o$covariates)) && length(ordered)) {
        key<-function(ts)vapply(ts,paste,character(1),collapse=':')
        combined<-c(ordered[!covariate],ordered[covariate])
        ordered<-combined[match(key(combined),key(ordered))]
    }
    o$modelTerms<-ordered;o$automaticModel<-FALSE
    o
}

.je_covariate_checks <- function(model) {
    o<-model$options;empty<-data.frame();out<-list()
    if(!length(model$covs) || !length(model$factors)) return(empty)
    if(isTRUE(o$slopeHomogeneity)) {
        additive<-c(.je_combinations(model$factors),as.list(model$covs))
        interactions<-unlist(lapply(model$factors,function(f)lapply(model$covs,function(c)c(f,c))),recursive=FALSE)
        fit<-function(terms) stats::lm(stats::as.formula(paste(model$dep,'~',.je_rhs(terms))),data=model$data,
            weights=if(is.null(model$weights)) NULL else model$data[[model$weights]])
        a<-fit(additive);b<-fit(c(additive,interactions))
        if(b$rank<ncol(stats::model.matrix(b)) || stats::df.residual(b)<1)
            stop('Slope homogeneity is not estimable: check factor cells, covariate variation, and residual degrees of freedom.',call.=FALSE)
        tab<-stats::anova(a,b)
        out[[1]]<-data.frame(test='Homogeneity of regression slopes',term='All factor × covariate interactions',
            df=tab$Df[2],dfError=stats::df.residual(b),F=tab$F[2],p=tab[['Pr(>F)']][2])
    }
    if(isTRUE(o$factorCovariateIndependenceCheck)) for(cov in model$covs) {
        fit<-stats::lm(stats::as.formula(paste(cov,'~',.je_rhs(.je_combinations(model$factors)))),model$data)
        tab<-stats::anova(fit)
        for(i in seq_len(nrow(tab)-1L)) out[[length(out)+1]]<-data.frame(test='Factor–covariate independence',
            term=paste(.je_label(cov,model),'~',.je_label(rownames(tab)[i],model)),df=tab$Df[i],
            dfError=stats::df.residual(fit),F=tab[['F value']][i],p=tab[['Pr(>F)']][i])
    }
    if(length(out)) do.call(rbind,out) else empty
}

.je_covariate_plot <- function(model,ids,x,line,facet) {
    if(any(!ids[-1] %in% model$factors)) stop('Use categorical factors for covariate plot lines and panels.',call.=FALSE)
    if(!ids[1] %in% unlist(model$betweenTerms)) stop('The plotted covariate must be in the model.',call.=FALSE)
    values<-seq(min(model$data[[ids[1]]]),max(model$data[[ids[1]]]),length.out=60)
    o<-model$options
    grid<-emmeans::emmeans(model$fit,specs=ids,at=stats::setNames(list(values),ids[1]))
    d<-as.data.frame(summary(grid,infer=c(TRUE,FALSE),level=o$descriptivePlotCiLevel/100))
    d$.mean<-d$emmean;delta<-if(o$descriptivePlotErrorBarType=='se')d$SE else (d$upper.CL-d$lower.CL)/2
    d$.lower<-d$emmean-delta;d$.upper<-d$emmean+delta
    list(data=d,x=ids[1],line=if(nzchar(line))ids[2] else NULL,facet=if(nzchar(facet))tail(ids,1) else NULL,
        xLabel=x,lineLabel=line,facetLabel=facet,yLabel=paste('Adjusted',unname(model$names[model$dep])),
        error=isTRUE(o$descriptivePlotErrorBar),trend=TRUE)
}
