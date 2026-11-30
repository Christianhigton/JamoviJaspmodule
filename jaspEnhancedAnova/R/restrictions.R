.je_html_table <- function(x,highlight=rep(FALSE,nrow(as.data.frame(x)))) {
    x<-as.data.frame(x)
    if(!nrow(x)) return('')
    fmt<-function(v) .je_escape(if(is.numeric(v)) format(v,digits=5,trim=TRUE) else as.character(v))
    paste0('<table><thead><tr>',paste(paste0('<th>',.je_escape(names(x)),'</th>'),collapse=''),
        '</tr></thead><tbody>',paste(vapply(seq_len(nrow(x)),function(i)
            paste0(if(isTRUE(highlight[i])) '<tr style="font-weight:600">' else '<tr>',paste(vapply(x,function(col) paste0('<td>',fmt(col[i]),'</td>'),character(1)),collapse=''),'</tr>'),character(1)),collapse=''),'</tbody></table>')
}
.je_seed <- function(seed,expr) {
    existed<-exists('.Random.seed',.GlobalEnv,inherits=FALSE)
    if(existed) old<-get('.Random.seed',.GlobalEnv)
    on.exit(if(existed) assign('.Random.seed',old,.GlobalEnv) else if(exists('.Random.seed',.GlobalEnv,inherits=FALSE)) rm('.Random.seed',envir=.GlobalEnv),add=TRUE)
    set.seed(seed);force(expr)
}
.je_restriction_fit <- function(model) {
    rhs<-.je_rhs(model$betweenTerms)
    include<-isTRUE(model$options$restrictedInterceptInclusion)
    if(!include && length(model$betweenTerms)) rhs<-paste(rhs,'- 1')
    lhs<-if(model$repeated) paste0('cbind(',paste(model$dep,collapse=','),')') else model$dep
    formula<-stats::as.formula(paste(lhs,'~',rhs))
    contrasts<-stats::setNames(rep(list('contr.treatment'),length(model$factors)),model$factors)
    stats::lm(formula,model$data,contrasts=contrasts,
        weights=if(is.null(model$weights)) NULL else model$data[[model$weights]])
}
.je_restriction_parameters <- function(fit,model) {
    b<-stats::coef(fit);cov<-stats::vcov(fit)
    nm<-if(is.matrix(b) && nrow(b)==1) colnames(b) else colnames(cov)
    b<-as.vector(b);names(b)<-nm
    labels<-nm
    for(k in names(model$names)[order(nchar(names(model$names)),decreasing=TRUE)]) labels<-gsub(k,model$names[[k]],labels,fixed=TRUE)
    labels<-gsub('(Intercept)','.Intercept.',labels,fixed=TRUE)
    labels<-gsub(':','.',labels,fixed=TRUE)
    aliases<-make.names(labels,unique=TRUE)
    list(b=b,cov=cov,names=nm,aliases=aliases)
}
.je_restriction_alias_fit <- function(fit,pars) {
    # Colons in interaction coefficients are R's sequence operator in the
    # restriction parser. Give both the design and coefficients safe aliases.
    fit$x<-stats::model.matrix(fit)
    colnames(fit$x)<-pars$aliases
    names(fit$coefficients)<-pars$aliases
    fit
}
.je_restricted <- function(model) {
    o<-model$options;hypotheses<-o$restrictedModels %||% list()
    hypotheses<-Filter(function(h) nzchar(trimws(.je_chr(h$syntax))),hypotheses)
    if(!length(hypotheses) && nzchar(trimws(.je_chr(o$restrictedSyntax))))
        hypotheses<-list(list(label='H1',syntax=o$restrictedSyntax))
    if(!length(hypotheses) && !isTRUE(o$restrictedAvailableCoefficients)) return('')
    fit<-.je_restriction_fit(model);pars<-.je_restriction_parameters(fit,model)
    if(!model$repeated) fit<-.je_restriction_alias_fit(fit,pars)
    out<-if(isTRUE(o$restrictedAvailableCoefficients)) paste0('<h4>Available coefficients</h4>',.je_html_table(data.frame(Coefficient=pars$aliases,Estimate=pars$b))) else ''
    if(!length(hypotheses)) return(out)
    models<-stats::setNames(lapply(hypotheses,function(h) .je_chr(h$syntax)),vapply(seq_along(hypotheses),function(i) {
        n<-.je_chr(hypotheses[[i]]$label);if(nzchar(n)) n else paste0('H',i)
    },character(1)))
    if(anyDuplicated(names(models))) stop('Hypothesis model names must be unique.',call.=FALSE)
    translate<-function(s,rm=model$repeated) {
        # Token replacement avoids interpreting or executing arbitrary R expressions.
        tokens<-gregexpr('[.A-Za-z][.A-Za-z0-9_]*',s,perl=TRUE)
        words<-regmatches(s,tokens)[[1]]
        idx<-match(words,pars$aliases)
        if(anyNA(idx)) stop(paste('Unknown coefficient:',paste(unique(words[is.na(idx)]),collapse=', '),'. Enable Show available coefficients.'),call.=FALSE)
        regmatches(s,tokens)<-list(words);s
    }
    constraints<-lapply(models,translate)
    comparison<-.je_chr(o$restrictedModelComparison)
    if(!nzchar(comparison)) comparison<-'complement'
    if(length(models)>1 && comparison=='complement') stop('A complement comparison requires a single hypothesis model. Select the unconstrained reference for multiple models.',call.=FALSE)
    args<-list(object=fit,hypotheses=constraints,comparison=comparison,type='goric')
    if(model$repeated) {
        b<-pars$b;names(b)<-pars$aliases
        cov<-pars$cov;dimnames(cov)<-list(pars$aliases,pars$aliases)
        args$object<-b;args$VCOV<-cov;args$type<-'gorica';args$sample_nobs<-nrow(model$data)
    }
    result<-.je_seed(o$bootstrapSeed %||% 12345,do.call(restriktor::goric,args))
    if(!is.null(result$ratio.gw))
        colnames(result$ratio.gw)<-sub('^vs[.] ', '', colnames(result$ratio.gw))
    tab<-result$result
    if(!is.null(tab)) {
        if(isTRUE(o$restrictedModelComparisonWeights) && !is.null(result$ratio.gw)) {
            reference<-.je_chr(o$restrictedModelComparisonReference)
            if(!reference %in% colnames(result$ratio.gw)) stop('The reference must name a model included in this comparison.',call.=FALSE)
            tab[['Weight ratio']]<-result$ratio.gw[,reference]
        }
        out<-paste0(out,'<h4>',toupper(args$type),' model comparison</h4>',.je_html_table(tab))
    }
    if(isTRUE(o$restrictedModelComparisonMatrix) && !is.null(result$ratio.gw))
        out<-paste0(out,'<h4>Relative model weights</h4>',.je_html_table(cbind(Model=rownames(result$ratio.gw),as.data.frame(result$ratio.gw))))
    robust<-.je_chr(o$restrictedHeterogeneityCorrection)
    se<-if(robust=='none' || !nzchar(robust)) 'standard' else sub('huberWhite','HC',robust,fixed=TRUE)
    for(i in seq_along(models)) {
        fitted<-if(model$repeated) result$objectList[[i]] else restriktor::restriktor(fit,constraints=constraints[[i]],se=se)
        out<-paste0(out,'<h4>',.je_escape(names(models)[i]),'</h4>')
        summaryRequested<-isTRUE(o$restrictedModelSummaryForAllModels) || isTRUE(hypotheses[[i]]$summary)
        marginalRequested<-isTRUE(o$restrictedMarginalMeanForAllModels) || isTRUE(hypotheses[[i]]$marginalMean)
        draws<-if(isTRUE(o$restrictedBootstrap) && (summaryRequested || marginalRequested)) .je_restricted_draws(model,constraints[[i]],se,pars) else NULL
        if(summaryRequested || isTRUE(o$restrictedModelComparisonCoefficients)) {
            b<-if(is.null(draws)) restriktor::coef.restriktor(fitted) else apply(draws,1,stats::median)
            highlighted<-rep(FALSE,length(b))
            if(isTRUE(o$restrictedModelComparisonCoefficients) && isTRUE(o$restrictedModelComparisonCoefficientsHighlight) && length(fitted$iact) && !is.null(fitted$constraints)) {
                active<-fitted$iact[fitted$iact>0 & fitted$iact<=nrow(fitted$constraints)]
                if(length(active)) highlighted<-colSums(abs(fitted$constraints[active,,drop=FALSE]))>1e-8
            }
            table<-data.frame(Coefficient=pars$aliases,Estimate=as.vector(b))
            if(!is.null(draws)) {
                alpha<-(1-o$restrictedBootstrapCiLevel/100)/2
                table$SE<-apply(draws,1,stats::sd)
                table$Lower<-apply(draws,1,stats::quantile,probs=alpha)
                table$Upper<-apply(draws,1,stats::quantile,probs=1-alpha)
            } else if(!model$repeated && summaryRequested) {
                coefs<-stats::coef(summary(fitted))
                table$SE<-coefs[,2];table$t<-coefs[,3];table$p<-coefs[,4]
            }
            out<-paste0(out,.je_html_table(table,highlighted))
        }
        if((isTRUE(o$restrictedInformedHypothesisTestForAllModels) || isTRUE(hypotheses[[i]]$informedHypothesisTest)) && !model$repeated) {
            tests<-lapply(c('A','B'),function(kind) {
                r<-restriktor::conTest(fitted,type=kind,test='F')
                data.frame(Test=kind,Statistic=r$Ts,p=r$pvalue)
            })
            out<-paste0(out,.je_html_table(do.call(rbind,tests)))
        }
        if(marginalRequested) {
            terms<-.je_terms(o$restrictedMarginalMeanTerms)
            for(t in terms) {
                ids<-.je_encode(t,model)
                if(model$repeated) {
                    # The covariance is a subject-level multivariate estimate.
                    grid<-emmeans::ref_grid(fit,mult.levs=rev(stats::setNames(lapply(model$design$factors,`[[`,'levels'),model$within)))
                    grid@bhat<-as.vector(restriktor::coef.restriktor(fitted));grid@V<-pars$cov
                } else {
                    covariance<-summary(fitted)$V;dimnames(covariance)<-list(pars$names,pars$names)
                    grid<-emmeans::qdrg(formula=stats::formula(fit),data=model$data,
                        coef=stats::setNames(as.vector(restriktor::coef.restriktor(fitted)),pars$names),
                        vcov=covariance,df=fitted$df.residual,contrasts=fit$contrasts)
                }
                emm<-emmeans::emmeans(grid,ids)
                means<-as.data.frame(summary(emm,infer=c(FALSE,FALSE)))
                if(!is.null(draws)) {
                    samples<-emm@linfct %*% draws
                    alpha<-(1-o$restrictedBootstrapCiLevel/100)/2
                    means$emmean<-apply(samples,1,stats::median);means$SE<-apply(samples,1,stats::sd)
                    means$lower.CL<-apply(samples,1,stats::quantile,probs=alpha)
                    means$upper.CL<-apply(samples,1,stats::quantile,probs=1-alpha)
                }
                out<-paste0(out,'<h5>',.je_escape(paste(t,collapse=' × ')),'</h5>',.je_html_table(means))
            }
        }

    }
    out
}

.je_restricted_draws <- function(model,constraint,se,pars) {
    count<-model$options$restrictedBootstrapSamples
    boot<-.je_seed(model$options$bootstrapSeed,replicate(count,{
        bmodel<-model;bmodel$data<-model$data[sample.int(nrow(model$data),replace=TRUE),,drop=FALSE]
        tryCatch({
            bf<-.je_restriction_fit(bmodel)
            if(model$repeated) {
                bp<-.je_restriction_parameters(bf,bmodel);names(bp$b)<-bp$aliases;dimnames(bp$cov)<-list(bp$aliases,bp$aliases)
                br<-restriktor::goric(bp$b,VCOV=bp$cov,hypotheses=list(constraint),comparison='none',type='gorica')
                as.vector(restriktor::coef.restriktor(br$objectList[[1]]))
            } else {
                bf<-.je_restriction_alias_fit(bf,.je_restriction_parameters(bf,bmodel))
                as.vector(stats::coef(restriktor::restriktor(bf,constraints=constraint,se=se)))
            }
        },error=function(e) rep(NA_real_,length(pars$b)))
    }))
    valid<-colSums(is.finite(boot))==nrow(boot)
    if(sum(valid)<.9*count) stop('Too many bootstrap samples were not estimable; simplify the model or add observations.',call.=FALSE)
    boot[,valid,drop=FALSE]
}
