.je_emm <- function(model, terms, by=character(), pooled=NULL) {
    terms <- .je_vec(terms); by <- .je_vec(by)
    if(!length(by)) by<-NULL
    valid <- unique(unlist(c(model$betweenTerms,model$withinTerms),use.names=FALSE))
    if (!all(c(terms,by) %in% c(model$factors,model$within)) || !all(terms %in% valid))
        stop('Follow-up terms must be factors included in the model.',call.=FALSE)
    if (model$repeated) {
        if (is.null(pooled)) pooled <- isTRUE(model$options$poolErrorTermFollowup)
        emmeans::emmeans(model$fit,specs=terms,by=by,model=if(pooled) 'univariate' else 'multivariate')
    } else emmeans::emmeans(model$fit,specs=terms,by=by)
}
.je_adjustments <- function(o, repeated=FALSE) {
    n <- c(Tukey='tukey',Scheffe='scheffe',Bonferroni='bonferroni',Holm='holm',Sidak='sidak',Fdr='fdr')
    out <- unname(n[vapply(names(n),function(k) isTRUE(o[[paste0('postHocCorrection',k)]]),logical(1))])
    if (!length(out)) 'none' else out
}
.je_pair_table <- function(emm, model, term, method='pairwise',adjust='none',ci=TRUE,level=.95,effect=FALSE,flag=FALSE) {
    pw <- emmeans::contrast(emm,method=method,adjust=adjust)
    s <- as.data.frame(summary(pw,infer=c(ci,TRUE),level=level,adjust=adjust))
    get <- function(n) if (n %in% names(s)) s[[n]] else rep(NA_real_,nrow(s))
    by <- pw@misc$by.vars
    labels <- if (length(by)) apply(s[,by,drop=FALSE],1,function(x) paste(paste(.je_label(by,model),x,sep=' = '),collapse='; ')) else rep('',nrow(s))
    out <- data.frame(term=ifelse(nzchar(labels),paste(term,labels,sep=' | '),term),comparison=as.character(s$contrast),
        adjustment=adjust,estimate=get('estimate'),se=get('SE'),df=get('df'),t=get('t.ratio'),p=get('p.value'),
        lower=if(ci) get('lower.CL') else NA_real_,upper=if(ci) get('upper.CL') else NA_real_,d=NA_real_,dLower=NA_real_,dUpper=NA_real_,bias=NA_real_,
        flag=if(flag) ifelse(get('p.value')<.001,'***',ifelse(get('p.value')<.01,'**',ifelse(get('p.value')<.05,'*',''))) else '',stringsAsFactors=FALSE)
    if (effect) {
        fit<-if(model$repeated) model$fit$lm else model$fit
        sigma<-sqrt(mean(stats::sigma(fit)^2))
        dmethod<-if(is.list(method)) lapply(method,function(v) v/(sum(abs(v))/2)) else method
        dlevel<-if(is.character(method) && identical(method,'pairwise') && adjust!='none' && nrow(emm@grid)>1)
            1-(1-level)/choose(nrow(emm@grid),2) else level
        ds<-as.data.frame(emmeans::eff_size(emm,sigma=sigma,edf=stats::df.residual(fit),method=dmethod,level=dlevel))
        out$d<-ds$effect.size
        if(ci) {out$dLower<-ds$lower.CL;out$dUpper<-ds$upper.CL}
    }
    out
}
.je_pairs <- function(model, terms, type='posthoc') {
    o<-model$options;terms<-.je_terms(terms)
    if(!length(terms)) return(data.frame())
    out<-list()
    for(term in terms) {
        ids<-.je_encode(term,model);label<-paste(term,collapse=' ? ')
        contexts<-if(isTRUE(o$postHocConditionalTable) && length(ids)>1)
            lapply(seq_along(ids),function(i) list(specs=ids[i],by=ids[-i])) else list(list(specs=ids,by=NULL))
        if(model$repeated || isTRUE(o$postHocTypeStandard)) for(context in contexts) {
            specs<-context$specs;by<-context$by;emm<-.je_emm(model,specs,by)
            for(adj in .je_adjustments(o,model$repeated)) {
                p<-.je_pair_table(emm,model,label,adjust=adj,ci=isTRUE(o$postHocCi),
                    level=(o$postHocCiLevel %||% 95)/100,
                    effect=isTRUE(o$postHocEffectSize) || isTRUE(o$postHocTypeStandardEffectSize),flag=isTRUE(o$postHocSignificanceFlag))
                if(isTRUE(o$postHocTypeStandardBootstrap)) {
                    includeSize<-isTRUE(o$postHocTypeStandardEffectSize)
                    ci<-.je_bootstrap(model,function(m) {
                        table<-.je_pair_table(.je_emm(m,specs,by),m,label,effect=includeSize)
                        if(includeSize) c(table$estimate,table$d) else table$estimate
                    },
                        o$postHocTypeStandardBootstrapSamples,o$postHocCiLevel/100)
                    idx<-seq_len(nrow(p))
                    p$lower<-ci[idx,1];p$upper<-ci[idx,2];p$estimate<-attr(ci,'median')[idx];p$se<-attr(ci,'se')[idx]
                    p$bias<-attr(ci,'bias')[idx];p$adjustment<-paste(adj,'(BCa bootstrap CI)')
                    if(includeSize) {
                        p$d<-attr(ci,'median')[idx+nrow(p)];p$dLower<-ci[idx+nrow(p),1];p$dUpper<-ci[idx+nrow(p),2]
                    }
                }
                out[[length(out)+1]]<-p
            }
        }
    }
    # Like JASP, Games-Howell and Dunnett use the observed one-way groups for
    # each constituent factor, rather than covariate-adjusted marginal means.
    if(!model$repeated) for(factor in .je_vec(terms)) {
        f<-.je_encode(factor,model)
        if(isTRUE(o$postHocTypeDunnet)) {
            single<-model;single$factors<-f;single$betweenTerms<-list(f);single$covs<-character();single$weights<-NULL
            single<-.je_fit(single)
            out[[length(out)+1]]<-.je_seed(o$bootstrapSeed %||% 12345,
                .je_pair_table(.je_emm(single,f),single,paste(factor,'(observed means)'),method='trt.vs.ctrl',adjust='mvt',
                    ci=isTRUE(o$postHocCi),level=o$postHocCiLevel/100,flag=isTRUE(o$postHocSignificanceFlag)))
        }
        if(isTRUE(o$postHocTypeGames)) {
            x<-split(model$data[[model$dep]],model$data[[f]])
            n<-lengths(x);v<-vapply(x,stats::var,numeric(1));mn<-vapply(x,mean,numeric(1))
            if(any(n<2) || any(v<=0)) stop('Games-Howell needs at least two observations and positive variance in each group.',call.=FALSE)
            for(ij in utils::combn(seq_along(x),2,simplify=FALSE)) {
                i<-ij[1];j<-ij[2];se<-sqrt(v[i]/n[i]+v[j]/n[j]);df<-se^4/((v[i]/n[i])^2/(n[i]-1)+(v[j]/n[j])^2/(n[j]-1))
                est<-mn[i]-mn[j];crit<-stats::qtukey(o$postHocCiLevel/100,length(x),df)/sqrt(2)
                p<-stats::ptukey(abs(est/se)*sqrt(2),length(x),df,lower.tail=FALSE)
                out[[length(out)+1]]<-data.frame(term=paste(factor,'(observed means)'),comparison=paste(names(x)[i],'-',names(x)[j]),adjustment='Games-Howell',
                    estimate=est,se=se,df=df,t=abs(est/se),p=p,
                    lower=if(isTRUE(o$postHocCi)) est-crit*se else NA_real_,upper=if(isTRUE(o$postHocCi)) est+crit*se else NA_real_,
                    d=NA_real_,dLower=NA_real_,dUpper=NA_real_,bias=NA_real_,flag=if(isTRUE(o$postHocSignificanceFlag) && p<.05) '*' else '')
            }
        }
    }
    if(length(out)) do.call(rbind,out) else data.frame()
}

.je_letter_groups <- function(model) {
    if(!isTRUE(model$options$postHocLetterTable)) return(data.frame())
    out<-list()
    for(term in .je_terms(model$options$postHocTerms)) {
        ids<-.je_encode(term,model);emm<-.je_emm(model,ids)
        for(adj in .je_adjustments(model$options,model$repeated)) {
            s<-as.data.frame(multcomp::cld(emm,alpha=model$options$postHocLetterAlpha,adjust=adj,sort=FALSE))
            out[[length(out)+1]]<-data.frame(term=paste(term,collapse=' × '),level=apply(s[,ids,drop=FALSE],1,paste,collapse=' × '),
                mean=s$emmean,group=trimws(s$.group),adjustment=adj)
        }
    }
    if(length(out)) do.call(rbind,out) else data.frame()
}

.je_marginal <- function(model) {
    o <- model$options; terms <- .je_terms(o$marginalMeanTerms)
    means <- pairs <- list()
    for (term in terms) {
        t <- .je_encode(term,model); emm <- .je_emm(model,t)
        adj <- if(isTRUE(o$marginalMeanBootstrap)) 'none' else .je_chr(o$marginalMeanCiCorrection)
        s <- as.data.frame(summary(emm,infer=c(TRUE,isTRUE(o$marginalMeanComparedToZero)),
            level=(o$effectSizeCiLevel %||% 95)/100,adjust=adj))
        m <- data.frame(term=paste(term,collapse=' × '),level=apply(s[,t,drop=FALSE],1,paste,collapse=' × '),mean=s$emmean,
            se=s$SE,df=s$df,lower=s$lower.CL,upper=s$upper.CL,t=NA_real_,p=NA_real_)
        if (isTRUE(o$marginalMeanComparedToZero)) {m$t <- s$t.ratio;m$p <- s$p.value}
        if(isTRUE(o$marginalMeanBootstrap)) {
            ci<-.je_bootstrap(model,function(b) as.data.frame(.je_emm(b,t))$emmean,o$marginalMeanBootstrapSamples,(o$effectSizeCiLevel %||% 95)/100)
            m$lower<-ci[,1];m$upper<-ci[,2]
            m$mean<-attr(ci,'median');m$se<-attr(ci,'se');m$bias<-attr(ci,'bias')
        }
        means[[length(means)+1]] <- m
        if (isTRUE(o$marginalMeansPairwise)) pairs[[length(pairs)+1]] <- .je_pair_table(emm,model,paste(term,collapse=' × '),adjust=adj)
    }
    list(means=if(length(means)) do.call(rbind,means) else data.frame(),pairs=if(length(pairs)) do.call(rbind,pairs) else data.frame())
}

# Effectsize operates on the selected ANOVA table for between-subject tests,
# and on the afex model (with its distinct error strata) for repeated measures.
.je_effects <- function(model) {
    o<-model$options
    if(!isTRUE(o$effectSizeEstimates)) return(data.frame())
    raw<-model$raw[!model$raw$term %in% c('(Intercept)','Residuals'),,drop=FALSE]
    if(model$repeated) object<-model$fit else {
        object<-data.frame('Sum Sq'=c(raw$ss,stats::deviance(model$fit)),
            Df=c(raw$df,stats::df.residual(model$fit)),check.names=FALSE)
        rownames(object)<-c(raw$term,'Residuals');class(object)<-c('anova','data.frame')
    }
    ci<-if(isTRUE(o$effectSizeCi) && !model$repeated) o$effectSizeCiLevel/100 else NULL
    definitions<-list(
        list(key='effectSizeEtaSquared',label='Eta squared',fun=effectsize::eta_squared,partial=FALSE,column='Eta2'),
        list(key='effectSizePartialEtaSquared',label='Partial eta squared',fun=effectsize::eta_squared,partial=TRUE,column='Eta2_partial'),
        list(key='effectSizeOmegaSquared',label='Omega squared',fun=effectsize::omega_squared,partial=FALSE,column='Omega2'),
        list(key='effectSizePartialOmegaSquared',label='Partial omega squared',fun=effectsize::omega_squared,partial=TRUE,column='Omega2_partial'))
    canonical<-function(x) vapply(strsplit(gsub('`','',x,fixed=TRUE),':',fixed=TRUE),function(t) paste(sort(t),collapse=':'),character(1))
    out<-list()
    for(def in definitions) if(isTRUE(o[[def$key]])) {
        es<-suppressWarnings(def$fun(object,partial=def$partial,ci=ci,alternative='two.sided',verbose=FALSE))
        idx<-match(canonical(raw$term),canonical(es$Parameter));es<-es[idx,,drop=FALSE]
        values<-es[[def$column]]
        # In a one-way design effectsize labels partial effects with the ordinary
        # name because the two estimators are identical.
        if(is.null(values)) values<-es[[grep('^(Eta2|Omega2)',names(es),value=TRUE)[1]]]
        out[[length(out)+1]]<-data.frame(term=.je_label(raw$term,model),effect=def$label,
            estimate=values,lower=if(is.null(ci)) NA_real_ else es$CI_low,upper=if(is.null(ci)) NA_real_ else es$CI_high)
    }
    if(model$repeated && isTRUE(o$effectSizeGeneralEtaSquared)) {
        idx<-match(canonical(raw$term),canonical(rownames(model$fit$anova_table)))
        out[[length(out)+1]]<-data.frame(term=.je_label(raw$term,model),effect='Generalized eta squared',estimate=model$fit$anova_table$ges[idx],lower=NA_real_,upper=NA_real_)
    }
    if(length(out)) do.call(rbind,out) else data.frame()
}

.je_simple_pooled_error <- function(model,simple,mods) {
    raw<-model$raw
    if (!model$repeated) return(c(ms=stats::deviance(model$fit)/stats::df.residual(model$fit),df=stats::df.residual(model$fit)))
    base<-intersect(simple,model$within); terms<-list(base)
    for (m in intersect(mods,model$within)) terms<-c(terms,lapply(terms,c,m))
    idx<-vapply(terms,function(t) which(vapply(strsplit(raw$term,':',fixed=TRUE),function(x)
        setequal(intersect(x,model$within),t),logical(1)))[1],integer(1))
    if (anyNA(idx)) stop('No pooled error stratum is available for the selected simple effect.',call.=FALSE)
    ss<-raw$errorSS[idx];df<-raw$dfError[idx]
    c(ms=sum(ss)/sum(df),df=sum(ss)^2/sum(ss^2/df))
}
.je_simple <- function(model) {
    o<-model$options; empty<-list(tests=data.frame(),pairs=data.frame())
    simple<-.je_chr(o$simpleMainEffectFactor)
    if (!nzchar(simple)) return(empty)
    mods<-c(.je_chr(o$simpleMainEffectModeratorFactorOne),.je_chr(o$simpleMainEffectModeratorFactorTwo));mods<-mods[nzchar(mods)]
    if (!length(mods) || anyDuplicated(c(simple,mods))) stop('Choose a simple-effect factor and one or two different moderators.',call.=FALSE)
    simple<-.je_encode(simple,model);mods<-.je_encode(mods,model)
    allf<-c(model$factors,model$within)
    if (!all(c(simple,mods) %in% allf)) stop('Simple effects require categorical factors in the design.',call.=FALSE)
    valid<-unique(unlist(c(model$withinTerms,model$betweenTerms),use.names=FALSE))
    if (!simple %in% valid) stop('The simple-effect factor must occur in the model terms.',call.=FALSE)
    dat<-if(model$repeated) model$long else model$data
    levels<-lapply(dat[,mods,drop=FALSE],levels)
    strata<-expand.grid(levels,KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
    pooled<-.je_simple_pooled_error(model,simple,mods);tests<-pairs<-list()
    for (i in seq_len(nrow(strata))) {
        keep<-rep(TRUE,nrow(dat));for(m in mods) keep<-keep & dat[[m]]==strata[i,m]
        sub<-model;sub$options$automaticModel<-FALSE
        sub$betweenTerms<-Filter(function(t) !any(t %in% mods),model$betweenTerms)
        sub$withinTerms<-Filter(function(t) !any(t %in% mods),model$withinTerms)
        sub$factors<-setdiff(model$factors,mods);sub$within<-setdiff(model$within,mods)
        selected<-droplevels(dat[keep,,drop=FALSE])
        sub$repeated<-length(sub$within)>0
        if (sub$repeated) sub$long<-selected else {
            if (model$repeated) {
                # Averaging unused within factors maintains one row per subject.
                selected<-stats::aggregate(selected$.value,selected[,c('.subject',sub$factors,sub$covs),drop=FALSE],mean)
                names(selected)[ncol(selected)]<-'.value';sub$dep<-'.value'
            }
            sub$data<-selected
        }
        label<-paste(paste(.je_label(mods,model),as.character(strata[i,]),sep=' = '),collapse='; ')
        sub<-tryCatch(.je_fit(sub),error=function(e) e)
        if (inherits(sub,'error')) {
            tests[[length(tests)+1]]<-data.frame(stratum=paste(label,'(not estimable)'),term=.je_label(simple,model),correction='None',ss=NA_real_,df=NA_real_,ms=NA_real_,dfError=NA_real_,F=NA_real_,p=NA_real_,eta=NA_real_,omega=NA_real_,etaLower=NA_real_,etaUpper=NA_real_,omegaLower=NA_real_,omegaUpper=NA_real_)
            next
        }
        r<-sub$raw[sub$raw$term==simple,,drop=FALSE]
        if (!nrow(r)) stop('The chosen simple effect is absent from the model.',call.=FALSE)
        error<-if(isTRUE(o$simpleMainEffectErrorTermPooled)) pooled else c(ms=r$errorSS/r$dfError,df=r$dfError)
        F<-r$ms/error['ms'];dfError<-unname(error['df'])
        row<-data.frame(stratum=label,term=.je_label(simple,model),correction=if(isTRUE(o$simpleMainEffectErrorTermPooled)) 'Pooled error' else 'Separate error',
            ss=r$ss,df=r$df,ms=r$ms,dfError=dfError,F=unname(F),p=stats::pf(F,r$df,dfError,lower.tail=FALSE),
            eta=NA_real_,omega=NA_real_,etaLower=NA_real_,etaUpper=NA_real_,omegaLower=NA_real_,omegaUpper=NA_real_)
        if (isTRUE(o$simpleEffectSizeEstimates)) {
            for (kind in c('Eta','Omega')) if (isTRUE(o[[paste0('simpleEffectSizePartial',kind,'Squared')]])) {
                fun<-if(kind=='Eta') effectsize::F_to_eta2 else effectsize::F_to_omega2
                ci<-if(isTRUE(o$simpleEffectSizeCi) && !model$repeated) o$simpleEffectSizeCiLevel/100 else NULL
                e<-suppressWarnings(fun(F,r$df,dfError,ci=ci,alternative='two.sided'))
                k<-tolower(kind);row[[k]]<-e[[1]]
                if (!is.null(ci)) {row[[paste0(k,'Lower')]]<-e$CI_low;row[[paste0(k,'Upper')]]<-e$CI_high}
            }
        }
        tests[[length(tests)+1]]<-row
        if(isTRUE(o$simpleEffectsPostHoc)) {
            emm<-.je_emm(sub,simple,pooled=isTRUE(o$simpleMainEffectErrorTermPooled))
            if(isTRUE(o$simpleMainEffectErrorTermPooled)) {
                emm@V<-emm@V*(unname(error['ms'])/(r$errorSS/r$dfError))
                emm@dffun<-function(k,dfargs) dfargs$df
                emm@dfargs<-list(df=dfError)
            }
            for(adj in .je_adjustments(o,model$repeated)) pairs[[length(pairs)+1]]<-.je_pair_table(emm,sub,label,adjust=adj,
                ci=isTRUE(o$postHocCi),level=o$postHocCiLevel/100)
        }
    }
    list(tests=do.call(rbind,tests),pairs=if(length(pairs)) do.call(rbind,pairs) else data.frame())
}

.je_contrast_one <- function(model) {
    o<-model$options;kind<-.je_chr(o$contrastType)
    if(!nzchar(kind) || kind=='none') return(data.frame())
    factors<-.je_terms(o$contrastFactors)
    if(!length(factors)) factors<-as.list(unname(model$names[c(model$factors,model$within)]))
    out<-list()
    for (factor in factors) {
        f<-.je_encode(factor,model);emm<-.je_emm(model,f)
        k<-nrow(emm@grid)
        mat<-switch(kind,simple=t(stats::contr.treatment(k)),deviation={
                a<-matrix(-1/k,nrow=k-1,ncol=k);for(i in 2:k)a[i-1,i]<-(k-1)/k;a
            },
            helmert={a<-stats::contr.helmert(k);a<-apply(a,2,function(x) x/max(abs(x)));t(matrix(rev(a),nrow=k,ncol=k-1))},polynomial=t(stats::contr.poly(k)),
            repeated=t(vapply(seq_len(k-1),function(j) {v<-numeric(k);v[j]<-1;v[j+1]<- -1;v},numeric(k))),
            difference=t(vapply(2:k,function(j) {v<-numeric(k);v[seq_len(j-1)]<- -1/(j-1);v[j]<-1;v},numeric(k))),
            custom={
                lines<-strsplit(trimws(.je_chr(o$contrastSyntax)),'[;\n]')[[1]]
                if(!length(lines) || !nzchar(lines[1])) stop('Enter numeric coefficients for the custom contrasts.',call.=FALSE)
                rows<-lapply(lines,function(l) suppressWarnings(as.numeric(strsplit(trimws(l),'[ ,\t]+')[[1]])))
                if(any(lengths(rows)!=k) || any(!is.finite(unlist(rows))) || any(vapply(rows,function(r) abs(sum(r))>1e-8 || all(r==0),logical(1))))
                    stop(paste('Each custom contrast needs',k,'finite coefficients summing to zero.'),call.=FALSE)
                do.call(rbind,rows)
            })
        if(kind=='simple') {mat<-matrix(0,nrow=k-1,ncol=k);for(j in 2:k){mat[j-1,1]<- -1;mat[j-1,j]<-1}}
        # Preserve the user's scale for estimates; only standardized effect sizes
        # rescale weights to sum(abs(weights)) == 2, matching JASP.
        methods<-lapply(seq_len(nrow(mat)),function(i) mat[i,]);names(methods)<-paste(kind,seq_along(methods))
        out[[length(out)+1]]<-.je_pair_table(emm,model,paste(factor,collapse=' × '),method=methods,ci=isTRUE(o$contrastCi),level=o$contrastCiLevel/100,effect=isTRUE(o$contrastEffectSize))
    }
    do.call(rbind,out)
}

.je_contrasts <- function(model) {
    rows<-Filter(function(r) nzchar(.je_chr(r$type)) && r$type!='none',model$options$contrasts %||% list())
    out<-list()
    for(r in rows) {
        m<-model;m$options$contrastType<-r$type;m$options$contrastFactors<-r$factor;m$options$contrastSyntax<-r$syntax
        out[[length(out)+1]]<-.je_contrast_one(m)
    }
    for(t in .je_terms(model$options$customContrastTerms)) {
        m<-model;m$options$contrastType<-'custom';m$options$contrastFactors<-list(t)
        out[[length(out)+1]]<-.je_contrast_one(m)
    }
    if(!length(out)) .je_contrast_one(model) else do.call(rbind,out)
}
.je_contrast_order <- function(model) {
    terms<-.je_terms(model$options$customContrastTerms)
    for(r in model$options$contrasts %||% list()) if(identical(r$type,'custom')) terms<-c(terms,list(r$factor))
    out<-list()
    for(t in terms) {
        ids<-.je_encode(t,model);grid<-.je_emm(model,ids)@grid
        out[[length(out)+1]]<-data.frame(term=paste(t,collapse=' × '),index=seq_len(nrow(grid)),level=apply(grid[,ids,drop=FALSE],1,paste,collapse=' × '))
    }
    if(length(out)) do.call(rbind,out) else data.frame()
}
