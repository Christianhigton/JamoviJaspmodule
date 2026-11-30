# Resample whole subjects, retaining every measurement belonging to a subject.
.je_resample <- function(model) {
    .je_refit_sample(model,sample.int(nrow(model$data),replace=TRUE))
}
.je_refit_sample <- function(model,indices) {
    d<-model$data[indices,,drop=FALSE]
    names(d)<-unname(model$names[names(d)])
    .je_prepare(d,model$options,model$repeated)
}
.je_bootstrap <- function(model,statistic,count,level=.95) {
    target<-statistic(model)
    .je_seed(model$options$bootstrapSeed %||% 12345,{
        sample_statistic<-function(data,indices) tryCatch({
            value<-suppressWarnings(suppressMessages(statistic(.je_refit_sample(model,indices))))
            if(length(value)!=length(target)) stop('A factor level was missing from a bootstrap sample.')
            value
        },error=function(e) rep(NA_real_,length(target)))
        result<-boot::boot(model$data,statistic=sample_statistic,R=count)
        valid<-rowSums(is.finite(result$t))==ncol(result$t)
        if(sum(valid)<.9*count) stop('More than 10% of bootstrap samples were not estimable. Simplify the model or add observations.',call.=FALSE)
        intervals<-t(vapply(seq_along(target),function(i) {
            tryCatch({
                ci<-suppressWarnings(boot::boot.ci(result,conf=level,type='bca',index=i)$bca[1,4:5])
                if(length(ci)!=2 || any(!is.finite(ci))) stop('BCa interval unavailable.')
                ci
            },
                error=function(e)c(NA_real_,NA_real_))
        },numeric(2)))
        if(anyNA(intervals)) warning('Some BCa intervals could not be computed. Increase the bootstrap sample count or simplify the model.',call.=FALSE)
        attr(intervals,'median')<-apply(result$t,2,stats::median,na.rm=TRUE)
        attr(intervals,'se')<-apply(result$t,2,stats::sd,na.rm=TRUE)
        attr(intervals,'bias')<-colMeans(result$t,na.rm=TRUE)-result$t0
        intervals
    })
}
