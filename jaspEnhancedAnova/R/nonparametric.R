.je_nonparametric <- function(model) {
    o<-model$options;out<-pairs<-list()
    if(!model$repeated) {
        for(factor in .je_vec(o$kruskalWallisFactors)) {
            f<-.je_encode(factor,model);g<-model$data[[f]];y<-model$data[[model$dep]]
            if(!is.factor(g)) stop('Kruskal-Wallis requires a categorical factor.',call.=FALSE)
            r<-stats::kruskal.test(y,g);H<-unname(r$statistic);k<-nlevels(g);n<-length(y)
            out[[length(out)+1]]<-data.frame(term=factor,test='Kruskal-Wallis',statistic=H,df=k-1,p=r$p.value,
                epsilon=if(isTRUE(o$kruskalEffectSizeEstimates) && isTRUE(o$kruskalEpsilon)) H/(n-1) else NA_real_,
                eta=if(isTRUE(o$kruskalEffectSizeEstimates) && isTRUE(o$kruskalEta)) max(0,(H-k+1)/(n-k)) else NA_real_)
            row<-out[[length(out)]]
            for(kind in c('epsilon','eta')) {
                row[[paste0(kind,'Lower')]]<-NA_real_;row[[paste0(kind,'Upper')]]<-NA_real_
                if(isTRUE(o$kruskalEffectSizeEstimates) && isTRUE(o[[if(kind=='epsilon') 'kruskalEpsilon' else 'kruskalEta']])) {
                    fun<-if(kind=='epsilon') effectsize::rank_epsilon_squared else effectsize::rank_eta_squared
                    e<-.je_seed(o$bootstrapSeed %||% 12345,fun(y,g,ci=o$kruskalCiLevel/100,alternative='two.sided',iterations=1000,verbose=FALSE))
                    row[[paste0(kind,'Lower')]]<-e$CI_low;row[[paste0(kind,'Upper')]]<-e$CI_high
                }
            }
            out[[length(out)]]<-row
            if(isTRUE(o$postHocTypeDunn)) {
                # Dunn's rank-mean test, including the standard correction for ties.
                rank<-rank(y);avg<-tapply(rank,g,mean);nn<-table(g)
                ties<-table(y);variance<-n*(n+1)/12-sum(ties^3-ties)/(12*(n-1))
                comparisons<-utils::combn(seq_along(avg),2,simplify=FALSE)
                z<-vapply(comparisons,function(ij) (avg[ij[1]]-avg[ij[2]])/sqrt(variance*(1/nn[ij[1]]+1/nn[ij[2]])),numeric(1))
                rawp<-2*stats::pnorm(abs(z),lower.tail=FALSE)
                biserial<-vapply(comparisons,function(ij) {
                    a<-y[g==levels(g)[ij[1]]];b<-y[g==levels(g)[ij[2]]]
                    u<-unname(stats::wilcox.test(a,b,exact=FALSE)$statistic)
                    2*u/(length(a)*length(b))-1
                },numeric(1))
                pairs[[length(pairs)+1]]<-data.frame(term=factor,comparison=vapply(comparisons,function(ij) paste(names(avg)[ij],collapse=' - '),character(1)),
                    test='Dunn',statistic=z,df=NA_real_,rankA=vapply(comparisons,function(ij) avg[ij[1]],numeric(1)),
                    rankB=vapply(comparisons,function(ij) avg[ij[2]],numeric(1)),rb=biserial,
                    p=rawp,pBonf=stats::p.adjust(rawp,'bonferroni'),pHolm=stats::p.adjust(rawp,'holm'))
            }
        }
    } else {
        factor<-.je_chr(o$friedmanWithinFactor)
        if(!nzchar(factor)) return(list(tests=data.frame(),pairs=data.frame()))
        f<-.je_encode(factor,model)
        if(!f %in% model$within) stop('Select a repeated-measures factor for Friedman tests.',call.=FALSE)
        grouping<-.je_chr(o$friedmanBetweenFactor)
        g<-if(nzchar(grouping)) .je_encode(grouping,model) else character()
        if(length(g) && !g %in% model$factors) stop('Friedman grouping must be a between-subject factor.',call.=FALSE)
        if(length(model$within)>1 && !isTRUE(o$friedmanAverage)) stop('Friedman needs one value per subject and level. Select Average unused RM factors to analyze an averaged factor.',call.=FALSE)
        data<-model$long
        groups<-if(length(g)) split(data,data[[g]],drop=TRUE) else list(All=data)
        for(group in names(groups)) {
            d<-groups[[group]]
            d<-stats::aggregate(d$.value,d[,c('.subject',f),drop=FALSE],mean);names(d)[3]<-'.value'
            d<-droplevels(d)
            r<-stats::friedman.test(d$.value,d[[f]],d$.subject)
            if(!is.finite(unname(r$statistic))) stop('Friedman requires variation in within-subject ranks.',call.=FALSE)
            k<-nlevels(d[[f]]);n<-nlevels(d$.subject)
            out[[length(out)+1]]<-data.frame(term=paste(factor,group,sep=' | '),test='Friedman',statistic=unname(r$statistic),df=unname(r$parameter),p=r$p.value,epsilon=NA_real_,eta=unname(r$statistic)/(n*(k-1)))
            if(isTRUE(o$conoverTest)) {
                result<-PMCMRplus::frdAllPairsConoverTest(y=d$.value,groups=d[[f]],blocks=d$.subject,p.adjust.method='none')
                rankValues<-stats::ave(d$.value,d$.subject,FUN=base::rank);rankSums<-tapply(rankValues,d[[f]],sum)
                local<-list()
                for(i in seq_len(nrow(result$p.value))) for(j in seq_len(ncol(result$p.value))) {
                    p<-result$p.value[i,j]
                    if(!is.finite(p)) next
                    a<-rownames(result$p.value)[i];b<-colnames(result$p.value)[j]
                    if(match(a,levels(d[[f]]))>match(b,levels(d[[f]]))) {swap<-a;a<-b;b<-swap}
                    first<-d[d[[f]]==a,,drop=FALSE];second<-d[d[[f]]==b,,drop=FALSE]
                    diff<-first$.value-second$.value[match(first$.subject,second$.subject)]
                    diff<-diff[diff!=0];ranks<-rank(abs(diff))
                    rb<-if(length(diff)) 2*sum(ranks[diff>0])/sum(ranks)-1 else 0
                    local[[length(local)+1]]<-data.frame(term=paste(factor,group,sep=' | '),comparison=paste(a,'-',b),test='Conover',
                        statistic=abs(result$statistic[i,j]),df=(n-1)*(k-1),rankA=unname(rankSums[a]),rankB=unname(rankSums[b]),rb=rb,p=p)
                }
                local<-do.call(rbind,local)
                order<-vapply(utils::combn(levels(d[[f]]),2,simplify=FALSE),paste,character(1),collapse=' - ')
                local<-local[match(order,local$comparison),,drop=FALSE]
                local$pBonf<-stats::p.adjust(local$p,'bonferroni');local$pHolm<-stats::p.adjust(local$p,'holm')
                pairs[[length(pairs)+1]]<-local
            }
        }
    }
    list(tests=if(length(out)) do.call(rbind,out) else data.frame(),pairs=if(length(pairs)) do.call(rbind,pairs) else data.frame())
}
