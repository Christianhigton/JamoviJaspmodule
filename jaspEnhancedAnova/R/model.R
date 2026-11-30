# Shared statistical models. Temporary contrast settings are restored on exit;
# afex settings are passed explicitly so analyses do not affect one another.
.je_chr <- function(x) if (is.null(x) || !length(x)) "" else as.character(x[[1]])
.je_vec <- function(x) unique(as.character(unlist(x, use.names = FALSE)))
.je_terms <- function(x) {
    if (is.null(x) || !length(x)) return(list())
    if (is.character(x)) x <- as.list(x)
    lapply(x, function(t) .je_vec(if (is.list(t) && !is.null(t$components)) t$components else t))
}
.je_quote <- function(x) paste0("`", gsub("`", "\\`", x, fixed = TRUE), "`")
.je_combinations <- function(x) unlist(lapply(seq_along(x), function(k)
    utils::combn(x, k, simplify = FALSE)), recursive = FALSE)
.je_rhs <- function(terms) if (!length(terms)) "1" else paste(vapply(terms,
    function(t) paste(.je_quote(t), collapse = ":"), character(1)), collapse = " + ")
.je_escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
}
.je_encode <- function(x, model) {
    i <- match(x, unname(model$names))
    if (anyNA(i)) stop("Select factors or terms from the current design.", call. = FALSE)
    names(model$names)[i]
}
.je_label <- function(x, model) vapply(strsplit(x, ":", fixed = TRUE), function(t) {
    t <- gsub("`", "", trimws(t), fixed = TRUE)
    v <- unname(model$names[t]); v[is.na(v)] <- t[is.na(v)]
    paste(v, collapse = " × ")
}, character(1), USE.NAMES = FALSE)
.je_grid <- function(factors) {
    if (!length(factors)) return(data.frame())
    g <- expand.grid(rev(lapply(factors, `[[`, "levels")), KEEP.OUT.ATTRS = FALSE,
                     stringsAsFactors = FALSE)
    g <- g[, rev(seq_along(g)), drop = FALSE]
    names(g) <- vapply(factors, `[[`, character(1), "label")
    g
}
.je_cell_labels <- function(grid) vapply(seq_len(nrow(grid)), function(i)
    paste(paste(names(grid), as.character(grid[i, ]), sep = " = "), collapse = "; "), character(1))

.je_design <- function(o) {
    cells <- .je_vec(o$repeatedMeasuresCells)
    explicit <- o$rmCells
    if (length(explicit) && any(vapply(explicit, function(c) nzchar(.je_chr(c$measure)), logical(1)))) {
        fs <- lapply(o$repeatedMeasuresFactors, function(f) list(label=.je_chr(f$label), levels=.je_vec(f$levels)))
        grid <- .je_grid(fs)
        labels <- .je_cell_labels(grid)
        assigned <- vapply(explicit, function(c) .je_chr(c$cell), character(1))
        if (anyDuplicated(assigned) || !setequal(labels, assigned))
            stop("The repeated-measures cell grid does not match the factor levels. Reassign the cells.", call.=FALSE)
        explicit <- explicit[match(labels, assigned)]
        cells <- vapply(explicit, function(c) .je_chr(c$measure), character(1))
        if (any(!nzchar(cells))) stop("Assign a numeric measurement to every repeated-measures cell.", call.=FALSE)
    } else {
        spec <- trimws(.je_chr(o$rmFactorSpec))
        if (nzchar(spec)) {
            fs <- lapply(strsplit(spec, ";", fixed=TRUE)[[1]], function(s) {
                p <- regexpr(":", s, fixed=TRUE)
                if (p < 2) stop("Invalid legacy RM specification. Use Factor:level1,level2;Other:a,b.", call.=FALSE)
                list(label=trimws(substr(s,1,p-1)), levels=trimws(strsplit(substr(s,p+1,nchar(s)),",",fixed=TRUE)[[1]]))
            })
        } else {
            lv <- trimws(strsplit(.je_chr(o$rmFactorLevels), ",", fixed=TRUE)[[1]])
            if (!length(lv) || all(!nzchar(lv))) lv <- cells
            fs <- list(list(label=.je_chr(o$rmFactorNames),levels=lv))
        }
        if (!length(cells)) stop("Define repeated-measures factors and assign a measurement to each cell.", call.=FALSE)
        grid <- .je_grid(fs)
    }
    fn <- vapply(fs, `[[`, character(1), "label")
    if (any(!nzchar(fn)) || anyDuplicated(fn)) stop("Each repeated-measures factor needs a unique name.",call.=FALSE)
    if (any(vapply(fs,function(f) length(f$levels)<2 || any(!nzchar(f$levels)) || anyDuplicated(f$levels)>0,logical(1))))
        stop("Each repeated-measures factor needs at least two distinct, nonempty levels.",call.=FALSE)
    if (nrow(grid)!=length(cells) || anyDuplicated(cells))
        stop("Assign one distinct measurement to every combination of factor levels.",call.=FALSE)
    list(factors=fs,grid=grid,cells=cells)
}

.je_prepare <- function(data, o, repeated=FALSE) {
    design <- if (repeated) .je_design(o) else NULL
    factors <- .je_vec(if (repeated) o$betweenSubjectFactors else o$fixedFactors)
    covs <- .je_vec(o$covariates)
    dep <- if (repeated) design$cells else .je_chr(o$dependent)
    if (!repeated && (!nzchar(dep) || !length(c(factors,covs))))
        stop("Select an outcome and at least one fixed factor or covariate.",call.=FALSE)
    if (!repeated && length(.je_vec(o$randomFactors)))
        stop("Random factors require a mixed-effects model; remove the legacy Random Factors selection.",call.=FALSE)
    weights <- if (repeated) character() else .je_chr(o$wlsWeights)
    vars <- unique(c(dep,factors,covs,weights[nzchar(weights)]))
    if (!all(vars %in% names(data))) stop("One or more assigned columns are missing from the dataset.",call.=FALSE)
    if (length(intersect(factors,covs)) || length(intersect(dep,c(factors,covs))))
        stop("Outcome, factor, and covariate assignments must use different columns.",call.=FALSE)
    dat <- as.data.frame(data[,vars,drop=FALSE])
    rows <- which(stats::complete.cases(dat))
    rowIds<-suppressWarnings(as.numeric(rownames(data)))
    if(length(rowIds)!=nrow(data) || anyNA(rowIds) || any(rowIds<1 | rowIds!=floor(rowIds)) || anyDuplicated(rowIds)) rowIds<-seq_len(nrow(data))
    dat <- dat[rows,,drop=FALSE]
    if (nrow(dat)<3) stop("At least three complete subjects are required.",call.=FALSE)
    for (v in unique(c(dep,covs,weights[nzchar(weights)])))
        if (!is.numeric(dat[[v]]) || any(!is.finite(dat[[v]]))) stop(paste("Use finite numeric values for",v),call.=FALSE)
    if (length(weights) && nzchar(weights) && any(dat[[weights]]<=0)) stop("WLS weights must be strictly positive.",call.=FALSE)
    for (v in factors) {
        dat[[v]] <- droplevels(as.factor(dat[[v]]))
        if (nlevels(dat[[v]])<2) stop(paste("At least two observed levels are required for",v),call.=FALSE)
    }
    ids <- paste0("V",seq_along(vars)); names(dat) <- ids
    mapping <- stats::setNames(vars,ids)
    enc <- function(x) ids[match(x,vars)]
    model <- list(repeated=repeated,names=mapping,rows=as.integer(rowIds[rows]),omitted=nrow(data)-length(rows),
                  factors=enc(factors),covs=enc(covs),data=dat,dep=enc(dep),options=o,
                  weights=if (length(weights) && nzchar(weights)) enc(weights) else NULL)
    supplied <- .je_terms(if (repeated) o$betweenModelTerms else o$modelTerms)
    terms <- if (isTRUE(o$automaticModel %||% TRUE))
        c(.je_combinations(model$factors),lapply(model$covs,identity)) else lapply(supplied,.je_encode,model=model)
    if (any(!unlist(terms) %in% c(model$factors,model$covs))) stop("Model terms contain unassigned predictors.",call.=FALSE)
    model$betweenTerms <- terms
    if (repeated) {
        wn <- vapply(design$factors,`[[`,character(1),"label")
        if (any(wn %in% vars)) stop("RM factor names must differ from dataset column names.",call.=FALSE)
        wi <- paste0("W",seq_along(wn)); model$names <- c(mapping,stats::setNames(wn,wi))
        model$within <- wi; model$design <- design
        supplied <- .je_terms(o$withinModelTerms)
        model$withinTerms <- if (isTRUE(o$automaticModel %||% TRUE)) .je_combinations(wi) else lapply(supplied,.je_encode,model=model)
        if(!length(model$withinTerms)) stop('Select at least one repeated-measures model term.',call.=FALSE)
        if (any(!unlist(model$withinTerms) %in% wi)) stop("Within-subject model terms must use RM factors.",call.=FALSE)
        pieces <- lapply(seq_along(model$dep),function(i) {
            d <- dat[,unique(c(model$factors,model$covs)),drop=FALSE]
            d$.subject <- factor(seq_len(nrow(dat))); d$.value <- dat[[model$dep[i]]]
            for (j in seq_along(wi)) d[[wi[j]]] <- factor(design$grid[i,j],levels=design$factors[[j]]$levels)
            d
        })
        model$long <- do.call(rbind,pieces)
    }
    .je_fit(model)
}

.je_with_contrasts <- function(code) {
    old <- options(contrasts=c("contr.sum","contr.poly")); on.exit(options(old),add=TRUE)
    force(code)
}
.je_fit <- function(model) {
    o <- model$options
    typ <- switch(.je_chr(o$sumOfSquares),type1=1L,type2=2L,type3=3L,3L)
    if (!model$repeated) {
        if(!length(model$betweenTerms)) stop('Select at least one model term.',call.=FALSE)
        f <- stats::as.formula(paste(.je_quote(model$dep),"~",.je_rhs(model$betweenTerms)))
        model$fit <- .je_with_contrasts(stats::lm(f,model$data,weights=if (is.null(model$weights)) NULL else model$data[[model$weights]]))
        if (model$fit$rank<ncol(stats::model.matrix(model$fit))) stop("The model is singular. Check empty cells or redundant predictors.",call.=FALSE)
        if (stats::df.residual(model$fit)<1) stop("No residual degrees of freedom remain.",call.=FALSE)
        tab <- if (typ==1) stats::anova(model$fit) else car::Anova(model$fit,type=typ)
        raw <- data.frame(term=rownames(tab),ss=tab[[if(typ==1) 'Sum Sq' else 'Sum Sq']],df=tab$Df,
                          F=tab[['F value']],p=tab[['Pr(>F)']],stringsAsFactors=FALSE)
        raw <- raw[raw$term!='(Intercept)',,drop=FALSE]
        raw$errorSS <- stats::deviance(model$fit)
        raw$dfError <- stats::df.residual(model$fit)
        raw$ms <- raw$ss/raw$df
        model$formula <- f
    } else {
        # Preserve JASP's term order for sequential sums of squares. Algebraic
        # equivalence of factorial formulas does not imply equal Type I tests.
        fixedTerms<-model$betweenTerms
        for(w in model$withinTerms) fixedTerms<-c(fixedTerms,list(w),lapply(model$betweenTerms,function(b)c(w,b)))
        fixed<-.je_rhs(fixedTerms)
        errors<-paste(vapply(model$withinTerms,function(w) paste0('.subject/(',.je_rhs(list(w)),')'),character(1)),collapse=' + ')
        f <- stats::as.formula(paste('.value ~',fixed,'+ Error(',errors,')'))
        model$fit <- .je_with_contrasts(withCallingHandlers(suppressMessages(afex::aov_car(f,data=model$long,
            type=if(typ==1) 3 else typ,factorize=FALSE,return='afex_aov',include_aov=TRUE,
            anova_table=list(correction='none',es='ges'))),warning=function(w) {
                if(grepl('Numerical variables NOT centered on 0',conditionMessage(w),fixed=TRUE)) invokeRestart('muffleWarning')
            }))
        model$summary <- suppressWarnings(summary(model$fit))
        tab <- as.data.frame(unclass(model$summary$univariate.tests))
        if (typ==1) {
            seq_fit <- .je_with_contrasts(stats::aov(f,data=model$long))
            for (stratum in summary(seq_fit)) for (t in stratum) {
                rownames(t) <- trimws(rownames(t))
                for (term in intersect(rownames(t),rownames(tab))) {
                    if (term=='Residuals') next
                    tab[term,c('Sum Sq','num Df','F value','Pr(>F)','Error SS','den Df')] <-
                        c(t[term,'Sum Sq'],t[term,'Df'],t[term,'F value'],t[term,'Pr(>F)'],t['Residuals','Sum Sq'],t['Residuals','Df'])
                }
            }
        }
        raw <- data.frame(term=rownames(tab),ss=tab[['Sum Sq']],df=tab[['num Df']],
                          errorSS=tab[['Error SS']],dfError=tab[['den Df']],F=tab[['F value']],p=tab[['Pr(>F)']],stringsAsFactors=FALSE)
        raw$ms <- raw$ss/raw$df
        model$formula <- f
    }
    model$ssType <- typ; model$raw <- raw
    model
}

`%||%` <- function(x,y) if (is.null(x)) y else x

.je_omnibus <- function(model) {
    tab <- model$raw; o <- model$options
    tab <- tab[tab$term!='(Intercept)',,drop=FALSE]
    tab$correction <- 'None'
    if (model$repeated) {
        out <- if (isTRUE(o$sphericityCorrectionNone)) list(tab) else list()
        adj <- model$summary$pval.adjustments
        for (kind in c('GG','HF')) {
            active <- isTRUE(o[[if(kind=='GG') 'sphericityCorrectionGreenhouseGeisser' else 'sphericityCorrectionHuynhFeldt']])
            if (!active) next
            a <- tab; a$correction <- if(kind=='GG') 'Greenhouse-Geisser' else 'Huynh-Feldt'
            idx <- match(a$term,rownames(adj)); eps <- rep(1,nrow(a))
            if (!is.null(adj)) eps[!is.na(idx)] <- pmin(1,adj[idx[!is.na(idx)],paste(kind,'eps')])
            a$df <- a$df*eps; a$dfError <- a$dfError*eps; a$ms <- a$ss/a$df
            a$p <- stats::pf(a$F,a$df,a$dfError,lower.tail=FALSE)
            out[[length(out)+1]] <- a
        }
        if (!length(out)) out <- list(tab)
        tab <- do.call(rbind,out)
    } else if (isTRUE(o$homogeneityCorrectionWelch) || isTRUE(o$homogeneityCorrectionBrown)) {
        if (length(model$factors)!=1 || length(model$covs) || !is.null(model$weights))
            stop('Welch and Brown-Forsythe corrections require an unweighted one-way design without covariates.',call.=FALSE)
        dat <- model$data; g <- dat[[model$factors]]; y <- dat[[model$dep]]
        pieces <- split(y,g); n <- lengths(pieces); v <- vapply(pieces,stats::var,numeric(1)); k <- length(n)
        if (any(n<2) || any(v<=0)) stop('Variance corrections require at least two observations and positive variance per group.',call.=FALSE)
        extra <- list()
        if (isTRUE(o$homogeneityCorrectionWelch)) {
            w <- stats::oneway.test(y~g,var.equal=FALSE)
            extra[[length(extra)+1]] <- data.frame(term=model$factors,ss=NA_real_,df=unname(w$parameter[1]),ms=NA_real_,
                dfError=unname(w$parameter[2]),F=unname(w$statistic),p=w$p.value,errorSS=NA_real_,correction='Welch')
        }
        if (isTRUE(o$homogeneityCorrectionBrown)) {
            means <- vapply(pieces,mean,numeric(1)); den <- sum((1-n/sum(n))*v)
            F <- sum(n*(means-mean(y))^2)/den
            df <- den^2/sum((1-n/sum(n))^2*v^2/(n-1))
            extra[[length(extra)+1]] <- data.frame(term=model$factors,ss=NA_real_,df=k-1,ms=NA_real_,dfError=df,F=F,
                p=stats::pf(F,k-1,df,lower.tail=FALSE),errorSS=NA_real_,correction='Brown-Forsythe')
        }
        tab <- if (isTRUE(o$homogeneityCorrectionNone)) rbind(tab,do.call(rbind,extra)) else do.call(rbind,extra)
    }
    tab$term <- .je_label(tab$term,model)
    if(isTRUE(o$vovkSellke)) tab$maxpr<-ifelse(is.na(tab$p),NA_real_,ifelse(tab$p==0,Inf,ifelse(tab$p>=1/exp(1),1,-1/(exp(1)*tab$p*log(tab$p)))))
    tab
}
