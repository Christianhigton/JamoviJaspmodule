.je_option_values <- function(options) {
    if (is.list(options)) options else as.list(options$values())
}
.je_fill <- function(table, data) {
    table$deleteRows()
    if (!is.null(data) && nrow(data)) for (i in seq_len(nrow(data))) {
        row<-as.list(data[i,,drop=FALSE]);row<-row[!vapply(row,function(v) length(v)==0 || is.na(v),logical(1))]
        table$addRow(i,row)
    }
    table$setVisible(!is.null(data) && nrow(data)>0)
}
.je_feature <- function(name,expr,notes,default=data.frame()) {
    tryCatch(withCallingHandlers(force(expr),warning=function(w) {
        notes$messages<-unique(c(notes$messages,paste0('<p><strong>',.je_escape(name),':</strong> ',.je_escape(conditionMessage(w)),'</p>')))
        invokeRestart('muffleWarning')
    }),error=function(e) {
        notes$messages<-c(notes$messages,paste0('<p><strong>',.je_escape(name),':</strong> ',.je_escape(conditionMessage(e)),'</p>'))
        default
    })
}
.je_run <- function(self,repeated=FALSE,ancova=FALSE) {
    o<-.je_option_values(self$options)
    tables<-c('modelSummary','descriptivesSection','effectSizesSection','assumptionsSection','contrasts','postHocSection',
        'marginalMeansSection','marginalComparisons','simpleEffectsSection','simpleComparisons','nonparametric','nonparametricComparisons','postHocGroups','contrastOrder')
    for (n in tables) .je_fill(self$results[[n]],data.frame())
    if(ancova) .je_fill(self$results$covariateChecks,data.frame())
    for (n in c('qqPlot','residualPlot','descriptivePlot','barPlot','raincloudPlot')) {
        self$results[[n]]$setState(NULL);self$results[[n]]$setVisible(FALSE)
    }
    for(n in c('status','orderRestrictions','savedColumns','apa','reproducibility')) self$results[[n]]$setContent('')
    self$results$about$setContent(.je_about_html('https://github.com/jasp-stats/jaspAnova'))
    self$results$about$setVisible(isTRUE(o$showAbout))
    if(repeated) self$results$design$setContent('')
    model<-tryCatch({
        syntaxOptions<-o
        if(ancova) o<-.je_ancova_options(o)
        model<-.je_prepare(self$data,o,repeated)
        model$ancova<-ancova
        model$syntaxOptions<-syntaxOptions
        model
    },error=function(e)e)
    if(inherits(model,'error')) {
        self$results$status$setContent(paste0('<p>',.je_escape(conditionMessage(model)),'</p>'))
        self$results$status$setVisible(TRUE)
        return(invisible(NULL))
    }
    notes<-new.env(parent=emptyenv());notes$messages<-character()
    if(ancova) {
        .je_fill(self$results$covariateChecks,.je_feature('Covariate checks',.je_covariate_checks(model),notes))
        self$results$covariateChecks$setNote('slopes','Slope homogeneity jointly tests factor-by-covariate interactions against the additive ANCOVA model. Independence checks use observed covariates and are not a condition for randomized assignment.')
    }
    .je_fill(self$results$modelSummary,.je_feature('ANOVA',.je_omnibus(model),notes))
    self$results$modelSummary$setNote('model',paste('Type',c('I','II','III')[model$ssType],'sums of squares.',length(model$rows),'complete subjects;',model$omitted,'omitted. Adapted from JASP; cite jamovi and JASP.'))
    if(model$repeated && length(model$covs)) self$results$modelSummary$setNote('covariates',
        'Covariates are not automatically centered. RM main effects involving covariates are evaluated at zero; marginal means use the covariate means.')
    else if(ancova && length(model$covs)) self$results$modelSummary$setNote('covariates',
        'Adjusted means use covariate means. Covariates are not automatically centered; main effects in models with covariate interactions are evaluated at zero.')
    else self$results$modelSummary$setNote('covariates',NULL)
    if(isTRUE(o$descriptives)) .je_fill(self$results$descriptivesSection,.je_descriptive(model))
    .je_fill(self$results$effectSizesSection,.je_feature('Effect sizes',.je_effects(model),notes))
    .je_fill(self$results$assumptionsSection,.je_feature('Assumptions',.je_assumptions(model),notes))
    .je_fill(self$results$contrasts,.je_feature('Contrasts',.je_contrasts(model),notes))
    .je_fill(self$results$contrastOrder,.je_feature('Custom contrast ordering',.je_contrast_order(model),notes))
    .je_fill(self$results$postHocSection,.je_feature('Post hoc tests',.je_pairs(model,o$postHocTerms),notes))
    self$results$postHocSection$setNote('bootstrap',if(isTRUE(o$postHocTypeStandardBootstrap))
        'Bootstrap estimates are medians with BCa intervals. Bias and SE use the bootstrap distribution; t statistics and adjusted p values come from the fitted model.' else NULL)
    .je_fill(self$results$postHocGroups,.je_feature('Letter groups',.je_letter_groups(model),notes))
    m<-.je_feature('Marginal means',.je_marginal(model),notes,list(means=data.frame(),pairs=data.frame()))
    .je_fill(self$results$marginalMeansSection,m$means);.je_fill(self$results$marginalComparisons,m$pairs)
    self$results$marginalMeansSection$setNote('bootstrap',if(isTRUE(o$marginalMeanBootstrap))
        'Bootstrap marginal means are medians with bootstrap SE and BCa intervals. Tests against zero use the fitted model.' else NULL)
    s<-.je_feature('Simple effects',.je_simple(model),notes,list(tests=data.frame(),pairs=data.frame()))
    .je_fill(self$results$simpleEffectsSection,s$tests);.je_fill(self$results$simpleComparisons,s$pairs)
    if(repeated) self$results$simpleEffectsSection$setNote('ci','Repeated-measures simple effects report point effect-size estimates, as in JASP.')
    n<-.je_feature('Nonparametric tests',.je_nonparametric(model),notes,list(tests=data.frame(),pairs=data.frame()))
    .je_fill(self$results$nonparametric,n$tests);.je_fill(self$results$nonparametricComparisons,n$pairs)
    self$results$nonparametric$setNote('rank-model','Rank tests use observed outcomes; other model factors, covariates, and weights are not adjusted.')
    self$results$orderRestrictions$setContent(.je_feature('Order restrictions',.je_restricted(model),notes,''))
    self$results$orderRestrictions$setVisible(nzchar(self$results$orderRestrictions$content %||% ''))
    if(repeated) self$results$design$setContent(paste0('<p>',length(model$rows),' subjects; ',
        paste(vapply(model$design$factors,function(f) paste0(.je_escape(f$label),' (',length(f$levels),' levels)'),character(1)),collapse='; '),'.</p>'))
    plots<-c(qqPlot=isTRUE(o$qqPlot),residualPlot=isTRUE(o$residualPlot),
        descriptivePlot=nzchar(.je_chr(o$descriptivePlotHorizontalAxis)),barPlot=nzchar(.je_chr(o$barPlotHorizontalAxis)),raincloudPlot=nzchar(.je_chr(o$rainCloudHorizontalAxis)))
    for(n in names(plots)) if(plots[n]) {
        state<-.je_feature(n,.je_plot_state(model,n),notes,NULL)
        if(!is.null(state)) {self$results[[n]]$setState(state);self$results[[n]]$setVisible(TRUE)}
    }
    .je_feature('Saved columns',.je_save_columns(self,model),notes,NULL)
    if(isTRUE(o$apaReport)) self$results$apa$setContent(.je_apa(model))
    if(isTRUE(o$showSyntax)) self$results$reproducibility$setContent(.je_syntax(model))
    if(repeated && isTRUE(o$effectSizeCi)) notes$messages<-c(notes$messages,'<p>Repeated-measures effect-size confidence intervals are not reported: the between-subject noncentral-F interval does not apply to this design.</p>')
    self$results$status$setContent(paste(notes$messages,collapse=''))
    self$results$status$setVisible(length(notes$messages)>0)
    invisible(model)
}
.je_save_columns <- function(self,model) {
    o<-model$options;out<-character()
    fit<-if(model$repeated) model$fit$lm else model$fit
    if(isTRUE(o$residsOV) && identical(o$residualsSavedToDataType,'student') && stats::df.residual(fit)<=1)
        stop('Studentized residuals need more than one residual degree of freedom.',call.=FALSE)
    res<-stats::residuals(fit);pred<-stats::fitted(fit)
    if(model$repeated) {
        if(identical(o$residualsSavedToDataType,'standard') || identical(o$residualsSavedToDataType,'student')) {
            h<-stats::hatvalues(fit);df<-stats::df.residual(fit)
            mse<-colSums(res^2)/df
            den<-matrix(1-h,nrow=nrow(res),ncol=ncol(res))*matrix(mse,nrow=nrow(res),ncol=ncol(res),byrow=TRUE)
            if(identical(o$residualsSavedToDataType,'student')) den<-(1-h)*(matrix(colSums(res^2),nrow=nrow(res),ncol=ncol(res),byrow=TRUE)-res^2/(1-h))/(df-1)
            res<-res/sqrt(den)
        }
        res<-rowMeans(res);pred<-rowMeans(pred)
    } else {
        if(identical(o$residualsSavedToDataType,'standard')) res<-stats::rstandard(fit)
        if(identical(o$residualsSavedToDataType,'student')) res<-stats::rstudent(fit)
    }
    if(isTRUE(o$residsOV)) {
        title<-.je_chr(o$residualsSavedToDataColumn);if(!nzchar(title)) title<-'Residuals'
        self$results$residsOV$setTitle(title)
        self$results$residsOV$setRowNums(model$rows);self$results$residsOV$setValues(res)
        out<-c(out,'Residuals')
    }
    if(isTRUE(o$predictOV)) {
        title<-.je_chr(o$predictionsSavedToDataColumn);if(!nzchar(title)) title<-'Predicted values'
        self$results$predictOV$setTitle(title)
        self$results$predictOV$setRowNums(model$rows);self$results$predictOV$setValues(pred)
        out<-c(out,'Predicted values')
    }
    self$results$savedColumns$setContent(if(length(out)) paste0('<p>',paste(out,collapse=' and '),
        if(model$repeated) ' are subject means across repeated cells' else ' were added to the dataset',
        '. Rename the generated columns directly in the data grid.</p>') else '')
}
.je_apa <- function(model) {
    r<-model$raw; r<-r[!r$term %in% c('(Intercept)','Residuals'),,drop=FALSE]
    paste0('<p>',paste(vapply(seq_len(nrow(r)),function(i) paste0(.je_escape(.je_label(r$term[i],model)),
        ': <em>F</em>(',format(round(r$df[i],2)),', ',format(round(r$dfError[i],2)),') = ',format(round(r$F[i],2)),
        ', <em>p</em> ',if(r$p[i]<.001) '&lt; .001' else paste0('= ',sprintf('%.3f',r$p[i])),'.'),character(1)),collapse=' '),
        ' Uncorrected tests; consult the ANOVA table for selected variance or sphericity corrections.</p>')
}
.je_syntax <- function(model) {
    o<-if(isTRUE(model$ancova) && !is.null(model$syntaxOptions)) model$syntaxOptions else model$options
    o$data<-NULL;o$residsOV<-NULL;o$predictOV<-NULL
    name<-if(isTRUE(model$ancova)) 'enhancedAncova' else if(model$repeated) 'enhancedRepeatedMeasuresAnova' else 'enhancedAnova'
    entrypoint<-get0(name,mode='function',inherits=TRUE)
    if(!is.null(entrypoint)) o<-o[intersect(names(o),names(formals(entrypoint)))]
    else o<-Filter(function(value)!is.function(value),o)
    text<-capture.output(dput(o))
    paste0('<pre>',.je_escape(paste0('analysis_options <- ',paste(text,collapse='\n'),'\n',
        'do.call(jaspEnhancedAnova::',name,', c(list(data = data), analysis_options))')),'</pre>')
}
