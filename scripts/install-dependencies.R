# Run with the R bundled with the target jamovi installation.
dir.create('build/rlib',recursive=TRUE,showWarnings=FALSE)
lib <- normalizePath('build/rlib',winslash='/')
.libPaths(c(lib,'C:/Program Files/jamovi 2.7.41.0/Resources/modules/base/R',.libPaths()))
pkgs <- c('jmvcore','R6','ggplot2','rlang','car','afex','emmeans','effectsize','multcomp','multcompView',
          'sandwich','restriktor','PMCMRplus','testthat','yaml')
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing)) install.packages(missing,lib=lib,repos='https://cloud.r-project.org',type='binary')
failed <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if (length(failed)) stop('Dependencies unavailable: ',paste(failed,collapse=', '))
