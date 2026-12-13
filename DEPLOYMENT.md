# Deployment

These commands build and install the `jaspEnhancedAnova` development module. For `jaspEnhancedRegression`, use the same commands with that folder name and `jaspEnhancedRegression_0.2.0.jmo`; it has no disabled analyses.

## Active Module

Only these analyses are currently enabled in `jaspEnhancedAnova`:

- JASP Enhanced ANOVA
- JASP Enhanced Repeated Measures ANOVA
- JASP Enhanced ANCOVA
- JASP Enhanced MANCOVA

Disabled analyses are retained in `jaspEnhancedAnova/disabled/`.

## Prepare

```sh
cd /Users/christianhigton/JamoviJaspmodule/jaspEnhancedAnova
'/Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/library/node/node-darwin/bin/node' \
  '/Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/library/jmvtools/node_modules/jamovi-compiler/index.js' \
  --prepare '.' \
  --home '/Applications/jamovi.app' \
  --assume-app-version '2.7.0'
```

## Build `.jmo`

```sh
cd /Users/christianhigton/JamoviJaspmodule/jaspEnhancedAnova
'/Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/library/node/node-darwin/bin/node' \
  '/Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/library/jmvtools/node_modules/jamovi-compiler/index.js' \
  --build '.' \
  --home '/Applications/jamovi.app' \
  --assume-app-version '2.7.0' \
  --jmo '/Users/christianhigton/JamoviJaspmodule/jaspEnhancedAnova_0.3.2.jmo'
```

## Manual Local Install

The jamovi binary on this machine does not accept `--install`, so install by unpacking into the user module directory:

```sh
cd /Users/christianhigton/JamoviJaspmodule
rm -rf /private/tmp/jaspEnhancedAnova-install
unzip -q jaspEnhancedAnova_0.3.2.jmo -d /private/tmp/jaspEnhancedAnova-install
ditto /private/tmp/jaspEnhancedAnova-install/jaspEnhancedAnova \
  "/Users/christianhigton/Library/Application Support/jamovi/modules/jaspEnhancedAnova"
```

Fully quit and reopen jamovi after installing.

## Verify Installed R Package

Use jamovi's bundled R, since the module is built for that version. The `Rscript` on the PATH may be a different R version.

```sh
A=/Applications/jamovi.app/Contents
export R_HOME="$A/Frameworks/R.framework/Versions/4.5-arm64/Resources"
DYLD_LIBRARY_PATH="$R_HOME/lib:$A/Frameworks" "$R_HOME/bin/exec/R" --vanilla --slave -e '
.libPaths(c(path.expand("~/Library/Application Support/jamovi/modules/jaspEnhancedAnova/R"),
  "/Applications/jamovi.app/Contents/Resources/modules/jmv/R",
  "/Applications/jamovi.app/Contents/Resources/modules/base/R"))
library(jaspEnhancedAnova)
cat("loaded", as.character(packageVersion("jaspEnhancedAnova")), "\n")'
```

## Run the Tests

With `R_HOME` and `DYLD_LIBRARY_PATH` set as above, point the test script at an unpacked build. Change the module name to test the other module:

```sh
M=jaspEnhancedRegression
"$R_HOME/bin/exec/R" --vanilla --slave --file=.github/scripts/run-tests.R --args \
  "/private/tmp/$M-install/$M" "$M/tests/testthat" "$A/Resources/modules"
```

## Re-enable Disabled Analyses Later

To re-enable an analysis:

1. Move its `.a.yaml`, `.u.yaml`, and `.r.yaml` files from `jaspEnhancedAnova/disabled/jamovi/` back into `jaspEnhancedAnova/jamovi/`.
2. Move its `.b.R` file from `jaspEnhancedAnova/disabled/R/` back into `jaspEnhancedAnova/R/`.
3. Run prepare and build again.
4. Reinstall the rebuilt `.jmo`.
