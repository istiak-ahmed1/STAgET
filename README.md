# STAgET: Summary Table generator of Common Agricultural Experimental Trial

An R package for analysing the most common agricultural field-experiment
designs. Every design function analyses one or more response variables
(traits) in a single call and returns ANOVA summaries plus grouped,
letter-annotated treatment-mean tables.

## Designs included

| Function | Design |
|---|---|
| `crd_analysis()` | CRD, 1/2/3-factor (factorial) |
| `rcbd_analysis()` | RCBD, 1/2/3-factor (factorial) |
| `splitplot_analysis()` | Split-plot |
| `splitsplitplot_analysis()` | Split-split-plot |
| `stripplot_analysis()` | Strip-plot |
| `stripsplitplot_analysis()` | Strip-split-plot |
| `lsd_analysis()` | Latin Square Design |
| `augmented_rcbd_analysis()` | Augmented RCBD (Federer's design, via `agricolae::DAU.test()`) |
| `export_results()` | Write any result list to a multi-sheet .xlsx workbook |

## Install

```r
install.packages(c("agricolae", "writexl", "devtools"))
devtools::install_github("istiak-ahmed1/STAgET")
```

Or, from the package source directory:

```r
devtools::document()   # (re)generates NAMESPACE / man pages from the
                        # roxygen2 comments already in the R/ files
devtools::install()
```

## Quick start

```r
library(STAgET)

# CRD, one factor, several traits at once
res <- crd_analysis(df[ , 5:8], df$Variety, test = "LSD")
res$ANOVA          # one row per trait
res$Means$A        # Treatment x trait mean table, "mean ± SE letter"

# RCBD, two factors
res2 <- rcbd_analysis(df[ , 5:8], df$Nitrogen, df$Rep, df$Variety, test = "HSD")

# Split-plot
res3 <- splitplot_analysis(df[ , 4:10], df$Rep, df$Variety, df$Nitrogen, test = "LSD")

# Export one or several results to Excel (one sheet per table)
export_results(res, "crd_results.xlsx")
export_results(list(CRD = res, RCBD = res2, SplitPlot = res3), "all_results.xlsx")
```

Every `*_analysis()` function returns:

* **`Means`** - a named list of mean tables (one per main effect /
  interaction), each row a treatment level, each column a trait, formatted
  as `"mean ± SE letter"`.
* **`ANOVA`** - one row per trait, with the relevant error mean square(s),
  CV(s), R-squared, and the p-value / significance code (`***`, `**`, `*`,
  `ns`) for every term tested.

`test` accepts `"LSD"`, `"HSD"`, `"DMRT"` (and `"NONE"` to skip mean
separation), except for `augmented_rcbd_analysis()`, which supports
`"LSD"` and `"HSD"` (matching `agricolae::DAU.test()`'s own options).

## Worked examples

`inst/examples/run_examples.R` builds small simulated datasets and calls
every function in the package, then exports the combined results to one
workbook. After installing the package, run it with:

```r
source(system.file("examples", "run_examples.R", package = "STAgET"))
```

or open the file directly and run it line by line.

## A note on how this package was built

This package's source files were written and reviewed without access to a
working R installation in the environment that authored them. The model
formulas for CRD, RCBD, Split-plot, Strip-plot, and Latin Square Design
were taken from / cross-checked against the published `doebioresearch`
CRAN package's source code; the Split-split-plot and Strip-split-plot
formulas and error-term structures were derived from Gomez & Gomez
(1984)'s standard ANOVA partitions and verified by degrees-of-freedom
arithmetic; Augmented RCBD is a thin wrapper around `agricolae::DAU.test()`,
whose source was read directly to confirm its return structure.

Because of this, please run `inst/examples/run_examples.R` (and/or
`devtools::check()`) yourself once after installing, to confirm everything
behaves as expected on your machine before relying on it for real data.
If anything errors or looks off, let me know the message and I'll fix it.
