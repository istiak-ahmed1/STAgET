# Internal helper functions shared by every *_analysis() function in STAgET.
# None of these are exported; they are implementation details only.

#' @keywords internal
#' @noRd
.sig_code <- function(p) {
  ifelse(is.na(p), NA_character_,
    ifelse(p < 0.001, "***",
      ifelse(p < 0.01, "**",
        ifelse(p < 0.05, "*", "ns"))))
}

#' @keywords internal
#' @noRd
.cv_pct <- function(mse, mean_y) {
  (sqrt(mse) / mean_y) * 100
}

#' Run a multiple-comparison test using the manual (y, trt, DFerror, MSerror)
#' signature, so it can be pointed at any error stratum (main-plot error,
#' sub-plot error, residual, ...), not just the model's overall residual.
#'
#' @keywords internal
#' @noRd
.mc_groups <- function(y, trt, dfE, MSE, test = c("LSD", "HSD", "DMRT", "NONE")) {
  test <- match.arg(test)
  trt <- factor(trt)

  if (test == "NONE") {
    return(data.frame(Treatment = levels(trt), groups = "", stringsAsFactors = FALSE))
  }

  mc <- switch(test,
    LSD  = agricolae::LSD.test(y, trt, dfE, MSE, group = TRUE),
    HSD  = agricolae::HSD.test(y, trt, dfE, MSE, group = TRUE),
    DMRT = agricolae::duncan.test(y, trt, dfE, MSE, group = TRUE)
  )

  g <- mc$groups
  g$Treatment <- rownames(g)
  g[, c("Treatment", "groups")]
}

#' Build a one-column-per-trait-ready mean table: "mean +/- SE letter" for
#' every level of `trt`, using the error term (dfE, MSE) supplied by the
#' caller. This is the single quantity that gets merged across traits into
#' a wide table by .merge_var_tables().
#'
#' @keywords internal
#' @noRd
.mean_table <- function(y, trt, dfE, MSE, test = "LSD") {
  trt <- factor(trt)

  means <- tapply(y, trt, mean, na.rm = TRUE)
  ns    <- tapply(y, trt, length)

  g <- .mc_groups(y, trt, dfE, MSE, test)

  d <- data.frame(
    Treatment = names(means),
    Mean = as.numeric(means),
    N = as.numeric(ns[names(means)]),
    stringsAsFactors = FALSE
  )
  d <- merge(d, g, by = "Treatment")
  d$SE <- sqrt(MSE / d$N)
  d$value <- paste0(round(d$Mean, 2), " ± ", round(d$SE, 2), " ", d$groups)
  d$value <- trimws(d$value)

  d[, c("Treatment", "value")]
}

#' Merge a named list of per-trait two-column (Treatment, value) tables into
#' one wide table: Treatment + one column per trait.
#'
#' @keywords internal
#' @noRd
.merge_var_tables <- function(tabs, varnames) {
  out <- Reduce(function(x, y) merge(x, y, by = "Treatment"), tabs)
  colnames(out)[-1] <- varnames
  out
}
