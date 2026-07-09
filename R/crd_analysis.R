#' Analysis of a Completely Randomized Design (CRD)
#'
#' Performs ANOVA and grouped mean separation for a one-, two-, or
#' three-factor (factorial) Completely Randomized Design. \code{data} may
#' contain several response columns (traits); each is analysed in turn.
#'
#' @param data A data frame of one or more numeric response (trait) columns.
#' @param factor1 Vector of levels for the first factor (required).
#' @param factor2 Optional vector of levels for a second factor, for a
#'   2-factor factorial CRD.
#' @param factor3 Optional vector of levels for a third factor, for a
#'   3-factor factorial CRD.
#' @param test Mean-comparison test: one of \code{"LSD"}, \code{"HSD"},
#'   \code{"DMRT"}, \code{"NONE"}.
#'
#' @return A list with:
#' \describe{
#'   \item{Means}{A named list of mean tables (one per main effect /
#'     interaction), each with one row per treatment level and one column
#'     per trait, formatted as "mean ± SE letter".}
#'   \item{ANOVA}{A data frame with one row per trait: overall mean,
#'     residual MSE, CV, R-squared, and the p-value / significance code of
#'     every term tested.}
#' }
#'
#' @examples
#' \dontrun{
#' crd_analysis(df[, 5:7], df$Variety, test = "LSD")
#' crd_analysis(df[, 5:7], df$Nitrogen, df$Variety, test = "HSD")
#' crd_analysis(df[, 5:7], df$N, df$Variety, df$Method, test = "DMRT")
#' }
#' @export
crd_analysis <- function(data, factor1, factor2 = NULL, factor3 = NULL,
                          test = c("LSD", "HSD", "DMRT", "NONE")) {
  test <- match.arg(test)
  data <- as.data.frame(data)

  A <- factor(factor1)
  B <- if (!is.null(factor2)) factor(factor2) else NULL
  C <- if (!is.null(factor3)) factor(factor3) else NULL

  nfac <- 1L + (!is.null(B)) + (!is.null(C))
  if (nfac < 3 && !is.null(C)) stop("factor3 supplied without factor2.")

  effects <- if (nfac == 1) {
    list(A = A)
  } else if (nfac == 2) {
    list(A = A, B = B, `A:B` = A:B)
  } else {
    list(A = A, B = B, C = C, `A:B` = A:B, `A:C` = A:C, `B:C` = B:C, `A:B:C` = A:B:C)
  }

  means_store <- list()
  anova_summary <- data.frame()

  for (i in seq_len(ncol(data))) {
    varname <- colnames(data)[i]
    y <- as.numeric(data[[i]])

    model <- if (nfac == 1) {
      stats::lm(y ~ A)
    } else if (nfac == 2) {
      stats::lm(y ~ A * B)
    } else {
      stats::lm(y ~ A * B * C)
    }

    av <- stats::anova(model)
    err_row <- nrow(av)
    dfE <- av[err_row, "Df"]
    MSE <- av[err_row, "Mean Sq"]
    R2  <- summary(model)$r.squared
    CV  <- .cv_pct(MSE, mean(y))

    for (eff in names(effects)) {
      means_store[[eff]][[varname]] <- .mean_table(y, effects[[eff]], dfE, MSE, test)
    }

    row <- data.frame(
      Trait = varname,
      Mean  = round(mean(y), 3),
      MSE   = round(MSE, 3),
      CV    = round(CV, 2),
      R2    = round(R2, 3),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    for (eff in names(effects)) {
      p <- av[eff, "Pr(>F)"]
      row[[paste0("p_", eff)]]   <- signif(p, 3)
      row[[paste0("sig_", eff)]] <- .sig_code(p)
    }
    anova_summary <- rbind(anova_summary, row)
  }

  Means <- lapply(means_store, .merge_var_tables, varnames = colnames(data))
  list(Means = Means, ANOVA = anova_summary)
}
