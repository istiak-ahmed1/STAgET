#' Analysis of a Latin Square Design (LSD)
#'
#' Performs ANOVA (eliminating row and column effects) and grouped mean
#' separation for a Latin Square Design. \code{data} may contain several
#' response columns (traits); each is analysed in turn.
#'
#' @param data A data frame of one or more numeric response (trait) columns.
#' @param row Vector of row levels.
#' @param column Vector of column levels.
#' @param treatment Vector of treatment levels.
#' @param test Mean-comparison test: one of \code{"LSD"}, \code{"HSD"},
#'   \code{"DMRT"}, \code{"NONE"}.
#'
#' @return A list with \code{Means} (a single Treatment mean table) and
#'   \code{ANOVA} (one row per trait: overall mean, residual MSE, CV,
#'   R-squared, and the treatment p-value).
#'
#' @examples
#' \dontrun{
#' lsd_analysis(df[, 4:8], df$Row, df$Column, df$Treatment, test = "LSD")
#' }
#' @export
lsd_analysis <- function(data, row, column, treatment,
                          test = c("LSD", "HSD", "DMRT", "NONE")) {
  test <- match.arg(test)
  data <- as.data.frame(data)

  rw  <- factor(row)
  col <- factor(column)
  trt <- factor(treatment)

  means_store <- list()
  anova_summary <- data.frame()

  for (i in seq_len(ncol(data))) {
    varname <- colnames(data)[i]
    y <- as.numeric(data[[i]])

    model <- stats::lm(y ~ rw + col + trt)
    av <- stats::anova(model)
    err_row <- nrow(av)
    dfE <- av[err_row, "Df"]; MSE <- av[err_row, "Mean Sq"]
    R2  <- summary(model)$r.squared
    CV  <- .cv_pct(MSE, mean(y))
    p_trt <- av["trt", "Pr(>F)"]

    means_store[["Treatment"]][[varname]] <- .mean_table(y, trt, dfE, MSE, test)

    anova_summary <- rbind(anova_summary, data.frame(
      Trait = varname, Mean = round(mean(y), 3), MSE = round(MSE, 3),
      CV = round(CV, 2), R2 = round(R2, 3),
      p_value = signif(p_trt, 3), sig = .sig_code(p_trt),
      stringsAsFactors = FALSE
    ))
  }

  Means <- lapply(means_store, .merge_var_tables, varnames = colnames(data))
  list(Means = Means, ANOVA = anova_summary)
}
