#' Analysis of a Strip-Plot Design
#'
#' Performs ANOVA (with independent strip errors for each factor and a
#' separate intersection/interaction error) and grouped mean separation for
#' a strip-plot design. \code{data} may contain several response columns
#' (traits); each is analysed in turn.
#'
#' @param data A data frame of one or more numeric response (trait) columns.
#' @param block Vector of block/replication levels.
#' @param factor1 Vector of levels for the first strip factor (A).
#' @param factor2 Vector of levels for the second strip factor (B).
#' @param test Mean-comparison test: one of \code{"LSD"}, \code{"HSD"},
#'   \code{"DMRT"}, \code{"NONE"}.
#'
#' @return A list with \code{Means} (mean tables for A, B, A:B) and
#'   \code{ANOVA} (one row per trait: overall mean, the three error
#'   MSEs/CVs, R-squared, and p-values for A, B, A:B).
#'
#' @examples
#' \dontrun{
#' stripplot_analysis(df[, 5:9], df$Rep, df$Tillage, df$Variety, test = "LSD")
#' }
#' @export
stripplot_analysis <- function(data, block, factor1, factor2,
                                test = c("LSD", "HSD", "DMRT", "NONE")) {
  test <- match.arg(test)
  data <- as.data.frame(data)

  blk <- factor(block)
  A <- factor(factor1)
  B <- factor(factor2)

  means_store <- list()
  anova_summary <- data.frame()

  for (i in seq_len(ncol(data))) {
    varname <- colnames(data)[i]
    y <- as.numeric(data[[i]])

    model <- stats::lm(y ~ blk + A + blk:A + B + blk:B + A:B)
    av <- stats::anova(model)
    # R's term order: blk, A, B, blk:A, blk:B, A:B, Residuals

    dfEa <- av["blk:A", "Df"]; MSEa <- av["blk:A", "Mean Sq"]  # error for factor1
    dfEb <- av["blk:B", "Df"]; MSEb <- av["blk:B", "Mean Sq"]  # error for factor2

    err_row <- nrow(av)
    dfEc <- av[err_row, "Df"]; MSEc <- av[err_row, "Mean Sq"]  # error for the A:B interaction

    f_p <- function(term, dfE, MSE) {
      Fval <- av[term, "Mean Sq"] / MSE
      stats::pf(Fval, av[term, "Df"], dfE, lower.tail = FALSE)
    }

    p_A  <- f_p("A", dfEa, MSEa)
    p_B  <- f_p("B", dfEb, MSEb)
    p_AB <- f_p("A:B", dfEc, MSEc)

    CV_a <- .cv_pct(MSEa, mean(y))
    CV_b <- .cv_pct(MSEb, mean(y))
    CV_c <- .cv_pct(MSEc, mean(y))
    R2   <- summary(model)$r.squared

    means_store[["A"]][[varname]]   <- .mean_table(y, A,   dfEa, MSEa, test)
    means_store[["B"]][[varname]]   <- .mean_table(y, B,   dfEb, MSEb, test)
    means_store[["A:B"]][[varname]] <- .mean_table(y, A:B, dfEc, MSEc, test)

    anova_summary <- rbind(anova_summary, data.frame(
      Trait = varname, Mean = round(mean(y), 3),
      MSE_a = round(MSEa, 3), MSE_b = round(MSEb, 3), MSE_c = round(MSEc, 3),
      CV_a = round(CV_a, 2), CV_b = round(CV_b, 2), CV_c = round(CV_c, 2),
      R2 = round(R2, 3),
      p_A = signif(p_A, 3), sig_A = .sig_code(p_A),
      p_B = signif(p_B, 3), sig_B = .sig_code(p_B),
      p_AB = signif(p_AB, 3), sig_AB = .sig_code(p_AB),
      stringsAsFactors = FALSE
    ))
  }

  Means <- lapply(means_store, .merge_var_tables, varnames = colnames(data))
  list(Means = Means, ANOVA = anova_summary)
}
