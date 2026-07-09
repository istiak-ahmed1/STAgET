#' Analysis of a Split-Plot Design
#'
#' Performs ANOVA (with separate main-plot and sub-plot error terms) and
#' grouped mean separation for a split-plot design. \code{data} may contain
#' several response columns (traits); each is analysed in turn.
#'
#' @param data A data frame of one or more numeric response (trait) columns.
#' @param block Vector of block/replication levels.
#' @param main_plot Vector of levels for the main-plot factor.
#' @param sub_plot Vector of levels for the sub-plot factor.
#' @param test Mean-comparison test: one of \code{"LSD"}, \code{"HSD"},
#'   \code{"DMRT"}, \code{"NONE"}.
#'
#' @return A list with \code{Means} (mean tables for the main-plot factor,
#'   the sub-plot factor, and their interaction) and \code{ANOVA} (one row
#'   per trait: overall mean, main-plot MSE/CV, sub-plot MSE/CV, R-squared,
#'   and p-values for A, B, and A:B).
#'
#' @examples
#' \dontrun{
#' splitplot_analysis(df[, 4:10], df$Rep, df$Variety, df$Nitrogen, test = "LSD")
#' }
#' @export
splitplot_analysis <- function(data, block, main_plot, sub_plot,
                                test = c("LSD", "HSD", "DMRT", "NONE")) {
  test <- match.arg(test)
  data <- as.data.frame(data)

  blk <- factor(block)
  A   <- factor(main_plot)
  B   <- factor(sub_plot)

  means_store <- list()
  anova_summary <- data.frame()

  for (i in seq_len(ncol(data))) {
    varname <- colnames(data)[i]
    y <- as.numeric(data[[i]])

    model <- stats::lm(y ~ blk + blk:A + A * B)
    av <- stats::anova(model)
    # R's term order: blk, A, B, blk:A, A:B, Residuals

    tmp <- av[3, ]; av[3, ] <- av[4, ]; av[4, ] <- tmp
    rownames(av)[3] <- "Ea"  # main-plot error (blk:A)
    rownames(av)[4] <- "B"
    rownames(av)[6] <- "Eb"  # sub-plot error (Residuals)

    dfEa <- av["Ea", "Df"]; MSEa <- av["Ea", "Mean Sq"]
    dfEb <- av["Eb", "Df"]; MSEb <- av["Eb", "Mean Sq"]

    F_A  <- av["A", "Mean Sq"] / MSEa
    p_A  <- stats::pf(F_A, av["A", "Df"], dfEa, lower.tail = FALSE)
    F_B  <- av["B", "Mean Sq"] / MSEb
    p_B  <- stats::pf(F_B, av["B", "Df"], dfEb, lower.tail = FALSE)
    F_AB <- av["A:B", "Mean Sq"] / MSEb
    p_AB <- stats::pf(F_AB, av["A:B", "Df"], dfEb, lower.tail = FALSE)

    CV_a <- .cv_pct(MSEa, mean(y))
    CV_b <- .cv_pct(MSEb, mean(y))
    R2   <- summary(model)$r.squared

    means_store[["A"]][[varname]]   <- .mean_table(y, A,   dfEa, MSEa, test)
    means_store[["B"]][[varname]]   <- .mean_table(y, B,   dfEb, MSEb, test)
    means_store[["A:B"]][[varname]] <- .mean_table(y, A:B, dfEb, MSEb, test)

    anova_summary <- rbind(anova_summary, data.frame(
      Trait = varname, Mean = round(mean(y), 3),
      MSE_a = round(MSEa, 3), MSE_b = round(MSEb, 3),
      CV_a = round(CV_a, 2), CV_b = round(CV_b, 2), R2 = round(R2, 3),
      p_A = signif(p_A, 3), sig_A = .sig_code(p_A),
      p_B = signif(p_B, 3), sig_B = .sig_code(p_B),
      p_AB = signif(p_AB, 3), sig_AB = .sig_code(p_AB),
      stringsAsFactors = FALSE
    ))
  }

  Means <- lapply(means_store, .merge_var_tables, varnames = colnames(data))
  list(Means = Means, ANOVA = anova_summary)
}
