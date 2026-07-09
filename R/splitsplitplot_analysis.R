#' Analysis of a Split-Split-Plot Design
#'
#' Performs ANOVA (with main-plot, sub-plot, and sub-sub-plot error terms)
#' and grouped mean separation for a split-split-plot design. \code{data}
#' may contain several response columns (traits); each is analysed in turn.
#'
#' The sub-plot error (Eb) pools block:B and block:A:B, following Gomez &
#' Gomez (1984)'s standard split-split-plot ANOVA partition.
#'
#' @param data A data frame of one or more numeric response (trait) columns.
#' @param block Vector of block/replication levels.
#' @param main_plot Vector of levels for the main-plot factor (A).
#' @param sub_plot Vector of levels for the sub-plot factor (B).
#' @param subsub_plot Vector of levels for the sub-sub-plot factor (C).
#' @param test Mean-comparison test: one of \code{"LSD"}, \code{"HSD"},
#'   \code{"DMRT"}, \code{"NONE"}.
#'
#' @return A list with \code{Means} (mean tables for A, B, A:B, C, A:C, B:C,
#'   A:B:C) and \code{ANOVA} (one row per trait: overall mean, the three
#'   error MSEs/CVs, R-squared, and p-values for every term).
#'
#' @examples
#' \dontrun{
#' splitsplitplot_analysis(df[, 6:12], df$Rep, df$Variety, df$Nitrogen,
#'                          df$Spacing, test = "LSD")
#' }
#' @export
splitsplitplot_analysis <- function(data, block, main_plot, sub_plot, subsub_plot,
                                     test = c("LSD", "HSD", "DMRT", "NONE")) {
  test <- match.arg(test)
  data <- as.data.frame(data)

  blk <- factor(block)
  A <- factor(main_plot)
  B <- factor(sub_plot)
  C <- factor(subsub_plot)

  means_store <- list()
  anova_summary <- data.frame()

  for (i in seq_len(ncol(data))) {
    varname <- colnames(data)[i]
    y <- as.numeric(data[[i]])

    model <- stats::lm(y ~ blk + blk:A + blk:B + blk:A:B + A * B * C)
    av <- stats::anova(model)
    # R's term order: blk, A, B, C, blk:A, blk:B, A:B, A:C, B:C, blk:A:B, A:B:C, Residuals

    dfEa <- av["blk:A", "Df"]; MSEa <- av["blk:A", "Mean Sq"]  # main-plot error

    dfEb <- av["blk:B", "Df"] + av["blk:A:B", "Df"]            # sub-plot error (pooled)
    SSEb <- av["blk:B", "Sum Sq"] + av["blk:A:B", "Sum Sq"]
    MSEb <- SSEb / dfEb

    err_row <- nrow(av)
    dfEc <- av[err_row, "Df"]; MSEc <- av[err_row, "Mean Sq"]  # sub-sub-plot error

    f_p <- function(term, dfE, MSE) {
      Fval <- av[term, "Mean Sq"] / MSE
      stats::pf(Fval, av[term, "Df"], dfE, lower.tail = FALSE)
    }

    p_A   <- f_p("A", dfEa, MSEa)
    p_B   <- f_p("B", dfEb, MSEb)
    p_AB  <- f_p("A:B", dfEb, MSEb)
    p_C   <- f_p("C", dfEc, MSEc)
    p_AC  <- f_p("A:C", dfEc, MSEc)
    p_BC  <- f_p("B:C", dfEc, MSEc)
    p_ABC <- f_p("A:B:C", dfEc, MSEc)

    CV_a <- .cv_pct(MSEa, mean(y))
    CV_b <- .cv_pct(MSEb, mean(y))
    CV_c <- .cv_pct(MSEc, mean(y))
    R2   <- summary(model)$r.squared

    means_store[["A"]][[varname]]     <- .mean_table(y, A,     dfEa, MSEa, test)
    means_store[["B"]][[varname]]     <- .mean_table(y, B,     dfEb, MSEb, test)
    means_store[["A:B"]][[varname]]   <- .mean_table(y, A:B,   dfEb, MSEb, test)
    means_store[["C"]][[varname]]     <- .mean_table(y, C,     dfEc, MSEc, test)
    means_store[["A:C"]][[varname]]   <- .mean_table(y, A:C,   dfEc, MSEc, test)
    means_store[["B:C"]][[varname]]   <- .mean_table(y, B:C,   dfEc, MSEc, test)
    means_store[["A:B:C"]][[varname]] <- .mean_table(y, A:B:C, dfEc, MSEc, test)

    anova_summary <- rbind(anova_summary, data.frame(
      Trait = varname, Mean = round(mean(y), 3),
      MSE_a = round(MSEa, 3), MSE_b = round(MSEb, 3), MSE_c = round(MSEc, 3),
      CV_a = round(CV_a, 2), CV_b = round(CV_b, 2), CV_c = round(CV_c, 2),
      R2 = round(R2, 3),
      p_A = signif(p_A, 3), sig_A = .sig_code(p_A),
      p_B = signif(p_B, 3), sig_B = .sig_code(p_B),
      p_AB = signif(p_AB, 3), sig_AB = .sig_code(p_AB),
      p_C = signif(p_C, 3), sig_C = .sig_code(p_C),
      p_AC = signif(p_AC, 3), sig_AC = .sig_code(p_AC),
      p_BC = signif(p_BC, 3), sig_BC = .sig_code(p_BC),
      p_ABC = signif(p_ABC, 3), sig_ABC = .sig_code(p_ABC),
      stringsAsFactors = FALSE
    ))
  }

  Means <- lapply(means_store, .merge_var_tables, varnames = colnames(data))
  list(Means = Means, ANOVA = anova_summary)
}
