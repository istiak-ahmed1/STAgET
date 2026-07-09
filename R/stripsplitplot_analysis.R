#' Analysis of a Strip-Split-Plot Design
#'
#' Performs ANOVA (with independent strip errors for A and B, an
#' intersection-plot error for A:B, and a sub-plot error for C and its
#' interactions) and grouped mean separation for a strip-split-plot design.
#' \code{data} may contain several response columns (traits); each is
#' analysed in turn.
#'
#' Unlike \code{\link{splitsplitplot_analysis}}, the B-factor error
#' (block:B) is \emph{not} pooled with block:A:B: in a strip-split-plot the
#' two strip factors (A and B) each retain their own, independent error
#' term, and block:A:B becomes the error for testing the A:B intersection
#' effect, following Gomez & Gomez (1984).
#'
#' @param data A data frame of one or more numeric response (trait) columns.
#' @param block Vector of block/replication levels.
#' @param factor1 Vector of levels for the first strip factor (A).
#' @param factor2 Vector of levels for the second strip factor (B).
#' @param sub_plot Vector of levels for the factor split within the A x B
#'   intersection plots (C).
#' @param test Mean-comparison test: one of \code{"LSD"}, \code{"HSD"},
#'   \code{"DMRT"}, \code{"NONE"}.
#'
#' @return A list with \code{Means} (mean tables for A, B, A:B, C, A:C,
#'   B:C, A:B:C) and \code{ANOVA} (one row per trait: overall mean, the
#'   four error MSEs/CVs, R-squared, and p-values for every term).
#'
#' @examples
#' \dontrun{
#' stripsplitplot_analysis(df[, 6:12], df$Rep, df$Tillage, df$Variety,
#'                          df$Nitrogen, test = "LSD")
#' }
#' @export
stripsplitplot_analysis <- function(data, block, factor1, factor2, sub_plot,
                                     test = c("LSD", "HSD", "DMRT", "NONE")) {
  test <- match.arg(test)
  data <- as.data.frame(data)

  blk <- factor(block)
  A <- factor(factor1)
  B <- factor(factor2)
  C <- factor(sub_plot)

  means_store <- list()
  anova_summary <- data.frame()

  for (i in seq_len(ncol(data))) {
    varname <- colnames(data)[i]
    y <- as.numeric(data[[i]])

    model <- stats::lm(y ~ blk + blk:A + blk:B + blk:A:B + A * B * C)
    av <- stats::anova(model)
    # R's term order: blk, A, B, C, blk:A, blk:B, A:B, A:C, B:C, blk:A:B, A:B:C, Residuals

    dfEa  <- av["blk:A", "Df"];   MSEa  <- av["blk:A", "Mean Sq"]      # error for factor1
    dfEb  <- av["blk:B", "Df"];   MSEb  <- av["blk:B", "Mean Sq"]      # error for factor2
    dfEab <- av["blk:A:B", "Df"]; MSEab <- av["blk:A:B", "Mean Sq"]    # error for the A x B intersection

    err_row <- nrow(av)
    dfEd <- av[err_row, "Df"]; MSEd <- av[err_row, "Mean Sq"]          # sub-plot error (C and its interactions)

    f_p <- function(term, dfE, MSE) {
      Fval <- av[term, "Mean Sq"] / MSE
      stats::pf(Fval, av[term, "Df"], dfE, lower.tail = FALSE)
    }

    p_A   <- f_p("A", dfEa, MSEa)
    p_B   <- f_p("B", dfEb, MSEb)
    p_AB  <- f_p("A:B", dfEab, MSEab)
    p_C   <- f_p("C", dfEd, MSEd)
    p_AC  <- f_p("A:C", dfEd, MSEd)
    p_BC  <- f_p("B:C", dfEd, MSEd)
    p_ABC <- f_p("A:B:C", dfEd, MSEd)

    CV_a  <- .cv_pct(MSEa, mean(y))
    CV_b  <- .cv_pct(MSEb, mean(y))
    CV_ab <- .cv_pct(MSEab, mean(y))
    CV_d  <- .cv_pct(MSEd, mean(y))
    R2    <- summary(model)$r.squared

    means_store[["A"]][[varname]]     <- .mean_table(y, A,     dfEa,  MSEa,  test)
    means_store[["B"]][[varname]]     <- .mean_table(y, B,     dfEb,  MSEb,  test)
    means_store[["A:B"]][[varname]]   <- .mean_table(y, A:B,   dfEab, MSEab, test)
    means_store[["C"]][[varname]]     <- .mean_table(y, C,     dfEd,  MSEd,  test)
    means_store[["A:C"]][[varname]]   <- .mean_table(y, A:C,   dfEd,  MSEd,  test)
    means_store[["B:C"]][[varname]]   <- .mean_table(y, B:C,   dfEd,  MSEd,  test)
    means_store[["A:B:C"]][[varname]] <- .mean_table(y, A:B:C, dfEd,  MSEd,  test)

    anova_summary <- rbind(anova_summary, data.frame(
      Trait = varname, Mean = round(mean(y), 3),
      MSE_a = round(MSEa, 3), MSE_b = round(MSEb, 3),
      MSE_ab = round(MSEab, 3), MSE_d = round(MSEd, 3),
      CV_a = round(CV_a, 2), CV_b = round(CV_b, 2),
      CV_ab = round(CV_ab, 2), CV_d = round(CV_d, 2),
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
