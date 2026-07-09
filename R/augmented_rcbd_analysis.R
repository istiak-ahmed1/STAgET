#' Analysis of an Augmented RCBD (Federer's Augmented Design)
#'
#' Analyses an augmented block design - a block design where a small set of
#' replicated "check" treatments is grown alongside many unreplicated
#' "augmented"/test entries - using Federer's (1956) method, via
#' \code{agricolae::DAU.test()}. \code{data} may contain several response
#' columns (traits); each is analysed in turn.
#'
#' Treatment means are reported block-adjusted (the standard quantity for
#' augmented designs), together with their standard error and a
#' significance-letter grouping.
#'
#' @param data A data frame of one or more numeric response (trait) columns.
#' @param block Vector of block levels.
#' @param treatment Vector of treatment levels (checks must appear more than
#'   once per block design; augmented/test entries appear once).
#' @param test Mean-comparison test: \code{"LSD"} or \code{"HSD"}.
#'
#' @return A list with \code{Means} (a single, block-adjusted Treatment
#'   mean table) and \code{ANOVA} (one row per trait: overall mean, CV,
#'   and the number of check vs. augmented treatments).
#'
#' @examples
#' \dontrun{
#' augmented_rcbd_analysis(df[, 4:8], df$Block, df$Treatment, test = "LSD")
#' }
#' @export
augmented_rcbd_analysis <- function(data, block, treatment,
                                     test = c("LSD", "HSD")) {
  test <- match.arg(test)
  method <- if (test == "HSD") "tukey" else "lsd"
  data <- as.data.frame(data)

  blk <- factor(block)
  trt <- factor(treatment)

  means_store <- list()
  anova_summary <- data.frame()

  for (i in seq_len(ncol(data))) {
    varname <- colnames(data)[i]
    y <- as.numeric(data[[i]])

    res <- agricolae::DAU.test(blk, trt, y, method = method, group = TRUE, console = FALSE)

    g <- res$groups
    g$Treatment <- rownames(g)
    se_lookup <- res$means$SE
    names(se_lookup) <- rownames(res$means)
    g$SE <- se_lookup[g$Treatment]

    tab <- data.frame(
      Treatment = g$Treatment,
      value = trimws(paste0(round(g[[1]], 2), " ± ", round(g$SE, 2), " ", g$groups)),
      stringsAsFactors = FALSE
    )
    means_store[["Treatment"]][[varname]] <- tab

    anova_summary <- rbind(anova_summary, data.frame(
      Trait     = varname,
      Mean      = round(res$statistics$Mean, 3),
      CV        = round(res$statistics$CV, 2),
      Controls  = res$parameters$Controls,
      Augmented = res$parameters$Augmented,
      stringsAsFactors = FALSE
    ))
  }

  Means <- lapply(means_store, .merge_var_tables, varnames = colnames(data))
  list(Means = Means, ANOVA = anova_summary)
}
