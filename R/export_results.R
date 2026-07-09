#' Export analysis results to an Excel workbook
#'
#' Takes the list returned by any \code{*_analysis()} function in this
#' package (or a named list combining several of them, e.g.
#' \code{list(CRD = crd_analysis(...), RCBD = rcbd_analysis(...))}) and
#' writes every data frame it contains to its own sheet in a single .xlsx
#' file.
#'
#' @param results A (possibly nested) named list of data frames, such as the
#'   list returned by \code{\link{crd_analysis}}, \code{\link{rcbd_analysis}},
#'   \code{\link{splitplot_analysis}}, etc.
#' @param file Path to the .xlsx file to write.
#'
#' @return Invisibly, the path written to.
#'
#' @examples
#' \dontrun{
#' res <- crd_analysis(df[, 5:7], df$Variety, test = "LSD")
#' export_results(res, "crd_results.xlsx")
#'
#' res2 <- rcbd_analysis(df[, 5:7], df$Variety, df$Rep, test = "LSD")
#' export_results(list(CRD = res, RCBD = res2), "all_results.xlsx")
#' }
#' @export
export_results <- function(results, file) {
  sheets <- .flatten_for_excel(results)

  # Excel sheet names: max 31 chars, must be unique.
  nm <- substr(names(sheets), 1, 31)
  nm <- make.unique(nm, sep = "_")
  names(sheets) <- nm

  writexl::write_xlsx(sheets, path = file)
  invisible(file)
}

#' @keywords internal
#' @noRd
.flatten_for_excel <- function(x, prefix = "") {
  if (is.data.frame(x)) {
    out <- list(x)
    names(out) <- if (nzchar(prefix)) prefix else "Sheet1"
    return(out)
  }

  if (!is.list(x)) {
    stop("export_results() only knows how to flatten data frames and lists of data frames.")
  }

  out <- list()
  nms <- names(x)
  if (is.null(nms)) nms <- paste0("item", seq_along(x))
  nms[nms == ""] <- paste0("item", seq_along(x))[nms == ""]

  for (i in seq_along(x)) {
    new_prefix <- if (nzchar(prefix)) paste0(prefix, "_", nms[i]) else nms[i]
    out <- c(out, .flatten_for_excel(x[[i]], new_prefix))
  }
  out
}
