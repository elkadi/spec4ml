#' Recursive averages-based spectral simulation (AvgSim)
#'
#' Generate candidate spectra by repeatedly averaging every distinct pair of
#' rows in a pool and retaining the rows used to generate them. Randomly
#' select the requested number of rows from the final pool.
#'
#' @param DataIn Numeric spectral matrix or data frame with optional leading
#'   metadata columns.
#' @param DataColNo Number of leading metadata columns to exclude.
#' @param S Number of output rows (including any selected original rows).
#' @param l Single class label to assign to all output rows.
#' @param FolderOut Directory for optional CSV export.
#' @param FileNameOut Optional CSV filename; NULL disables export.
#' @return A data frame with a label column followed by numeric spectral columns.
#' @details Use only training data from one class at a time, after splitting
#'   data into training and validation sets. Synthetic spectra are not
#'   independent observations. Original rows may be selected but are not
#'   guaranteed to be present in the output. Use set.seed() for reproducibility.
#'   The expansion pool is capped using the requested size to avoid generating
#'   unnecessarily large combinations. Based on the original AvgSimClean.R.
#' @examples
#' set.seed(1)
#' spectra <- matrix(1:12, nrow = 4)
#' AvgSim(spectra, DataColNo = 0, S = 10, l = "A")
#' @export
AvgSim <- function(DataIn, DataColNo = 4, S = 50, l = "P",
                   FolderOut = getwd(), FileNameOut = NULL) {
  whole_number <- function(x, lower) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= lower && x == floor(x) && x <= .Machine$integer.max
  }
  if (!is.matrix(DataIn) && !is.data.frame(DataIn)) {
    stop("DataIn must be a matrix or data frame.")
  }
  if (!whole_number(DataColNo, 0) || DataColNo >= ncol(DataIn)) {
    stop("DataColNo must leave at least one spectral column.")
  }
  if (!whole_number(S, 1)) stop("S must be a positive whole number.")
  if (length(l) != 1L || is.na(l)) stop("l must be a single non-missing label.")
  pool <- as.data.frame(DataIn[, seq.int(DataColNo + 1L, ncol(DataIn)),
                              drop = FALSE], stringsAsFactors = FALSE)
  if (!all(vapply(pool, is.numeric, logical(1)))) {
    stop("Spectral columns must be numeric.")
  }
  pool <- as.matrix(pool)
  if (nrow(pool) < 1L || any(!is.finite(pool))) {
    stop("Supply at least one spectrum with finite values.")
  }
  if (nrow(pool) < 2L && S > nrow(pool)) {
    stop("At least two spectra are needed for expansion.")
  }
  if ("label" %in% colnames(pool)) stop("Spectral column name 'label' is reserved.")
  # k rows produce k + choose(k, 2) candidates.
  cap <- max(2, ceiling((sqrt(1 + 8 * as.double(S)) - 1) / 2))
  while (nrow(pool) < S) {
    if (nrow(pool) > cap) {
      pool <- pool[sample.int(nrow(pool), cap), , drop = FALSE]
    }
    pairs <- utils::combn(nrow(pool), 2L)
    # Half before adding to avoid overflow for very large finite values.
    means <- pool[pairs[1L, ], , drop = FALSE] / 2 +
      pool[pairs[2L, ], , drop = FALSE] / 2
    pool <- rbind(means, pool)
  }
  selected <- pool[sample.int(nrow(pool), S), , drop = FALSE]
  out <- data.frame(label = rep(l, S), selected, check.names = FALSE,
                    stringsAsFactors = FALSE, row.names = NULL)
  if (!is.null(FileNameOut)) {
    utils::write.csv(out, file.path(FolderOut, FileNameOut), row.names = FALSE)
  }
  out
}
