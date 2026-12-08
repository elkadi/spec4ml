#' Recursive Averaging-Based Augmentation (RABA)
#'
#' Generate new spectra by recursively averaging distinct pairs of rows.
#' Original spectra are used as parents but are never copied to the output.
#' Sample the final generation without replacement if it exceeds the target.
#'
#' @param DataIn Numeric spectral matrix or data frame with optional leading
#'   metadata columns.
#' @param DataColNo Number of leading metadata columns to exclude.
#' @param S Number of synthetic spectra to generate.
#' @param l Single class label to assign to all output rows.
#' @param FolderOut Directory for optional CSV export.
#' @param FileNameOut Optional CSV filename; NULL disables export.
#' @return A data frame with a label column followed by numeric spectral columns.
#' @details Use only training data from one class at a time, after splitting
#'   data into training and validation sets. Synthetic spectra are not
#'   independent observations. Numerical duplicates can occur, including
#'   matches to original spectra. Use set.seed() for reproducibility.
#'   Each unordered pair of parent row indices is used at most once. The
#'   final round samples pair indices before computing means, avoiding
#'   unnecessary pair matrices. Adapted from the original AvgSimClean.R.
#' @examples
#' set.seed(1)
#' spectra <- matrix(1:12, nrow = 4)
#' raba(spectra, DataColNo = 0, S = 10, l = "A")
#' @aliases AvgSim
#' @export
raba <- function(DataIn, DataColNo = 4, S = 50, l = "P",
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
  if (nrow(pool) < 2L) {
    stop("At least two spectra are needed for expansion.")
  }
  if ("label" %in% colnames(pool)) stop("Spectral column name 'label' is reserved.")
  n_original <- nrow(pool)
  previous_pairs <- 0
  generated <- 0L
  while (generated < S) {
    n <- as.double(nrow(pool))
    total_pairs <- n * (n - 1) / 2
    if (total_pairs > 2^53) stop("Too many candidate pairs for exact indexing.")
    available <- total_pairs - previous_pairs
    take <- min(S - generated, available)
    # Pair ranks enumerate (1,2), (1,3), (2,3), (1,4), ...
    ranks <- if (take == available) seq_len(take) else
      sample.int(available, take)
    ranks <- ranks + previous_pairs
    j <- floor((1 + sqrt(1 + 8 * (ranks - 1))) / 2) + 1
    # Correct possible floating-point rounding at triangular boundaries.
    too_high <- (j - 1) * (j - 2) / 2 >= ranks
    j[too_high] <- j[too_high] - 1
    too_low <- j * (j - 1) / 2 < ranks
    j[too_low] <- j[too_low] + 1
    i <- ranks - (j - 1) * (j - 2) / 2
    means <- pool[i, , drop = FALSE] / 2 + pool[j, , drop = FALSE] / 2
    previous_pairs <- total_pairs
    pool <- rbind(pool, means)
    generated <- generated + take
  }
  selected <- pool[n_original + seq_len(S), , drop = FALSE]
  out <- data.frame(label = rep(l, S), selected, check.names = FALSE,
                    stringsAsFactors = FALSE, row.names = NULL)
  if (!is.null(FileNameOut)) {
    utils::write.csv(out, file.path(FolderOut, FileNameOut), row.names = FALSE)
  }
  out
}

#' @rdname raba
#' @export
AvgSim <- raba
