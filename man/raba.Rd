\name{raba}
\alias{raba}
\alias{AvgSim}
\title{Recursive Averaging-Based Augmentation (RABA)}
\usage{
raba(DataIn, DataColNo = 4, S = 50, l = "P",
       FolderOut = getwd(), FileNameOut = NULL)

AvgSim(DataIn, DataColNo = 4, S = 50, l = "P",
       FolderOut = getwd(), FileNameOut = NULL)
}
\arguments{
\item{DataIn}{Numeric spectral matrix or data frame with optional leading metadata columns.}
\item{DataColNo}{Number of leading metadata columns to exclude.}
\item{S}{Number of synthetic spectra to generate.}
\item{l}{Single class label to assign to all output rows.}
\item{FolderOut}{Directory for optional CSV export.}
\item{FileNameOut}{Optional CSV filename; NULL disables export.}
}
\value{A data frame with a label column followed by numeric spectral columns.}
\description{Recursively average distinct pairs of rows to produce the requested number of synthetic spectra. Original rows are used as parents but never copied to the output.}
\details{Use one class of training data at a time, after splitting data into training and validation sets. Synthetic spectra are not independent observations. Numerical duplicates can occur, including matches to original spectra. Use \code{set.seed()} for reproducibility. Each unordered pair of parent row indices is used at most once. The final round samples pair indices before computing means. Adapted from the original AvgSimClean.R. The historical function name \code{AvgSim()} is retained as a compatibility alias.}
\examples{
set.seed(1)
spectra <- matrix(1:12, nrow = 4)
raba(spectra, DataColNo = 0, S = 10, l = "A")
}
