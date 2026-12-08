\name{AvgSim}
\alias{AvgSim}
\title{Recursive averages-based spectral simulation (AvgSim)}
\usage{
AvgSim(DataIn, DataColNo = 4, S = 50, l = "P",
       FolderOut = getwd(), FileNameOut = NULL)
}
\arguments{
\item{DataIn}{Numeric spectral matrix or data frame with optional leading metadata columns.}
\item{DataColNo}{Number of leading metadata columns to exclude.}
\item{S}{Number of output rows, including any selected original rows.}
\item{l}{Single class label to assign to all output rows.}
\item{FolderOut}{Directory for optional CSV export.}
\item{FileNameOut}{Optional CSV filename; NULL disables export.}
}
\value{A data frame with a label column followed by numeric spectral columns.}
\description{Repeatedly average every distinct pair of rows in a candidate pool, retain the rows used to generate them, then randomly select the requested number of rows.}
\details{Use one class of training data at a time, after splitting data into training and validation sets. Synthetic spectra are not independent observations. Original rows may be selected but are not guaranteed to be present in the output. Use \code{set.seed()} for reproducibility. The expansion pool is capped using the requested size. Based on the original AvgSimClean.R.}
\examples{
set.seed(1)
spectra <- matrix(1:12, nrow = 4)
AvgSim(spectra, DataColNo = 0, S = 10, l = "A")
}
