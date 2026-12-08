if (file.exists("R/raba.R")) {
  source("R/raba.R")
} else {
  library(spec4ml)
}
x <- data.frame(id = c("a", "b"), w1 = c(0, 4), w2 = c(2, 6))
set.seed(42)
y <- raba(x, DataColNo = 1, S = 3, l = "A")
stopifnot(nrow(y) == 3L, identical(names(y), c("label", "w1", "w2")),
          all(y$label == "A"), identical(sort(y$w1), c(1, 2, 3)),
          identical(sort(y$w2), c(3, 4, 5)))
set.seed(42)
a <- raba(x, 1, 100, "A")
set.seed(42)
b <- raba(x, 1, 100, "A")
stopifnot(identical(a, b), nrow(a) == 100L,
          all(a$w1 > 0 & a$w1 < 4), all(a$w2 - a$w1 == 2),
          any(a$w1 %% 2 != 0))
stopifnot(identical(raba(x, 1, 1)$w1, 2),
          nrow(raba(matrix(c(1, 3), ncol = 1), 0, 5)) == 5L)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(fails(raba(x[1, , drop = FALSE], 1, 1)),
          fails(raba(x[1, , drop = FALSE], 1, 3)),
          fails(raba(x, 1, 0)), fails(raba(x, 1, 1.5)),
          fails(raba(x, 3, 5)), fails(raba(x, 0, 5)),
          fails(raba(data.frame(v = c(1, NA)), 0, 5)))
f <- tempfile(fileext = ".csv")
z <- raba(x, 1, 5, "A", dirname(f), basename(f))
stopifnot(file.exists(f), isTRUE(all.equal(z, read.csv(f))))
unlink(f)
# A full first generation contains all distinct original pairs.
p <- matrix(c(0, 2, 8, 20), ncol = 1)
g <- raba(p, 0, 6)
stopifnot(identical(sort(g[[2]]), sort(colMeans(utils::combn(p[, 1], 2)))))
# Small target: sample pairs, not original rows, even if input exceeds S.
set.seed(12)
v <- matrix(2^(0:9), ncol = 1)
q <- raba(v, 0, 3)
stopifnot(nrow(q) == 3, all(q[[2]] %in% colMeans(utils::combn(v[, 1], 2))))

stopifnot(identical(AvgSim, raba))
