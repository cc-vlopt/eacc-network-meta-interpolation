suppressPackageStartupMessages({
  library(MASS)
  library(readr)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

repo_root <- getOption("reviewer_demo_root", default = normalizePath(file.path(getwd()), winslash = "/", mustWork = FALSE))
data_dir <- normalizePath(file.path(repo_root, "data"), winslash = "/", mustWork = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

simulate_binary_database <- function(n, probs, cor_mat, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  z <- MASS::mvrnorm(n = n, mu = rep(0, length(probs)), Sigma = cor_mat)
  thr <- qnorm(1 - probs)
  out <- sweep(z, 2, thr, `>`)
  out <- apply(out, 2, as.integer)
  out <- as.data.frame(out)
  names(out) <- names(probs)
  out
}

vars <- c("age65", "htn", "male", "smoke")
cor_mat <- matrix(
  c(
    1.00, 0.32, 0.10, -0.08,
    0.32, 1.00, 0.05,  0.02,
    0.10, 0.05, 1.00,  0.12,
   -0.08, 0.02, 0.12,  1.00
  ),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(vars, vars)
)

db1 <- simulate_binary_database(
  n = 1200,
  probs = c(age65 = 0.48, htn = 0.44, male = 0.50, smoke = 0.32),
  cor_mat = cor_mat,
  seed = 1001
)
db2 <- simulate_binary_database(
  n = 1200,
  probs = c(age65 = 0.66, htn = 0.61, male = 0.46, smoke = 0.20),
  cor_mat = cor_mat,
  seed = 1002
)

readr::write_csv(db1, file.path(data_dir, "demo_external_db1.csv"))
readr::write_csv(db2, file.path(data_dir, "demo_external_db2.csv"))

message("Synthetic demo data written to: ", data_dir)
