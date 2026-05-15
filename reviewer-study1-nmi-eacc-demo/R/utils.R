suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(purrr)
  library(MASS)
})

ALL_VARS <- c("age65", "htn", "male", "smoke")
EM_VARS <- c("age65", "htn")
PM_VARS <- c("male", "smoke")

`%||%` <- function(x, y) if (is.null(x)) y else x

clip01 <- function(x, eps = 1e-6) pmin(pmax(x, eps), 1 - eps)
inv_probit <- function(z) pnorm(z)

make_psd <- function(S, eps = 1e-8) {
  S <- as.matrix(S)
  S <- (S + t(S)) / 2
  S[!is.finite(S)] <- 0
  diag(S) <- pmax(diag(S), eps)
  S
}

safe_solve <- function(A, b = NULL) {
  A <- make_psd(A, eps = 1e-10)
  if (is.null(b)) {
    tryCatch(solve(A), error = function(e) MASS::ginv(A))
  } else {
    tryCatch(solve(A, b), error = function(e) MASS::ginv(A) %*% b)
  }
}

regularize_psd_matrix <- function(M, eps = 1e-12) {
  M <- as.matrix(M)
  if (!length(M)) return(matrix(numeric(0), nrow = 0, ncol = 0))
  rn <- rownames(M)
  cn <- colnames(M)
  M <- (M + t(M)) / 2
  M[!is.finite(M)] <- 0
  ee <- tryCatch(eigen(M, symmetric = TRUE), error = function(e) NULL)
  if (is.null(ee)) {
    out <- diag(pmax(diag(M), eps), nrow = nrow(M))
  } else {
    vals <- pmax(as.numeric(ee$values), eps)
    out <- ee$vectors %*% diag(vals, nrow = length(vals)) %*% t(ee$vectors)
  }
  out <- (out + t(out)) / 2
  rownames(out) <- rn
  colnames(out) <- cn
  out
}

te_probit_from_counts <- function(r1, n1, r2, n2, cc = 0.5, eps = 1e-6) {
  p1 <- clip01((r1 + cc) / (n1 + 2 * cc), eps = eps)
  p2 <- clip01((r2 + cc) / (n2 + 2 * cc), eps = eps)
  z1 <- qnorm(p1)
  z2 <- qnorm(p2)
  phi1 <- dnorm(z1)
  phi2 <- dnorm(z2)
  te <- z1 - z2
  var1 <- p1 * (1 - p1) / (n1 * phi1^2)
  var2 <- p2 * (1 - p2) / (n2 * phi2^2)
  se <- sqrt(var1 + var2)
  list(te = as.numeric(te), se = as.numeric(se))
}

nma_fe <- function(y, se, t1, t2, ref = "A") {
  ok <- is.finite(y) & is.finite(se) & se > 0
  y <- y[ok]
  se <- se[ok]
  t1 <- as.character(t1[ok])
  t2 <- as.character(t2[ok])
  trts <- sort(unique(c(t1, t2)))
  trts_noref <- setdiff(trts, ref)
  if (!length(trts_noref) || !length(y)) return(NULL)
  X <- matrix(0, nrow = length(y), ncol = length(trts_noref))
  colnames(X) <- trts_noref
  for (i in seq_along(y)) {
    if (t2[i] != ref) X[i, t2[i]] <- 1
    if (t1[i] != ref) X[i, t1[i]] <- X[i, t1[i]] - 1
  }
  W <- diag(1 / (se^2), nrow = length(se))
  XtWX <- t(X) %*% W %*% X
  XtWy <- t(X) %*% W %*% y
  beta <- as.numeric(tryCatch(solve(XtWX, XtWy), error = function(e) MASS::ginv(XtWX) %*% XtWy))
  V <- tryCatch(solve(XtWX), error = function(e) MASS::ginv(XtWX))
  names(beta) <- trts_noref
  rownames(V) <- colnames(V) <- trts_noref
  list(d = beta, V = V, trts = trts, ref = ref)
}

pair_contrast_w_se <- function(fit, a, b) {
  if (is.null(fit)) return(c(mean = NA_real_, se = NA_real_))
  da <- if (a == fit$ref) 0 else if (a %in% names(fit$d)) unname(fit$d[a]) else NA_real_
  db <- if (b == fit$ref) 0 else if (b %in% names(fit$d)) unname(fit$d[b]) else NA_real_
  if (!is.finite(da) || !is.finite(db)) return(c(mean = NA_real_, se = NA_real_))
  present <- intersect(c(a, b), colnames(fit$V))
  cvec <- numeric(length(colnames(fit$V)))
  names(cvec) <- colnames(fit$V)
  if (a != fit$ref && a %in% names(cvec)) cvec[a] <- -1
  if (b != fit$ref && b %in% names(cvec)) cvec[b] <- cvec[b] + 1
  var_ab <- if (length(cvec)) as.numeric(t(cvec) %*% fit$V %*% cvec) else 0
  c(mean = unname(db - da), se = sqrt(pmax(var_ab, 0)))
}

run_fe_nma_by_target <- function(df_long, method, truth_tab = NULL) {
  out <- lapply(sort(unique(df_long$target_id)), function(tid) {
    sub <- df_long %>%
      dplyr::filter(target_id == tid, is.finite(TE), is.finite(seTE), seTE > 0)
    fit <- nma_fe(y = sub$TE, se = sub$seTE, t1 = sub$Trt1, t2 = sub$Trt2, ref = "A")
    bc <- pair_contrast_w_se(fit, "B", "C")
    tibble(
      method = method,
      target_id = tid,
      mean = as.numeric(bc["mean"]),
      se = as.numeric(bc["se"]),
      lwr = as.numeric(bc["mean"]) - 1.96 * as.numeric(bc["se"]),
      upr = as.numeric(bc["mean"]) + 1.96 * as.numeric(bc["se"])
    )
  }) %>% dplyr::bind_rows()
  if (!is.null(truth_tab)) {
    out <- out %>%
      dplyr::left_join(truth_tab, by = "target_id") %>%
      dplyr::mutate(
        bias = mean - BC_true,
        width = upr - lwr,
        covered = lwr <= BC_true & BC_true <= upr
      )
  }
  out
}

summarise_performance <- function(df) {
  df %>%
    dplyr::mutate(
      sq_error = bias^2,
      covered = as.integer(covered),
      width = upr - lwr
    ) %>%
    dplyr::group_by(dplyr::across(dplyr::any_of(c("external_db", "method", "target_id")))) %>%
    dplyr::summarise(
      n_rep = dplyr::n(),
      mean_truth = mean(BC_true, na.rm = TRUE),
      mean_est = mean(mean, na.rm = TRUE),
      mean_bias = mean(bias, na.rm = TRUE),
      rmse = sqrt(mean(sq_error, na.rm = TRUE)),
      cover = mean(covered, na.rm = TRUE),
      mean_width = mean(width, na.rm = TRUE),
      .groups = "drop"
    )
}
