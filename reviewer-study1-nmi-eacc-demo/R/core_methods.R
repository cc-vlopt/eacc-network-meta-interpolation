repo_root <- getOption("reviewer_demo_root", default = normalizePath(getwd(), winslash = "/", mustWork = FALSE))
source(file.path(repo_root, "R", "utils.R"))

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

build_em <- function(sem_mode = c("shared", "half", "opposite")) {
  sem_mode <- match.arg(sem_mode)
  gamma_b <- c(age65 = 0.56, htn = 0.32)
  scale_c <- switch(sem_mode, shared = 1.0, half = 0.5, opposite = -1.0)
  gamma_c <- gamma_b * scale_c
  list(
    A = c(age65 = 0, htn = 0),
    B = gamma_b,
    C = gamma_c
  )
}

sample_trial_covariates <- function(pool_df, n, targets, sharpness = 8, tries = 15) {
  X <- as.matrix(pool_df[, ALL_VARS, drop = FALSE])
  d <- rowSums((sweep(X, 2, as.numeric(targets[ALL_VARS]), "-"))^2)
  w <- exp(-sharpness * d)
  w[!is.finite(w) | w <= 0] <- min(w[w > 0], na.rm = TRUE)
  best <- NULL
  best_dev <- Inf
  for (k in seq_len(tries)) {
    idx <- sample.int(nrow(X), size = n, replace = TRUE, prob = w)
    samp <- as.data.frame(X[idx, , drop = FALSE])
    names(samp) <- ALL_VARS
    dev <- max(abs(colMeans(samp) - as.numeric(targets[ALL_VARS])))
    if (dev < best_dev) {
      best <- samp
      best_dev <- dev
    }
    if (best_dev < 0.03) break
  }
  best
}

generate_trial_ipd <- function(trial_id, edge, trt1, trt2, n_per_arm, pool_df, targets,
                               tau, em_list, beta_pm, alpha0, kappa = 0) {
  samp <- sample_trial_covariates(pool_df, n = 2 * n_per_arm, targets = targets)
  arm1 <- samp[seq_len(n_per_arm), , drop = FALSE]
  arm2 <- samp[(n_per_arm + 1):(2 * n_per_arm), , drop = FALSE]
  dat <- dplyr::bind_rows(
    dplyr::mutate(arm1, Arm = "A1", Trt = trt1),
    dplyr::mutate(arm2, Arm = "A2", Trt = trt2)
  )
  lp <- alpha0 + kappa + tau[dat$Trt] +
    beta_pm["male"] * dat$male +
    beta_pm["smoke"] * dat$smoke +
    vapply(seq_len(nrow(dat)), function(i) {
      gam <- em_list[[dat$Trt[i]]]
      gam["age65"] * dat$age65[i] + gam["htn"] * dat$htn[i]
    }, numeric(1))
  dat$y <- rbinom(nrow(dat), 1, inv_probit(lp))
  dplyr::mutate(dat, Study = trial_id, Edge = edge, Trt1 = trt1, Trt2 = trt2)
}

make_agd9_for_trial <- function(ipd_trial) {
  trt1 <- unique(ipd_trial$Trt1)
  trt2 <- unique(ipd_trial$Trt2)
  stopifnot(length(trt1) == 1, length(trt2) == 1)
  trt1 <- trt1[1]
  trt2 <- trt2[1]

  arm_counts <- function(df) {
    a1 <- df %>% dplyr::filter(Trt == trt1)
    a2 <- df %>% dplyr::filter(Trt == trt2)
    if (!nrow(a1) || !nrow(a2)) return(NULL)
    list(r1 = sum(a1$y), n1 = nrow(a1), r2 = sum(a2$y), n2 = nrow(a2))
  }

  make_row <- function(df, type, group_var = "overall", group_level = NA_real_) {
    cnt <- arm_counts(df)
    if (is.null(cnt) || min(cnt$n1, cnt$n2) < 8) return(NULL)
    te <- te_probit_from_counts(cnt$r1, cnt$n1, cnt$r2, cnt$n2)
    overall_means <- colMeans(df[, ALL_VARS, drop = FALSE])
    if (group_var != "overall") {
      hidden <- setdiff(ALL_VARS, group_var)
      overall_means[hidden] <- NA_real_
      overall_means[group_var] <- group_level
    }
    tibble::tibble(
      Study = unique(df$Study)[1],
      Edge = unique(df$Edge)[1],
      Trt1 = trt1,
      Trt2 = trt2,
      type = type,
      group_var = group_var,
      group_level = group_level,
      TE = te$te,
      se = te$se,
      n1 = cnt$n1,
      n2 = cnt$n2,
      age65 = overall_means["age65"],
      htn = overall_means["htn"],
      male = overall_means["male"],
      smoke = overall_means["smoke"]
    )
  }

  out <- list(make_row(ipd_trial, type = "overall"))
  for (v in ALL_VARS) {
    for (lv in 0:1) {
      out[[length(out) + 1]] <- make_row(
        ipd_trial %>% dplyr::filter(.data[[v]] == lv),
        type = "subgroup",
        group_var = v,
        group_level = lv
      )
    }
  }
  dplyr::bind_rows(out)
}

match_external_moments <- function(external_df, targets, n_match = 300, expand_factor = 1L) {
  pool <- external_df[, ALL_VARS, drop = FALSE]
  if (expand_factor > 1L) {
    pool <- pool[rep(seq_len(nrow(pool)), each = expand_factor), , drop = FALSE]
  }
  X <- as.matrix(pool)
  d <- rowSums((sweep(X, 2, as.numeric(targets[ALL_VARS]), "-"))^2)
  ord <- order(d)
  take <- ord[seq_len(min(n_match, length(ord)))]
  matched <- pool[take, , drop = FALSE]
  mu <- colMeans(matched)
  Sigma <- stats::cov(matched)
  Sigma <- make_psd(Sigma, eps = 1e-8)
  rownames(Sigma) <- colnames(Sigma) <- ALL_VARS
  list(matched = matched, mu = mu, Sigma = Sigma, achieved = colMeans(matched))
}

blup_impute_agd4 <- function(agd4, mu, Sigma, random = FALSE, mean_scaled = TRUE) {
  mu <- as.numeric(mu[ALL_VARS])
  names(mu) <- ALL_VARS
  S <- make_psd(Sigma[ALL_VARS, ALL_VARS, drop = FALSE], eps = 1e-8)

  row_imp <- function(z) {
    x <- vapply(ALL_VARS, function(v) suppressWarnings(as.numeric(z[[v]])), numeric(1))
    names(x) <- ALL_VARS
    obs <- which(is.finite(x))
    mis <- which(!is.finite(x))
    n_eff <- suppressWarnings(as.numeric(z[["n1"]])) + suppressWarnings(as.numeric(z[["n2"]]))
    if (!is.finite(n_eff) || n_eff <= 0) n_eff <- 100

    if (!length(mis)) {
      return(list(x = clip01(x), missing = character(0), cond = matrix(numeric(0), 0, 0)))
    }

    if (!length(obs)) {
      Cond <- S[mis, mis, drop = FALSE]
      Cond_use <- if (random && mean_scaled) Cond / n_eff else Cond
      xm <- if (random) {
        tryCatch(as.numeric(MASS::mvrnorm(1, mu[mis], make_psd(Cond_use, eps = 1e-10))), error = function(e) mu[mis])
      } else {
        mu[mis]
      }
      x[mis] <- xm
      rownames(Cond) <- colnames(Cond) <- ALL_VARS[mis]
      return(list(x = clip01(x), missing = ALL_VARS[mis], cond = regularize_psd_matrix(Cond, eps = 1e-12)))
    }

    mu_o <- mu[obs]
    mu_m <- mu[mis]
    S_oo <- make_psd(S[obs, obs, drop = FALSE], eps = 1e-8)
    S_mo <- S[mis, obs, drop = FALSE]
    S_mm <- S[mis, mis, drop = FALSE]
    S_om <- t(S_mo)
    xhat_m <- as.numeric(mu_m + S_mo %*% safe_solve(S_oo, x[obs] - mu_o))
    Cond <- tryCatch(S_mm - S_mo %*% safe_solve(S_oo, S_om), error = function(e) diag(length(mis)) * 1e-10)
    Cond <- regularize_psd_matrix(Cond, eps = 1e-12)
    rownames(Cond) <- colnames(Cond) <- ALL_VARS[mis]
    if (random) {
      Cond_use <- if (mean_scaled) Cond / n_eff else Cond
      eps <- tryCatch(MASS::mvrnorm(1, rep(0, length(mis)), make_psd(Cond_use, eps = 1e-10)), error = function(e) rep(0, length(mis)))
      x[mis] <- xhat_m + eps
    } else {
      x[mis] <- xhat_m
    }
    list(x = clip01(x), missing = ALL_VARS[mis], cond = Cond)
  }

  rows <- lapply(seq_len(nrow(agd4)), function(i) row_imp(agd4[i, , drop = FALSE]))
  Ximp <- t(vapply(rows, function(r) r$x, numeric(length(ALL_VARS))))
  colnames(Ximp) <- ALL_VARS
  agd4[, ALL_VARS] <- Ximp
  agd4$.imp_missing <- I(lapply(rows, `[[`, "missing"))
  agd4$.imp_cond <- I(lapply(rows, `[[`, "cond"))
  agd4
}

wls_fit_predict_edge_vimp <- function(df_edge, vars_keep, targets_tbl) {
  dat <- df_edge %>%
    dplyr::mutate(dplyr::across(c(TE, se, dplyr::all_of(vars_keep)), ~ suppressWarnings(as.numeric(.)))) %>%
    dplyr::filter(dplyr::if_all(c(TE, se, dplyr::all_of(vars_keep)), is.finite), se > 0)
  if (!".imp_missing" %in% names(dat)) dat$.imp_missing <- I(replicate(nrow(dat), character(0), simplify = FALSE))
  if (!".imp_cond" %in% names(dat)) dat$.imp_cond <- I(replicate(nrow(dat), matrix(numeric(0), 0, 0), simplify = FALSE))

  if (length(vars_keep)) {
    keep_var <- vapply(vars_keep, function(v) {
      vx <- dat[[v]]
      length(unique(vx)) >= 2 && stats::var(vx, na.rm = TRUE) > 1e-12
    }, logical(1))
    vars_keep <- vars_keep[keep_var]
  }
  if (nrow(dat) < (1 + length(vars_keep))) {
    return(list(preds = tibble::tibble(), regdat = dat, coef_table = tibble::tibble()))
  }

  w_raw <- 1 / (dat$se^2)
  w <- pmin(w_raw, as.numeric(stats::quantile(w_raw, 0.99, na.rm = TRUE)))
  dat$w <- w
  rhs <- if (length(vars_keep)) paste(vars_keep, collapse = " + ") else "1"
  fml <- as.formula(paste0("TE ~ ", rhs))
  fit <- try(stats::lm(fml, data = dat, weights = w), silent = TRUE)

  if (inherits(fit, "try-error") || any(!is.finite(stats::coef(fit)))) {
    X <- stats::model.matrix(fml, dat)
    y <- dat$TE
    sw <- sqrt(w)
    Xw <- X * sw
    yw <- y * sw
    beta <- try(stats::qr.coef(stats::qr(Xw, tol = 1e-10), yw), silent = TRUE)
    if (inherits(beta, "try-error") || any(!is.finite(beta))) beta <- as.numeric(MASS::ginv(t(Xw) %*% Xw) %*% t(Xw) %*% yw)
    coefs <- stats::setNames(as.numeric(beta), colnames(X))
    yhat <- as.numeric(X %*% coefs)
    e <- y - yhat
    sigma2 <- sum((e^2) * w) / max(1L, nrow(X) - stats::qr(Xw, tol = 1e-10)$rank)
    V <- sigma2 * MASS::ginv(t(Xw) %*% Xw)
    rownames(V) <- colnames(V) <- names(coefs)
  } else {
    coefs <- stats::coef(fit)
    V <- try(stats::vcov(fit), silent = TRUE)
    if (inherits(V, "try-error") || is.null(dim(V))) {
      X <- stats::model.matrix(fml, dat)
      sigma2 <- sum(stats::residuals(fit)^2 * w) / max(1L, nrow(X) - fit$rank)
      V <- sigma2 * MASS::ginv(t(X * sqrt(w)) %*% (X * sqrt(w)))
      rownames(V) <- colnames(V) <- names(coefs)
    }
  }

  X <- stats::model.matrix(fml, dat)
  X <- X[, names(coefs), drop = FALSE]
  y <- dat$TE
  resid <- as.numeric(y - X %*% as.numeric(coefs))
  A <- t(X * sqrt(w)) %*% (X * sqrt(w))
  A_inv <- safe_solve(A)
  rownames(A_inv) <- colnames(A_inv) <- names(coefs)

  p <- length(coefs)
  V_imp_raw <- matrix(0, nrow = p, ncol = p, dimnames = list(names(coefs), names(coefs)))
  vars_used <- character(0)
  for (rr in seq_len(nrow(dat))) {
    mis_vars <- intersect(dat$.imp_missing[[rr]], vars_keep)
    mis_terms <- intersect(mis_vars, names(coefs))
    if (!length(mis_terms)) next
    C_all <- dat$.imp_cond[[rr]]
    if (is.null(C_all) || !length(C_all)) next
    C_r <- C_all[mis_terms, mis_terms, drop = FALSE]
    if (!all(is.finite(C_r))) next
    S_r <- matrix(0, nrow = p, ncol = length(mis_terms), dimnames = list(names(coefs), mis_terms))
    for (vv in mis_terms) S_r[vv, vv] <- 1
    beta_M <- matrix(as.numeric(coefs[mis_terms]), ncol = 1)
    x_r <- matrix(as.numeric(X[rr, names(coefs), drop = TRUE]), ncol = 1, dimnames = list(names(coefs), NULL))
    mid <- resid[rr] * S_r - x_r %*% t(beta_M)
    G_r <- A_inv %*% (w[rr] * mid)
    V_imp_raw <- V_imp_raw + G_r %*% C_r %*% t(G_r)
    vars_used <- union(vars_used, mis_terms)
  }
  k_imp <- max(length(vars_used), 1L)
  lambda <- 1 / k_imp
  V_imp <- lambda * regularize_psd_matrix(V_imp_raw, eps = 0)
  V_reg <- regularize_psd_matrix(as.matrix(V), eps = 0)
  V_total <- V_reg + V_imp

  coef_table <- tibble::tibble(
    term = names(coefs),
    estimate = as.numeric(coefs),
    std_error = sqrt(pmax(0, diag(V_total))),
    std_error_reg = sqrt(pmax(0, diag(V_reg))),
    std_error_imp = sqrt(pmax(0, diag(V_imp))),
    imp_var_lambda = lambda,
    imp_var_k = k_imp
  )

  preds <- lapply(seq_len(nrow(targets_tbl)), function(i) {
    tg <- targets_tbl[i, ]
    xv <- stats::setNames(numeric(length(names(coefs))), names(coefs))
    xv["(Intercept)"] <- 1
    for (v in setdiff(names(coefs), "(Intercept)")) xv[v] <- suppressWarnings(as.numeric(tg[[v]]))
    xb <- sum(coefs[names(xv)] * xv)
    var_reg <- as.numeric(t(xv) %*% V_reg[names(xv), names(xv), drop = FALSE] %*% xv)
    var_imp <- as.numeric(t(xv) %*% V_imp[names(xv), names(xv), drop = FALSE] %*% xv)
    var_total <- as.numeric(t(xv) %*% V_total[names(xv), names(xv), drop = FALSE] %*% xv)
    tibble::tibble(
      target_id = as.integer(tg$target_id),
      mean = xb,
      se = sqrt(pmax(var_total, 0)),
      se_reg = sqrt(pmax(var_reg, 0)),
      se_imp = sqrt(pmax(var_imp, 0)),
      lwr = xb - 1.96 * sqrt(pmax(var_total, 0)),
      upr = xb + 1.96 * sqrt(pmax(var_total, 0))
    )
  }) %>% dplyr::bind_rows()
  list(preds = preds, regdat = dat, coef_table = coef_table)
}

nmi_M2 <- function(X) {
  X <- as.matrix(X)
  m <- ncol(X)
  cross <- if (m >= 2) {
    cmb <- combn(seq_len(m), 2)
    do.call(cbind, lapply(seq_len(ncol(cmb)), function(j) 2 * X[, cmb[1, j]] * X[, cmb[2, j]]))
  } else {
    matrix(nrow = nrow(X), ncol = 0)
  }
  cbind(1, X^2, 2 * X, cross)
}

nmi_u <- function(x_vect) {
  x_vect <- as.numeric(x_vect)
  m <- length(x_vect)
  cross <- if (m >= 2) {
    cmb <- combn(seq_len(m), 2)
    vapply(seq_len(ncol(cmb)), function(j) 2 * x_vect[cmb[1, j]] * x_vect[cmb[2, j]], numeric(1))
  } else {
    numeric(0)
  }
  c(1, x_vect^2, 2 * x_vect, cross)
}

nmi_interpolate_edge <- function(df_edge, vars_keep, targets_tbl) {
  dat <- df_edge %>%
    dplyr::mutate(dplyr::across(c(TE, se, dplyr::all_of(vars_keep)), ~ suppressWarnings(as.numeric(.)))) %>%
    dplyr::filter(dplyr::if_all(c(TE, se, dplyr::all_of(vars_keep)), is.finite), se > 0)
  if (nrow(dat) < (1 + length(vars_keep))) {
    return(list(preds = tibble::tibble(), regdat = dat, coef_table = tibble::tibble()))
  }
  X <- as.matrix(dat[, vars_keep, drop = FALSE])
  y <- as.numeric(dat$TE)
  X_design <- cbind("(Intercept)" = 1, X)
  beta_hat <- tryCatch(stats::lm.fit(x = X_design, y = y)$coefficients, error = function(e) as.numeric(MASS::ginv(X_design) %*% y))
  beta_hat[!is.finite(beta_hat)] <- 0
  names(beta_hat) <- colnames(X_design)
  M2 <- nmi_M2(X)
  sigma_hat <- as.numeric(t(M2) %*% safe_solve(M2 %*% t(M2), dat$se^2))
  preds <- lapply(seq_len(nrow(targets_tbl)), function(i) {
    tg <- targets_tbl[i, ]
    x_vect <- as.numeric(tg[, vars_keep, drop = TRUE])
    xb <- sum(beta_hat * c(1, x_vect))
    var_target <- as.numeric(t(sigma_hat) %*% nmi_u(x_vect))
    se_target <- sqrt(pmax(var_target, 0))
    tibble::tibble(
      target_id = as.integer(tg$target_id),
      mean = xb,
      se = se_target,
      lwr = xb - 1.96 * se_target,
      upr = xb + 1.96 * se_target
    )
  }) %>% dplyr::bind_rows()
  list(preds = preds, regdat = dat, coef_table = tibble::tibble(term = names(beta_hat), estimate = beta_hat))
}

nmi_impute_from_trial_anchor <- function(agd, anchor_ipd) {
  rho <- stats::cor(anchor_ipd[, ALL_VARS, drop = FALSE], use = "pairwise.complete.obs")
  rho <- make_psd(rho, eps = 1e-8)
  out <- agd %>%
    dplyr::group_split(Study, .keep = TRUE) %>%
    lapply(function(df_study) {
      overall <- df_study %>% dplyr::filter(type == "overall")
      if (!nrow(overall)) overall <- df_study[1, , drop = FALSE]
      mu <- vapply(ALL_VARS, function(v) suppressWarnings(as.numeric(overall[[v]][1])), numeric(1))
      mu <- clip01(mu)
      n_eff <- suppressWarnings(as.numeric(overall$n1[1])) + suppressWarnings(as.numeric(overall$n2[1]))
      if (!is.finite(n_eff) || n_eff <= 0) n_eff <- 100
      sd_bar <- sqrt(pmax(mu * (1 - mu) / n_eff, 1e-10))
      Sigma <- diag(sd_bar, nrow = length(ALL_VARS)) %*% rho %*% diag(sd_bar, nrow = length(ALL_VARS))
      rownames(Sigma) <- colnames(Sigma) <- ALL_VARS
      blup_impute_agd4(df_study, mu = mu, Sigma = Sigma, random = FALSE)
    }) %>%
    dplyr::bind_rows()
  out
}

edge_trial_predictions <- function(agd_imp, targets_tbl, method, use_nmi = FALSE) {
  by_edge_trial <- split(agd_imp, interaction(agd_imp$Edge, agd_imp$Study, drop = TRUE))
  rows <- lapply(by_edge_trial, function(df_es) {
    fit <- if (use_nmi) nmi_interpolate_edge(df_es, ALL_VARS, targets_tbl) else wls_fit_predict_edge_vimp(df_es, ALL_VARS, targets_tbl)
    if (!nrow(fit$preds)) return(NULL)
    fit$preds %>%
      dplyr::mutate(
        Study = unique(df_es$Study),
        Edge = unique(df_es$Edge),
        Trt1 = unique(df_es$Trt1),
        Trt2 = unique(df_es$Trt2),
        .before = 1
      ) %>%
      dplyr::transmute(target_id, Study, Edge, Trt1, Trt2, TE = mean, seTE = se)
  })
  dplyr::bind_rows(rows)
}

run_fullboot_generic <- function(agd_use, match_list, external_df = NULL, targets_tbl, B = 5, rematch = FALSE, n_match = 300) {
  draws <- lapply(seq_len(B), function(b) {
    agd_b_rows <- lapply(names(match_list), function(trial_id) {
      df_tr <- agd_use %>% dplyr::filter(Study == trial_id)
      match_obj <- match_list[[trial_id]]
      if (rematch) {
        ext_b <- external_df[sample.int(nrow(external_df), nrow(external_df), replace = TRUE), , drop = FALSE]
        match_obj <- match_external_moments(ext_b, targets = match_obj$targets, n_match = n_match)
      } else {
        mat_b <- match_obj$matched[sample.int(nrow(match_obj$matched), nrow(match_obj$matched), replace = TRUE), , drop = FALSE]
        match_obj <- list(
          matched = mat_b,
          mu = colMeans(mat_b),
          Sigma = make_psd(stats::cov(mat_b), eps = 1e-8),
          targets = match_obj$targets
        )
      }
      blup_impute_agd4(df_tr, mu = match_obj$mu, Sigma = match_obj$Sigma, random = TRUE, mean_scaled = TRUE)
    })
    agd_b <- dplyr::bind_rows(agd_b_rows)
    preds_b <- edge_trial_predictions(agd_b, targets_tbl, method = "boot", use_nmi = FALSE)
    if (!nrow(preds_b)) return(NULL)
    run_fe_nma_by_target(preds_b, method = "boot")
  })
  draws <- draws[!vapply(draws, is.null, logical(1))]
  if (!length(draws)) return(tibble::tibble())
  draw_df <- dplyr::bind_rows(lapply(seq_along(draws), function(i) dplyr::mutate(draws[[i]], draw = i))) %>%
    dplyr::rename(boot_est = mean, boot_se = se)
  draw_df %>%
    dplyr::group_by(target_id) %>%
    dplyr::summarise(
      mean = mean(boot_est, na.rm = TRUE),
      W = mean(boot_se^2, na.rm = TRUE),
      Bvar = if (dplyr::n() >= 2L) stats::var(boot_est, na.rm = TRUE) else 0,
      n_boot_ok = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Tvar = W + (1 + 1 / pmax(1, n_boot_ok)) * Bvar,
      se = sqrt(pmax(Tvar, 0)),
      lwr = mean - 1.96 * se,
      upr = mean + 1.96 * se
    )
}

truth_bc <- function(targets_tbl, tau, em_list) {
  targets_tbl %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      BC_true = (tau["B"] - tau["C"]) +
        (em_list$B["age65"] - em_list$C["age65"]) * age65 +
        (em_list$B["htn"] - em_list$C["htn"]) * htn
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(target_id, BC_true)
}
