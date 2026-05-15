suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(purrr)
  library(MASS)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

cmd <- commandArgs(FALSE)
file_arg <- grep("^--file=", cmd, value = TRUE)
script_path <- if (length(file_arg)) {
  normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)
} else {
  normalizePath(sys.frames()[[1]]$ofile %||% file.path(getwd(), "run_demo_study1.R"), winslash = "/", mustWork = FALSE)
}
repo_root <- dirname(script_path)
if (!file.exists(file.path(repo_root, "R", "core_methods.R"))) {
  repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
options(reviewer_demo_root = repo_root)

source(file.path(repo_root, "R", "core_methods.R"))

data_files <- c(
  file.path(repo_root, "data", "demo_external_db1.csv"),
  file.path(repo_root, "data", "demo_external_db2.csv")
)
if (!all(file.exists(data_files))) source(file.path(repo_root, "data", "generate_demo_data.R"))

out_dir <- file.path(repo_root, "outputs_demo")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

db_map <- list(
  DB1 = readr::read_csv(data_files[1], show_col_types = FALSE),
  DB2 = readr::read_csv(data_files[2], show_col_types = FALSE)
)

trial_pool <- simulate_binary_database(
  n = 1600,
  probs = c(age65 = 0.52, htn = 0.48, male = 0.50, smoke = 0.30),
  cor_mat = matrix(
    c(
      1.00, 0.30, 0.08, -0.06,
      0.30, 1.00, 0.04,  0.02,
      0.08, 0.04, 1.00,  0.12,
     -0.06, 0.02, 0.12,  1.00
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(ALL_VARS, ALL_VARS)
  ),
  seed = 5001
)

targets_tbl <- tibble::tibble(
  target_id = 1L,
  age65 = 0.50,
  htn = 0.50,
  male = 0.50,
  smoke = 0.50
)

beta_pm <- c(male = 0.26, smoke = 0.30)
alpha0 <- qnorm(0.10) - 0.5 * sum(beta_pm)
tau <- c(A = 0, B = -0.18, C = -0.34)
em_list <- build_em("shared")
truth_tab <- truth_bc(targets_tbl, tau = tau, em_list = em_list)

trial_specs <- tibble::tribble(
  ~Study, ~Edge, ~Trt1, ~Trt2, ~n_per_arm, ~kappa,
  "AB-1", "AB", "A",   "B",   120,        0.010,
  "AB-2", "AB", "A",   "B",   120,       -0.005,
  "AC-1", "AC", "A",   "C",   100,        0.005,
  "AC-2", "AC", "A",   "C",   100,       -0.010
)

REPS <- 3L
B_BOOT <- 5L
all_rows <- list()

for (rep_idx in seq_len(REPS)) {
  set.seed(7000 + rep_idx)
  ipd_trials <- lapply(seq_len(nrow(trial_specs)), function(i) {
    sp <- trial_specs[i, ]
    targets_trial <- c(
      age65 = 0.50,
      htn = 0.45 + 0.1 * runif(1),
      male = 0.45 + 0.1 * runif(1),
      smoke = 0.25 + 0.1 * runif(1)
    )
    generate_trial_ipd(
      trial_id = sp$Study,
      edge = sp$Edge,
      trt1 = sp$Trt1,
      trt2 = sp$Trt2,
      n_per_arm = sp$n_per_arm,
      pool_df = trial_pool,
      targets = targets_trial,
      tau = tau,
      em_list = em_list,
      beta_pm = beta_pm,
      alpha0 = alpha0,
      kappa = sp$kappa
    )
  })
  ipd_all <- dplyr::bind_rows(ipd_trials)
  agd_all <- ipd_all %>%
    dplyr::group_split(Study, .keep = TRUE) %>%
    lapply(make_agd9_for_trial) %>%
    dplyr::bind_rows()

  agd_nmi <- nmi_impute_from_trial_anchor(agd_all, anchor_ipd = ipd_all %>% dplyr::filter(Study == "AB-1"))
  pred_nmi <- edge_trial_predictions(agd_nmi, targets_tbl, method = "NMI", use_nmi = TRUE)
  bc_nmi <- run_fe_nma_by_target(pred_nmi, method = "NMI", truth_tab = truth_tab)

  for (db_name in names(db_map)) {
    external_df <- db_map[[db_name]]
    match_list <- lapply(split(agd_all, agd_all$Study), function(df_study) {
      overall <- df_study %>% dplyr::filter(type == "overall")
      targets_trial <- c(age65 = overall$age65[1], htn = overall$htn[1], male = overall$male[1], smoke = overall$smoke[1])
      obj <- match_external_moments(external_df, targets = targets_trial, n_match = 250)
      obj$targets <- targets_trial
      obj
    })

    agd_eacc <- dplyr::bind_rows(lapply(names(match_list), function(study_id) {
      blup_impute_agd4(
        agd_all %>% dplyr::filter(Study == study_id),
        mu = match_list[[study_id]]$mu,
        Sigma = match_list[[study_id]]$Sigma,
        random = FALSE
      )
    }))
    pred_eacc <- edge_trial_predictions(agd_eacc, targets_tbl, method = "EACC", use_nmi = FALSE)
    bc_eacc <- run_fe_nma_by_target(pred_eacc, method = "EACC", truth_tab = truth_tab)

    bc_full <- run_fullboot_generic(agd_all, match_list, targets_tbl = targets_tbl, B = B_BOOT, rematch = FALSE) %>%
      dplyr::mutate(method = "Fullboot-EACC") %>%
      dplyr::left_join(truth_tab, by = "target_id") %>%
      dplyr::mutate(bias = mean - BC_true, covered = lwr <= BC_true & BC_true <= upr)

    bc_rematch <- run_fullboot_generic(agd_all, match_list, external_df = external_df, targets_tbl = targets_tbl, B = B_BOOT, rematch = TRUE) %>%
      dplyr::mutate(method = "Fullboot-EACC-Rematch") %>%
      dplyr::left_join(truth_tab, by = "target_id") %>%
      dplyr::mutate(bias = mean - BC_true, covered = lwr <= BC_true & BC_true <= upr)

    all_rows[[length(all_rows) + 1]] <- dplyr::bind_rows(
      dplyr::mutate(bc_nmi, external_db = db_name, rep = rep_idx, .before = 1),
      dplyr::mutate(bc_eacc, external_db = db_name, rep = rep_idx, .before = 1),
      dplyr::mutate(bc_full, external_db = db_name, rep = rep_idx, .before = 1),
      dplyr::mutate(bc_rematch, external_db = db_name, rep = rep_idx, .before = 1)
    )
  }
}

all_results <- dplyr::bind_rows(all_rows)
summary_results <- summarise_performance(all_results)

readr::write_csv(all_results, file.path(out_dir, "study1_all_reps.csv"))
readr::write_csv(summary_results, file.path(out_dir, "study1_summary.csv"))
message("Study 1 demo complete. Outputs written to: ", out_dir)
