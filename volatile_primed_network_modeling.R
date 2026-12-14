# LASSO 2 December 2026 for Naive and Primed plants

# ==============================================================================
# CRASH-PROOF, NATURE-STANDARD MULTI-OMICS PIECEWISE SEM PIPELINE
# Pure-R NMF + Stability-Selected Post-LASSO OLS (Zero OpenMP/Thread Conflicts)
# ==============================================================================
library(readxl)
library(dplyr)
library(glmnet)
library(mixOmics)

set.seed(42)

plant_traits_raw <- as.data.frame(read_xlsx("plant_traits.xlsx"))
asv_raw          <- as.data.frame(read_xlsx("microbiome_asv.xlsx"))
trans_raw        <- as.data.frame(read_xlsx("transcriptome.xlsx"))
meta_data        <- as.data.frame(read_xlsx("meta_data.xlsx"))

clean_headers <- function(df) {
  colnames(df) <- tolower(trimws(colnames(df)))
  colnames(df)[colnames(df) == "riit_sh"] <- "rii_sh"
  for (col in intersect(c("pot_id", "plant_type"), colnames(df))) {
    df[[col]] <- tolower(trimws(as.character(df[[col]])))
    df[[col]] <- gsub("^naive$", "naïve", df[[col]])
  }
  return(df)
}

plant_traits_raw <- clean_headers(plant_traits_raw)
asv_raw          <- clean_headers(asv_raw)
trans_raw        <- clean_headers(trans_raw)
meta_data        <- clean_headers(meta_data)

unique_pots <- unique(meta_data$pot_id)

brunet_nmf_rank1 <- function(V, nrun = 10, max_iter = 500, tol = 1e-6, seed = 42) {
  set.seed(seed)
  n <- nrow(V)
  p <- ncol(V)
  best_err <- Inf
  best_W <- NULL
  best_H <- NULL
  eps <- 1e-9
  
  for (r in seq_len(nrun)) {
    W <- matrix(runif(n, 0.1, 1.0), nrow = n, ncol = 1)
    H <- matrix(runif(p, 0.1, 1.0), nrow = 1, ncol = p)
    prev_err <- Inf
    
    for (iter in seq_len(max_iter)) {
      WH <- pmax(W %*% H, eps)
      H <- H * (t(W) %*% (V / WH)) / pmax(sum(W), eps)
      WH <- pmax(W %*% H, eps)
      W <- W * ((V / WH) %*% t(H)) / pmax(sum(H), eps)
      
      if (iter %% 25 == 0) {
        err <- sum(V * log(pmax(V, eps) / pmax(W %*% H, eps)) - V + (W %*% H))
        if (abs(prev_err - err) < tol) break
        prev_err <- err
      }
    }
    final_err <- sum(V * log(pmax(V, eps) / pmax(W %*% H, eps)) - V + (W %*% H))
    if (final_err < best_err) {
      best_err <- final_err
      best_W <- W
      best_H <- H
    }
  }
  list(W = as.numeric(best_W[, 1]), H = as.numeric(best_H[1, ]))
}

process_microbiome <- function(target_filter, seed = 42) {
  set.seed(seed)
  sub_asv  <- asv_raw %>% dplyr::filter(plant_type == target_filter)
  pot_keys <- sub_asv$pot_id
  asv_only <- sub_asv[, !colnames(sub_asv) %in% c("pot_id", "plant_type"), drop = FALSE]
  
  asv_mat <- matrix(suppressWarnings(as.numeric(data.matrix(asv_only))),
                    nrow = nrow(asv_only), ncol = ncol(asv_only))
  asv_mat[is.na(asv_mat) | !is.finite(asv_mat)] <- 0
  colnames(asv_mat) <- colnames(asv_only)
  
  asv_tidy <- data.frame(pot_id = pot_keys, asv_mat, check.names = FALSE) %>%
    dplyr::group_by(pot_id) %>%
    dplyr::summarise(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
    as.data.frame()
  
  rownames(asv_tidy) <- asv_tidy$pot_id
  valid_pots <- intersect(unique_pots, asv_tidy$pot_id)
  asv_tidy   <- asv_tidy[valid_pots, , drop = FALSE]
  
  mat <- data.matrix(asv_tidy[, colnames(asv_tidy) != "pot_id", drop = FALSE])
  mat[is.na(mat) | !is.finite(mat)] <- 0
  
  cleaned <- mat[, apply(mat, 2, var) > 0, drop = FALSE]
  clr_mat <- log(cleaned + 1) - rowMeans(log(cleaned + 1))
  
  spca_fit <- mixOmics::spca(clr_mat, ncomp = 1, keepX = 15)
  loadings <- spca_fit$loadings$X[, 1]
  top_asvs <- sort(loadings[loadings != 0], decreasing = TRUE)
  
  list(
    df = data.frame(pot_id = rownames(asv_tidy), microbiome_lf1 = as.numeric(spca_fit$variates$X[, 1])),
    top_asvs = data.frame(ASV = names(top_asvs), Loading = as.numeric(top_asvs))
  )
}

process_transcriptome <- function(target_filter, seed = 42) {
  sub_trans  <- trans_raw %>% dplyr::filter(plant_type == target_filter)
  pot_keys   <- sub_trans$pot_id
  trans_only <- sub_trans[, !colnames(sub_trans) %in% c("pot_id", "plant_type"), drop = FALSE]
  
  trans_mat <- matrix(suppressWarnings(as.numeric(data.matrix(trans_only))),
                      nrow = nrow(trans_only), ncol = ncol(trans_only))
  trans_mat[is.na(trans_mat) | !is.finite(trans_mat)] <- 0
  colnames(trans_mat) <- colnames(trans_only)
  
  trans_tidy <- data.frame(pot_id = pot_keys, trans_mat, check.names = FALSE) %>%
    dplyr::group_by(pot_id) %>%
    dplyr::summarise(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
    as.data.frame()
  
  rownames(trans_tidy) <- trans_tidy$pot_id
  valid_pots <- intersect(unique_pots, trans_tidy$pot_id)
  trans_tidy <- trans_tidy[valid_pots, , drop = FALSE]
  
  mat <- data.matrix(trans_tidy[, colnames(trans_tidy) != "pot_id", drop = FALSE])
  mat[is.na(mat) | !is.finite(mat)] <- 0
  mat <- mat[, apply(mat, 2, var) > 0, drop = FALSE]
  mat[mat <= 0] <- 1e-5
  
  nmf_res <- brunet_nmf_rank1(mat, nrun = 10, seed = seed)
  names(nmf_res$H) <- colnames(mat)
  top_tx <- sort(nmf_res$H, decreasing = TRUE)[1:min(20, length(nmf_res$H))]
  
  list(
    df = data.frame(pot_id = rownames(trans_tidy), transcript_lf1 = nmf_res$W),
    top_transcripts = data.frame(Transcript = names(top_tx), Weight = as.numeric(top_tx))
  )
}

naive_micro  <- process_microbiome("naïve")
primed_micro <- process_microbiome("primed")
naive_trans  <- process_transcriptome("naïve")
primed_trans <- process_transcriptome("primed")

build_master_framework <- function(target_filter, micro_df, trans_df) {
  traits_clean <- plant_traits_raw %>%
    dplyr::filter(plant_type == target_filter) %>%
    dplyr::group_by(pot_id, plant_type) %>%
    dplyr::summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
  
  meta_clean <- meta_data %>%
    dplyr::filter(plant_type == target_filter) %>%
    dplyr::group_by(pot_id, plant_type) %>%
    dplyr::summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
  
  master <- meta_clean %>%
    dplyr::left_join(traits_clean, by = c("pot_id", "plant_type")) %>%
    dplyr::left_join(micro_df, by = "pot_id") %>%
    dplyr::left_join(trans_df, by = "pot_id")
  
  if ("vp_diversity" %in% colnames(master)) {
    master$vp_diversity_squared <- master$vp_diversity^2
  }
  return(master)
}

master_naive  <- build_master_framework("naïve",  naive_micro$df,  naive_trans$df)
master_primed <- build_master_framework("primed", primed_micro$df, primed_trans$df)

discover_stable_paths <- function(response, candidate_predictors, data_frame,
                                  n_boot = 100, stability_threshold = 0.70, seed = 42) {
  set.seed(seed)
  response <- tolower(trimws(response))
  candidate_predictors <- intersect(tolower(trimws(candidate_predictors)), colnames(data_frame))
  candidate_predictors <- candidate_predictors[candidate_predictors != response]
  
  if (!response %in% colnames(data_frame) || length(candidate_predictors) == 0) return(NULL)
  
  vars_needed <- c(response, candidate_predictors)
  df_clean <- data_frame[complete.cases(data_frame[, vars_needed, drop = FALSE]), vars_needed, drop = FALSE]
  n_obs <- nrow(df_clean)
  if (n_obs < 15) return(NULL)
  
  df_std <- as.data.frame(scale(df_clean))
  if ("vp_diversity" %in% colnames(df_std) && "vp_diversity_squared" %in% colnames(df_std)) {
    df_std$vp_diversity_squared <- df_std$vp_diversity^2
  }
  
  Y <- df_std[[response]]
  X <- as.matrix(df_std[, candidate_predictors, drop = FALSE])
  
  selection_counts <- setNames(rep(0, ncol(X)), colnames(X))
  
  for (b in seq_len(n_boot)) {
    boot_idx <- sample(seq_len(n_obs), size = n_obs, replace = TRUE)
    X_b <- X[boot_idx, , drop = FALSE]
    Y_b <- Y[boot_idx]
    
    if (sd(Y_b) == 0 || any(apply(X_b, 2, sd) == 0)) next
    
    cv_b <- tryCatch(
      cv.glmnet(X_b, Y_b, alpha = 1, standardize = FALSE, nfolds = 10),
      error = function(e) NULL
    )
    if (!is.null(cv_b)) {
      coefs_b <- as.matrix(coef(cv_b, s = "lambda.min"))
      selected_b <- intersect(rownames(coefs_b)[coefs_b[, 1] != 0], colnames(X))
      selection_counts[selected_b] <- selection_counts[selected_b] + 1
    }
  }
  
  selection_prob <- selection_counts / n_boot
  surviving_predictors <- names(selection_prob)[selection_prob >= stability_threshold]
  if (length(surviving_predictors) == 0) return(NULL)
  
  formula_string <- paste(response, "~", paste(surviving_predictors, collapse = " + "))
  ols_fit        <- lm(as.formula(formula_string), data = df_std)
  ols_summary    <- summary(ols_fit)$coefficients
  adj_r2         <- summary(ols_fit)$adj.r.squared
  
  if (nrow(ols_summary) > 1) {
    preds <- rownames(ols_summary)[-1]
    df_res <- data.frame(
      Downstream_Response   = response,
      Upstream_Predictor    = preds,
      Standardized_Beta     = round(as.numeric(ols_summary[-1, 1]), 4),
      Standard_Error        = round(as.numeric(ols_summary[-1, 2]), 4),
      T_Statistic           = round(as.numeric(ols_summary[-1, 3]), 4),
      P_Value               = signif(as.numeric(ols_summary[-1, 4]), 4),
      Bootstrap_Stability   = round(as.numeric(selection_prob[preds]), 3),
      Model_Adj_R2          = round(adj_r2, 4),
      Sample_Size_n         = n_obs,
      Significant_P05       = as.numeric(ols_summary[-1, 4]) < 0.05,
      stringsAsFactors      = FALSE
    )
    return(df_res)
  }
  return(NULL)
}

run_hierarchical_sem <- function(data_frame) {
  colnames(data_frame) <- tolower(trimws(colnames(data_frame)))
  
  tier0_exogenous <- c("vp_diversity", "vp_diversity_squared")
  tier1_omics     <- c("microbiome_lf1", "transcript_lf1")
  tier2_morph     <- c("root_biomass")
  tier3_bef       <- c("rii_ph", "rii_sh", "rii_sy", "rii_rb",
                       "compl_ph", "compl_sh", "compl_sy",
                       "select_ph", "select_sh", "select_sy")
  
  all_results <- list()
  
  for (target in intersect(tier1_omics, colnames(data_frame))) {
    preds <- c(tier0_exogenous, tier1_omics[tier1_omics != target])
    all_results[[target]] <- discover_stable_paths(target, preds, data_frame)
  }
  
  for (target in intersect(tier2_morph, colnames(data_frame))) {
    preds <- c(tier0_exogenous, tier1_omics)
    all_results[[target]] <- discover_stable_paths(target, preds, data_frame)
  }
  
  for (target in intersect(tier3_bef, colnames(data_frame))) {
    preds <- c(tier0_exogenous, tier1_omics, tier2_morph)
    all_results[[target]] <- discover_stable_paths(target, preds, data_frame)
  }
  bind_rows(all_results)
}
sem_naive_all  <- run_hierarchical_sem(master_naive)
sem_primed_all <- run_hierarchical_sem(master_primed)
sem_naive_sig  <- sem_naive_all  %>% dplyr::filter(Significant_P05 == TRUE)
sem_primed_sig <- sem_primed_all %>% dplyr::filter(Significant_P05 == TRUE)
write.csv(sem_naive_all,  "SEM_Naive_All_Stable_Paths.csv",  row.names = FALSE)
write.csv(sem_primed_all, "SEM_Primed_All_Stable_Paths.csv", row.names = FALSE)
write.csv(sem_naive_sig,  "SEM_Naive_Significant_P05.csv",   row.names = FALSE)
write.csv(sem_primed_sig, "SEM_Primed_Significant_P05.csv",  row.names = FALSE)
write.csv(naive_micro$top_asvs,          "Top15_ASVs_Naive.csv",          row.names = FALSE)
write.csv(primed_micro$top_asvs,         "Top15_ASVs_Primed_VP.csv",      row.names = FALSE)
write.csv(naive_trans$top_transcripts,   "Top20_Transcripts_Naive.csv",   row.names = FALSE)
write.csv(primed_trans$top_transcripts,  "Top20_Transcripts_Primed_VP.csv", row.names = FALSE)
print(sem_naive_sig)
print(sem_primed_sig)
print(naive_micro$top_asvs)
print(primed_micro$top_asvs)
print(naive_trans$top_transcripts)
print(primed_trans$top_transcripts)


node_summary_naive <- sem_naive_sig %>%
  dplyr::group_by(Downstream_Response) %>%
  dplyr::summarise(
    Predictors_Selected = paste(Upstream_Predictor, collapse = " + "),
    Model_Adj_R2        = dplyr::first(Model_Adj_R2),
    Sample_Size_n       = dplyr::first(Sample_Size_n),
    .groups             = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(Model_Adj_R2))

print(node_summary_naive)
write.csv(node_summary_naive, "SEM_Naive_Node_R2_Summary.csv", row.names = FALSE)


node_summary_primed <- sem_primed_sig %>%
  dplyr::group_by(Downstream_Response) %>%
  dplyr::summarise(
    Predictors_Selected = paste(Upstream_Predictor, collapse = " + "),
    Model_Adj_R2        = dplyr::first(Model_Adj_R2),
    Sample_Size_n       = dplyr::first(Sample_Size_n),
    .groups             = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(Model_Adj_R2))

print(node_summary_primed)
write.csv(node_summary_primed, "SEM_Primed_Node_R2_Summary.csv", row.names = FALSE)




