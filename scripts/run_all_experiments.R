# ============================================================
# QPT Dissertation Experiments (RQ1–RQ3)
# ============================================================

library(tidyverse)
library(tma)

source("R/core_functions.R")
source("R/rq1_reliability.R")
# source("R/rq2_robustness.R")
# source("R/rq3_validity.R")

# ---------------------------
# Load data
# ---------------------------
empirical_truth_df <- read.csv("data/human_identified_anchor_networks_100.csv")
# empirical_truth_df <- empirical_truth_df[-c(23, 74), ] # this was the original 83 anchors for the proposal
# empirical_truth_df <- head(empirical_truth_df, 83)
mm_df <- read.csv("data/multimodal_dataset.csv")

code_names <- colnames(mm_df[, 9:22])
# range_max <- max(mm_df$Start, na.rm = TRUE)
range_max <- 82.4
# range_max <- 60
# range_max <- 5

# ---------------------------
# Create TMA contexts
# ---------------------------
full_context <- tma::contexts(
    x = mm_df,
    units = c("PlayerID", "LevelID", "StuckID", "Learned"),
    hoo_rules = tma::rules(
        PlayerID %in% UNIT$PlayerID &
            LevelID %in% UNIT$LevelID &
            StuckID %in% UNIT$StuckID &
            Learned %in% UNIT$Learned
    ),
    split_rules = function(unit, unit_context) {
        split(unit_context, by = c("PlayerID", "LevelID", "StuckID", "Learned"))
    }
)

# ---------------------------
# Prepare human-annotated network
# ---------------------------
gt_N <- get_ground_truth_network(empirical_truth_df, code_names)

# rq1_results <- run_rq1_reliability(
#     G_input = empirical_truth_df,
#     gt_N = gt_N,
#     full_context = full_context,
#     code_names = code_names,
#     n_runs = 1500,
#     range_max = range_max, 
#     all_anchor = TRUE
# )


# Check residual based on specific window lengths
# est <- get_estimated_network(9.292-8.73333+0.00001, 9.292-8.816+0.00001, local_contexts = get_local_contexts(empirical_truth_df, full_context), code_names = code_names)
# merged <- dplyr::inner_join(
#     gt_N, est, by = "Unique_id", suffix = c(".gt", ".est"))
# if (nrow(merged) == 0) return(penalty)
# 
# gt_cols  <- grep("\\.gt$",  names(merged), value = TRUE)
# est_cols <- grep("\\.est$", names(merged), value = TRUE)
# 
# res <- sum(vapply(seq_len(nrow(merged)), function(i) {
#     truth <- as.numeric(merged[i, gt_cols])
#     est   <- as.numeric(merged[i, est_cols])
#     if (anyNA(truth) || anyNA(est)) return(penalty)
#     sum(abs(truth - est))}, numeric(1)))
# 
# res
# 
source("R/rq2_robustness.R")

rq2_results <- run_rq2_robustness(
    G_input = empirical_truth_df,
    gt_N = gt_N,
    full_context = full_context,
    code_names = code_names,
    error_levels = seq(0.05, 0.95, 0.1),
    # error_levels = seq(0.001, 0.002, 0.001),
    # error_levels = c(0.1, 0.2),
    n_iter = 30,
    n_restarts = 40,
    range_max = range_max, 
    flip = "both", 
    output_path = "output/rq2_0.05_0.95_all.csv"
)
rq2_results <- run_rq2_robustness(
    G_input = empirical_truth_df,
    gt_N = gt_N,
    full_context = full_context,
    code_names = code_names,
    error_levels = seq(0.05, 0.95, 0.1),
    # error_levels = seq(0.001, 0.002, 0.001),
    # error_levels = c(0.1, 0.2),
    n_iter = 30,
    n_restarts = 40,
    range_max = range_max, 
    flip = "FP", 
    output_path = "output/rq2_0.05_0.95_FP.csv"
)
rq2_results <- run_rq2_robustness(
    G_input = empirical_truth_df,
    gt_N = gt_N,
    full_context = full_context,
    code_names = code_names,
    error_levels = seq(0.05, 0.95, 0.1),
    # error_levels = seq(0.001, 0.002, 0.001),
    # error_levels = c(0.1, 0.2),
    n_iter = 30,
    n_restarts = 40,
    range_max = range_max, 
    flip = "FN", 
    output_path = "output/rq2_0.05_0.95_FN.csv"
)

# source("R/rq3_recoverability.R")
# 
param_bounds <- list(
    log = c(0, 679.899),
    eye = c(0, 679.899)
)
# 
rq3_results <- rq3_run(
    n_trials = 300,
    G_input = gt_N,
    full_context = full_context,
    code_names = code_names,
    param_bounds = param_bounds,
    n_anchors = 100,
    r = 1000,
    binary = TRUE,
    seed = 1345,
    save_every = 5,
    out_file = "output/rq3_result.csv"
)

# sanity check for RQ3
# ------------------------------------------------------------
# Test whether two parameter vectors induce identical anchor networks
# ------------------------------------------------------------
test_same_anchor_networks <- function(
        G_input,
        full_context,
        code_names,
        p_a,                    # c(p_log, p_eye) e.g., ground truth
        p_b,                    # c(p_log, p_eye) e.g., optimized
        build_estimated_network_fn = build_est_network_log_eye,
        n_anchors = 100,        # set to NULL to use all anchors present
        anchor_ids = NULL,      # optional: explicitly provide anchor Unique_id values
        ...
) {
    # Build contexts once for fairness and speed
    local_contexts <- get_local_contexts(G_input, full_context)
    
    # Build networks under p_a and p_b
    N_a <- build_estimated_network_fn(
        p = p_a, G_input = G_input, local_contexts = local_contexts, code_names = code_names, ...
    ) %>% mutate(Unique_id = as.numeric(Unique_id))
    
    N_b <- build_estimated_network_fn(
        p = p_b, G_input = G_input, local_contexts = local_contexts, code_names = code_names, ...
    ) %>% mutate(Unique_id = as.numeric(Unique_id))
    
    # Decide which anchors to compare
    common_ids <- intersect(N_a$Unique_id, N_b$Unique_id)
    
    if (!is.null(anchor_ids)) {
        use_ids <- intersect(common_ids, as.numeric(anchor_ids))
    } else if (!is.null(n_anchors)) {
        use_ids <- sort(common_ids)[seq_len(min(n_anchors, length(common_ids)))]
    } else {
        use_ids <- sort(common_ids)
    }
    
    A <- N_a %>% filter(Unique_id %in% use_ids) %>% arrange(Unique_id)
    B <- N_b %>% filter(Unique_id %in% use_ids) %>% arrange(Unique_id)
    
    # Align columns (exclude Unique_id)
    cols_a <- setdiff(names(A), "Unique_id")
    cols_b <- setdiff(names(B), "Unique_id")
    
    if (!identical(cols_a, cols_b)) stop("Network columns not aligned between A and B.")
    
    mat_a <- as.matrix(A[, cols_a, drop = FALSE])
    mat_b <- as.matrix(B[, cols_a, drop = FALSE])
    print(mat_a)
    print(mat_b)
    # Per-anchor mismatch counts
    per_anchor_mismatch <- rowSums(abs(mat_a - mat_b))
    
    out <- tibble(
        Unique_id = A$Unique_id,
        mismatch_edges = per_anchor_mismatch,
        identical = per_anchor_mismatch == 0
    )
    
    list(
        identical_all = all(out$identical),
        n_anchors_tested = nrow(out),
        n_identical = sum(out$identical),
        n_different = sum(!out$identical),
        anchors_detail = out,
        # Optional: return the raw networks for deeper debugging
        networks_a = A,
        networks_b = B
    )
}

# ------------------------------------------------------------
# Example: trial 1 values you gave
# p_true = (34.5, 94.6) and p_hat = (24.5, 102)
# ------------------------------------------------------------
p_true_1 <- c(34.5, 94.6)
p_hat_1  <- c(24.5, 102)

check_1 <- test_same_anchor_networks(
    G_input = gt_N,
    full_context = full_context,
    code_names = code_names,
    p_a = p_true_1,
    p_b = p_hat_1,
    n_anchors = 100,
    binary = TRUE,
    ignore_self_tran = FALSE
)

check_1$identical_all
check_1$n_different
check_1$anchors_detail %>% filter(!identical)


source("R/rq4_anchor_size_distribution.R")

param_bounds <- list(
    log = c(0, 82.4),
    eye = c(0, 82.4)
)

rq4_results <- rq4_anchor_distribution(
    G_input = empirical_truth_df,
    gt_N_full = gt_N,
    full_context = full_context,
    code_names = code_names,
    param_bounds = param_bounds,
    m_grid = seq(100, 10, by = -10),
    n_subsets_per_m = 20,
    r = 40,
    replace = FALSE,   # change to TRUE for bootstrap-style sampling
    seed = 1345
)

