library(dplyr)
library(tidyr)

# ---------------------------
# Helper: compute mismatch-loss residual for a given subset + params
# ---------------------------
empirical_truth_df <- read.csv("data/human_identified_anchor_networks.csv")
calc_residual_mismatch <- function(g_input_subset, full_context, code_names,
                                   p_log, p_eye,
                                   ignore_self_tran = TRUE,
                                   binary = TRUE,
                                   penalty = 1e6) {
    gt_sub <- get_ground_truth_network(g_input_subset, code_names)
    
    local_sub <- get_local_contexts(g_input_subset, full_context)
    
    est_sub <- get_estimated_network(
        p_log = p_log,
        p_eye = p_eye,
        g_input = g_input_subset,
        local_contexts = local_sub,
        code_names = code_names,
        ignore_self_tran = ignore_self_tran,
        binary = binary
    )
    
    merged <- inner_join(gt_sub, est_sub, by = "Unique_id", suffix = c(".gt", ".est"))
    if (nrow(merged) == 0) return(penalty)
    
    gt_cols  <- grep("\\.gt$",  names(merged), value = TRUE)
    est_cols <- grep("\\.est$", names(merged), value = TRUE)
    
    sum(vapply(seq_len(nrow(merged)), function(i) {
        truth <- as.numeric(merged[i, gt_cols])
        est   <- as.numeric(merged[i, est_cols])
        if (anyNA(truth) || anyNA(est)) return(penalty)
        sum(abs(truth - est))
    }, numeric(1)))
}

# ---------------------------
# Main search: remove 2 rows out of 85 (3570 combos)
# ---------------------------
search_removed_pairs <- function(empirical_truth_df_85, full_context, code_names,
                                 pA = c(2.5, 1.5),
                                 pB = c(4.1, 1.6),
                                 ignore_self_tran = TRUE,
                                 binary = TRUE,
                                 penalty = 1e6,
                                 output_path = "output/rq1_search_removed_2rows.csv") {
    stopifnot(nrow(empirical_truth_df_85) == 85)
    
    idx_pairs <- combn(1:85, 2, simplify = FALSE)
    
    results <- vector("list", length(idx_pairs))
    
    for (k in seq_along(idx_pairs)) {
        rm_idx <- idx_pairs[[k]]
        keep_df <- empirical_truth_df_85[-rm_idx, , drop = FALSE]
        
        t0 <- Sys.time()
        
        res_A <- calc_residual_mismatch(
            g_input_subset = keep_df,
            full_context = full_context,
            code_names = code_names,
            p_log = pA[1], p_eye = pA[2],
            ignore_self_tran = ignore_self_tran,
            binary = binary,
            penalty = penalty
        )
        
        res_B <- calc_residual_mismatch(
            g_input_subset = keep_df,
            full_context = full_context,
            code_names = code_names,
            p_log = pB[1], p_eye = pB[2],
            ignore_self_tran = ignore_self_tran,
            binary = binary,
            penalty = penalty
        )
        
        runtime_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        
        # store row index and Unique_id for traceability
        rm_uid <- keep_df$Unique_id[0]  # placeholder to keep structure
        rm_uid <- empirical_truth_df_85$Unique_id[rm_idx]
        
        results[[k]] <- data.frame(
            combo_id = k,
            removed_row_1 = rm_idx[1],
            removed_row_2 = rm_idx[2],
            removed_uid_1 = rm_uid[1],
            removed_uid_2 = rm_uid[2],
            residual_A_2p5_1p5 = res_A,
            residual_B_4p1_1p6 = res_B,
            delta_A_minus_B = res_A - res_B,
            B_beats_A = is.finite(res_A) && is.finite(res_B) && (res_B < res_A),
            runtime_sec = runtime_sec,
            stringsAsFactors = FALSE
        )
        
        if (k %% 100 == 0) {
            message(sprintf("checked %d / %d combos", k, length(idx_pairs)))
        }
    }
    
    out <- bind_rows(results) %>%
        arrange(desc(B_beats_A), desc(delta_A_minus_B), residual_B_4p1_1p6)
    
    dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
    write.csv(out, output_path, row.names = FALSE)
    
    out
}

# ---------------------------
# Run it (using your already-loaded objects)
# ---------------------------
empirical_truth_df_85 <- head(empirical_truth_df, 85)

pair_search <- search_removed_pairs(
    empirical_truth_df_85 = empirical_truth_df_85,
    full_context = full_context,
    code_names = code_names,
    pA = c(2.5, 1.5),
    pB = c(4.1, 1.6),
    output_path = "output/rq1_search_removed_2rows.csv"
)

# View top candidates where (4.1, 1.6) beats (2.5, 1.5)
pair_search %>%
    filter(B_beats_A) %>%
    select(combo_id, removed_row_1, removed_row_2, removed_uid_1, removed_uid_2,
           residual_A_2p5_1p5, residual_B_4p1_1p6, delta_A_minus_B) %>%
    head(20)