# ============================================================
# rq2_robustness.R — RQ2 (Robustness)
# Edge-flip perturbations of gt_N, repeated NM restarts, pick best
# Depends on: core_functions.R (general_loss, run_nm_once, build_est_network_log_eye)
# Output: output/rq2_error_simulations.csv
# ============================================================

source("R/core_functions.R")
library(dplyr)

# ------------------------------------------------------------
# 1) Edge-flip perturbation on gt_N (excluding Unique_id)
#    Flip exactly round(error_rate * n_edges) cells (0<->1)
# ------------------------------------------------------------
introduce_edge_flip_error <- function(gt_N, error_rate, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    
    gt_mat <- as.matrix(gt_N[, -1, drop = FALSE])  # exclude Unique_id
    n_cells <- length(gt_mat)
    
    k <- as.integer(round(error_rate * n_cells))
    if (k <= 0) return(gt_N)
    
    flip_idx <- sample.int(n_cells, size = k, replace = FALSE)
    gt_mat[flip_idx] <- 1 - gt_mat[flip_idx]
    
    out <- data.frame(Unique_id = gt_N$Unique_id, gt_mat, check.names = FALSE)
    out
}
introduce_edge_flip_error_FP <- function(gt_N, error_rate, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    
    gt_mat <- as.matrix(gt_N[, -1, drop = FALSE])
    
    zero_idx <- which(gt_mat == 0)
    n_zero <- length(zero_idx)
    
    k <- as.integer(round(error_rate * n_zero))
    if (k <= 0) return(gt_N)
    
    flip_idx <- sample(zero_idx, size = min(k, n_zero), replace = FALSE)
    gt_mat[flip_idx] <- 1
    
    out <- data.frame(Unique_id = gt_N$Unique_id, gt_mat, check.names = FALSE)
    out
}

introduce_edge_flip_error_FN <- function(gt_N, error_rate, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    
    gt_mat <- as.matrix(gt_N[, -1, drop = FALSE])
    
    one_idx <- which(gt_mat == 1)
    n_one <- length(one_idx)
    
    k <- as.integer(round(error_rate * n_one))
    if (k <= 0) return(gt_N)
    
    flip_idx <- sample(one_idx, size = min(k, n_one), replace = FALSE)
    gt_mat[flip_idx] <- 0
    
    out <- data.frame(Unique_id = gt_N$Unique_id, gt_mat, check.names = FALSE)
    out
}

# ------------------------------------------------------------
# 2) Run NM restarts r times on a fixed gt_N, return ALL runs
# ------------------------------------------------------------
run_nm_restarts <- function(
        G_input,
        gt_N,
        full_context,
        code_names,
        n_restarts = 25,
        start_range,
        bounds,
        ignore_self_tran = TRUE,
        binary = TRUE,
        metric_fn = Metrics::rmse,
        penalty = 1e6
) {
    runs <- vector("list", n_restarts)
    
    for (k in seq_len(n_restarts)) {
        one <- run_nm_once(
            G_input = G_input,
            gt_N = gt_N,
            full_context = full_context,
            code_names = code_names,
            build_estimated_network_fn = build_est_network_log_eye,
            start_range = start_range,
            bounds = bounds,
            metric_fn = metric_fn,
            penalty = penalty,
            ignore_self_tran = ignore_self_tran,
            binary = binary
        )
        
        runs[[k]] <- data.frame(
            restart_id = k,
            p0_log = one$p0[1],
            p0_eye = one$p0[2],
            p_log  = one$p_opt[1],
            p_eye  = one$p_opt[2],
            interpretation_residual = one$value,
            stringsAsFactors = FALSE
        )
    }
    
    dplyr::bind_rows(runs)
}

# ------------------------------------------------------------
# 3) Pick the best restart
#    Tie-breaker: smallest ||p||_2 among minimal residuals
# ------------------------------------------------------------
pick_best_restart <- function(runs_df) {
    if (nrow(runs_df) == 0) return(runs_df)
    
    runs_df %>%
        mutate(
            p_norm = sqrt(p_log^2 + p_eye^2)
        ) %>%
        arrange(interpretation_residual, p_norm) %>%
        slice(1) %>%
        select(-p_norm)
}

# ------------------------------------------------------------
# 4) Main RQ2 simulation
#    For each error rate:
#      - perturb gt_N by flips
#      - run repeated NM (n_restarts)
#      - keep best p_log, p_eye, loss, plus timing
# ------------------------------------------------------------
run_rq2_robustness <- function(
        G_input,
        gt_N,
        full_context,
        code_names,
        error_levels = seq(0, 0.9, by = 0.1),
        n_iter = 100,
        n_restarts = 25,
        range_max,
        output_path = "output/rq2_error_simulations.csv",
        seed = 123,
        ignore_self_tran = TRUE,
        binary = TRUE,
        metric_fn = Metrics::rmse,
        penalty = 1e6, 
        flip = "both"
) {
    set.seed(seed)
    
    start_range <- c(0, range_max)
    bounds <- c(0, range_max)
    
    results <- data.frame(
        iteration = integer(),
        error_rate = numeric(),
        restart_id = integer(),
        p0_log = numeric(),
        p0_eye = numeric(),
        p_log  = numeric(),
        p_eye  = numeric(),
        interpretation_residual = numeric(),
        runtime_sec = numeric(),
        stringsAsFactors = FALSE
    )
    
    dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
    
    for (err in error_levels) {
        message(sprintf("RQ2: error_rate = %.2f", err))
        
        for (i in seq_len(n_iter)) {
            message(sprintf("  iteration %d / %d", i, n_iter))
            
            # fixed noisy gt for this iteration
            if(flip == "both") {gt_noisy <- introduce_edge_flip_error(gt_N, error_rate = err)}
            if(flip == "FP") {gt_noisy <- introduce_edge_flip_error_FP(gt_N, error_rate = err)}
            if(flip == "FN") {gt_noisy <- introduce_edge_flip_error_FN(gt_N, error_rate = err)}
            t0 <- proc.time()[["elapsed"]]
            
            # run restarts
            runs_df <- run_nm_restarts(
                G_input = G_input,
                gt_N = gt_noisy,
                full_context = full_context,
                code_names = code_names,
                n_restarts = n_restarts,
                start_range = start_range,
                bounds = bounds,
                ignore_self_tran = ignore_self_tran,
                binary = binary,
                metric_fn = metric_fn,
                penalty = penalty
            )
            
            runtime_sec <- proc.time()[["elapsed"]] - t0
            
            # pick best
            best <- pick_best_restart(runs_df)
            
            # if something went wrong, still write a row
            if (nrow(best) == 0 || !is.finite(best$interpretation_residual[1])) {
                best_row <- data.frame(
                    iteration = i,
                    error_rate = err,
                    restart_id = NA_integer_,
                    p0_log = NA_real_,
                    p0_eye = NA_real_,
                    p_log  = NA_real_,
                    p_eye  = NA_real_,
                    interpretation_residual = Inf,
                    runtime_sec = runtime_sec,
                    stringsAsFactors = FALSE
                )
            } else {
                best_row <- best %>%
                    mutate(
                        iteration = .env$i,
                        error_rate = .env$err,
                        runtime_sec = .env$runtime_sec
                    ) %>%
                    select(
                        iteration, error_rate,
                        restart_id, p0_log, p0_eye, p_log, p_eye,
                        interpretation_residual, runtime_sec
                    )
            }
            
            results <- bind_rows(results, best_row)
            utils::write.csv(results, output_path, row.names = FALSE)
        }
    }
    
    message("✅ RQ2 results saved to: ", output_path)
    invisible(results)
}

# ------------------------------------------------------------
# Optional plotting helper
# ------------------------------------------------------------
plot_rq2_robustness <- function(results) {
    library(ggplot2)
    
    long <- results %>%
        tidyr::pivot_longer(
            cols = c(p_log, p_eye),
            names_to = "mode",
            values_to = "wlp"
        )
    
    ggplot(long, aes(x = factor(error_rate), y = wlp, fill = mode)) +
        geom_boxplot(outlier.size = 1.2) +
        labs(
            x = "Edge flip rate",
            y = "Optimized WLP (seconds)",
            fill = "mode"
        ) +
        theme_minimal()
}
