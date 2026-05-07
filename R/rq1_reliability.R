# ============================================================
# rq1_reliability.R — RQ1 (Reliability)
# Many independent Nelder–Mead runs, no bootstrap
# Saves ONE output CSV: rq1_nm_all_runs.csv
# ============================================================

source("R/core_functions.R")

run_rq1_reliability <- function(
        G_input,
        gt_N,
        full_context,
        code_names,
        n_runs = 200,
        range_max,
        output_path = "output/rq1_nm_all_runs.csv",
        ignore_self_tran = TRUE,
        binary = TRUE,
        metric_fn = Metrics::rmse,
        penalty = 1e6, 
        all_anchor = TRUE,
        ...
) {
    message("Running many independent Nelder–Mead runs on FULL gt_N (no bootstrap).")
    # browser()
    # bounds and random start range
    start_range <- c(0, range_max)
    bounds <- c(0, 679.899)
    
    # one table for all runs
    all_results <- data.frame(
        run_id = integer(),
        p0_log = numeric(),
        p0_eye = numeric(),
        p_log  = numeric(),
        p_eye  = numeric(),
        interpretation_residual = numeric(),
        runtime_sec = numeric(),
        stringsAsFactors = FALSE
    )
    
    # run loop
    for (r in seq_len(n_runs)) {
        message(sprintf("NM run %d / %d", r, n_runs))
        t_start <- Sys.time()
        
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
            binary = binary, 
            anchor_all= TRUE
        )
        t_end <- Sys.time()
        elapsed_sec <- as.numeric(difftime(t_end, t_start, units = "secs"))
        
        message(sprintf(
            "Completed run %d in %.2f seconds", r, elapsed_sec
        ))
        new_row <- data.frame(
            run_id = r,
            p0_log = one$p0[1],
            p0_eye = one$p0[2],
            p_log  = one$p_opt[1],
            p_eye  = one$p_opt[2],
            interpretation_residual = one$value,
            runtime_sec = elapsed_sec,
            stringsAsFactors = FALSE
        )
        
        
        all_results <- dplyr::bind_rows(all_results, new_row)
        
        # rewrite output each iteration so you can monitor progress
        dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
        utils::write.csv(all_results, output_path, row.names = FALSE)
    }
    
    message("✅ RQ1 NM runs saved to: ", output_path)
    invisible(all_results)
}
