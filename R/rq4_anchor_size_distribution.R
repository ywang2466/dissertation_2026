# ============================================================
# rq4_anchor_size_distribution.R
# RQ4: Distribution of p_log and p_eye by number of anchors
# ============================================================

source("R/core_functions.R")

library(dplyr)
library(tibble)
library(dfoptim)

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

norm2 <- function(x) sqrt(sum(x^2))

pick_best_run <- function(runs) {
    loss_vec  <- vapply(runs, function(z) z$value, numeric(1))
    pnorm_vec <- vapply(runs, function(z) norm2(z$p_opt), numeric(1))
    ord <- order(loss_vec, pnorm_vec, na.last = TRUE)
    runs[[ord[1]]]
}

run_nm_repeated_anchor <- function(
        r,
        G_input,
        gt_N_subset,
        local_contexts,
        code_names,
        lower_bounds,
        upper_bounds,
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6
) {
    runs <- vector("list", r)
    
    for (k in seq_len(r)) {
        p0 <- c(
            runif(1, lower_bounds[1], upper_bounds[1]),
            runif(1, lower_bounds[2], upper_bounds[2])
        )
        
        fn <- function(p) anchor_loss_precomputed(
            p = p,
            G_input = G_input,
            gt_N_subset = gt_N_subset,
            local_contexts = local_contexts,
            code_names = code_names,
            ignore_self_tran = ignore_self_tran,
            binary = binary,
            penalty = penalty
        )
        
        out <- tryCatch(
            dfoptim::nmkb(fn = fn, par = p0,
                          lower = lower_bounds,
                          upper = upper_bounds),
            error = function(e) list(par = c(NA_real_, NA_real_),
                                     value = Inf, feval = NA,
                                     niter = NA, convergence = NA)
        )
        
        runs[[k]] <- list(
            p_opt = out$par,
            value = out$value,
            feval = out$feval,
            niter = out$niter,
            convergence = out$convergence
        )
    }
    
    pick_best_run(runs)
}

# Loss using subset only
anchor_loss_precomputed <- function(
        p,
        G_input,
        gt_N_subset,
        local_contexts,
        code_names,
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6
) {
    est_N <- build_est_network_log_eye(
        p = p,
        G_input = G_input,
        local_contexts = local_contexts,
        code_names = code_names,
        ignore_self_tran = ignore_self_tran,
        binary = binary
    ) %>%
        mutate(Unique_id = as.numeric(Unique_id))
    
    merged <- inner_join(
        gt_N_subset, est_N,
        by = "Unique_id",
        suffix = c(".gt", ".est")
    )
    
    if (nrow(merged) == 0) return(penalty)
    
    gt_cols  <- grep("\\.gt$", names(merged), value = TRUE)
    est_cols <- grep("\\.est$", names(merged), value = TRUE)
    
    gt_mat  <- as.matrix(merged[, gt_cols, drop = FALSE])
    est_mat <- as.matrix(merged[, est_cols, drop = FALSE])
    
    sum(abs(gt_mat - est_mat))
}

# ------------------------------------------------------------
# Main RQ4 function
# ------------------------------------------------------------

rq4_anchor_distribution <- function(
        G_input,
        gt_N_full,
        full_context,
        code_names,
        param_bounds,
        m_grid = seq(10, 100, by = 10),
        n_subsets_per_m = 50,
        r = 40,
        replace = FALSE,
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6,
        seed = 1,
        save_every = 5,
        out_file = "output/rq4_anchor_size_distribution.csv"
) {
    
    set.seed(seed)
    dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
    
    local_contexts <- get_local_contexts(G_input, full_context)
    anchor_ids <- sort(unique(gt_N_full$Unique_id))
    
    results <- list()
    counter <- 0
    
    for (m in m_grid) {
        
        message(sprintf("RQ4: anchors = %d", m))
        
        for (b in seq_len(n_subsets_per_m)) {
            print(b)
            counter <- counter + 1
            
            # Sampling
            if (replace) {
                use_ids <- sample(anchor_ids, size = m, replace = TRUE)
            } else {
                use_ids <- sample(anchor_ids, size = m, replace = FALSE)
            }
            
            gt_sub <- gt_N_full %>%
                filter(Unique_id %in% use_ids) %>%
                arrange(Unique_id)
            
            best <- run_nm_repeated_anchor(
                r = r,
                G_input = G_input,
                gt_N_subset = gt_sub,
                local_contexts = local_contexts,
                code_names = code_names,
                lower_bounds = c(param_bounds$log[1], param_bounds$eye[1]),
                upper_bounds = c(param_bounds$log[2], param_bounds$eye[2]),
                ignore_self_tran = ignore_self_tran,
                binary = binary,
                penalty = penalty
            )
            
            results[[counter]] <- tibble(
                subset_id = b,
                m_anchors = m,
                replace = replace,
                p_log = best$p_opt[1],
                p_eye = best$p_opt[2],
                loss_subset = best$value,
                nm_feval = best$feval,
                nm_niter = best$niter,
                nm_convergence = best$convergence
            )
            
            if (counter %% save_every == 0) {
                write.csv(bind_rows(results), out_file, row.names = FALSE)
            }
        }
    }
    
    out <- bind_rows(results)
    write.csv(out, out_file, row.names = FALSE)
    
    message("✅ RQ4 distribution saved to: ", out_file)
    invisible(out)
}