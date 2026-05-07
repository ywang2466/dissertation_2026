
source("R/core_functions.R")

library(dplyr)
library(tibble)
library(dfoptim)

# ============================================================
# RQ3 Recoverability (ordered steps + tie-break + rolling save)
#
# (1) sample p_true_log, p_true_eye
# (2) generate simulated-annotated networks for 100 anchors
# (3) repeated Nelder-Mead (r = 40) from random starts
#     optimize using ONLY the simulated-annotated networks (anchors)
# (4) output p_true, p_opt (tie-break: least loss, then smallest ||p_opt||2),
#     also output ||p_opt||2 and ||p_opt - p_true||2
# (5) overwrite "rq3_result.csv" every 5 trials
# ============================================================

# -----------------------------
# Helpers
# -----------------------------
norm2 <- function(x) sqrt(sum(x^2))

# Choose which 100 anchors to use (stable, reproducible)
get_anchor_ids <- function(G_input, n_anchors = 100) {
    ids <- sort(unique(as.numeric(G_input$Unique_id)))
    ids[seq_len(min(n_anchors, length(ids)))]
}

# (2) Simulated-annotated networks induced by p_true, restricted to anchors
simulate_annotated_networks <- function(G_input, full_context, code_names, p_true,
                                        anchor_ids,
                                        ignore_self_tran = FALSE, binary = TRUE) {
    
    local_contexts <- get_local_contexts(G_input, full_context)
    
    gt_sim <- build_est_network_log_eye(
        p = p_true,
        G_input = G_input,
        local_contexts = local_contexts,
        code_names = code_names,
        ignore_self_tran = ignore_self_tran,
        binary = binary
    ) %>%
        mutate(Unique_id = as.numeric(Unique_id)) %>%
        filter(Unique_id %in% anchor_ids) %>%
        arrange(Unique_id)
    
    gt_sim
}

# (3) One NM run with vector bounds, using only anchor networks for the loss
run_nm_once_anchor_loss <- function(
        G_input,
        full_context,
        code_names,
        gt_anchor_N,
        local_contexts,              # precomputed for speed
        start_lower, start_upper,    # length 2
        lower_bounds, upper_bounds,  # length 2
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6
) {
    
    p0 <- c(
        runif(1, start_lower[1], start_upper[1]),
        runif(1, start_lower[2], start_upper[2])
    )
    
    conn_names <- get_connection_names(code_names)
    
    loss_fn <- function(p) {
        
        est_N <- build_est_network_log_eye(
            p = p,
            G_input = G_input,
            local_contexts = local_contexts,
            code_names = code_names,
            ignore_self_tran = ignore_self_tran,
            binary = binary
        ) %>%
            mutate(Unique_id = as.numeric(Unique_id)) %>%
            filter(Unique_id %in% gt_anchor_N$Unique_id) %>%
            arrange(Unique_id)
        
        merged <- inner_join(
            gt_anchor_N, est_N,
            by = "Unique_id",
            suffix = c(".gt", ".est")
        )
        
        if (nrow(merged) == 0) return(penalty)
        
        gt_cols  <- paste0(conn_names, ".gt")
        est_cols <- paste0(conn_names, ".est")
        
        if (!all(gt_cols %in% names(merged)) || !all(est_cols %in% names(merged))) return(penalty)
        
        gt_mat  <- as.matrix(merged[, gt_cols, drop = FALSE])
        est_mat <- as.matrix(merged[, est_cols, drop = FALSE])
        
        if (anyNA(gt_mat) || anyNA(est_mat)) return(penalty)
        
        sum(abs(gt_mat - est_mat))
    }
    
    out <- tryCatch(
        dfoptim::nmkb(fn = loss_fn, par = p0, lower = lower_bounds, upper = upper_bounds),
        error = function(e) list(par = c(NA_real_, NA_real_), value = Inf, feval = NA, niter = NA, convergence = NA)
    )
    
    list(
        p0 = p0,
        p_opt = out$par,
        value = out$value,
        feval = out$feval,
        niter = out$niter,
        convergence = out$convergence
    )
}

# (3) Repeated NM with tie-break: least loss, then smallest ||p_opt||2
run_nm_repeated_tiebreak <- function(
        r,
        G_input,
        full_context,
        code_names,
        gt_anchor_N,
        local_contexts,
        start_lower, start_upper,
        lower_bounds, upper_bounds,
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6
) {
    runs <- vector("list", r)
    
    for (k in seq_len(r)) {
        runs[[k]] <- run_nm_once_anchor_loss(
            G_input = G_input,
            full_context = full_context,
            code_names = code_names,
            gt_anchor_N = gt_anchor_N,
            local_contexts = local_contexts,
            start_lower = start_lower,
            start_upper = start_upper,
            lower_bounds = lower_bounds,
            upper_bounds = upper_bounds,
            ignore_self_tran = ignore_self_tran,
            binary = binary,
            penalty = penalty
        )
    }
    
    loss_vec <- vapply(runs, function(x) x$value, numeric(1))
    pnorm_vec <- vapply(runs, function(x) norm2(x$p_opt), numeric(1))
    
    # Order by loss first, then ||p_opt||2
    ord <- order(loss_vec, pnorm_vec, na.last = TRUE)
    best <- runs[[ord[1]]]
    
    list(best = best, all = runs)
}

# (1)-(4) One trial in the exact order you specified
rq3_one_trial <- function(
        trial_id,
        G_input,
        full_context,
        code_names,
        param_bounds,      # list(log=c(l,u), eye=c(l,u))
        n_anchors = 100,
        r = 40,
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6
) {
    
    # (1) sample ground truth parameters
    p_true <- c(
        runif(1, param_bounds$log[1], param_bounds$log[2]),
        runif(1, param_bounds$eye[1], param_bounds$eye[2])
    )
    
    # anchor ids (fixed selection)
    anchor_ids <- get_anchor_ids(G_input, n_anchors = n_anchors)
    
    # (2) simulate annotated networks for anchors
    gt_anchor_N <- simulate_annotated_networks(
        G_input = G_input,
        full_context = full_context,
        code_names = code_names,
        p_true = p_true,
        anchor_ids = anchor_ids,
        ignore_self_tran = ignore_self_tran,
        binary = binary
    )
    
    # precompute contexts once per trial
    local_contexts <- get_local_contexts(G_input, full_context)
    
    # (3) repeated NM, starts and bounds both within param domain
    nm_out <- run_nm_repeated_tiebreak(
        r = r,
        G_input = G_input,
        full_context = full_context,
        code_names = code_names,
        gt_anchor_N = gt_anchor_N,
        local_contexts = local_contexts,
        start_lower = c(param_bounds$log[1], param_bounds$eye[1]),
        start_upper = c(param_bounds$log[2], param_bounds$eye[2]),
        lower_bounds = c(param_bounds$log[1], param_bounds$eye[1]),
        upper_bounds = c(param_bounds$log[2], param_bounds$eye[2]),
        ignore_self_tran = ignore_self_tran,
        binary = binary,
        penalty = penalty
    )
    
    p_opt <- nm_out$best$p_opt
    best_loss <- nm_out$best$value
    
    # (4) required outputs
    p_opt_norm2 <- norm2(p_opt)
    dist_true_opt <- norm2(p_opt - p_true)
    
    tibble(
        trial = trial_id,
        p_true_log = p_true[1],
        p_true_eye = p_true[2],
        p_opt_log = p_opt[1],
        p_opt_eye = p_opt[2],
        best_loss = best_loss,
        p_opt_norm2 = p_opt_norm2,
        dist_true_opt = dist_true_opt,
        nm_best_convergence = nm_out$best$convergence,
        nm_best_feval = nm_out$best$feval,
        nm_best_niter = nm_out$best$niter
    )
}

# (5) Run many trials and overwrite a single CSV every 5 completed trials
rq3_run <- function(
        n_trials,
        G_input,
        full_context,
        code_names,
        param_bounds,
        n_anchors = 100,
        r = 40,
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6,
        seed = 1,
        save_every = 5,
        out_file = "output/rq3_result.csv"
) {
    set.seed(seed)
    
    out <- vector("list", n_trials)
    
    for (t in seq_len(n_trials)) {
        print(t)
        out[[t]] <- rq3_one_trial(
            trial_id = t,
            G_input = G_input,
            full_context = full_context,
            code_names = code_names,
            param_bounds = param_bounds,
            n_anchors = n_anchors,
            r = r,
            ignore_self_tran = ignore_self_tran,
            binary = binary,
            penalty = penalty
        )
        
        if (t %% save_every == 0 || t == n_trials) {
            tmp <- bind_rows(out[seq_len(t)])
            write.csv(tmp, out_file, row.names = FALSE)
        }
    }
    
    bind_rows(out)
}

# rq3_run <- function(
#         n_trials,
#         G_input, full_context, code_names,
#         param_bounds,
#         nm_start_bounds,
#         nm_bounds,
#         n_nm_reps = 200,
#         anchor_all = TRUE,
#         ignore_self_tran = FALSE,
#         binary = TRUE,
#         seed = 1,
#         save_every = 5,
#         out_file = "output/res_rq3.csv"
# ) {
#     browser()
#     set.seed(seed)
#     
#     out <- vector("list", n_trials)
#     
#     for (t in seq_len(n_trials)) {
#         
#         out[[t]] <- rq3_one_trial(
#             trial_id = t,
#             G_input = G_input,
#             full_context = full_context,
#             code_names = code_names,
#             param_bounds = param_bounds,
#             nm_start_bounds = nm_start_bounds,
#             nm_bounds = nm_bounds,
#             n_nm_reps = n_nm_reps,
#             anchor_all = anchor_all,
#             ignore_self_tran = ignore_self_tran,
#             binary = binary
#         )
#         
#         # ---- overwrite the SAME file every `save_every` trials
#         if (t %% save_every == 0 || t == n_trials) {
#             
#             tmp <- dplyr::bind_rows(out[seq_len(t)])
#             
#             write.csv(
#                 tmp,
#                 out_file,
#                 row.names = FALSE
#             )
#         }
#     }
#     
#     dplyr::bind_rows(out)
# }
# 
# # 
# source("R/core_functions.R")
# 
# # ============================================================
# # RQ3 Simulation: sample p_true, recover it, compute residuals
# # Supports separate bounds for log and eye
# # ============================================================
# 
# # ---- helper: generate a "ground-truth" network from a chosen p_true
# make_gt_from_p_true <- function(G_input, full_context, code_names, p_true,
#                                 ignore_self_tran = FALSE, binary = TRUE) {
#     local_contexts <- get_local_contexts(G_input, full_context)
# 
#     gt_sim <- build_est_network_log_eye(
#         p = p_true,
#         G_input = G_input,
#         local_contexts = local_contexts,
#         code_names = code_names,
#         ignore_self_tran = ignore_self_tran,
#         binary = binary
#     )
# 
#     gt_sim %>%
#         dplyr::mutate(Unique_id = as.numeric(Unique_id)) %>%
#         dplyr::arrange(Unique_id)
# }
# 
# # ---- NEW: one NM run that supports vector bounds and per-dim random starts
# run_nm_once_vecbounds <- function(
#         G_input,
#         gt_N,
#         full_context,
#         code_names,
#         build_estimated_network_fn,
#         start_lower,   # numeric length 2: c(log_lower, eye_lower)
#         start_upper,   # numeric length 2: c(log_upper, eye_upper)
#         lower_bounds,  # numeric length 2
#         upper_bounds,  # numeric length 2
#         metric_fn = Metrics::rmse,
#         penalty = 1e6,
#         anchor_all = TRUE,
#         ...
# ) {
#     p0 <- c(
#         stats::runif(1, start_lower[1], start_upper[1]),
#         stats::runif(1, start_lower[2], start_upper[2])
#     )
# 
#     fn <- function(p) general_loss(
#         p = p,
#         G_input = G_input,
#         gt_N = gt_N,
#         full_context = full_context,
#         code_names = code_names,
#         build_estimated_network_fn = build_estimated_network_fn,
#         metric_fn = metric_fn,
#         penalty = penalty,
#         anchor_all = anchor_all,
#         ...
#     )
# 
#     out <- tryCatch(
#         dfoptim::nmkb(fn = fn, par = p0, lower = lower_bounds, upper = upper_bounds),
#         error = function(e) list(par = c(NA_real_, NA_real_), value = Inf, feval = NA, niter = NA, convergence = NA)
#     )
# 
#     list(
#         p0 = p0,
#         p_opt = out$par,
#         value = out$value,
#         feval = out$feval,
#         niter = out$niter,
#         convergence = out$convergence
#     )
# }
# 
# # ---- helper: repeated NM and keep the best solution
# run_nm_repeated <- function(
#         n_reps,
#         G_input, gt_N, full_context, code_names,
#         build_estimated_network_fn,
#         start_lower, start_upper,
#         lower_bounds, upper_bounds,
#         anchor_all = TRUE,
#         ...
# ) {
#     runs <- vector("list", n_reps)
#     for (r in seq_len(n_reps)) {
#         runs[[r]] <- run_nm_once_vecbounds(
#             G_input = G_input,
#             gt_N = gt_N,
#             full_context = full_context,
#             code_names = code_names,
#             build_estimated_network_fn = build_estimated_network_fn,
#             start_lower = start_lower,
#             start_upper = start_upper,
#             lower_bounds = lower_bounds,
#             upper_bounds = upper_bounds,
#             anchor_all = anchor_all,
#             ...
#         )
#     }
# 
#     vals <- vapply(runs, function(x) x$value, numeric(1))
#     best_idx <- which.min(vals)
# 
#     list(best = runs[[best_idx]], all = runs, best_idx = best_idx)
# }
# 
# # ---- one RQ3 trial
# rq3_one_trial <- function(
#         trial_id,
#         G_input, full_context, code_names,
#         param_bounds,          # list(log=c(l,u), eye=c(l,u))
#         nm_start_bounds,       # list(log=c(l,u), eye=c(l,u)) for random p0
#         nm_bounds,             # list(log=c(l,u), eye=c(l,u)) for nmkb bounds
#         n_nm_reps = 200,
#         anchor_all = TRUE,
#         ignore_self_tran = FALSE,
#         binary = TRUE
# ) {
#     stopifnot(is.list(param_bounds), is.list(nm_start_bounds), is.list(nm_bounds))
# 
#     p_true <- c(
#         stats::runif(1, param_bounds$log[1], param_bounds$log[2]),
#         stats::runif(1, param_bounds$eye[1], param_bounds$eye[2])
#     )
# 
#     gt_sim <- make_gt_from_p_true(
#         G_input = G_input,
#         full_context = full_context,
#         code_names = code_names,
#         p_true = p_true,
#         ignore_self_tran = ignore_self_tran,
#         binary = binary
#     )
# 
#     nm_out <- run_nm_repeated(
#         n_reps = n_nm_reps,
#         G_input = G_input,
#         gt_N = gt_sim,
#         full_context = full_context,
#         code_names = code_names,
#         build_estimated_network_fn = build_est_network_log_eye,
#         start_lower  = c(nm_start_bounds$log[1], nm_start_bounds$eye[1]),
#         start_upper  = c(nm_start_bounds$log[2], nm_start_bounds$eye[2]),
#         lower_bounds = c(nm_bounds$log[1], nm_bounds$eye[1]),
#         upper_bounds = c(nm_bounds$log[2], nm_bounds$eye[2]),
#         anchor_all = anchor_all,
#         ignore_self_tran = ignore_self_tran,
#         binary = binary
#     )
# 
#     p_hat <- nm_out$best$p_opt
#     loss_hat <- nm_out$best$value
# 
#     resid_log <- p_hat[1] - p_true[1]
#     resid_eye <- p_hat[2] - p_true[2]
#     resid_euclid <- sqrt(resid_log^2 + resid_eye^2)
# 
#     tibble::tibble(
#         trial = trial_id,
#         p_true_log = p_true[1],
#         p_true_eye = p_true[2],
#         p_hat_log = p_hat[1],
#         p_hat_eye = p_hat[2],
#         resid_log = resid_log,
#         resid_eye = resid_eye,
#         resid = resid_euclid,
#         abs_err_log = abs(resid_log),
#         abs_err_eye = abs(resid_eye),
#         loss_hat = loss_hat,
#         nm_best_convergence = nm_out$best$convergence,
#         nm_best_feval = nm_out$best$feval,
#         nm_best_niter = nm_out$best$niter,
#         nm_best_restart = nm_out$best_idx
#     )
# }
# # 
# # # ---- run many trials
# # rq3_run <- function(
# #         n_trials,
# #         G_input, full_context, code_names,
# #         param_bounds,
# #         nm_start_bounds,
# #         nm_bounds,
# #         n_nm_reps = 200,
# #         anchor_all = TRUE,
# #         ignore_self_tran = FALSE,
# #         binary = TRUE,
# #         seed = 1
# # ) {
# #     set.seed(seed)
# #     
# #     out <- vector("list", n_trials)
# #     for (t in seq_len(n_trials)) {
# #         out[[t]] <- rq3_one_trial(
# #             trial_id = t,
# #             G_input = G_input,
# #             full_context = full_context,
# #             code_names = code_names,
# #             param_bounds = param_bounds,
# #             nm_start_bounds = nm_start_bounds,
# #             nm_bounds = nm_bounds,
# #             n_nm_reps = n_nm_reps,
# #             anchor_all = anchor_all,
# #             ignore_self_tran = ignore_self_tran,
# #             binary = binary
# #         )
# #     }
# #     
# #     dplyr::bind_rows(out)
# # }
# # # source("R/core_functions.R")
# # # # ============================================================
# # # # RQ3 Simulation: sample ground-truth p, recover it, residuals
# # # # ============================================================
# # # 
# # # # ---- helper: generate a "ground-truth" network from a chosen p_true
# # # # This uses your own estimation pipeline to define ground truth for RQ3.
# # # make_gt_from_p_true <- function(G_input, full_context, code_names, p_true,
# # #                                 ignore_self_tran = FALSE, binary = TRUE) {
# # #     local_contexts <- get_local_contexts(G_input, full_context)
# # #     
# # #     gt_sim <- build_est_network_log_eye(
# # #         p = p_true,
# # #         G_input = G_input,
# # #         local_contexts = local_contexts,
# # #         code_names = code_names,
# # #         ignore_self_tran = ignore_self_tran,
# # #         binary = binary
# # #     )
# # #     
# # #     # ensure Unique_id numeric
# # #     gt_sim <- gt_sim %>% dplyr::mutate(Unique_id = as.numeric(Unique_id))
# # #     gt_sim
# # # }
# # # 
# # # # ---- helper: repeated NM and keep the best solution
# # # run_nm_repeated <- function(n_reps,
# # #                             G_input, gt_N, full_context, code_names,
# # #                             build_estimated_network_fn,
# # #                             start_range, bounds,
# # #                             anchor_all = TRUE,
# # #                             ...) {
# # #     runs <- vector("list", n_reps)
# # #     for (r in seq_len(n_reps)) {
# # #         runs[[r]] <- run_nm_once(
# # #             G_input = G_input,
# # #             gt_N = gt_N,
# # #             full_context = full_context,
# # #             code_names = code_names,
# # #             build_estimated_network_fn = build_estimated_network_fn,
# # #             start_range = start_range,
# # #             bounds = bounds,
# # #             anchor_all = anchor_all,
# # #             ...
# # #         )
# # #     }
# # #     
# # #     vals <- vapply(runs, function(x) x$value, numeric(1))
# # #     best_idx <- which.min(vals)
# # #     list(best = runs[[best_idx]], all = runs)
# # # }
# # # 
# # # # ---- one RQ3 trial: sample p_true, generate gt, recover p_hat, compute residuals
# # # rq3_one_trial <- function(trial_id,
# # #                           G_input, full_context, code_names,
# # #                           param_bounds,          # c(lower, upper) for each dim OR list
# # #                           nm_start_range,        # c(a, b) for runif starts
# # #                           nm_bounds,             # c(lower, upper) passed to nmkb
# # #                           n_nm_reps = 200,
# # #                           anchor_all = TRUE,
# # #                           ignore_self_tran = FALSE,
# # #                           binary = TRUE) {
# # #     
# # #     # param_bounds supports either:
# # #     # 1) matrix 2x2 with rows c("log","eye") and cols c("lower","upper")
# # #     # 2) list(log=c(l,u), eye=c(l,u))
# # #     if (is.list(param_bounds)) {
# # #         p_true <- c(
# # #             runif(1, param_bounds$log[1], param_bounds$log[2]),
# # #             runif(1, param_bounds$eye[1], param_bounds$eye[2])
# # #         )
# # #     } else {
# # #         p_true <- c(
# # #             runif(1, param_bounds[1, 1], param_bounds[1, 2]),
# # #             runif(1, param_bounds[2, 1], param_bounds[2, 2])
# # #         )
# # #     }
# # #     
# # #     # simulate ground truth network implied by p_true
# # #     gt_sim <- make_gt_from_p_true(
# # #         G_input = G_input,
# # #         full_context = full_context,
# # #         code_names = code_names,
# # #         p_true = p_true,
# # #         ignore_self_tran = ignore_self_tran,
# # #         binary = binary
# # #     )
# # #     
# # #     # recover p via repeated NM
# # #     nm_out <- run_nm_repeated(
# # #         n_reps = n_nm_reps,
# # #         G_input = G_input,
# # #         gt_N = gt_sim,
# # #         full_context = full_context,
# # #         code_names = code_names,
# # #         build_estimated_network_fn = build_est_network_log_eye,
# # #         start_range = nm_start_range,
# # #         bounds = nm_bounds,
# # #         anchor_all = anchor_all,
# # #         ignore_self_tran = ignore_self_tran,
# # #         binary = binary
# # #     )
# # #     
# # #     p_hat <- nm_out$best$p_opt
# # #     loss_hat <- nm_out$best$value
# # #     
# # #     # residuals
# # #     resid <- p_hat - p_true
# # #     
# # #     tibble::tibble(
# # #         trial = trial_id,
# # #         p_true_log = p_true[1],
# # #         p_true_eye = p_true[2],
# # #         p_hat_log = p_hat[1],
# # #         p_hat_eye = p_hat[2],
# # #         resid_log = resid[1],
# # #         resid_eye = resid[2],
# # #         abs_err_log = abs(resid[1]),
# # #         abs_err_eye = abs(resid[2]),
# # #         loss_hat = loss_hat,
# # #         nm_best_convergence = nm_out$best$convergence,
# # #         nm_best_feval = nm_out$best$feval,
# # #         nm_best_niter = nm_out$best$niter
# # #     )
# # # }
# # # 
# # # # ---- run many trials
# # # rq3_run <- function(n_trials,
# # #                     G_input, full_context, code_names,
# # #                     param_bounds,
# # #                     nm_start_range,
# # #                     nm_bounds,
# # #                     n_nm_reps = 200,
# # #                     anchor_all = TRUE,
# # #                     ignore_self_tran = FALSE,
# # #                     binary = TRUE,
# # #                     seed = 1) {
# # #     set.seed(seed)
# # #     
# # #     out <- vector("list", n_trials)
# # #     for (t in seq_len(n_trials)) {
# # #         out[[t]] <- rq3_one_trial(
# # #             trial_id = t,
# # #             G_input = G_input,
# # #             full_context = full_context,
# # #             code_names = code_names,
# # #             param_bounds = param_bounds,
# # #             nm_start_range = nm_start_range,
# # #             nm_bounds = nm_bounds,
# # #             n_nm_reps = n_nm_reps,
# # #             anchor_all = anchor_all,
# # #             ignore_self_tran = ignore_self_tran,
# # #             binary = binary
# # #         )
# # #     }
# # #     
# # #     dplyr::bind_rows(out)
# # # }
# # # 
# # # # 
# # # # run_rq3_parameter_recovery <- function(
# # # #         G_input,
# # # #         full_context,
# # # #         code_names,
# # # #         p_log_grid,
# # # #         p_eye_grid,
# # # #         n_runs_max = 200,
# # # #         range_max = 20,
# # # #         output_runs_path = "output/rq3_runs.csv",
# # # #         output_summary_path = "output/rq3_summary.csv",
# # # #         ignore_self_tran = TRUE,
# # # #         binary = TRUE,
# # # #         penalty = 1e6,
# # # #         seed = 123
# # # # ) {
# # # #     set.seed(seed)
# # # #     
# # # #     message("RQ3: parameter recovery with early stopping at loss == 0")
# # # #     
# # # #     # Build contexts once
# # # #     local_contexts <- get_local_contexts(G_input, full_context)
# # # #     
# # # #     # Prepare output holders (clean schemas)
# # # #     all_runs <- data.frame(
# # # #         row_type = character(),
# # # #         condition_id = integer(),
# # # #         p_log_true = numeric(),
# # # #         p_eye_true = numeric(),
# # # #         restart_id = integer(),
# # # #         p0_log = numeric(),
# # # #         p0_eye = numeric(),
# # # #         p_log = numeric(),
# # # #         p_eye = numeric(),
# # # #         interpretation_residual = numeric(),
# # # #         runtime_sec = numeric(),
# # # #         stringsAsFactors = FALSE
# # # #     )
# # # #     
# # # #     summaries <- data.frame(
# # # #         row_type = character(),
# # # #         condition_id = integer(),
# # # #         p_log_true = numeric(),
# # # #         p_eye_true = numeric(),
# # # #         recovered_p_log = numeric(),
# # # #         recovered_p_eye = numeric(),
# # # #         best_loss = numeric(),
# # # #         n_restarts_used = integer(),
# # # #         runtime_total_sec = numeric(),
# # # #         success_zero_loss = logical(),
# # # #         stringsAsFactors = FALSE
# # # #     )
# # # #     
# # # #     # Bounds and random start range
# # # #     start_range <- c(0, range_max)
# # # #     bounds <- c(0, range_max)
# # # #     
# # # #     dir.create(dirname(output_runs_path), showWarnings = FALSE, recursive = TRUE)
# # # #     dir.create(dirname(output_summary_path), showWarnings = FALSE, recursive = TRUE)
# # # #     
# # # #     # helper: incremental save (two files, no binding)
# # # #     save_two_tables <- function() {
# # # #         utils::write.csv(all_runs, output_runs_path, row.names = FALSE)
# # # #         utils::write.csv(summaries, output_summary_path, row.names = FALSE)
# # # #     }
# # # #     
# # # #     condition_id <- 0
# # # #     
# # # #     for (p_log_true in p_log_grid) {
# # # #         for (p_eye_true in p_eye_grid) {
# # # #             condition_id <- condition_id + 1
# # # #             message(sprintf(
# # # #                 "RQ3 condition %d: p_log_true=%.4f, p_eye_true=%.4f",
# # # #                 condition_id, p_log_true, p_eye_true
# # # #             ))
# # # #             
# # # #             # Synthetic ground truth from known parameters
# # # #             gt_N_star <- get_estimated_network(
# # # #                 p_log = p_log_true,
# # # #                 p_eye = p_eye_true,
# # # #                 g_input = G_input,
# # # #                 local_contexts = local_contexts,
# # # #                 code_names = code_names,
# # # #                 ignore_self_tran = ignore_self_tran,
# # # #                 binary = binary
# # # #             )
# # # #             
# # # #             best_loss <- Inf
# # # #             best_p <- c(NA_real_, NA_real_)
# # # #             best_restart <- NA_integer_
# # # #             
# # # #             t0_cond <- Sys.time()
# # # #             
# # # #             for (r in seq_len(n_runs_max)) {
# # # #                 message(sprintf("  restart %d / %d", r, n_runs_max))
# # # #                 t_start <- Sys.time()
# # # #                 
# # # #                 one <- run_nm_once(
# # # #                     G_input = G_input,
# # # #                     gt_N = gt_N_star,
# # # #                     full_context = full_context,
# # # #                     code_names = code_names,
# # # #                     build_estimated_network_fn = build_est_network_log_eye,
# # # #                     start_range = start_range,
# # # #                     bounds = bounds,
# # # #                     penalty = penalty,
# # # #                     ignore_self_tran = ignore_self_tran,
# # # #                     binary = binary
# # # #                 )
# # # #                 
# # # #                 t_end <- Sys.time()
# # # #                 elapsed <- as.numeric(difftime(t_end, t_start, units = "secs"))
# # # #                 
# # # #                 this_row <- data.frame(
# # # #                     row_type = "run",
# # # #                     condition_id = condition_id,
# # # #                     p_log_true = p_log_true,
# # # #                     p_eye_true = p_eye_true,
# # # #                     restart_id = r,
# # # #                     p0_log = one$p0[1],
# # # #                     p0_eye = one$p0[2],
# # # #                     p_log = one$p_opt[1],
# # # #                     p_eye = one$p_opt[2],
# # # #                     interpretation_residual = one$value,
# # # #                     runtime_sec = elapsed,
# # # #                     stringsAsFactors = FALSE
# # # #                 )
# # # #                 
# # # #                 all_runs <- dplyr::bind_rows(all_runs, this_row)
# # # #                 
# # # #                 # Update best
# # # #                 if (is.finite(one$value) && one$value < best_loss) {
# # # #                     best_loss <- one$value
# # # #                     best_p <- one$p_opt
# # # #                     best_restart <- r
# # # #                 }
# # # #                 
# # # #                 # Incremental save after each restart (optional but safe)
# # # #                 save_two_tables()
# # # #                 
# # # #                 # Early stop
# # # #                 if (is.finite(one$value) && one$value == 0) {
# # # #                     message(sprintf("  early stop: loss == 0 at restart %d", r))
# # # #                     break
# # # #                 }
# # # #             }
# # # #             
# # # #             t1_cond <- Sys.time()
# # # #             runtime_total <- as.numeric(difftime(t1_cond, t0_cond, units = "secs"))
# # # #             
# # # #             summary_row <- data.frame(
# # # #                 row_type = "summary",
# # # #                 condition_id = condition_id,
# # # #                 p_log_true = p_log_true,
# # # #                 p_eye_true = p_eye_true,
# # # #                 recovered_p_log = best_p[1],
# # # #                 recovered_p_eye = best_p[2],
# # # #                 best_loss = best_loss,
# # # #                 n_restarts_used = ifelse(is.na(best_restart), n_runs_max, best_restart),
# # # #                 runtime_total_sec = runtime_total,
# # # #                 success_zero_loss = is.finite(best_loss) && best_loss == 0,
# # # #                 stringsAsFactors = FALSE
# # # #             )
# # # #             
# # # #             summaries <- dplyr::bind_rows(summaries, summary_row)
# # # #             
# # # #             # Save after each condition
# # # #             save_two_tables()
# # # #         }
# # # #     }
# # # #     
# # # #     message("✅ RQ3 results saved to: ", output_runs_path, " and ", output_summary_path)
# # # #     invisible(list(all_runs = all_runs, summaries = summaries))
# # # # }
