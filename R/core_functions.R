# ============================================================
# core_functions.R — Updated for tma 2025 API
# General utilities + loss + Nelder–Mead runner (no bootstrap)
# ============================================================

library(tidyverse)
library(Metrics)
library(dfoptim)
library(tma)

# ------------------------------------------------------------
# 1. Utility: generate code-pair connection names
# ------------------------------------------------------------
get_connection_names <- function(code_names) {
  c(outer(code_names, code_names, paste, sep = " & "))
}

# ------------------------------------------------------------
# 2. Ground-Truth Network Construction (from human annotations)
# ------------------------------------------------------------
get_ground_truth_network <- function(g_input, code_names) {
  if (!("Unique_id" %in% colnames(g_input)) || !("Network.Represent" %in% colnames(g_input))) {
    stop("g_input must contain 'Unique_id' and 'Network.Represent' columns.")
  }
    # browser()
  gt_n <- data.frame(matrix(nrow = 0, ncol = 1 + length(code_names)^2))
  colnames(gt_n) <- c("Unique_id", get_connection_names(code_names))

  for (x in seq_len(nrow(g_input))) {
    temp_matrix <- matrix(
      0,
      nrow = length(code_names),
      ncol = length(code_names),
      dimnames = list(code_names, code_names)
    )

    network_rep_temp <- stringr::str_split(g_input[x, "Network.Represent"], ",")[[1]] |> trimws()
    pairs <- stringr::str_split(network_rep_temp, "&")

    for (i in pairs) {
      i <- rev(trimws(unlist(i)))
      # browser()
      if (length(i) == 2 && all(i %in% code_names)) {
        temp_matrix[i[1], i[2]] <- 1
        # print(temp_matrix)
      }
    }

    gt_n[x, ] <- c(g_input[x, "Unique_id"], as.vector(temp_matrix))
  }

  gt_n <- gt_n %>% mutate(Unique_id = as.numeric(Unique_id))
  gt_n
}

# ------------------------------------------------------------
# 3. Build Local Contexts using New tma Context Object
# ------------------------------------------------------------
get_local_contexts <- function(g_input, context_model) {
  local_contexts <- list()
  context_list <- context_model$model$contexts

  for (i in seq_len(nrow(g_input))) {
    uid <- g_input[i, "Unique_id"]
    found <- FALSE

    for (ctx_name in names(context_list)) {
      ctx <- context_list[[ctx_name]]
      if (uid %in% ctx[[1]]$unique_index) {
        local_contexts[[as.character(uid)]] <- ctx[[1]] %>%
          dplyr::filter(unique_index <= uid) %>%
          as.data.frame()
        found <- TRUE
        break
      }
    }

    if (!found) warning(paste("Unique_id", uid, "not found in any context"))
  }

  local_contexts
}

# ------------------------------------------------------------
# 4. Estimate parameter-induced networks (general, stable columns)
# ------------------------------------------------------------
get_estimated_network <- function(p_log, p_eye, g_input, local_contexts, code_names,
                                  ignore_self_tran = FALSE, binary = TRUE) {
  conn_names <- get_connection_names(code_names)
    # browser()
  est_N <- data.frame(matrix(nrow = 0, ncol = 1 + length(code_names)^2))
  colnames(est_N) <- c("Unique_id", conn_names)

  for (uid_chr in names(local_contexts)) {
    ctx <- local_contexts[[uid_chr]]
    if(is.null(ctx)) {break}
    ctx <- ctx %>% dplyr::arrange(Start, unique_index)
    # browser()
    subset_log <- ctx %>% dplyr::filter(modality == "log")
    subset_eye <- ctx %>% dplyr::filter(modality == "eye")
    t_ref <- max(ctx$Start, na.rm = TRUE)
    if(t_ref - p_log <= 0 ){
        log_keep <- subset_log[subset_log$Start >= (t_ref - t_ref), , drop = FALSE]
    }
    else{
        log_keep <- subset_log[subset_log$Start >= (t_ref - p_log), , drop = FALSE]
    }
    if(t_ref - p_eye <= 0 ){
        eye_keep <- subset_eye[subset_eye$Start >= (t_ref - t_ref), , drop = FALSE]
    }
    else{
        eye_keep <- subset_eye[subset_eye$Start >= (t_ref - p_eye), , drop = FALSE]
    }
    

    combined <- dplyr::bind_rows(
        log_keep,
        eye_keep
    ) %>%
        dplyr::arrange(unique_index)
    if (nrow(ctx[, code_names, drop = FALSE]) == 1){
        ground <- as.numeric(tail(ctx[, code_names, drop = FALSE], 1))
    }else{
        ground <- colSums(as.matrix(head(combined[, code_names, drop = FALSE], -1)))
    }
    response <- as.numeric(tail(ctx[, code_names, drop = FALSE], 1))
    est_n <- matrix(ground, ncol = 1) %*% matrix(response, nrow = 1)
    
    if (binary) est_n <- (est_n > 0) * 1

    uid_num <- suppressWarnings(as.numeric(uid_chr))
    row_vec <- as.vector(est_n)
    names(row_vec) <- conn_names

    est_N <- dplyr::bind_rows(
      est_N,
      data.frame(Unique_id = uid_num, as.list(row_vec), check.names = FALSE)
    )
  }

  est_N
}

# ------------------------------------------------------------
# 5. General loss function (for ANY NM optimization)
# ------------------------------------------------------------
general_loss <- function(
        p,
        G_input,
        gt_N,
        full_context,
        code_names,
        build_estimated_network_fn,
        metric_fn = Metrics::rmse,
        penalty = 1e6,
        anchor_all = TRUE,
        ...
) {
    # browser()
    local_contexts <- get_local_contexts(G_input, full_context)
    
    est_N <- build_estimated_network_fn(
        p = p,
        G_input = G_input,
        local_contexts = local_contexts,
        code_names = code_names,
        ...
    )
    
    merged <- dplyr::inner_join(
        gt_N, est_N,
        by = "Unique_id",
        suffix = c(".gt", ".est")
    )
    
    if (nrow(merged) == 0) return(penalty)
    
    gt_cols  <- grep("\\.gt$",  names(merged), value = TRUE)
    est_cols <- grep("\\.est$", names(merged), value = TRUE)
    
    if (length(gt_cols) == 0 || length(est_cols) == 0) return(penalty)
    
    gt_base  <- sub("\\.gt$",  "", gt_cols)
    est_base <- sub("\\.est$", "", est_cols)
    
    if (!identical(gt_base, est_base)) {
        stop("GT and EST columns are not aligned. Check naming/order before computing loss.")
    }
    
    gt_mat  <- as.matrix(merged[, gt_cols, drop = FALSE])
    est_mat <- as.matrix(merged[, est_cols, drop = FALSE])
    
    if (anyNA(gt_mat) || anyNA(est_mat)) return(penalty)
    
    if (anchor_all) {
        mismatch <- sum(abs(gt_mat - est_mat))
        return(mismatch)
        # lambda <- 1e-4
        # return(mismatch + lambda * sqrt(p[1]^2 + p[2]^2))
        # return(sum(abs(gt_mat - est_mat)))
    } else {
        return(sum(abs(gt_mat[1, ] - est_mat[1, ])))
    }
}


# ------------------------------------------------------------
# 6. One Nelder–Mead run from a random start
# ------------------------------------------------------------
run_nm_once <- function(
        G_input,
        gt_N,
        full_context,
        code_names,
        build_estimated_network_fn,
        start_range,
        bounds,
        metric_fn = Metrics::rmse,
        penalty = 1e6,
        anchor_all = TRUE,
        # ground_truth = FALSE,
        ...
) {
    p0 <- runif(2, start_range[1], start_range[2])
    fn <- function(p) general_loss(
        p = p,
        G_input = G_input,
        gt_N = gt_N,
        full_context = full_context,
        code_names = code_names,
        build_estimated_network_fn = build_estimated_network_fn,
        metric_fn = metric_fn,
        penalty = penalty,
        anchor_all = anchor_all,
        ...
    )
    out <- tryCatch(
        dfoptim::nmkb(fn = fn, par = p0, lower = bounds[1], upper = bounds[2]),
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

# ------------------------------------------------------------
# 7. Convenience builder for your 2-parameter (log, eye) case
# ------------------------------------------------------------
build_est_network_log_eye <- function(p, G_input, local_contexts, code_names,
                                     ignore_self_tran = FALSE, binary = TRUE) {
  get_estimated_network(
    p_log = p[1],
    p_eye = p[2],
    g_input = G_input,
    local_contexts = local_contexts,
    code_names = code_names,
    ignore_self_tran = ignore_self_tran,
    binary = binary
  )
}


