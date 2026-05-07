# ============================================================
# Per-anchor repeated Nelder–Mead, producing 30 best-of-r points per anchor
# For each Unique_id:
#   - for block b = 1..n_blocks:
#       run r NM restarts
#       pick best (min loss), tie break by shortest sqrt(p_log^2 + p_eye^2)
# Output:
#   1) per_anchor_repeated_best.csv   (n_blocks rows per anchor)
#   2) per_anchor_all_restarts.csv    (optional; can be large)
# ============================================================
source("R/core_functions.R")
library(dplyr)
library(tma)
library(stringr)
empirical_truth_df <- read.csv("data/human_identified_anchor_networks_100.csv")
# empirical_truth_df <- head(empirical_truth_df, 2)

# ind_icm <- c(2095, 4200, 411, 493)
# empirical_truth_df <- empirical_truth_df[empirical_truth_df$Unique_id %in% ind_icm,]
empirical_truth_df

G_input <- empirical_truth_df
mm_df <- read.csv("data/multimodal_dataset.csv")

code_names <- colnames(mm_df[, 9:22])
range_max <- max(mm_df$Start, na.rm = TRUE)
# range_max <- 20
# range_max <- 60
# range_max <- 5
# range_max <- max(mm_df$Start, na.rm = TRUE)
# range_max <- 1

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
# as.vector(get_connection_names(code_names))[gt_N==1]


# empirical_truth_df <- read_csv("data/human_identified_anchor_networks.csv")
# # empirical_truth_df <- read_csv("data/human_identified_anchor_networks.csv")
# gt_N <- get_ground_truth_network(empirical_truth_df, code_names)
# # View(human_identified_anchor_networks)
# -----------------------------
# Helper: pick best row within a block (tie break by shortest length)
# -----------------------------
pick_best_row <- function(df_block) {
    df_block %>%
        mutate(vec_len = sqrt(p_log^2 + p_eye^2)) %>%
        arrange(interpretation_residual, vec_len) %>%
        slice(1) %>%
        select(-vec_len)
}

# -----------------------------
# Run repeated NM for ONE anchor, returning n_blocks best-of-r rows
# -----------------------------
optimize_one_anchor_repeated <- function(
        uid,
        G_input,
        gt_N,
        full_context,
        code_names,
        r = r,
        n_blocks = n_blocks,
        range_max = range_max,
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6
) {
    # browser()
    gt_uid <- gt_N %>% filter(Unique_id == uid)
    if (nrow(gt_uid) != 1) return(NULL)
    
    G_uid <- G_input %>% filter(Unique_id == uid)
    if (nrow(G_uid) < 1) return(NULL)
    
    # Build contexts once globally then keep only this uid
    local_contexts_all <- get_local_contexts(G_input, full_context)
    uid_chr <- as.character(uid)
    if (!(uid_chr %in% names(local_contexts_all))) return(NULL)
    local_contexts_uid <- local_contexts_all[uid_chr]
    
    # Custom builder that only returns estimated network row for this uid
    build_est_network_one_uid <- function(p, G_input, local_contexts, code_names,
                                          ignore_self_tran = FALSE, binary = TRUE) {
        build_est_network_log_eye(
            p = p,
            G_input = G_input,
            local_contexts = local_contexts,   # already only this uid
            code_names = code_names,
            ignore_self_tran = ignore_self_tran,
            binary = binary
        ) %>%
            dplyr::filter(Unique_id == uid)
    }
    # What if i use the time elapse as the initial starting range
    # browser()
    
    # start_range <- c(0, 0.000001)
    start_range <- c(0, max(local_contexts_uid[[1]]$Start, na.rm = TRUE))
    # start_range <- c(0, range_max)
    
    bounds <- c(0, range_max)
    # bounds <- c(0, max(local_contexts_uid[[1]]$Start, na.rm = TRUE))
    
    best_rows <- vector("list", n_blocks)
    all_runs <- vector("list", n_blocks)
    
    for (b in seq_len(n_blocks)) {
        # print(b)
        block_runs <- vector("list", r)
        
        for (j in seq_len(r)) {
            # print(j)
            one <- run_nm_once(
                G_input = G_uid,
                gt_N = gt_uid,
                full_context = full_context,
                code_names = code_names,
                build_estimated_network_fn = build_est_network_one_uid,
                start_range = start_range,
                bounds = bounds,
                penalty = penalty,
                ignore_self_tran = ignore_self_tran,
                binary = binary
            )
            
            block_runs[[j]] <- data.frame(
                Unique_id = uid,
                block_id = b,
                restart_id = j,
                p0_log = one$p0[1],
                p0_eye = one$p0[2],
                p_log  = one$p_opt[1],
                p_eye  = one$p_opt[2],
                interpretation_residual = one$value,
                stringsAsFactors = FALSE
            )
        }
        
        df_block <- bind_rows(block_runs)
        all_runs[[b]] <- df_block
        
        best_rows[[b]] <- pick_best_row(df_block) %>%
            mutate(
                r = r,
                n_blocks = n_blocks
            )
    }
    
    list(
        best = bind_rows(best_rows),
        runs = bind_rows(all_runs)
    )
}

# -----------------------------
# Main driver: per-anchor repeated NM
# -----------------------------
run_per_anchor_repeated_nm <- function(
        G_input,
        gt_N,
        full_context,
        code_names,
        r = r,
        n_blocks = n_blocks,
        range_max = range_max,
        output_best_path = "output/per_anchor_repeated_best.csv",
        output_runs_path = NULL,  # set to a file path if you want all restarts saved
        ignore_self_tran = FALSE,
        binary = TRUE,
        penalty = 1e6,
        save_every = 5            # incremental save every N anchors
) {
    uids <- gt_N$Unique_id
    
    
    best_list <- list()
    runs_list <- list()
    
    for (i in seq_along(uids)) {
        uid <- uids[i]
        print(uid)
        message(sprintf("Per-anchor repeated NM: %d / %d (Unique_id = %s)", i, length(uids), uid))
        
        out <- optimize_one_anchor_repeated(
            uid = uid,
            G_input = G_input,
            gt_N = gt_N,
            full_context = full_context,
            code_names = code_names,
            r = r,
            n_blocks = n_blocks,
            range_max = range_max,
            ignore_self_tran = ignore_self_tran,
            binary = binary,
            penalty = penalty
        )
        
        if (is.null(out)) next
        
        best_list[[length(best_list) + 1]] <- out$best
        
        if (!is.null(output_runs_path)) {
            runs_list[[length(runs_list) + 1]] <- out$runs
        }
        
        # incremental save
        if (i %% save_every == 0 || i == length(uids)) {
            best_df <- bind_rows(best_list)
            dir.create(dirname(output_best_path), showWarnings = FALSE, recursive = TRUE)
            write.csv(best_df, output_best_path, row.names = FALSE)
            
            if (!is.null(output_runs_path)) {
                runs_df <- bind_rows(runs_list)
                dir.create(dirname(output_runs_path), showWarnings = FALSE, recursive = TRUE)
                write.csv(runs_df, output_runs_path, row.names = FALSE)
            }
        }
    }
    
    best_df <- bind_rows(best_list)
    runs_df <- if (!is.null(output_runs_path)) bind_rows(runs_list) else NULL
    
    invisible(list(best = best_df, runs = runs_df))
}

# -----------------------------
# Example calls
# -----------------------------
out_anchor <- run_per_anchor_repeated_nm(
    G_input = empirical_truth_df,
    gt_N = gt_N,
    full_context = full_context,
    code_names = code_names,
    r = 10,
    n_blocks = 30,
    range_max = range_max,
    output_best_path = "output/per_anchor_repeated_best.csv",
    output_runs_path = "output/per_anchor_all_restarts.csv"   # set "output/per_anchor_all_restarts.csv" if wanted
)

# out_anchor
# View(out_anchor)
# out_anchor <- read.csv("output/per_anchor_repeated_best.csv")
# original_order <- unique(empirical_truth_df$Unique_id)
out_anchor$best %>%
    group_by(Unique_id) %>%
    summarise(
        ever_zero = any(interpretation_residual == 0),
        .groups = "drop"
    ) %>%
    filter(!ever_zero)
