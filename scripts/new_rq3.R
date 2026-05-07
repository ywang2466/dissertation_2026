### Run experiments with different anchor numbers
library(tidyverse)
library(tma)
library(dplyr)

source("R/core_functions.R")

empirical_truth_df <- read.csv("data/human_identified_anchor_networks_100.csv")
mm_df <- read.csv("data/multimodal_dataset.csv")
mm_df$samplable <- ifelse(rowSums(mm_df[,code_names]) > 0, TRUE, FALSE)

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

gt_N <- get_ground_truth_network(empirical_truth_df, code_names)
anchor_ids <- mm_df[mm_df$samplable == TRUE,]$unique_index
gt_N_zero <- gt_N |>
    dplyr::filter(Unique_id %in% anchor_ids) |>
    dplyr::mutate(N = 0)

p_true <- c(4.09,2.84)

gt_N_zero <- gt_N[0, ]  # keep columns, remove all rows

gt_N_zero <- data.frame(
    Unique_id = anchor_ids,
    matrix(
        0,
        nrow = length(anchor_ids),
        ncol = ncol(gt_N) - 1,
        dimnames = list(NULL, names(gt_N)[-1])
    ),
    check.names = FALSE
)

local_contexts <- get_local_contexts(gt_N_zero, full_context)
source("R/core_functions.R")
# gt_N_zero <- head(gt_N_zero, 1)
# local_contexts <- local_contexts[[1]]
gt_sim <- get_estimated_network(p_log = p_true[1], p_eye = p_true[2], g_input = gt_N_zero,
                                local_contexts = local_contexts, code_names = code_names,
                                ignore_self_tran = ignore_self_tran, binary = TRUE)
View(gt_sim)

# initialization <- 679.899
initialization <- 82.4

run_anchor_trials <- function(
        gt_sim,
        full_context,
        code_names,
        anchor = 10,
        run = 30,
        n_repeats = 40,
        save_every = 5,
        out_file = "output/anchor_trials.csv",
        start_range = c(0.001, 82.4),
        bounds = c(0.001, 82.4),
        penalty = 1e6,
        anchor_all = TRUE,
        ignore_self_tran = FALSE,
        binary = TRUE,
        seed = NULL
) {
    
    if (!is.null(seed)) set.seed(seed)
    
    results_list <- vector("list", run)
    
    for (run_id in seq_len(run)) {
        
        # ------------------------------------
        # sample anchors
        # ------------------------------------
        gt_N_sample <- gt_sim %>%
            dplyr::sample_n(size = anchor, replace = FALSE) %>%
            dplyr::arrange(Unique_id)
        
        # ------------------------------------
        # 40 Nelder–Mead runs
        # ------------------------------------
        nm_results <- purrr::map_dfr(seq_len(n_repeats), function(rep_id) {
            
            out <- run_nm_once(
                G_input = gt_N_sample,
                gt_N = gt_N_sample,
                full_context = full_context,
                code_names = code_names,
                build_estimated_network_fn = build_est_network_log_eye,
                start_range = start_range,
                bounds = bounds,
                penalty = penalty,
                anchor_all = anchor_all,
                ignore_self_tran = ignore_self_tran,
                binary = binary
            )
            
            tibble::tibble(
                run = run_id,
                repetition = rep_id,
                p0_log = out$p0[1],
                p0_eye = out$p0[2],
                p_opt_log = out$p_opt[1],
                p_opt_eye = out$p_opt[2],
                loss = out$value,
                feval = out$feval,
                niter = out$niter,
                convergence = out$convergence
            )
        })
        
        nm_results$vec_len <- sqrt(nm_results$p_opt_log^2 + nm_results$p_opt_eye^2)
        
        best_nm <- nm_results %>%
            dplyr::arrange(loss, vec_len) %>%
            dplyr::slice(1)
        
        results_list[[run_id]] <- best_nm
        
        # ------------------------------------
        # save progress every 5 runs
        # ------------------------------------
        if (run_id %% save_every == 0) {
            partial_results <- dplyr::bind_rows(results_list[1:run_id])
            readr::write_csv(partial_results, out_file)
            message("Saved progress at run ", run_id)
        }
    }
    
    final_results <- dplyr::bind_rows(results_list)
    
    readr::write_csv(final_results, out_file)
    
    final_results
}
# anchor sizes to test
anchor_grid <- seq(210,250,10)

all_results <- purrr::map_dfr(anchor_grid, function(anchor_size) {
    
    message("Running anchor size: ", anchor_size)
    
    res <- run_anchor_trials(
        gt_sim = gt_sim,
        full_context = full_context,
        code_names = code_names,
        anchor = anchor_size,
        run = 30,
        n_repeats = 100,
        save_every = 5,
        out_file = paste0("output/rq_sim_anchor", anchor_size, "_second_10_run30.csv"),
        seed = 1345
    )
    
    res$anchor <- anchor_size
    
    res
})

### visualize with anchor numbers as an x-axis and loss (estimates) as y axis
# df <- read.csv("output/rq_sim_anchor10_run30.csv")
# anchor_number <- stringr::str_extract("rq_sim_anchor10_run30.csv", "\\d+") %>% as.numeric()
# 
# df <- df %>% mutate(anchor_number = anchor_number)

library(tidyverse)
path <- "output/"

# 
# # find all anchor result files
files <- list.files(
    path = path,
    pattern = "rq_sim_anchor[0-9]+_run30\\.csv",
    full.names = TRUE
)

# read and combine
all_results <- purrr::map_dfr(files, function(f) {
    
    anchor_num <- stringr::str_extract(basename(f), "(?<=anchor)[0-9]+") %>%
        as.numeric()
    
    readr::read_csv(f, show_col_types = FALSE) %>%
        dplyr::mutate(anchor_number = anchor_num)
}) %>%
    arrange(anchor_number, run)

# View(all_results)
# all_results <- head(all_results, 16*30)


# ------- CI assume normality ------- #
library(dplyr)
library(tidyr)
library(ggplot2)

# ------------------------------------------------------------
# 1. Compute mean and 95% CI by anchor number
# ------------------------------------------------------------
ci_df <- all_results %>%
    group_by(anchor_number) %>%
    summarise(
        mean_log = mean(p_opt_log, na.rm = TRUE),
        sd_log = sd(p_opt_log, na.rm = TRUE),
        n_log = sum(!is.na(p_opt_log)),
        lower_log = mean_log - 1.96 * sd_log / sqrt(n_log),
        upper_log = mean_log + 1.96 * sd_log / sqrt(n_log),
        
        mean_eye = mean(p_opt_eye, na.rm = TRUE),
        sd_eye = sd(p_opt_eye, na.rm = TRUE),
        n_eye = sum(!is.na(p_opt_eye)),
        lower_eye = mean_eye - 1.96 * sd_eye / sqrt(n_eye),
        upper_eye = mean_eye + 1.96 * sd_eye / sqrt(n_eye),
        
        .groups = "drop"
    ) %>%
    arrange(anchor_number)

# ------------------------------------------------------------
# 2. Convert to long format
# ------------------------------------------------------------
ci_long <- bind_rows(
    ci_df %>%
        transmute(
            anchor_number,
            Modality = "eye",
            mean = mean_eye,
            lower = lower_eye,
            upper = upper_eye
        ),
    ci_df %>%
        transmute(
            anchor_number,
            Modality = "log",
            mean = mean_log,
            lower = lower_log,
            upper = upper_log
        )
)

# ------------------------------------------------------------
# 3. Plot points + error bars
# ------------------------------------------------------------
scale_x_continuous(
    breaks = sort(unique(ci_long$anchor_number))
)
ggplot(
    ci_long,
    aes(
        x = anchor_number,
        y = mean,
        color = Modality
    )
) +
    geom_hline(yintercept = 2.84, linetype = "dashed") +
    geom_hline(yintercept = 4.08, linetype = "dashed") +
    geom_point(
        position = position_dodge(width = 3),
        size = 2
    ) +
    geom_errorbar(
        aes(ymin = lower, ymax = upper),
        position = position_dodge(width = 3),
        width = 2
    ) +
    scale_x_continuous(breaks = seq(10, 170, by = 10)) +
    labs(
        x = "Number of Anchors",
        y = "Estimated Window Length (seconds)",
        color = "Modality"
    ) +
    theme_minimal(base_size = 18)

# ------- IQR ------- #
library(dplyr)
library(tidyr)
library(ggplot2)

# ------------------------------------------------------------
# 1. Convert to long format (raw values, not summary)
# ------------------------------------------------------------
iqr_long <- all_results %>%
    select(anchor_number, p_opt_log, p_opt_eye) %>%
    pivot_longer(
        cols = c(p_opt_log, p_opt_eye),
        names_to = "Modality",
        values_to = "window_length"
    ) %>%
    mutate(
        Modality = recode(
            Modality,
            p_opt_log = "log",
            p_opt_eye = "eye"
        )
    )

# ------------------------------------------------------------
# 2. Boxplot (IQR visualization)
# ------------------------------------------------------------
ggplot(
    iqr_long,
    aes(
        x = factor(anchor_number),
        y = window_length,
        fill = Modality
    )
) +
    geom_boxplot(
        position = position_dodge(width = 0.8),
        outlier.alpha = 0.3
    ) +
    geom_hline(yintercept = 2.84, linetype = "dashed") +
    geom_hline(yintercept = 4.08, linetype = "dashed") +
    labs(
        x = "Number of Anchors",
        y = "Estimated Window Length (seconds)",
        fill = "Modality"
    ) +
    theme_minimal(base_size = 18)

# ------- CI  ------- #
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)

# ------------------------------------------------------------
# 0. Bootstrap CI helper
# ------------------------------------------------------------
bootstrap_mean_ci <- function(x, n_boot = 2000, conf = 0.95) {
    x <- x[!is.na(x)]

    if (length(x) == 0) {
        return(c(lower = NA_real_, upper = NA_real_))
    }

    boot_means <- replicate(n_boot, mean(sample(x, size = length(x), replace = TRUE)))

    alpha <- (1 - conf) / 2
    qs <- quantile(boot_means, probs = c(alpha, 1 - alpha), na.rm = TRUE)

    c(lower = unname(qs[1]), upper = unname(qs[2]))
}

# ------------------------------------------------------------
# 1. Compute mean and bootstrap 95% CI by anchor number
# ------------------------------------------------------------
set.seed(1345)

boot_ci_df <- all_results %>%
    group_by(anchor_number) %>%
    summarise(
        mean_log = mean(p_opt_log, na.rm = TRUE),
        ci_log = list(bootstrap_mean_ci(p_opt_log, n_boot = 2000, conf = 0.95)),

        mean_eye = mean(p_opt_eye, na.rm = TRUE),
        ci_eye = list(bootstrap_mean_ci(p_opt_eye, n_boot = 2000, conf = 0.95)),

        .groups = "drop"
    ) %>%
    mutate(
        lower_log = map_dbl(ci_log, 1),
        upper_log = map_dbl(ci_log, 2),
        lower_eye = map_dbl(ci_eye, 1),
        upper_eye = map_dbl(ci_eye, 2)
    ) %>%
    select(
        anchor_number,
        mean_log, lower_log, upper_log,
        mean_eye, lower_eye, upper_eye
    ) %>%
    arrange(anchor_number)

print(boot_ci_df)

# ------------------------------------------------------------
# 2. Convert to long format
# ------------------------------------------------------------
boot_ci_long <- bind_rows(
    boot_ci_df %>%
        transmute(
            anchor_number,
            Modality = "eye",
            mean = mean_eye,
            lower = lower_eye,
            upper = upper_eye
        ),
    boot_ci_df %>%
        transmute(
            anchor_number,
            Modality = "log",
            mean = mean_log,
            lower = lower_log,
            upper = upper_log
        )
)

print(boot_ci_long)

# ------------------------------------------------------------
# 3. Plot points + bootstrap CI error bars
# ------------------------------------------------------------
ggplot(
    boot_ci_long,
    aes(
        x = anchor_number,
        y = mean,
        color = Modality
    )
) +
    geom_hline(yintercept = 2.84, linetype = "dashed") +
    geom_hline(yintercept = 4.08, linetype = "dashed") +
    geom_point(
        position = position_dodge(width = 3),
        size = 2
    ) +
    geom_errorbar(
        aes(ymin = lower, ymax = upper),
        position = position_dodge(width = 3),
        width = 2
    ) +
    scale_x_continuous(breaks = sort(unique(boot_ci_long$anchor_number))) +
    labs(
        x = "Number of Anchors",
        y = "Estimated Window Length (seconds)",
        color = "Modality"
    ) +
    theme_minimal(base_size = 18)

