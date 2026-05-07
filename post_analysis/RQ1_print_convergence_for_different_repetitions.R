library(dplyr)
library(purrr)
library(tidyr)
library(ggplot2)


####### RQ1
### Part.1 Print the convergence for initial range 0 ~ 20 seconds

# -----------------------------
# Load and sort by run_id
# -----------------------------
df <- read.csv("output/rq1/rq1_range_0_86_sample_3000.csv") %>%
    arrange(run_id)

# helper: tie break rule
# 1) smallest interpretation_residual
# 2) if tie, smallest vector length sqrt(p_log^2 + p_eye^2)
pick_best_row <- function(block_df) {
    block_df %>%
        mutate(vec_len = sqrt(p_log^2 + p_eye^2)) %>%
        arrange(interpretation_residual, vec_len) %>%
        slice(1) %>%
        select(-vec_len)
}

# ------------------------------------------------------------
# summarize repeated NM with repetition = R
# using ONLY first N_prefix rows (in run_id order)
# ------------------------------------------------------------
summarize_restarts_prefix <- function(df_sorted, R, N_prefix) {
    # browser()
    if (N_prefix > nrow(df_sorted)) stop("N_prefix exceeds available rows.")
    if (N_prefix %% R != 0) stop("N_prefix must be divisible by R to form equal blocks.")
    
    n_blocks <- N_prefix / R
    
    df_use <- df_sorted %>%
        slice(1:N_prefix) %>%
        mutate(
            block_id = rep(seq_len(n_blocks), each = R),
            within_block = rep(seq_len(R), times = n_blocks)
        )
    
    out <- df_use %>%
        group_by(block_id) %>%
        group_modify(~ pick_best_row(.x)) %>%
        ungroup() %>%
        mutate(
            repetition = R,
            n_blocks = n_blocks,
            n_prefix = N_prefix
        )
    
    out
}

# ------------------------------------------------------------
# Your design:
# r = 10 uses first 300
# r = 20 uses first 600
# ...
# r = 100 uses first 3000
# ------------------------------------------------------------
reps <- seq(5, 100, by = 5)
# reps <- seq(1, 5, by = 1)
prefix_sizes <- reps * 30

rq1_best_list <- map2(reps, prefix_sizes, ~ summarize_restarts_prefix(df, .x, .y))
names(rq1_best_list) <- paste0("rep_", reps)

# sanity check
blocks_check <- map_dfr(rq1_best_list, ~ distinct(.x, repetition, n_blocks, n_prefix))
print(blocks_check)

# Combine for plotting
df_all <- bind_rows(rq1_best_list) %>%
    select(repetition, block_id, p_log, p_eye, interpretation_residual, runtime_sec, n_prefix)

df_plot <- df_all %>%
    select(repetition, p_log, p_eye) %>%
    pivot_longer(
        cols = c(p_eye, p_log),
        names_to = "mode",
        values_to = "wlp_sec"
    ) %>%
    mutate(
        mode = recode(mode, p_eye = "eye", p_log = "log"),
        repetition = factor(repetition, levels = reps)
    )

# ------------------------------------------------------------
# Plot (your exact styling)
# ------------------------------------------------------------
ggplot(df_plot, aes(x = repetition, y = wlp_sec, fill = mode)) +
    geom_boxplot(
        position = position_dodge(width = 0.8),
        width = 0.65,
        outlier.colour = "black",
        outlier.size = 2
    ) +
    scale_fill_manual(values = c(eye = "#F8766D", log = "#00BFC4")) +
    labs(
        x = "Number of Repetitions for Nelder-Mead Optimization with Random Starts",
        y = "Optimized WLPs in Seconds for Two Modalities",
        fill = "mode"
    ) +
    theme_gray(base_size = 16) +  # increases overall font size
    theme(
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 18),
        panel.grid.minor = element_blank()
    )

library(dplyr)

ci_by_r <- df_plot %>%
    group_by(repetition, mode) %>%
    summarise(
        n = sum(!is.na(wlp_sec)),
        mean = mean(wlp_sec, na.rm = TRUE),
        sd = sd(wlp_sec, na.rm = TRUE),
        se = sd / sqrt(n),
        tcrit = qt(0.975, df = pmax(n - 1, 1)),
        ci_lower = mean - tcrit * se,
        ci_upper = mean + tcrit * se,
        .groups = "drop"
    ) %>%
    arrange(repetition, mode)

ci_by_r

View(ci_by_r)
write.csv(ci_by_r, "output/rq1_95_ci.csv")

library(ggplot2)

dodge_w <- 0.5

ggplot(ci_by_r, aes(x = repetition, color = mode)) +
    
    geom_linerange(
        aes(ymin = ci_lower, ymax = ci_upper),
        position = position_dodge(width = dodge_w),
        linewidth = 3
    ) +
    
    scale_color_manual(
        values = c(eye = "#F8766D", log = "#00BFC4")
    ) +
    
    labs(
        x = "Number of Repetitions (r)",
        y = "95% Confidence Interval (seconds)",
        color = "Modality",
        title = "95% Confidence Intervals of Optimized Window Lengths Across r"
    ) +
    
    theme_gray(base_size = 14) +
    theme(
        panel.grid.minor = element_blank(),
        legend.position = "right"
    )


### Part.2 Does computational efficiency vary for different initial random start range? 
# (1) first least residual reached, 
# (2) ave. calculation time for least residual reached (round up), 
# (3) Ave. seconds for least residual reached

# df_20 <- read.csv("output/rq1_range_1_20_iter_3000.csv") %>%
#     arrange(run_id) %>%
#     head(1000)
# df_60 <- read.csv("output/rq1_range_1_60_iter_1000.csv")
# df_max <- read.csv("output/rq1_range_1_max_iter_1000.csv")
# 
# # First least residual reached
# arrange(df_20, interpretation_residual)[1,1]
# arrange(df_60, interpretation_residual)[1,1]
# arrange(df_max, interpretation_residual)[1,1]
# 
# # Total least residual reached
# df_20 %>% filter(df_20$interpretation_residual == min(df_20$interpretation_residual)) %>% nrow()
# df_60 %>% filter(df_60$interpretation_residual == min(df_60$interpretation_residual)) %>% nrow()
# df_max %>% filter(df_max$interpretation_residual == min(df_max$interpretation_residual)) %>% nrow()
# 
# # Ave. repetition number for least residual reached per 1000 runs of N-M
# df_20_ave_time <- round(1000 / (df_20 %>% filter(df_20$interpretation_residual == min(df_20$interpretation_residual)) %>% nrow()))
# df_60_ave_time <- round(1000 / (df_60 %>% filter(df_60$interpretation_residual == min(df_60$interpretation_residual)) %>% nrow()))
# df_max_ave_time <- round(1000 / (df_max %>% filter(df_max$interpretation_residual == min(df_max$interpretation_residual)) %>% nrow()))
# 
# # Ave. seconds each repetition
# round(mean(df_20$runtime_sec),1)
# round(mean(df_60$runtime_sec),1)
# round(mean(df_max$runtime_sec),1)
# 
# # Ave. seconds each repetition
# round(mean(df_20$runtime_sec) * df_20_ave_time,1)
# round(mean(df_60$runtime_sec) * df_60_ave_time,1)
# round(mean(df_max$runtime_sec) * df_max_ave_time,1)
# 
# round((mean(df_20$runtime_sec) * df_20_ave_time)/60)
# round((mean(df_60$runtime_sec) * df_60_ave_time)/60)
# round((mean(df_max$runtime_sec) * df_max_ave_time)/60)

