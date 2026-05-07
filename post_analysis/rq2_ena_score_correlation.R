# ============================================================
# rq2_correlations.R
# Loop through all rows in df_all_errors, compute ONA scores,
# correlate with the no-error baseline, and store as a new column.
# ============================================================

library(readr)
library(dplyr)
library(rENA)
library(tma)
library(ona)
library(ggplot2)
# ------------------------------------------------------------
# Inputs
# ------------------------------------------------------------
p_log_star <- 4.085311716
p_eye_star <- 2.838956852

input_file <- "output/rq2/rq2_output.csv"
# input_file <- "output/rq2/rq2_error_simulations_FN.csv"
# input_file <- "output/rq2/rq2_error_simulations_FN.csv"


df_all_errors <- read_csv(input_file) %>% as.data.frame()
data <- read.csv("data/multimodal_dataset.csv")

# NOTE: this script assumes code_names exists in your environment.
# If not, define it here, e.g.:
# code_names <- c("A", "B", "C")

# ------------------------------------------------------------
# Context model + tensor template
# ------------------------------------------------------------
ena.contexts <- tma::contexts(
    x = data,
    units = c("PlayerID", "StuckID", "Learned", "LevelID"),
    hoo_rules = tma::rules(
        PlayerID %in% UNIT$PlayerID &
            StuckID %in% UNIT$StuckID &
            Learned %in% UNIT$Learned &
            LevelID %in% UNIT$LevelID
    ),
    split_rules = function(unit, unit_context) {
        split(unit_context, by = c("PlayerID", "StuckID", "Learned", "LevelID"))
    }
)

win_weights_template <- tma::context_tensor(
    data,
    sender_cols = NULL,
    receiver_cols = NULL,
    mode_column = "modality",
    default_window = 7,
    default_weight = 1
)

# ------------------------------------------------------------
# ONA scores helper
# ------------------------------------------------------------
make_ona_scores <- function(p_log, p_eye, ena.contexts, win_weights_template, code_names) {
    win_weights <- win_weights_template
    win_weights["log", "window"] <- p_log
    win_weights["eye", "window"] <- p_eye
    
    ena.accum <- tma::accumulate(
        context_model = ena.contexts,
        tensor = win_weights,
        time_column = "Start",
        codes = code_names,
        ordered = TRUE
    )
    
    set <- model(ena.accum)
    as.matrix(set$points)
}

# ------------------------------------------------------------
# Baseline (no error) scores, computed once
# ------------------------------------------------------------
without_error <- make_ona_scores(
    p_log = p_log_star,
    p_eye = p_eye_star,
    ena.contexts = ena.contexts,
    win_weights_template = win_weights_template,
    code_names = code_names
)

base_vec <- as.vector(without_error)

# ------------------------------------------------------------
# Loop through all rows and compute correlations
# ------------------------------------------------------------
df_all_errors$cor_without_error_with_error <- vapply(
    seq_len(nrow(df_all_errors)),
    function(i) {
        with_error <- make_ona_scores(
            p_log = df_all_errors$p_log[i],
            p_eye = df_all_errors$p_eye[i],
            ena.contexts = ena.contexts,
            win_weights_template = win_weights_template,
            code_names = code_names
        )
        cor(base_vec, as.vector(with_error))
    },
    numeric(1)
)


ggplot(df_all_errors,
       aes(x = factor(error_rate),
           y = cor_without_error_with_error)) +
    geom_boxplot(outlier.size = 1.2, fill = "#66c2a5") +
    labs(
        x = "Edge flip rate",
        y = "Correlation with no-error ONA solution"
    ) +
    theme_minimal()

df_summary <- df_all_errors %>%
    group_by(error_rate) %>%
    summarise(
        mean_cor = mean(cor_without_error_with_error, na.rm = TRUE),
        sd_cor   = sd(cor_without_error_with_error, na.rm = TRUE),
        n = n(),
        se = sd_cor / sqrt(n),
        ci_lower = mean_cor - 1.96 * se,
        ci_upper = mean_cor + 1.96 * se,
        .groups = "drop"
    )
ggplot(df_summary,
       aes(x = error_rate, y = mean_cor)) +
    # geom_line(color = "#1b9e77", linewidth = 1) +
    geom_point(color = "#1b9e77", size = 2.5) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                  width = 0.02,
                  linewidth = 0.8) +
    labs(
        x = "Edge flip rate",
        y = "Mean correlation with no-error solution"
    ) +
    theme_minimal()

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------
write_csv(
    as_tibble(df_all_errors),
    paste0(input_file,"_with_cor.csv")
)
# library(rENA)
# library(tma)
# library(ona)
# 
# make_ona_scores <- function(p_log, p_eye, data, ena.contexts, win_weights){
#     win_weights["log", "window"] <- p_log
#     win_weights["eye", "window"] <- p_eye
#     
#     codes = code_names
#     
#     
#     ena.accum <- tma::accumulate(
#         context_model = ena.contexts, tensor = win_weights, time_column = "Start", codes = code_names, ordered = TRUE
#     )
#     set <- model(ena.accum)
#     return(as.matrix(set$points))
# }
# 
# p_log_star = 4.085311716
# p_eye_star = 2.838956852
# 
# df_all_errors <- read_csv("output/rq2/rq2_0.1_0.9.csv") %>% as.data.frame()
# df_all_errors
# 
# data <- read.csv("data/multimodal_dataset.csv")
# 
# ena.contexts = tma::contexts(
#     x = data,
#     units = c("PlayerID", "StuckID", "Learned", "LevelID"), 
#     hoo_rules = tma::rules(
#         PlayerID %in% UNIT$PlayerID & 
#             StuckID %in% UNIT$StuckID & 
#             Learned %in% UNIT$Learned & 
#             LevelID %in% UNIT$LevelID
#     ),
#     split_rules = function(unit, unit_context) {
#         split(unit_context, by = c("PlayerID", "StuckID", "Learned", "LevelID"))
#     })
# win_weights = tma::context_tensor(data, 
#                                   sender_cols = NULL, 
#                                   receiver_cols = NULL,
#                                   mode_column = "modality",
#                                   default_window = 7, 
#                                   default_weight = 1) 
# 
# 
# without_error <- make_ona_scores(p_log_star, p_eye_star, data, ena.contexts, win_weights)
# with_error <- make_ona_scores(df_all_errors[250,]$p_log, df_all_errors[250,]$p_eye, data, ena.contexts, win_weights)
# cor_without_error_with_error <- cor(as.vector(without_error), as.vector(with_error))
# 
# 

