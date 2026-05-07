# df <- read.csv("output/rq3/res_rq3_all_range.csv")
df <- read.csv("output/rq3_result_100.csv")

df <- head(df,300)

library(ggplot2)
library(tidyverse)

rho <- 0.34

df <- df %>%
    mutate(
        true_norm = sqrt(p_true_log^2 + p_true_eye^2),
        hat_norm  = sqrt(p_opt_log^2 + p_opt_eye^2),
        more_optimized = hat_norm < true_norm,
        close_enough = abs(p_true_log - p_opt_log) <= rho & abs(p_true_eye - p_opt_eye)  <= rho,
        recovered = best_loss == 0 & (close_enough | more_optimized),
        recovered_label = ifelse(recovered, "Recovered", "Not Recovered")
    )
ggplot(df) +
    geom_segment(
        aes(
            x = p_true_log, y = p_true_eye,
            xend = p_opt_log, yend = p_opt_eye,
            color = recovered_label
        ),
        alpha = 0.18,
        linewidth = 0.35,
        arrow = arrow(length = unit(0.08, "inches"), type = "closed")
    ) +
    geom_point(
        aes(
            x = p_true_log, y = p_true_eye,
            color = recovered_label
        ),
        size = 2.0,
        alpha = 0.8
    ) +
    scale_color_manual(
        values = c(
            "Not Recovered" = "#BDBDBD",
            "Recovered" = "#43B28C"
        )
    ) +
    labs(
        x = "True log window (p_true_log)",
        y = "True eye window (p_true_eye)",
        color = "Recovery error"
    ) +
    theme_minimal(base_size = 13)


df %>%
    mutate(
        zero_loss = best_loss == 0,
        accurate_recovery =
            abs(p_opt_log - p_true_log) < 0.34 &
            abs(p_opt_eye - p_true_eye) < 0.34,
        more_optimized =
            p_opt_log^2 + p_true_log^2 >
            p_opt_eye^2 + p_true_eye^2
    ) %>%
    summarise(
        total_cases = n(),
        zero_loss_cases = sum(zero_loss),
        accurate_recovery = sum(zero_loss & accurate_recovery),
        more_optimized = sum(zero_loss & more_optimized)
    )

accurate_case <- df %>%
    filter(
        best_loss == 0,
        abs(p_opt_log - p_true_log) < 0.34,
        abs(p_opt_eye - p_true_eye) < 0.34
    )

accurate_case

# df <- read.csv("output/rq3/res_rq3_all_range.csv")
# 
# library(ggplot2)
# library(tidyverse)
# library(grid)
# 
# rho <- 0.34
# 
# df <- df %>%
#     mutate(
#         true_norm = sqrt(p_true_log^2 + p_true_eye^2),
#         hat_norm  = sqrt(p_hat_log^2 + p_hat_eye^2),
#         more_optimized = hat_norm < true_norm,
#         close_enough = abs_err_log <= rho & abs_err_eye <= rho,
#         recovered = loss_hat == 0 & (close_enough | more_optimized),
#         recovered_label = ifelse(recovered, "Recovered", "Not Recovered")
#     )
# 
# ggplot(df) +
#     geom_segment(
#         aes(
#             x = p_true_log, y = p_true_eye,
#             xend = p_hat_log, yend = p_hat_eye,
#             color = recovered_label
#         ),
#         alpha = 0.35,
#         linewidth = 0.5,
#         arrow = arrow(length = unit(0.10, "inches"), type = "closed")
#     ) +
#     geom_point(
#         aes(
#             x = p_true_log, y = p_true_eye,
#             color = recovered_label
#         ),
#         size = 2.3,
#         alpha = 0.75
#     ) +
#     geom_point(
#         aes(x = p_hat_log, y = p_hat_eye),
#         color = "black",
#         size = 1.2,
#         alpha = 0.45
#     ) +
#     # geom_vline(
#     #     xintercept = 82.4,
#     #     linetype = "dashed",
#     #     color = "#F8766D",
#     #     linewidth = 0.8
#     # ) +
#     # geom_hline(
#     #     yintercept = 82.4,
#     #     linetype = "dashed",
#     #     color = "#F8766D",
#     #     linewidth = 0.8
#     # ) +
#     scale_color_manual(
#         values = c(
#             "Not Recovered" = "#BDBDBD",
#             "Recovered" = "#43B28C"
#         )
#     ) +
#     labs(
#         x = "True log window (p_true_log)",
#         y = "True eye window (p_true_eye)",
#         color = "Recovery error"
#     ) +
#     coord_cartesian(xlim = c(0, 700), ylim = c(0, 700)) +
#     theme_minimal(base_size = 13) +
#     theme(
#         panel.grid.major = element_line(color = "#D9D9D9", linewidth = 0.5),
#         panel.grid.minor = element_blank(),
#         legend.position = "right"
#     )
# 
# 
# ggplot(df) +
#     geom_segment(
#         aes(
#             x = p_true_log, y = p_true_eye,
#             xend = p_hat_log, yend = p_hat_eye,
#             color = recovered_label
#         ),
#         alpha = 0.18,
#         linewidth = 0.35,
#         arrow = arrow(length = unit(0.08, "inches"), type = "closed")
#     ) +
#     geom_point(
#         aes(
#             x = p_true_log, y = p_true_eye,
#             color = recovered_label
#         ),
#         size = 2.0,
#         alpha = 0.8
#     ) +
#     scale_color_manual(
#         values = c(
#             "Not Recovered" = "#BDBDBD",
#             "Recovered" = "#43B28C"
#         )
#     ) +
#     labs(
#         x = "True log window (p_true_log)",
#         y = "True eye window (p_true_eye)",
#         color = "Recovery error"
#     ) +
#     theme_minimal(base_size = 13)