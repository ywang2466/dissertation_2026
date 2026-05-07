####### RQ2
### Part.1 plot the optimized distribution of introducing human errors for 10%, 20%, and 1% and 2%. 
# human_error_10_20_percent <- read_csv("output/rq2_iter_30_nstarts_30_range_1_20_err_0.1&0.2.csv")
# human_error_1_2_percent <- read_csv("output/rq2_iter_30_nstarts_30_range_1_20_err_0.01&0.02.csv") %>% 
# filter(error_rate == 0.01 |error_rate == 0.02 )
# human_error_10_20_1_2_percent <- rbind(human_error_10_20_percent, human_error_1_2_percent)

# human_error_0.001 <- read.csv("output/rq2_error_simulations_0.001.csv")
# human_error_0.01 <- read.csv("output/rq2_error_simulations_0.01.csv")
# human_error_0.1_0.2 <- read.csv("output/rq2_error_simulations_0.1_0.2_sample_10.csv")
# human_error_new <- read.csv("output/rq2_error_simulations.csv")
# 
# human_error_10_20_1_0.1_percent <- rbind(human_error_0.001, human_error_0.01, human_error_0.1_0.2, human_error_new)
# 
# # human_error_10_20_1_0.1_percent <- human_error_10_20_1_0.1_percent[human_error_10_20_1_0.1_percent$error_rate %in% c(0.001, 0.01, 0.1, 0.2),]
# # human_error_10_20_1_0.1_percent <- human_error_10_20_1_0.1_percent[human_error_10_20_1_0.1_percent$error_rate >= 0.1 & human_error_10_20_1_0.1_percent$error_rate < 0.5,]
# # human_error_10_20_1_0.1_percent <- human_error_10_20_1_0.1_percent[human_error_10_20_1_0.1_percent$error_rate >= 0.5,]
# human_error_10_20_1_0.1_percent <- human_error_10_20_1_0.1_percent[human_error_10_20_1_0.1_percent$error_rate >= 0.1,]

plot_ci_by_error_rate <- function(df,
                                  conf_level = 0.95,
                                  p_log_star = 4.085311716,
                                  p_eye_star = 2.838956852,
                                  title) {
    
    alpha <- 1 - conf_level
    z <- qnorm(1 - alpha / 2)
    
    ci_summary <- df %>%
        dplyr::group_by(error_rate) %>%
        dplyr::summarise(
            n = dplyr::n(),
            
            p_log_mean = mean(p_log),
            p_log_sd   = sd(p_log),
            p_log_se   = p_log_sd / sqrt(n),
            p_log_ci_lower = p_log_mean - z * p_log_se,
            p_log_ci_upper = p_log_mean + z * p_log_se,
            
            p_eye_mean = mean(p_eye),
            p_eye_sd   = sd(p_eye),
            p_eye_se   = p_eye_sd / sqrt(n),
            p_eye_ci_lower = p_eye_mean - z * p_eye_se,
            p_eye_ci_upper = p_eye_mean + z * p_eye_se,
            .groups = "drop"
        )
    
    ci_long <- ci_summary %>%
        dplyr::select(
            error_rate,
            p_log_mean, p_log_ci_lower, p_log_ci_upper,
            p_eye_mean, p_eye_ci_lower, p_eye_ci_upper
        ) %>%
        tidyr::pivot_longer(
            cols = -error_rate,
            names_to = c("mode", ".value"),
            names_pattern = "(p_log|p_eye)_(.*)"
        ) %>%
        dplyr::mutate(
            mode = dplyr::recode(mode, p_log = "log", p_eye = "eye"),
            error_rate = factor(error_rate)
        )
    
    # two red reference points per error_rate, dodged by mode
    # ref_points <- ci_long %>%
    #     dplyr::distinct(error_rate, mode) %>%
    #     dplyr::mutate(
    #         mean = ifelse(mode == "log", p_log_star, p_eye_star)
    #     )
    
    dodge_w <- 0.3
    
    ggplot(ci_long, aes(x = error_rate, y = mean, color = mode, group = mode)) +
        geom_point(
            position = position_dodge(width = dodge_w),
            size = 3
        ) +
        geom_errorbar(
            aes(ymin = ci_lower, ymax = ci_upper),
            width = 0.15,
            position = position_dodge(width = dodge_w),
            linewidth = 0.8
        ) +
        # RED points, but still dodged by mode using the same grouping
        # geom_point(
        #     data = ref_points,
        #     aes(x = error_rate, y = mean, group = mode),
        #     position = position_dodge(width = dodge_w),
        #     inherit.aes = FALSE,
        #     color = "red",
        #     size = 3
        # ) +
        geom_hline(
            yintercept = p_log_star,
            linetype = "dashed",
            linewidth = 0.8,
            color = "#00BFC4"
        ) +
        geom_hline(
            yintercept = p_eye_star,
            linetype = "dashed",
            linewidth = 0.8,
            color = "#F8766D"
        ) +
        scale_color_manual(values = c(log = "#00BFC4", eye = "#F8766D")) +
        labs(
            x = "Annotation Error Rate",
            y = "Estimated Window Length (seconds)",
            color = "Modality",
            # title = sprintf("%s (CI = %.0f%%)", title, conf_level * 100)
            title = title
        ) +
        theme_gray() +
        theme(
            panel.grid.minor = element_blank(),
            legend.position = "right"
        )+ theme(
            plot.title = element_text(size = 30, face = "bold"),
            axis.title.x = element_text(size = 30),
            axis.title.y = element_text(size = 30),
            axis.text.x  = element_text(size = 30),
            axis.text.y  = element_text(size = 30),
            legend.title = element_text(size = 30),
            legend.text  = element_text(size = 30),
            panel.grid.minor = element_blank()
        )
    
}

human_error_10_20_1_0.1_percent <- read.csv("output/rq2_output.csv")
# write.csv(human_error_10_20_1_0.1_percent, file = "output/rq2/rq2_0.1_0.9.csv")
plot_ci_by_error_rate(
    human_error_10_20_1_0.1_percent,
    conf_level = 0.95,
    p_log_star = 4.085311716,
    p_eye_star = 2.838956852, 
    title = "Robustness of Optimized Window Lengths to Annotation Error"
)


# FP
rq2_FP <- read.csv("output/rq2/rq2_error_simulations_FP.csv")
plot_ci_by_error_rate(
    rq2_FP,
    conf_level = 0.95,
    p_log_star = 4.085311716,
    p_eye_star = 2.838956852, 
    title = "Robustness of Optimized Window Lengths to False Positive Annotation Error (flip 0 to 1)"
)

# FN
rq2_FN <- read.csv("output/rq2/rq2_error_simulations_FN.csv")
plot_ci_by_error_rate(
    rq2_FN,
    conf_level = 0.95,
    p_log_star = 4.085311716,
    p_eye_star = 2.838956852, 
    title = "Robustness of Optimized Window Lengths to False Negative Annotation Error (flip 1 to 0)"
    
)

