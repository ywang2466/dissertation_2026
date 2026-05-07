library(readr)
df <- read_csv("output/rq4/rq4_anchor_size.csv")

library(dplyr)
library(tidyr)
library(ggplot2)

plot_ci_by_n_anchors <- function(df,
                                 conf_level = 0.95,
                                 p_log_star = 4.085311716,
                                 p_eye_star = 2.838956852,
                                 title = "Stability of Optimized Window Lengths by Number of Anchors") {
    
    alpha <- 1 - conf_level
    z <- qnorm(1 - alpha / 2)
    
    ci_summary <- df %>%
        group_by(m_anchors) %>%
        summarise(
            n = n(),
            
            p_log_mean = mean(p_log, na.rm = TRUE),
            p_log_sd   = sd(p_log, na.rm = TRUE),
            p_log_se   = p_log_sd / sqrt(n),
            p_log_ci_lower = p_log_mean - z * p_log_se,
            p_log_ci_upper = p_log_mean + z * p_log_se,
            
            p_eye_mean = mean(p_eye, na.rm = TRUE),
            p_eye_sd   = sd(p_eye, na.rm = TRUE),
            p_eye_se   = p_eye_sd / sqrt(n),
            p_eye_ci_lower = p_eye_mean - z * p_eye_se,
            p_eye_ci_upper = p_eye_mean + z * p_eye_se,
            .groups = "drop"
        )
    
    ci_long <- ci_summary %>%
        select(
            m_anchors,
            p_log_mean, p_log_ci_lower, p_log_ci_upper,
            p_eye_mean, p_eye_ci_lower, p_eye_ci_upper
        ) %>%
        pivot_longer(
            cols = -m_anchors,
            names_to = c("mode", ".value"),
            names_pattern = "(p_log|p_eye)_(.*)"
        ) %>%
        mutate(
            mode = recode(mode, p_log = "log", p_eye = "eye"),
            m_anchors = factor(m_anchors, levels = sort(unique(df$m_anchors)))
        )
    
    dodge_w <- 0.3
    
    ggplot(ci_long, aes(x = m_anchors, y = mean, color = mode, group = mode)) +
        geom_point(position = position_dodge(width = dodge_w), size = 3) +
        geom_errorbar(
            aes(ymin = ci_lower, ymax = ci_upper),
            width = 0.15,
            position = position_dodge(width = dodge_w),
            linewidth = 0.8
        ) +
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
            x = "Number of Anchors",
            y = "Estimated Window Length (seconds)",
            color = "Modality",
            title = title
        ) +
        theme_gray() +
        theme(
            panel.grid.minor = element_blank(),
            legend.position = "right",
            plot.title = element_text(size = 30, face = "bold"),
            axis.title.x = element_text(size = 30),
            axis.title.y = element_text(size = 30),
            axis.text.x  = element_text(size = 30),
            axis.text.y  = element_text(size = 30),
            legend.title = element_text(size = 30),
            legend.text  = element_text(size = 30)
        )
}

# Example usage:
# df <- readr::read_csv("output/rq4_anchor_size_distribution.csv")
plot_ci_by_n_anchors(
    df,
    conf_level = 0.95,
    p_log_star = 4.085311716,
    p_eye_star = 2.838956852,
    title = "Stability of Optimized Window Lengths by Number of Anchors"
)




library(dplyr)
library(tidyr)
library(ggplot2)

plot_box_by_n_anchors <- function(df,
                                  p_log_star = 4.085311716,
                                  p_eye_star = 2.838956852,
                                  title = "Distribution of Optimized Window Lengths by Number of Anchors") {
    
    df_long <- df %>%
        select(m_anchors, p_log, p_eye) %>%
        pivot_longer(
            cols = c(p_log, p_eye),
            names_to = "mode",
            values_to = "value"
        ) %>%
        mutate(
            mode = recode(mode, p_log = "log", p_eye = "eye"),
            m_anchors = factor(m_anchors, levels = sort(unique(m_anchors)))
        )
    
    ggplot(df_long, aes(x = m_anchors, y = value, fill = mode)) +
        geom_boxplot(position = position_dodge(width = 0.75), width = 0.6) +
        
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
        
        scale_fill_manual(values = c(log = "#00BFC4", eye = "#F8766D")) +
        
        labs(
            x = "Number of Anchors",
            y = "Estimated Window Length (seconds)",
            fill = "Modality",
            title = title
        ) +
        
        theme_gray() +
        theme(
            panel.grid.minor = element_blank(),
            legend.position = "right",
            plot.title = element_text(size = 30, face = "bold"),
            axis.title.x = element_text(size = 30),
            axis.title.y = element_text(size = 30),
            axis.text.x  = element_text(size = 30),
            axis.text.y  = element_text(size = 30),
            legend.title = element_text(size = 30),
            legend.text  = element_text(size = 30)
        )
}

# run
plot_box_by_n_anchors(df)



