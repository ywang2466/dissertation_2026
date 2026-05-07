library(dplyr)
df_per_anchor <- read.csv("output/per_anchor_repeated_best.csv")

df_per_anchor <- df_per_anchor[df_per_anchor$interpretation_residual == 0,]
df_per_anchor$vec_length <- sqrt(df_per_anchor$p_log ^ 2 + df_per_anchor$p_eye ^ 2)
df_per_anchor

df_min_vec_per_anchor <- df_per_anchor %>%
    group_by(Unique_id) %>%
    slice_min(
        order_by = vec_length,
        n = 1,
        with_ties = FALSE
    ) %>%
    ungroup()
df_min_vec_per_anchor


df_plot <- df_min_vec_per_anchor %>%
    mutate(
        # is_outlier = (p_log > 80 | p_eye > 60)
        is_outlier = (p_log > 80 )
    )
library(ggplot2)
library(ggrepel)

ggplot(df_plot, aes(x = p_log, y = p_eye)) +
    geom_point(size = 2.5, alpha = 0.75) +
    geom_text_repel(
        data = df_plot %>% filter(is_outlier),
        aes(
            label = paste0(
                "ID ", Unique_id,
                "\n(",
                round(p_log, 1), ", ",
                round(p_eye, 2), ")"
            )
        ),
        color = "red",
        size = 4,
        box.padding = 0.5,
        point.padding = 0.4,
        min.segment.length = 0,
        max.overlaps = Inf
    ) +
    labs(
        x = "p_log (seconds)",
        y = "p_eye (seconds)",
        title = "Shortest Optimized Windows per Anchor"
    ) +
    theme_gray(base_size = 14) +
    theme(
        panel.grid.minor = element_blank()
    )


# 
# 
# df_zoom <- df_plot[df_plot$is_outlier == FALSE,]
# df_zoom <- df_zoom %>%
#     mutate(
#         is_zoomed_outlier = (p_log > 15 | p_eye > 20)
#     )
# library(ggplot2)
# library(ggrepel)
# 
# ggplot(df_zoom, aes(x = p_log, y = p_eye)) +
#     geom_point(size = 2.5, alpha = 0.75) +
#     geom_text_repel(
#         data = df_zoom %>% filter(is_zoomed_outlier),
#         aes(label = Unique_id),
#         color = "red",
#         size = 4,
#         box.padding = 0.4,
#         point.padding = 0.3,
#         min.segment.length = 0,
#         max.overlaps = Inf
#     ) +
#     labs(
#         x = "p_log (seconds)",
#         y = "p_eye (seconds)",
#         title = "Shortest Optimized Windows per Anchor",
#         subtitle = "Outliers defined as p_log > 15 or p_eye > 20"
#     ) +
#     theme_gray(base_size = 14) +
#     theme(panel.grid.minor = element_blank())
