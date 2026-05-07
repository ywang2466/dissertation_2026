library(tidyverse)

# ============================================================
# 1️⃣ Load data and compute L2 norm
# ============================================================

boot_df <- read.csv("output/bootstrap_anchors.csv")
library(tidyverse)

# ============================================================
# Step 1. Load data and compute L2 norm
# ============================================================

# If boot_df is already in your environment, skip this line
# boot_df <- read.csv("output/rq1_bootstrap_results.csv")

boot_df <- boot_df %>%
    mutate(l2_norm = sqrt(p_log^2 + p_eye^2))
# write.csv(boot_df, "output/bootstrap_anchors.csv")
# ============================================================
# Step 2. Select lowest L2 norm per bootstrap iteration
# ============================================================

boot_minL2 <- boot_df %>%
    group_by(boot_iter) %>%
    slice_min(order_by = l2_norm, n = 1, with_ties = FALSE) %>%
    ungroup()

# Sanity check
cat("✅ Number of unique bootstraps retained:", nrow(boot_minL2), "\n")

library(tidyverse)

# Assuming your final 50-row tibble is named boot_minL2

# 1️⃣ Reshape data for plotting
boot_long <- boot_minL2 %>%
    select(p_log, p_eye) %>%
    pivot_longer(cols = everything(),
                 names_to = "parameter",
                 values_to = "value")

# 2️⃣ Plot side-by-side boxplots
ggplot(boot_long, aes(x = parameter, y = value, fill = parameter)) +
    geom_boxplot(alpha = 0.6, width = 0.5, outlier.shape = 21, outlier.size = 2) +
    geom_jitter(width = 0.15, alpha = 0.5, color = "black", size = 1.5) +
    stat_summary(fun = mean, geom = "point", shape = 4, size = 4, stroke = 1.3, color = "red") +
    labs(
        title = "Distribution of Optimized QPT Parameters (Minimal L2 per Bootstrap)",
        subtitle = "Each box shows median, IQR, and outliers across 50 bootstraps",
        x = "",
        y = "Optimized window length (seconds)"
    ) +
    scale_fill_manual(values = c("p_log" = "#377EB8", "p_eye" = "#E41A1C")) +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none")

# 2️⃣ Compute descriptive statistics + 95% confidence intervals
boot_summary <- boot_long %>%
    group_by(parameter) %>%
    summarise(
        mean = mean(value, na.rm = TRUE),
        sd = sd(value, na.rm = TRUE),
        n = n(),
        se = sd / sqrt(n),
        lower_95 = mean - qt(0.975, df = n - 1) * se,
        upper_95 = mean + qt(0.975, df = n - 1) * se,
        .groups = "drop"
    )

print(boot_summary)
