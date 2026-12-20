# 02_plot.R
# Draws the power curves from results/power_grid.csv.
#
# Run from the repository root after 01_simulate.R:  Rscript R/02_plot.R

library(ggplot2)

results <- read.csv("results/power_grid.csv")

plot_data <- subset(results, delta == 0.5)
plot_data$carry_label <- factor(
  paste0("Carryover = ", plot_data$carry_frac * 100, "% of effect"),
  levels = paste0("Carryover = ", c(0, 25, 50), "% of effect")
)
plot_data$rho_label <- paste0("Correlation = ", plot_data$rho)

p <- ggplot(plot_data,
            aes(x = n_total, y = power, color = design, shape = design)) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  facet_grid(rho_label ~ carry_label) +
  scale_color_manual(values = c(Crossover = "#1b6ca8", Parallel = "#d1495b")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_x_continuous(breaks = seq(20, 60, 10)) +
  labs(
    title = "Power of crossover vs. parallel designs (standardized effect = 0.5)",
    subtitle = "5,000 simulated trials per point; two-sided alpha = 0.05; dashed line marks 80% power",
    x = "Total participants",
    y = "Power",
    color = NULL, shape = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/power_curves.png", p, width = 9, height = 5.5, dpi = 200)
