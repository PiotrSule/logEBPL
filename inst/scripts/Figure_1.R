library(ggplot2)
library(patchwork)

library(LogEBPL)

out_dir <- if (dir.exists("inst")) {
  "inst/output"
} else if (dir.exists("../inst")) {
  "../inst/output"
} else if (basename(getwd()) == "scripts" && dir.exists("../output")) {
  "../output"
} else {
  "output"
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Helper function to generate smooth grids avoiding singularity at x = m
make_grid <- function(xmin, xmax, m, n = 400) {
  sort(c(seq(xmin, m - 1e-4, length.out = n), seq(m + 1e-4, xmax, length.out = n)))
}

pal4 <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7")

# --- PANEL (a): Unimodal Asymmetry (a = 1.0 and a = 1.3, varying b & sigma) ---
g_a <- make_grid(0.1, 8.0, m = 2.0)
p_a_list <- list(
  list(m = 2.0, s = 0.45, a = 1.0, b = 0.5, lbl = "a=1.0, b=0.5 (strong right tail)"),
  list(m = 2.0, s = 0.45, a = 1.0, b = 1.0, lbl = "a=1.0, b=1.0 (symmetric log-Laplace)"),
  list(m = 2.0, s = 0.45, a = 1.0, b = 2.5, lbl = "a=1.0, b=2.5 (shifted right peak)"),
  list(m = 2.0, s = 0.55, a = 1.3, b = 0.3, lbl = "a=1.3, b=0.3 (left-concentrated)")
)
df_a <- do.call(rbind, lapply(p_a_list, function(p) {
  data.frame(x = g_a, pdf = dlogEBPL(g_a, p$m, p$s, p$a, p$b), Curve = p$lbl)
}))
df_a$Curve <- factor(df_a$Curve, levels = sapply(p_a_list, `[[`, "lbl"))

plot_a <- ggplot(df_a, aes(x = x, y = pdf, color = Curve, linetype = Curve)) +
  geom_line(linewidth = 0.95) +
  scale_color_manual(values = pal4) +
  theme_bw(base_size = 10) +
  labs(title = "(a) Unimodal Skewness Regimes (m = 2)", x = "x", y = "Density f(x)") +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

# --- PANEL (b): Sharp Spike Regimes for Price Relatives (0 < a < 1, m = 1) ---
g_b <- make_grid(0.55, 1.65, m = 1.0)
p_b_list <- list(
  list(m = 1.0, s = 0.20, a = 0.55, b = 1.0, lbl = "a=0.55, b=1.0 (symmetric spike)"),
  list(m = 1.0, s = 0.20, a = 0.75, b = 0.6, lbl = "a=0.75, b=0.6 (downward-skewed)"),
  list(m = 1.0, s = 0.20, a = 0.75, b = 1.8, lbl = "a=0.75, b=1.8 (upward-skewed)"),
  list(m = 1.0, s = 0.15, a = 0.85, b = 1.2, lbl = "a=0.85, b=1.2 (tight concentration)")
)
df_b <- do.call(rbind, lapply(p_b_list, function(p) {
  data.frame(x = g_b, pdf = dlogEBPL(g_b, p$m, p$s, p$a, p$b), Curve = p$lbl)
}))
df_b$Curve <- factor(df_b$Curve, levels = sapply(p_b_list, `[[`, "lbl"))

plot_b <- ggplot(df_b, aes(x = x, y = pdf, color = Curve, linetype = Curve)) +
  geom_line(linewidth = 0.95) +
  geom_vline(xintercept = 1.0, linetype = "dotted", color = "grey50") +
  coord_cartesian(ylim = c(0, 4.5)) +
  scale_color_manual(values = pal4) +
  theme_bw(base_size = 10) +
  labs(title = "(b) Sharp-Peak Price Relative Regimes (m = 1)", x = "x", y = "Density f(x)") +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

# --- PANEL (c): Bimodal with Dominant Lower Mode (a > 1, b < 1) ---
g_c <- make_grid(2.5, 22.0, m = 10.0)
p_c_list <- list(
  list(m = 10.0, s = 0.35, a = 1.8, b = 0.25, lbl = "a=1.8, b=0.25 (strong lower mode)"),
  list(m = 10.0, s = 0.35, a = 2.0, b = 0.50, lbl = "a=2.0, b=0.50 (asymmetric twin peaks)"),
  list(m = 10.0, s = 0.30, a = 2.4, b = 0.70, lbl = "a=2.4, b=0.70 (deep valley, b < 1)"),
  list(m = 10.0, s = 0.40, a = 1.5, b = 0.40, lbl = "a=1.5, b=0.40 (wide lower cluster)")
)
df_c <- do.call(rbind, lapply(p_c_list, function(p) {
  data.frame(x = g_c, pdf = dlogEBPL(g_c, p$m, p$s, p$a, p$b), Curve = p$lbl)
}))
df_c$Curve <- factor(df_c$Curve, levels = sapply(p_c_list, `[[`, "lbl"))

plot_c <- ggplot(df_c, aes(x = x, y = pdf, color = Curve, linetype = Curve)) +
  geom_line(linewidth = 0.95) +
  geom_vline(xintercept = 10.0, linetype = "dotted", color = "grey50") +
  scale_color_manual(values = pal4) +
  theme_bw(base_size = 10) +
  labs(title = "(c) Bimodal: Dominant Lower Mode (b < 1, m = 10)", x = "x", y = "Density f(x)") +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

# --- PANEL (d): Bimodal with Dominant Upper Mode (a > 1, b > 1) ---
g_d <- make_grid(3.5, 24.0, m = 10.0)
p_d_list <- list(
  list(m = 10.0, s = 0.35, a = 1.8, b = 1.6, lbl = "a=1.8, b=1.6 (moderate upper mode)"),
  list(m = 10.0, s = 0.35, a = 2.0, b = 2.8, lbl = "a=2.0, b=2.8 (dominant regular mode)"),
  list(m = 10.0, s = 0.30, a = 2.5, b = 3.5, lbl = "a=2.5, b=3.5 (sharp upper peak)"),
  list(m = 10.0, s = 0.42, a = 1.6, b = 2.2, lbl = "a=1.6, b=2.2 (heavy upper tail)")
)
df_d <- do.call(rbind, lapply(p_d_list, function(p) {
  data.frame(x = g_d, pdf = dlogEBPL(g_d, p$m, p$s, p$a, p$b), Curve = p$lbl)
}))
df_d$Curve <- factor(df_d$Curve, levels = sapply(p_d_list, `[[`, "lbl"))

plot_d <- ggplot(df_d, aes(x = x, y = pdf, color = Curve, linetype = Curve)) +
  geom_line(linewidth = 0.95) +
  geom_vline(xintercept = 10.0, linetype = "dotted", color = "grey50") +
  scale_color_manual(values = pal4) +
  theme_bw(base_size = 10) +
  labs(title = "(d) Bimodal: Dominant Upper Mode (b > 1, m = 10)", x = "x", y = "Density f(x)") +
  theme(legend.position = "bottom", legend.title = element_blank()) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

# Combine all 4 panels into one publication-ready figure
gallery_plot <- (plot_a | plot_b) / (plot_c | plot_d) +
  plot_annotation(
    title = "Shape Flexibility of the Log-EBPL(m, sigma, a, b). Probability Density Function",
    theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5))
  )

out_file <- file.path(out_dir, "Figure_1.pdf")
ggsave(out_file, plot = gallery_plot, width = 12.0, height = 9.2, dpi = 300)
print(gallery_plot)
message("Figure saved to file: ", out_file)

