#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
})

dir.create("paper/assets", recursive = TRUE, showWarnings = FALSE)

read_csv_safe <- function(path, ...) {
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA", "NaN"))
  for (nm in names(df)) {
    if (is.character(df[[nm]])) {
      u <- unique(na.omit(df[[nm]]))
      if (length(u) > 0 && all(u %in% c("True", "False", "TRUE", "FALSE"))) {
        df[[nm]] <- tolower(df[[nm]]) == "true"
      }
    }
  }
  as_tibble(df)
}

# -----------------------------------------------------------------------------
# Shared Political Analysis ggplot2 theme and palette
# -----------------------------------------------------------------------------
COL_BLUE   <- "#1b5e91"   # Proposed C3/C4; Forced-choice conjoint
COL_RED    <- "#c0392b"   # Abadie CCV / lme4; Accent / Toral
COL_AMBER  <- "#d97706"   # Abadie TSCB; Rating conjoint
COL_TEAL   <- "#0f766e"   # Non-conjoint RM; Heterogeneity ratio
COL_PURPLE <- "#6d28d9"   # Single-profile conjoint; Moderator R2
COL_GRAY   <- "#94a3b8"   # Neutral / null
COL_DARK   <- "#1e293b"
COL_MUTED  <- "#475569"

theme_pa <- function(base_size = 10) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      plot.background   = element_rect(fill = "white", color = NA),
      panel.background  = element_rect(fill = "white", color = NA),
      panel.grid.major  = element_line(color = "#e6ebf0", linewidth = 0.45),
      panel.grid.minor  = element_blank(),
      axis.line         = element_line(color = "#475569", linewidth = 0.55),
      axis.ticks        = element_line(color = "#475569", linewidth = 0.45),
      axis.text         = element_text(color = "#334155", size = base_size * 0.88),
      axis.title        = element_text(color = COL_DARK, size = base_size * 0.96, face = "plain"),
      plot.title        = element_text(color = COL_DARK, size = base_size * 1.04, face = "bold", hjust = 0, margin = margin(b = 6)),
      plot.subtitle     = element_text(color = COL_MUTED, size = base_size * 0.88, hjust = 0, margin = margin(b = 6)),
      strip.text        = element_text(color = COL_DARK, size = base_size * 0.94, face = "bold"),
      strip.background  = element_rect(fill = "#f8fafc", color = "#cbd5e1", linewidth = 0.45),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key        = element_rect(fill = "white", color = NA),
      legend.title      = element_blank(),
      legend.text       = element_text(color = "#334155", size = base_size * 0.84),
      plot.margin       = margin(6, 10, 6, 8)
    )
}

save_grid_pair <- function(draw_fn, stem, width, height) {
  png_path <- file.path("paper/assets", paste0(stem, ".png"))
  svg_path <- file.path("paper/assets", paste0(stem, ".svg"))
  png(png_path, width = width, height = height, units = "in", res = 300, type = "cairo", bg = "white")
  draw_fn()
  dev.off()
  svg(svg_path, width = width, height = height, bg = "white")
  draw_fn()
  dev.off()
  cat(sprintf("Saved %s (%.0f KB) and %s\n", png_path, file.info(png_path)$size / 1024, svg_path))
}

# Helper to map continuous value to discrete grid index coordinates for Figure 1 overlays
interp_pos <- function(val, grid_vals) {
  approx(x = grid_vals, y = seq_along(grid_vals), xout = val, rule = 2)$y
}

# =============================================================================
# FIGURE 1: Finite-Sample Power Map (ggplot2 facet_wrap)
# =============================================================================
pm <- read_csv_safe("sim/results/power_map.csv") %>%
  filter(abs(rho_eps - 0.5) < 1e-9, sigma_tau %in% c(0.15, 0.25, 0.50))

reg <- read_csv_safe("data/registry.csv")

N_vals <- sort(unique(pm$N))
J_vals <- sort(unique(pm$J))

pm <- pm %>%
  mutate(
    j_idx = match(J, J_vals),
    n_idx = match(N, N_vals),
    panel = factor(
      case_when(
        sigma_tau == 0.15 ~ "Small (σ = 0.15; ≈ 7.5 pp binary)",
        sigma_tau == 0.25 ~ "Moderate (σ = 0.25; ≈ 12.5 pp binary)",
        sigma_tau == 0.50 ~ "Large (σ = 0.50; ≈ 25 pp binary)"
      ),
      levels = c(
        "Small (σ = 0.15; ≈ 7.5 pp binary)",
        "Moderate (σ = 0.25; ≈ 12.5 pp binary)",
        "Large (σ = 0.50; ≈ 25 pp binary)"
      )
    ),
    txt_col = ifelse(rej_T >= 0.62, "#111827", "white"),
    lbl = sprintf("%.2f", rej_T)
  )

# Corpus nominal (N, J) and effective-task (N, T) IQR boxes & medians
n_q <- quantile(reg$n_respondents, c(0.25, 0.5, 0.75))
j_q <- quantile(reg$j_rounds_nominal, c(0.25, 0.5, 0.75))
t_q <- quantile(reg$n_tasks_nominal, c(0.25, 0.5, 0.75))

box_df <- tibble(
  type = factor(c("Nominal (N, J) IQR", "Effective (N, T) IQR"),
                levels = c("Nominal (N, J) IQR", "Effective (N, T) IQR")),
  xmin = c(interp_pos(j_q[1], J_vals), interp_pos(t_q[1], J_vals)),
  xmax = c(interp_pos(j_q[3], J_vals), interp_pos(t_q[3], J_vals)),
  ymin = c(interp_pos(n_q[1], N_vals), interp_pos(n_q[1], N_vals)),
  ymax = c(interp_pos(n_q[3], N_vals), interp_pos(n_q[3], N_vals)),
  xmed = c(interp_pos(j_q[2], J_vals), interp_pos(t_q[2], J_vals)),
  ymed = c(interp_pos(n_q[2], N_vals), interp_pos(n_q[2], N_vals))
)

p_fig1 <- ggplot(pm, aes(x = j_idx, y = n_idx)) +
  geom_tile(aes(fill = rej_T), color = "white", linewidth = 0.25) +
  geom_contour(aes(z = rej_T), breaks = 0.80, color = "white", linetype = "solid", linewidth = 0.95) +
  geom_text(aes(label = lbl, color = txt_col), size = 2.6, fontface = "plain", show.legend = FALSE) +
  scale_color_identity() +
  geom_rect(data = box_df %>% filter(type == "Effective (N, T) IQR"),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = NA, color = "#38bdf8", linewidth = 1.15, linetype = "dashed") +
  geom_point(data = box_df %>% filter(type == "Effective (N, T) IQR"),
             aes(x = xmed, y = ymed), inherit.aes = FALSE,
             shape = 23, size = 7.4, fill = NA, color = "#111827", stroke = 2.0) +
  geom_point(data = box_df %>% filter(type == "Effective (N, T) IQR"),
             aes(x = xmed, y = ymed), inherit.aes = FALSE,
             shape = 23, size = 7.4, fill = NA, color = "#38bdf8", stroke = 1.2) +
  facet_wrap(~ panel, nrow = 1) +
  scale_fill_viridis_c(
    option = "viridis", limits = c(0, 1),
    name = "Power (α = 0.05)",
    breaks = seq(0, 1, 0.2),
    guide = guide_colorbar(barwidth = 0.8, barheight = 10, title.position = "top")
  ) +
  scale_x_continuous(breaks = seq_along(J_vals), labels = J_vals, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_along(N_vals), labels = comma(N_vals), expand = c(0, 0)) +
  labs(
    x = "Effective repetitions per respondent (J rounds or T independent tasks)",
    y = "Respondents (N)"
  ) +
  theme_pa(base_size = 9.8) +
  theme(
    panel.grid = element_blank(),
    axis.line  = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 8.6, face = "bold", color = COL_DARK),
    panel.spacing = unit(0.9, "lines")
  )

save_grid_pair(function() {
  print(p_fig1)
}, "fig1_power_map", width = 12.6, height = 4.35)

# =============================================================================
# FIGURE 2: Head-to-Head Monte Carlo Benchmarks (3-panel ggplot2)
# =============================================================================
ccv_raw <- read_csv_safe("sim/results/benchmarks_ccv_boot.csv", show_col_types = FALSE) %>%
  filter(benchmark == "abadie_ccv", q == 1.0) %>%
  mutate(ci_red_pct = (1 - sqrt(mean_V_c3 / mean_V_comp)) * 100)

ccv_j <- ccv_raw %>%
  group_by(J) %>%
  summarise(
    ccv_fallback = mean(ccv_fallback_frac) * 100,
    tscb_undef   = (1 - mean(tscb_defined_rate)) * 100,
    cov_c3       = mean(cov_c3),
    cov_ccv      = mean(cov_comp),
    ci_red_pct   = mean(ci_red_pct),
    .groups = "drop"
  ) %>%
  arrange(J) %>%
  mutate(j_idx = row_number(), j_lbl = as.character(J))

# Panel A data (explicitly distinguishing TSCB run-level non-computability vs CCV respondent-level half-split fallback)
p2a_long <- bind_rows(
  ccv_j %>% transmute(j_idx, j_lbl, method = "Abadie et al. TSCB: undefined runs (%)", val = tscb_undef),
  ccv_j %>% transmute(j_idx, j_lbl, method = "Abadie et al. CCV: respondent fallback (%)", val = ccv_fallback),
  ccv_j %>% transmute(j_idx, j_lbl, method = "Sharpened variance: no splitting (0%)", val = 0)
) %>%
  mutate(method = factor(method, levels = c(
    "Abadie et al. TSCB: undefined runs (%)",
    "Abadie et al. CCV: respondent fallback (%)",
    "Sharpened variance: no splitting (0%)"
  )))

p2a_lbl <- bind_rows(
  ccv_j %>% transmute(
    j_idx, val = tscb_undef,
    lbl = ifelse(tscb_undef >= 99.5, sprintf("%.0f%%", tscb_undef), sprintf("%.1f%%", tscb_undef)),
    col = COL_AMBER,
    nx = c(0, 0, 0.25, 0.26),
    ny = c(-7.5, -7.5, 4.5, 3.0)
  ),
  ccv_j %>% transmute(
    j_idx, val = ccv_fallback,
    lbl = sprintf("%.1f%%", ccv_fallback),
    col = COL_RED,
    nx = c(-0.02, -0.22, 0.24, 0.26),
    ny = c(-7.5, -7.5, 5.5, 11.5)
  )
)

p2a <- ggplot(p2a_long, aes(x = j_idx, y = val, color = method, shape = method)) +
  annotate("rect", xmin = 0.62, xmax = 3.35, ymin = -Inf, ymax = Inf, fill = "#eef2f6") +
  annotate("text", x = 2.0, y = 109, label = "Typical survey range (J ≤ 10)",
           size = 2.8, fontface = "italic", color = COL_MUTED) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.6) +
  geom_text(data = p2a_lbl, aes(x = j_idx + nx, y = val + ny, label = lbl, color = NULL, shape = NULL),
            color = p2a_lbl$col, size = 2.75, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c(COL_AMBER, COL_RED, COL_BLUE)) +
  scale_shape_manual(values = c(15, 16, 17)) +
  scale_x_continuous(breaks = ccv_j$j_idx, labels = ccv_j$j_lbl, limits = c(0.62, 4.58)) +
  scale_y_continuous(limits = c(-5, 115), breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%")) +
  labs(title = "A. Small-J Split-Cluster Degeneracy", x = "Rounds per respondent (J)", y = "Undefined runs / fallback rate (%)") +
  theme_pa(base_size = 9.5) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.box.margin = margin(t = -2)
  )

# Panel B data
p2b_long <- bind_rows(
  ccv_j %>% transmute(j_idx, method = "Abadie et al. CCV (conservative)", val = cov_ccv),
  ccv_j %>% transmute(j_idx, method = "Sharpened variance (calibrated)", val = cov_c3)
) %>%
  mutate(method = factor(method, levels = c(
    "Abadie et al. CCV (conservative)",
    "Sharpened variance (calibrated)"
  )))

p2b <- ggplot(p2b_long, aes(x = j_idx, y = val, color = method, shape = method)) +
  annotate("rect", xmin = 0.62, xmax = 3.35, ymin = -Inf, ymax = Inf, fill = "#eef2f6") +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "#475569", linewidth = 0.6) +
  geom_segment(data = ccv_j, aes(x = j_idx, xend = j_idx, y = cov_c3 + 0.002, yend = cov_ccv - 0.002),
               inherit.aes = FALSE, linetype = "dotted", color = "#94a3b8", linewidth = 0.6) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.6) +
  geom_label(data = ccv_j, aes(x = j_idx, y = 0.5 * (cov_c3 + cov_ccv), label = sprintf("−%.1f%%", ci_red_pct)),
             inherit.aes = FALSE, size = 2.6, fontface = "bold", color = COL_DARK,
             fill = "white", linewidth = 0.25, label.padding = unit(0.14, "lines")) +
  geom_text(data = ccv_j, aes(x = j_idx, y = cov_ccv + 0.0045, label = sprintf("%.3f", cov_ccv)),
            inherit.aes = FALSE, size = 2.65, fontface = "bold", color = COL_RED) +
  geom_text(data = ccv_j, aes(x = j_idx, y = cov_c3 - 0.0052, label = sprintf("%.3f", cov_c3)),
            inherit.aes = FALSE, size = 2.65, fontface = "bold", color = COL_BLUE) +
  annotate("text", x = 2.5, y = 0.9355, label = "Boxed: sharpened CI width reduction vs. CCV",
           size = 2.55, fontface = "italic", color = COL_MUTED) +
  scale_color_manual(values = c(COL_RED, COL_BLUE)) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = ccv_j$j_idx, labels = ccv_j$j_lbl, limits = c(0.58, 4.42)) +
  scale_y_continuous(limits = c(0.933, 1.008), breaks = seq(0.94, 1.00, 0.01)) +
  labs(title = "B. SATE Coverage & CI Reduction", x = "Rounds per respondent (J)", y = "Empirical 95% CI coverage") +
  theme_pa(base_size = 9.5) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.box.margin = margin(t = -2)
  )

# Panel C data
lme_null <- read_csv_safe("sim/results/benchmarks_lme4.csv", show_col_types = FALSE) %>%
  filter(sigma_tau == 0.0) %>%
  mutate(
    regime = factor(ifelse(dgp == "normal", "Equal-variance Gaussian", "Transient treated-arm noise"),
                    levels = c("Equal-variance Gaussian", "Transient treated-arm noise")),
    j_fac = factor(paste0("J = ", J), levels = c("J = 3", "J = 5", "J = 10"))
  ) %>%
  pivot_longer(cols = c(c4_rej, lme_rej_mix), names_to = "method", values_to = "rate") %>%
  mutate(
    rate_pct = rate * 100,
    method = factor(ifelse(method == "c4_rej", "Variance-gap test T", "R lme4 random-slope LRT"),
                    levels = c("Variance-gap test T", "R lme4 random-slope LRT")),
    y_lbl = ifelse(rate_pct < 15, pmax(rate_pct + 4.2, 8.8), rate_pct + 4.0)
  )

p2c <- ggplot(lme_null, aes(x = j_fac, y = rate_pct, fill = method)) +
  geom_hline(yintercept = 5.0, linetype = "dashed", color = "#475569", linewidth = 0.6) +
  geom_col(position = position_dodge(width = 0.74), width = 0.62) +
  geom_text(aes(y = y_lbl, label = sprintf("%.1f%%", rate_pct), color = method),
            position = position_dodge(width = 0.84), size = 2.32, fontface = "bold", show.legend = FALSE) +
  facet_wrap(~ regime, nrow = 1) +
  scale_fill_manual(values = c(COL_BLUE, COL_RED)) +
  scale_color_manual(values = c(COL_BLUE, COL_RED)) +
  scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  labs(title = "C. False-Positive Rate (Variance-Gap vs. lme4)", x = "Constant-effect null regime (σ = 0)", y = "False-positive rate (%)") +
  theme_pa(base_size = 9.5) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.box.margin = margin(t = -2),
    strip.text = element_text(size = 8.4),
    panel.spacing = unit(0.6, "lines")
  )

save_grid_pair(function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 3, widths = unit(c(1.03, 1.0, 1.24), "null"))))
  print(p2a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p2b, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p2c, vp = viewport(layout.pos.row = 1, layout.pos.col = 3))
}, "fig2_benchmarks", width = 13.4, height = 4.45)

# =============================================================================
# FIGURE 3: Redesigned Target-Population SE Audit (2-panel ggplot2, clean & uncluttered)
# =============================================================================
res <- read_csv_safe("audit/results.csv", show_col_types = FALSE)
ok  <- res %>% filter(est_status == "ok") %>%
  mutate(
    sig_c4_bh_05   = as.logical(sig_c4_bh_05),
    sig_q0_c2_05   = as.logical(sig_q0_c2_05),
    lme4_sig_bh_05 = as.logical(lme4_sig_bh_05),
    has_mod_cols   = as.logical(has_mod_cols),
    bucket = case_when(
      design_family != "conjoint" ~ "Non-conjoint designs",
      design_subtype == "conjoint_rating" ~ "Rating conjoint",
      profiles_per_task == 1 ~ "Single-profile conjoint",
      TRUE ~ "Forced-choice conjoint"
    )
  )

# Panel A: balanced x-axis [0.89, 1.68] with explicit capped-tail marker for 5 extreme contrasts (> 1.65)
CAP_X <- 1.65
bkt_stats <- ok %>%
  group_by(bucket) %>%
  summarise(
    n = n(),
    q25 = quantile(ratio_pate_sate_c3, 0.25),
    med = median(ratio_pate_sate_c3),
    q75 = quantile(ratio_pate_sate_c3, 0.75),
    .groups = "drop"
  ) %>%
  mutate(
    y_lbl = sprintf("%s\n(n = %d, med = %.2f)", bucket, n, med)
  )

bkt_order <- c("Forced-choice conjoint", "Rating conjoint", "Single-profile conjoint", "Non-conjoint designs")
bkt_stats <- bkt_stats %>%
  mutate(bucket = factor(bucket, levels = bkt_order)) %>%
  arrange(bucket) %>%
  mutate(y_lbl = factor(y_lbl, levels = y_lbl))

ok_p3a <- ok %>%
  left_join(bkt_stats %>% select(bucket, y_lbl), by = "bucket") %>%
  mutate(
    x_plot = pmin(ratio_pate_sate_c3, CAP_X),
    is_capped = ratio_pate_sate_c3 > CAP_X
  )

n_capped <- sum(ok_p3a$is_capped)
max_ratio <- max(ok$ratio_pate_sate_c3)
corpus_med_r <- median(ok$ratio_pate_sate_c3)

set.seed(2026)
p3a <- ggplot(ok_p3a, aes(x = x_plot, y = y_lbl, color = bucket)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#64748b", linewidth = 0.6) +
  geom_vline(xintercept = corpus_med_r, linetype = "dotted", color = COL_RED, linewidth = 0.75) +
  geom_vline(xintercept = CAP_X, linetype = "dotted", color = "#cbd5e1", linewidth = 0.6) +
  geom_jitter(data = ok_p3a %>% filter(!is_capped), height = 0.19, width = 0, size = 1.65, alpha = 0.42, show.legend = FALSE) +
  geom_jitter(data = ok_p3a %>% filter(is_capped), height = 0.14, width = 0, shape = 17, size = 2.3, alpha = 0.85, show.legend = FALSE) +
  geom_segment(data = bkt_stats, aes(x = q25, xend = q75, y = y_lbl, yend = y_lbl),
               inherit.aes = FALSE, color = COL_DARK, linewidth = 1.7) +
  geom_point(data = bkt_stats, aes(x = med, y = y_lbl),
             inherit.aes = FALSE, shape = 21, size = 3.1, fill = "white", color = COL_DARK, stroke = 1.1) +
  annotate("text", x = corpus_med_r + 0.015, y = 4.44,
           label = sprintf("Corpus median = %.3f", corpus_med_r),
           hjust = 0, vjust = 1, size = 2.9, fontface = "bold", color = COL_RED) +
  annotate("text", x = CAP_X - 0.01, y = 0.58,
           label = sprintf("▲ %d contrasts > 1.65 (max %.2f)", n_capped, max_ratio),
           hjust = 1, vjust = 0, size = 2.65, fontface = "italic", color = COL_MUTED) +
  scale_color_manual(values = c(
    "Forced-choice conjoint" = COL_BLUE,
    "Rating conjoint"        = COL_AMBER,
    "Single-profile conjoint"= COL_PURPLE,
    "Non-conjoint designs"   = COL_TEAL
  )) +
  scale_x_continuous(
    limits = c(0.89, 1.68),
    breaks = c(0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.65),
    labels = c("0.9", "1.0", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.65+")
  ) +
  coord_cartesian(ylim = c(0.5, 4.52)) +
  labs(
    title = "A. PATE-to-SATE SE Ratio by Design Family",
    x = expression("PATE-to-SATE SE ratio  " * SE(q == 0) / SE[sharp](q == 1)),
    y = NULL
  ) +
  theme_pa(base_size = 9.8) +
  theme(panel.grid.major.y = element_blank())

# Panel B: Minimalist 5-curve finite-population SE trajectories with direct right-edge labels
t1_meta <- tibble(
  study_id = c("eady2025_apsr", "blair2025_ajps", "teele2018_apsr", "toral2024_ajps", "worldbank2024_apsr"),
  label    = c("Eady & Rasmussen (2025)", "Blair et al. (2025)", "Teele et al. (2018)", "Toral (2024)", "Heinzel et al. (2025)"),
  color    = c(COL_BLUE, COL_PURPLE, COL_TEAL, COL_RED, COL_AMBER),
  lw       = c(0.85, 0.85, 0.85, 1.25, 0.85)
)

q_grid <- seq(0, 1, length.out = 201)
curve_list <- list()
doc_pts    <- list()
end_lbls   <- list()

for (k in seq_len(nrow(t1_meta))) {
  sid <- t1_meta$study_id[k]
  g <- ok %>% filter(study_id == sid)
  c_sp <- pmax(g$C_sharp, 0)
  med_y <- sapply(q_grid, function(qv) {
    vq <- pmax(g$V_base + (1 - qv) * g$C_gap - qv * c_sp, 1e-18)
    median(sqrt(vq / g$V_cr0))
  })
  curve_list[[k]] <- tibble(study_id = sid, label = t1_meta$label[k], q = q_grid, y = med_y, lw = t1_meta$lw[k])
  q_doc <- g$q_documented[1]
  y_doc <- median(g$ratio_qdoc_c3_cr0)
  doc_pts[[k]] <- tibble(study_id = sid, label = t1_meta$label[k], q = q_doc, y = y_doc)
  end_lbls[[k]] <- tibble(study_id = sid, label = t1_meta$label[k], q = 1.0, y = tail(med_y, 1))
}

curves_df <- bind_rows(curve_list)
doc_df    <- bind_rows(doc_pts)
end_df    <- bind_rows(end_lbls)
toral_pt  <- doc_df %>% filter(study_id == "toral2024_ajps")
toral_red <- (1 - toral_pt$y) * 100

col_vec <- setNames(t1_meta$color, t1_meta$label)

p3b <- ggplot(curves_df, aes(x = q, y = y, color = label)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#64748b", linewidth = 0.6) +
  geom_line(aes(linewidth = lw), show.legend = FALSE) +
  scale_linewidth_identity() +
  geom_point(data = doc_df, aes(x = q, y = y, fill = label),
             shape = 21, size = 3.0, color = "white", stroke = 0.7, show.legend = FALSE) +
  geom_text(data = end_df, aes(x = 1.02, y = y, label = label, color = label),
            hjust = 0, vjust = 0.5, size = 2.75, fontface = "bold", show.legend = FALSE) +
  annotate("text", x = 0.90, y = 0.938,
           label = sprintf("Documented q = %.2f\n(−%.1f%% median SE)", toral_pt$q, toral_red),
           hjust = 0.5, vjust = 1, size = 2.7, fontface = "bold", color = COL_RED) +
  annotate("text", x = 0.03, y = 0.880,
           label = "Dots mark each study's documented sampling share q.\nOther four elite surveys have q ≤ 0.09 (SE reduction < 0.3%).",
           hjust = 0, vjust = 0, size = 2.6, fontface = "italic", color = COL_MUTED) +
  scale_color_manual(values = col_vec) +
  scale_fill_manual(values = col_vec) +
  scale_x_continuous(limits = c(0, 1.44), breaks = seq(0, 1, 0.2), expand = c(0.02, 0)) +
  scale_y_continuous(limits = c(0.870, 1.008), breaks = seq(0.875, 1.00, 0.025)) +
  labs(
    title = "B. Finite-Population SE Curves in Exact-Frame Elite Studies",
    x = "Sampling share q = N / M  (PATE 0 → SATE 1)",
    y = expression("Median " * SE[sharp](q) / SE[CR0])
  ) +
  theme_pa(base_size = 9.8)

save_grid_pair(function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.02, 1.12), "null"))))
  print(p3a, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p3b, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
}, "fig3_se_audit", width = 12.6, height = 4.6)

# =============================================================================
# FIGURE 4: Persistent Heterogeneity Landscape (ggplot2)
# =============================================================================
st <- read_csv_safe("audit/study_summary.csv", show_col_types = FALSE) %>%
  mutate(
    bucket = case_when(
      design_family != "conjoint" ~ "Non-conjoint designs",
      design_subtype == "conjoint_rating" ~ "Rating conjoint",
      profiles_per_task == 1 ~ "Single-profile conjoint",
      TRUE ~ "Forced-choice conjoint"
    ),
    pct = share_c4_bh_05 * 100,
    frac = sprintf("%d/%d", n_c4_bh_05, n_contrasts_ok)
  ) %>%
  arrange(pct, n_c4_bh_05, n_contrasts_ok) %>%
  mutate(
    citation_short = factor(citation_short, levels = citation_short),
    bucket = factor(bucket, levels = bkt_order)
  )

corpus_rate <- mean(ok$sig_c4_bh_05) * 100
n_c4_sig    <- sum(ok$sig_c4_bh_05)
n_st_sig    <- sum(st$n_c4_bh_05 > 0)

st <- st %>%
  mutate(
    inside = pct >= corpus_rate - 12 & pct <= corpus_rate + 2,
    lbl_x  = ifelse(inside, pct - 1.4, pct + 1.4),
    lbl_hj = ifelse(inside, 1, 0),
    lbl_col = ifelse(inside, "white", "#334155")
  )

p4a <- ggplot(st, aes(x = pct, y = citation_short, fill = bucket)) +
  geom_vline(xintercept = corpus_rate, linetype = "dashed", color = COL_RED, linewidth = 0.75) +
  geom_col(width = 0.74, alpha = 0.90) +
  geom_text(aes(x = lbl_x, label = frac, hjust = lbl_hj), color = st$lbl_col, size = 2.45, fontface = "bold") +
  annotate("text", x = corpus_rate + 2.0, y = 3.2,
           label = sprintf("Corpus rate: %.1f%%\n(%d/%d contrasts; %d/33 studies ≥ 1)",
                           corpus_rate, n_c4_sig, nrow(ok), n_st_sig),
           hjust = 0, vjust = 0, size = 2.75, fontface = "bold", color = COL_RED) +
  scale_fill_manual(values = c(
    "Forced-choice conjoint" = COL_BLUE,
    "Rating conjoint"        = COL_AMBER,
    "Single-profile conjoint"= COL_PURPLE,
    "Non-conjoint designs"   = COL_TEAL
  )) +
  scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  labs(
    title = "A. Significant Heterogeneity by Study (33 Studies)",
    x = "Contrasts with significant heterogeneity (%)",
    y = NULL
  ) +
  theme_pa(base_size = 9.4) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 7.4),
    legend.position = "bottom",
    legend.box.margin = margin(t = -2)
  ) +
  guides(fill = guide_legend(nrow = 2))

# Panel B1: sigma_tau / SD(Y)
ok_b1 <- ok %>%
  filter(!is.na(ratio_sigma_outcome_sd)) %>%
  mutate(
    grp = factor(
      ifelse(sig_c4_bh_05,
             sprintf("Significant (n = %d, med = %.2f)", sum(sig_c4_bh_05), median(ratio_sigma_outcome_sd[sig_c4_bh_05])),
             sprintf("Not significant (n = %d, med = %.2f)", sum(!sig_c4_bh_05), median(ratio_sigma_outcome_sd[!sig_c4_bh_05]))),
      levels = c(
        sprintf("Not significant (n = %d, med = %.2f)", sum(!sig_c4_bh_05), median(ratio_sigma_outcome_sd[!sig_c4_bh_05])),
        sprintf("Significant (n = %d, med = %.2f)", sum(sig_c4_bh_05), median(ratio_sigma_outcome_sd[sig_c4_bh_05]))
      )
    )
  )
med_sd_all <- median(ok_b1$ratio_sigma_outcome_sd)

p4b1 <- ggplot(ok_b1, aes(x = ratio_sigma_outcome_sd, fill = grp)) +
  geom_histogram(position = "identity", breaks = seq(0, 1.45, length.out = 30), alpha = 0.78, color = "white", linewidth = 0.25) +
  geom_vline(xintercept = med_sd_all, linetype = "dashed", color = COL_RED, linewidth = 0.75) +
  annotate("text", x = med_sd_all + 0.03, y = 64,
           label = sprintf("Overall median = %.2f SD(Y)", med_sd_all),
           hjust = 0, vjust = 1, size = 2.8, fontface = "bold", color = COL_RED) +
  scale_fill_manual(values = c("#cbd5e1", COL_BLUE)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "B1. Heterogeneity Relative to Outcome SD",
    x = expression("Standardized heterogeneity  " * hat(sigma)[tau] / SD(Y)),
    y = "Contrasts"
  ) +
  theme_pa(base_size = 9.4) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position = c(0.98, 0.96),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.9), color = NA)
  )

# Panel B2: sigma_tau / |tau_hat| among significant average effects (max observed = 14.43)
sig_q0_all <- ok %>% filter(sig_q0_c2_05 == TRUE)
sig_q0_pos <- sig_q0_all %>%
  filter(ratio_sigma_abs_tau > 0)

med_rel_sig <- median(sig_q0_all$ratio_sigma_abs_tau, na.rm = TRUE)
share_gt1   <- mean(sig_q0_all$ratio_sigma_abs_tau >= 1.0, na.rm = TRUE) * 100

p4b2 <- ggplot(sig_q0_pos, aes(x = ratio_sigma_abs_tau)) +
  geom_histogram(bins = 24, fill = COL_TEAL, alpha = 0.84, color = "white", linewidth = 0.25) +
  geom_vline(xintercept = 1.0, linetype = "dotted", color = COL_DARK, linewidth = 0.7) +
  geom_vline(xintercept = med_rel_sig, linetype = "dashed", color = COL_RED, linewidth = 0.8) +
  annotate("text", x = 15.0, y = 34.5,
           label = sprintf("bold('Median = %.2f ' %%*%% ' |' * hat(tau) * '|')", med_rel_sig),
           parse = TRUE, hjust = 1, vjust = 1, size = 2.8, color = COL_RED) +
  annotate("text", x = 15.0, y = 30.0,
           label = sprintf("bold('%.0f%% have ' * hat(sigma)[tau] >= '|' * hat(tau) * '|')", share_gt1),
           parse = TRUE, hjust = 1, vjust = 1, size = 2.8, color = COL_RED) +
  scale_x_log10(
    breaks = c(0.25, 0.5, 1, 2, 5, 10, 15),
    labels = c("0.25", "0.5", "1", "2", "5", "10", "15")
  ) +
  coord_cartesian(xlim = c(0.18, 16.0)) +
  scale_y_continuous(limits = c(0, 38), expand = c(0, 0)) +
  labs(
    title = "B2. Heterogeneity vs. Average Effect Magnitude",
    x = expression("Ratio  " * hat(sigma)[tau] / "|" * hat(tau) * "|" * "  (significant average effects, n = 250)"),
    y = "Contrasts"
  ) +
  theme_pa(base_size = 9.4) +
  theme(panel.grid.major.x = element_blank())

save_grid_pair(function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2, widths = unit(c(1.32, 1.0), "null"), heights = unit(c(1, 1), "null"))))
  print(p4a,  vp = viewport(layout.pos.row = 1:2, layout.pos.col = 1))
  print(p4b1, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p4b2, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
}, "fig4_heterogeneity", width = 13.0, height = 6.7)

# =============================================================================
# FIGURE 5: Variance-Gap vs. R lme4 & Unmodeled Heterogeneity After Moderators (ggplot2)
# =============================================================================
d5 <- ok %>%
  mutate(
    c4_norm   = sigma_tau_hat / outcome_sd,
    lme4_norm = lme4_sigma_tau_hat / outcome_sd,
    agree_grp = case_when(
      sig_c4_bh_05 & lme4_sig_bh_05  ~ sprintf("Both significant (n = %d)", sum(sig_c4_bh_05 & lme4_sig_bh_05)),
      sig_c4_bh_05 & !lme4_sig_bh_05 ~ sprintf("Variance-gap only (n = %d)", sum(sig_c4_bh_05 & !lme4_sig_bh_05)),
      !sig_c4_bh_05 & lme4_sig_bh_05 ~ sprintf("lme4 only (n = %d)", sum(!sig_c4_bh_05 & lme4_sig_bh_05)),
      TRUE                           ~ sprintf("Neither (n = %d)", sum(!sig_c4_bh_05 & !lme4_sig_bh_05))
    )
  )

lvl_5a <- c(
  sprintf("Both significant (n = %d)", sum(ok$sig_c4_bh_05 & ok$lme4_sig_bh_05)),
  sprintf("Variance-gap only (n = %d)", sum(ok$sig_c4_bh_05 & !ok$lme4_sig_bh_05)),
  sprintf("lme4 only (n = %d)", sum(!ok$sig_c4_bh_05 & ok$lme4_sig_bh_05)),
  sprintf("Neither (n = %d)", sum(!ok$sig_c4_bh_05 & !ok$lme4_sig_bh_05))
)
d5 <- d5 %>% mutate(agree_grp = factor(agree_grp, levels = lvl_5a))

p5a <- ggplot(d5, aes(x = lme4_norm, y = c4_norm, color = agree_grp, shape = agree_grp)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.65) +
  geom_point(size = 2.0, alpha = 0.72) +
  scale_color_manual(values = c(COL_BLUE, COL_AMBER, COL_TEAL, COL_GRAY)) +
  scale_shape_manual(values = c(16, 17, 15, 16)) +
  coord_cartesian(xlim = c(-0.02, 1.42), ylim = c(-0.02, 1.42)) +
  labs(
    title = "A. Variance-Gap vs. Mixed-Effects (lme4) (n = 419)",
    x = expression("Mixed-effects estimate  " * hat(sigma)[tau * ", lme4"] / SD(Y)),
    y = expression("Variance-gap estimate  " * hat(sigma)[tau] / SD(Y))
  ) +
  theme_pa(base_size = 9.5) +
  theme(
    legend.position = "bottom",
    legend.box.margin = margin(t = -2)
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# Panel B1: R^2_het explained by authors' moderators (max observed = 62.9%)
c4_mod_all <- ok %>% filter(sig_c4_bh_05 == TRUE, has_mod_cols == TRUE)
c4_mod     <- c4_mod_all %>% filter(!is.na(r2_het_explained_trunc)) %>%
  mutate(r2_pct = r2_het_explained_trunc * 100)
med_r2     <- median(c4_mod$r2_pct)
pct_resid  <- mean(c4_mod$p_val_resid_z < 0.05) * 100

p5b1 <- ggplot(c4_mod, aes(x = r2_pct)) +
  geom_histogram(breaks = seq(0, 70, by = 5), fill = COL_PURPLE, alpha = 0.80, color = "white", linewidth = 0.3) +
  geom_vline(xintercept = med_r2, linetype = "dashed", color = COL_RED, linewidth = 0.75) +
  annotate("text", x = med_r2 + 3.0, y = 76,
           label = sprintf("Median explained = %.1f%%\n%.1f%% remain significant after conditioning", med_r2, pct_resid),
           hjust = 0, vjust = 1, size = 2.8, fontface = "bold", color = COL_RED) +
  scale_x_continuous(limits = c(0, 70), breaks = seq(0, 70, 10), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, 88), expand = c(0, 0)) +
  labs(
    title = sprintf("B1. Heterogeneity Explained by Moderators (n = %d)", nrow(c4_mod)),
    x = expression("Share of " * hat(sigma)[tau]^2 * " explained (" * widehat(R)[het]^2 * ", %)"),
    y = "Contrasts"
  ) +
  theme_pa(base_size = 9.4) +
  theme(panel.grid.major.x = element_blank())

# Panel B2: C4 detection rate by author moderator status (plain-English labels)
sub_df <- read_csv_safe("audit/subgroup_comparison.csv", show_col_types = FALSE)
spec_b2 <- tibble(
  track = c("Track1_AuthorClaim", "Track1_AuthorClaim", "Track1_AuthorClaim",
            "Track2_PreservedModerators", "Track2_PreservedModerators"),
  group = c("orig_het_detected", "orig_het_null", "orig_het_not_tested",
            "Authors' mod_* interaction significant (raw p < 0.05)",
            "Authors' mod_* interaction null (raw p >= 0.05)"),
  clean = c("Paper reported heterogeneity", "Paper tested, found null", "Paper did not test",
            "Moderator interaction p < 0.05", "Moderator interaction p ≥ 0.05"),
  col   = c(COL_BLUE, COL_AMBER, COL_RED, COL_TEAL, "#eab308")
) %>%
  left_join(sub_df, by = c("track", "group")) %>%
  mutate(
    rate_pct = c4_bh_05_rate * 100,
    lbl = sprintf("%.1f%% (%d/%d)", rate_pct, c4_bh_05_count, n_contrasts),
    clean = factor(clean, levels = rev(clean))
  )

p5b2 <- ggplot(spec_b2, aes(x = rate_pct, y = clean, fill = clean)) +
  geom_col(width = 0.62, alpha = 0.88, show.legend = FALSE) +
  geom_hline(yintercept = 2.5, linetype = "dotted", color = "#cbd5e1", linewidth = 0.65) +
  geom_text(aes(x = rate_pct + 1.3, label = lbl), hjust = 0, size = 2.75, color = COL_DARK, fontface = "bold") +
  scale_fill_manual(values = rev(spec_b2$col)) +
  scale_x_continuous(limits = c(0, 72), breaks = seq(0, 60, 15), expand = c(0, 0)) +
  labs(
    title = "B2. Heterogeneity Detection by Subgroup Results",
    x = "Contrasts with significant heterogeneity (%)",
    y = NULL
  ) +
  theme_pa(base_size = 9.4) +
  theme(panel.grid.major.y = element_blank())

save_grid_pair(function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2, widths = unit(c(1.02, 1.08), "null"), heights = unit(c(1, 1.05), "null"))))
  print(p5a,  vp = viewport(layout.pos.row = 1:2, layout.pos.col = 1))
  print(p5b1, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p5b2, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
}, "fig5_lme4_moderators", width = 12.8, height = 5.4)

cat("All 5 ggplot2 figures generated successfully.\n")
