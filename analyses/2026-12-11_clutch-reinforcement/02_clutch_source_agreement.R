# =============================================================================
# 02_clutch_source_agreement.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Do Gonzalez-Voyer et al. 2022 (GV) and Myhrvold et al. 2015 (MH) agree on
# clutch size closely enough to combine them (GV first, MH fills gaps)?
#
# Checked at two levels:
#   species: every bird species with a clutch size in both sources, and the
#            subset that belongs to the stable pairs
#   pair:    the pair mean (the actual predictor), computed from GV alone vs
#            MH alone, for stable pairs where all four values exist
# Statistics on log clutch size: Pearson r, Spearman rho, Lin's concordance
# correlation coefficient (CCC), Bland-Altman bias and 95% limits of agreement.
#
# Requires 01_build_pair_dataset.R to have been run. Run from project root.
# Outputs (output/): clutch_agreement_summary.csv, clutch_source_agreement.png
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir <- "analyses/2026-12-11_clutch-reinforcement/output"

species <- read_csv(file.path(out_dir, "species_clutch_sources.csv"), show_col_types = FALSE)
pairs   <- read_csv(file.path(out_dir, "pairs_stable.csv"), show_col_types = FALSE)

stable_species <- unique(c(pairs$species_a, pairs$species_b))

agreement <- function(x, y, level) {
  lx <- log(x); ly <- log(y); d <- lx - ly
  # Lin's CCC with population (1/n) moments
  sxy <- mean((lx - mean(lx)) * (ly - mean(ly)))
  ccc <- 2 * sxy / (mean((lx - mean(lx))^2) + mean((ly - mean(ly))^2) +
                    (mean(lx) - mean(ly))^2)
  tibble(
    level,
    n                     = length(x),
    pearson_r_log         = cor(lx, ly),
    spearman_rho          = cor(x, y, method = "spearman"),
    lin_ccc_log           = ccc,
    # Bland-Altman on the log scale; exp() gives the GV/MH ratio
    bias_log              = mean(d),
    loa_lower_log         = mean(d) - 1.96 * sd(d),
    loa_upper_log         = mean(d) + 1.96 * sd(d),
    ratio_bias            = exp(mean(d)),
    ratio_loa_lower       = exp(mean(d) - 1.96 * sd(d)),
    ratio_loa_upper       = exp(mean(d) + 1.96 * sd(d)),
    pct_identical         = 100 * mean(abs(x - y) < 1e-9),
    pct_within_0.5_eggs   = 100 * mean(abs(x - y) <= 0.5),
    paired_wilcoxon_p     = suppressWarnings(wilcox.test(lx, ly, paired = TRUE)$p.value)
  )
}

both_sp <- species |> filter(!is.na(clutch_gv), !is.na(clutch_mh))
both_stable <- both_sp |> filter(species %in% stable_species)
both_pairs <- pairs |>
  filter(!is.na(clutch_gv_a), !is.na(clutch_gv_b),
         !is.na(clutch_mh_a), !is.na(clutch_mh_b)) |>
  mutate(mean_clutch_gv = (clutch_gv_a + clutch_gv_b) / 2,
         mean_clutch_mh = (clutch_mh_a + clutch_mh_b) / 2)

summary_tbl <- bind_rows(
  agreement(both_sp$clutch_gv,      both_sp$clutch_mh,      "species: all birds in both sources"),
  agreement(both_stable$clutch_gv,  both_stable$clutch_mh,  "species: in stable pairs"),
  agreement(both_pairs$mean_clutch_gv, both_pairs$mean_clutch_mh, "pair mean: stable pairs")
)
write_csv(summary_tbl, file.path(out_dir, "clutch_agreement_summary.csv"))
print(summary_tbl |> mutate(across(where(is.numeric), ~ signif(.x, 3))) |>
        pivot_longer(-level) |> pivot_wider(names_from = level), n = Inf)

# -----------------------------------------------------------------------------
# Figure: species in stable pairs. a) GV vs MH with 1:1 line;
# b) Bland-Altman (difference vs mean, log scale).
# -----------------------------------------------------------------------------
fig_dat <- both_stable |>
  mutate(mean_log = (log(clutch_gv) + log(clutch_mh)) / 2,
         diff_log = log(clutch_gv) - log(clutch_mh))
s <- summary_tbl |> filter(level == "species: in stable pairs")

base_theme <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 9, hjust = 0),
        plot.tag = element_text(size = 10, face = "bold"))
brks <- c(1, 2, 4, 8, 16)

p_a <- ggplot(fig_dat, aes(clutch_mh, clutch_gv)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_point(position = position_jitter(width = 0.03, height = 0.03, seed = 1),
             shape = 16, size = 1, alpha = 0.35, colour = "#2c5f8a") +
  scale_x_log10(breaks = brks) + scale_y_log10(breaks = brks) +
  coord_equal() +
  labs(x = "Clutch size, Myhrvold 2015 (eggs)",
       y = "Clutch size, Gonzalez-Voyer 2022 (eggs)",
       title = sprintf("Sources agree (CCC = %.2f, n = %d species)", s$lin_ccc_log, s$n),
       tag = "a") +
  base_theme

p_b <- ggplot(fig_dat, aes(mean_log, diff_log)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_hline(yintercept = s$bias_log, colour = "#2c5f8a", linewidth = 0.5) +
  geom_hline(yintercept = c(s$loa_lower_log, s$loa_upper_log),
             colour = "#2c5f8a", linewidth = 0.4, linetype = "dashed") +
  geom_point(position = position_jitter(width = 0.01, height = 0.01, seed = 1),
             shape = 16, size = 1, alpha = 0.35, colour = "#2c5f8a") +
  labs(x = "Mean of the two sources (log clutch size)",
       y = "GV − MH (log clutch size)",
       title = sprintf("Bias %.3f; 95%% limits %.2f to %.2f",
                       s$bias_log, s$loa_lower_log, s$loa_upper_log),
       tag = "b") +
  base_theme

# Methods:
# 1. Took every species in the stable sister pairs (present in all 100 trees) that has a clutch size in both Gonzalez-Voyer 2022 and Myhrvold 2015 (values <= 0 and -999 treated as missing).
# 2. Panel a plots one source against the other on log axes with the 1:1 line; points are jittered slightly because clutch sizes are often whole numbers.
# 3. Lin's concordance correlation coefficient was computed on log clutch size.
# 4. Panel b is a Bland-Altman plot on the log scale: solid line = mean difference (bias), dashed lines = bias +/- 1.96 SD of the differences.
png(file.path(out_dir, "clutch_source_agreement.png"),
    width = 7.2, height = 3.4, units = "in", res = 300)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_b, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
invisible(dev.off())
cat("Wrote", file.path(out_dir, "clutch_source_agreement.png"), "\n")
