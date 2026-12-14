# =============================================================================
# 04_test_clutch_colour_sympatry.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Prediction (reinforcement / cost of hybridisation): in sympatric pairs, male
# plumage difference between the two species increases with the pair's
# reproductive investment (clutch size); in allopatric pairs there is no
# relationship.
#
# Data: stable pairs (all 100 trees) with both male colour distance (03) and
# clutch size for both species (01).
#
# Main model (OLS):
#   log(male colour distance) ~ log(mean clutch) * biogeography
#                               + log(1 + pair age) + passerine + clutch data source
#   biogeography: Allopatric (overlap = 0) vs Sympatric (any overlap > 0).
#   The slope of log clutch is reported within each biogeography class, and
#   the interaction term tests whether the two slopes differ.
#
# Robustness checks (same structure unless stated):
#   + latitude and body mass (both covary with clutch size and with colour)
#   random intercepts for order/family (crude stand-in for phylogeny)
#   three overlap classes: allopatric / narrow (0-20%) / extensive (>20%)
#   Bray-Curtis colour distance instead of the quadratic-form distance
#   only pairs where both species have a separate male plate (not monomorphic)
#
# NOT YET PHYLOGENETIC: no tree is used. Replace with PGLS over the 100 Jetz
# trees once they are available.
#
# Run from the project root after 01 and 03.
# Outputs (output/): sympatry_test_results.csv, sympatry_test_clutch_colour.png
# =============================================================================

suppressPackageStartupMessages({library(tidyverse); library(lme4)})

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir <- "analyses/2026-12-11_clutch-reinforcement/output"

taxonomy <- read_csv("Gonzalez_Voyer_2022.csv", show_col_types = FALSE,
                     name_repair = "unique_quiet", guess_max = 20000) |>
  transmute(species, order = str_trim(order), family = str_trim(family))

d_all <- read_csv(file.path(out_dir, "pairs_stable_colour.csv"), show_col_types = FALSE) |>
  filter(!is.na(colour_dist_qf_male), !is.na(mean_clutch)) |>
  left_join(taxonomy, by = c("species_a" = "species")) |>
  mutate(
    biogeography  = factor(if_else(range_overlap > 0, "Sympatric", "Allopatric"),
                           levels = c("Allopatric", "Sympatric")),
    overlap_class = factor(overlap_class,
                           levels = c("Allopatric", "Narrow (0-20%)", "Extensive (>20%)")),
    log_dist_qf   = log(colour_dist_qf_male),
    log_dist_bc   = log(colour_dist_bc_male),
    # log(1 + age): some pairs have an age of 0 in the Jetz trees
    log_age       = log1p(pair_age_mean_my),
    sex_specific  = plate_a_male == "Male" & plate_b_male == "Male",
    pair_clutch_source = factor(pair_clutch_source, levels = c("Both_GV", "Mixed", "Both_MH"))
  )

cat("Pairs analysed:", nrow(d_all), "\n"); print(count(d_all, biogeography))

# Slope of log clutch within each group, from one model with group-specific
# slopes (nesting), plus the interaction p-value from the crossed model.
fit_set <- function(data, response = "log_dist_qf", group = "biogeography",
                    extra = "", label, mixed = FALSE) {
  base <- paste("log_age + passerine + pair_clutch_source", extra)
  if (n_distinct(data$pair_clutch_source) < 2) base <- sub("\\+ pair_clutch_source", "", base)
  re <- if (mixed) " + (1 | order/family)" else ""
  f_nest <- as.formula(paste(response, "~", group, "+", group, ":log_mean_clutch +", base, re))
  f_int  <- as.formula(paste(response, "~", group, "* log_mean_clutch +", base, re))
  fitter <- if (mixed) function(f) lmer(f, data = data, REML = FALSE) else function(f) lm(f, data = data)
  m_nest <- fitter(f_nest); m_int <- fitter(f_int)
  cn <- coef(summary(m_nest)); rows <- grep(":log_mean_clutch$", rownames(cn))
  slopes <- tibble(
    label, group_level = sub(paste0("^", group), "", sub(":log_mean_clutch$", "", rownames(cn)[rows])),
    n = as.integer(table(data[[group]])[sub(paste0("^", group), "", sub(":log_mean_clutch$", "", rownames(cn)[rows]))]),
    slope = cn[rows, "Estimate"], se = cn[rows, "Std. Error"],
    ci_low = slope - 1.96 * se, ci_high = slope + 1.96 * se,
    p = if (mixed) 2 * pnorm(-abs(cn[rows, "t value"])) else cn[rows, "Pr(>|t|)"])
  # interaction test: likelihood ratio (mixed) or F test (OLS) against no interaction
  f_add <- as.formula(paste(response, "~", group, "+ log_mean_clutch +", base, re))
  m_add <- fitter(f_add)
  p_int <- if (mixed) anova(m_add, m_int)$`Pr(>Chisq)`[2] else anova(m_add, m_int)$`Pr(>F)`[2]
  slopes |> mutate(p_interaction = p_int)
}

results <- bind_rows(
  fit_set(d_all, label = "1 Main: QF distance, OLS"),
  fit_set(d_all, extra = "+ latitude_abs + body_mass_log", label = "2 + latitude, body mass"),
  fit_set(d_all, label = "3 Random order/family", mixed = TRUE),
  fit_set(d_all, group = "overlap_class", label = "4 Three overlap classes"),
  fit_set(d_all, response = "log_dist_bc", label = "5 Bray-Curtis distance"),
  fit_set(filter(d_all, sex_specific), label = "6 Separate male plates only")
)
write_csv(results, file.path(out_dir, "sympatry_test_results.csv"))
print(results |> mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)

# Raw (unadjusted) Spearman correlations within each group
print(d_all |> group_by(biogeography) |>
        summarise(n = n(), spearman_rho = cor(log_mean_clutch, colour_dist_qf_male, method = "spearman"),
                  p = cor.test(log_mean_clutch, colour_dist_qf_male, method = "spearman", exact = FALSE)$p.value))

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------
main <- filter(results, label == "1 Main: QF distance, OLS")
lab_df <- main |>
  transmute(biogeography = factor(group_level, levels = levels(d_all$biogeography)),
            txt = sprintf("n = %d; slope %.2f (95%% CI %.2f to %.2f)", n, slope, ci_low, ci_high))
cols <- c(Allopatric = "#4d4d4d", Sympatric = "#c0392b")

p <- ggplot(d_all, aes(mean_clutch, colour_dist_qf_male, colour = biogeography)) +
  geom_point(shape = 16, size = 1.1, alpha = 0.45,
             position = position_jitter(width = 0.02, height = 0, seed = 1)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.7, fill = "grey80") +
  geom_text(data = lab_df, aes(x = Inf, y = Inf, label = txt), inherit.aes = FALSE,
            hjust = 1.02, vjust = 1.4, size = 7 / .pt, colour = "black") +
  facet_wrap(~ biogeography) +
  scale_x_log10(breaks = c(1, 2, 3, 5, 8, 12)) +
  scale_y_log10() +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = "Mean clutch size of the pair (eggs, log scale)",
       y = "Male plumage colour distance\n(log scale)",
       title = "Male colour difference vs clutch size, by range overlap") +
  theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        strip.background = element_blank(), strip.text = element_text(size = 9, hjust = 0),
        plot.title = element_text(size = 9, hjust = 0))

# Methods:
# 1. Sister pairs found in all 100 replicate Jetz et al. trees (Cooney et al. 2017) with clutch size for both species (Gonzalez-Voyer 2022, gaps filled from Myhrvold 2015) and a male colour distance.
# 2. Male colour distance: quadratic-form distance between the two species' colour compositions from HBW illustrations (Han, Huang & Liu 2026), near-white background class removed.
# 3. Sympatric = any breeding-range overlap (> 0); allopatric = no overlap.
# 4. Lines are simple least-squares fits of log distance on log clutch size within each panel, with 95% confidence bands; the slopes printed in each panel come from the main model, which also adjusts for log pair age, passerine status and clutch data source.
# 5. Points are jittered slightly along x because clutch sizes are often whole numbers.
ggsave(file.path(out_dir, "sympatry_test_clutch_colour.png"), p,
       width = 7.2, height = 3.4, units = "in", dpi = 300)
