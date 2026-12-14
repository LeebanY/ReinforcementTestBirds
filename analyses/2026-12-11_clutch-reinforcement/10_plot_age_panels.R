# =============================================================================
# 10_plot_age_panels.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Figure: fitted relationship between pair mean clutch size and pair mean
# dichromatism for allopatric and sympatric pairs, at three pair ages
# (young = 10th, median, old = 90th percentile of pair age), from the
# phylogenetic age model of script 08 (MCC tree):
#   d ~ log_clutch * biog * age_c + latitude + migration + passerine
#       + clutch data source + phylogeny
# Lines are predictions at the given age, with covariates held at typical
# values (mean latitude and migration, the most common passerine level,
# clutch data from Gonzalez-Voyer for both species); phylogenetic effect at
# zero. Points: observed pairs in the matching third of the age distribution.
# Panel labels: sympatric-minus-allopatric clutch slope pooled over 25 trees
# (script 09, output/all_trees_summary.csv).
#
# Run from the project root after 06, 08 and 09.
# Output (output/): age_panels_fitted_lines.png
# =============================================================================

suppressPackageStartupMessages({library(tidyverse); library(ape); library(glmmTMB)})

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir <- "analyses/2026-12-11_clutch-reinforcement/output"

# ---- Data and model (as in 08) -----------------------------------------------
regions <- c("pl.head", "pl.back", "pl.belly", "pl.wings", "pl.tail")
gv <- read_csv("Gonzalez_Voyer_2022.csv", show_col_types = FALSE,
               name_repair = "unique_quiet", guess_max = 20000) |>
  transmute(species, ds = rowSums(across(all_of(regions))))
pairs <- read_csv(file.path(out_dir, "pairs_stable.csv"), show_col_types = FALSE) |>
  filter(!is.na(clutch_a), !is.na(clutch_b)) |>
  left_join(gv |> rename(ds_a = ds), by = c("species_a" = "species")) |>
  left_join(gv |> rename(ds_b = ds), by = c("species_b" = "species")) |>
  filter(!is.na(ds_a), !is.na(ds_b)) |>
  mutate(biog = factor(if_else(range_overlap > 0, "Sympatric", "Allopatric")),
         la = log1p(pair_age_mean_my),
         age_c = la - mean(la),
         pair_mean_dichro = (pmax(ds_a, 0) + pmax(ds_b, 0)) / 2,
         pair_clutch_source = factor(pair_clutch_source, levels = c("Both_GV", "Mixed", "Both_MH")),
         passerine = factor(passerine),
         g = factor(1))
mcc <- read.tree(file.path(out_dir, "mcc_tree.tre"))
A <- vcv(mcc, corr = TRUE)
pairs <- pairs |> mutate(pair_tip = factor(species_a, levels = rownames(A)))

m_age <- glmmTMB(pair_mean_dichro ~ log_mean_clutch * biog * age_c + latitude_abs + migration +
                   passerine + pair_clutch_source + propto(0 + pair_tip | g, A), data = pairs)

# ---- Predictions at three ages ---------------------------------------------------
q_age <- quantile(pairs$la, c(0.1, 0.5, 0.9))
age_labels <- sprintf("%s (%.1f Myr)", c("Young pairs", "Median age", "Old pairs"), expm1(q_age))
typical_passerine <- names(which.max(table(pairs$passerine)))

fe <- fixef(m_age)$cond; V <- vcov(m_age)$cond
tt <- delete.response(terms(reformulas::nobars(formula(m_age))))   # fixed-effect terms only
newd <- expand_grid(age_i = 1:3, biog = levels(pairs$biog),
                    log_mean_clutch = seq(min(pairs$log_mean_clutch), max(pairs$log_mean_clutch), length.out = 60)) |>
  mutate(age_c = q_age[age_i] - mean(pairs$la),
         latitude_abs = mean(pairs$latitude_abs), migration = mean(pairs$migration),
         passerine = factor(typical_passerine, levels = levels(pairs$passerine)),
         pair_clutch_source = factor("Both_GV", levels = levels(pairs$pair_clutch_source)),
         biog = factor(biog, levels = levels(pairs$biog)))
X <- model.matrix(tt, newd, contrasts.arg = list(biog = "contr.treatment", passerine = "contr.treatment",
                                                  pair_clutch_source = "contr.treatment"))
stopifnot(identical(colnames(X), names(fe)))
newd <- newd |> mutate(fit = drop(X %*% fe), se = sqrt(rowSums((X %*% V) * X)),
                       lo = fit - 1.96 * se, hi = fit + 1.96 * se,
                       clutch = exp(log_mean_clutch),
                       panel = factor(age_labels[age_i], levels = age_labels))

# observed pairs, split into thirds of pair age
pts <- pairs |>
  mutate(age_third = ntile(la, 3),
         panel = factor(age_labels[age_third], levels = age_labels),
         clutch = exp(log_mean_clutch))

# pooled 25-tree estimates for the panel labels
pool <- read_csv(file.path(out_dir, "all_trees_summary.csv"), show_col_types = FALSE) |>
  filter(test == "T3 age", grepl("sympatry effect, (young|median|old)", quantity)) |>
  mutate(panel = factor(case_when(grepl("young", quantity) ~ age_labels[1],
                                  grepl("median", quantity) ~ age_labels[2],
                                  grepl("old", quantity) ~ age_labels[3]), levels = age_labels),
         p_txt = if_else(as.numeric(p_one_sided) < 0.01, sprintf("%.3f", as.numeric(p_one_sided)),
                         sprintf("%.2f", as.numeric(p_one_sided))),
         label = sprintf("Sympatric minus allopatric slope\n%.2f (95%% CI %.2f to %.2f)\none-sided p = %s",
                         pooled_estimate, ci_low, ci_high, p_txt))

cols <- c(Allopatric = "#4d4d4d", Sympatric = "#c0392b")
p <- ggplot() +
  geom_point(data = pts, aes(clutch, pair_mean_dichro, colour = biog), shape = 16, size = 0.9, alpha = 0.25,
             position = position_jitter(width = 0.015, height = 0.06, seed = 1)) +
  geom_line(data = newd, aes(clutch, fit, colour = biog), linewidth = 1) +
  geom_text(data = pool, aes(x = 0.95, y = 9.8, label = label), hjust = 0, vjust = 1,
            size = 6.5 / .pt, lineheight = 0.95) +
  facet_wrap(~ panel, nrow = 1) +
  scale_x_log10(breaks = c(1, 2, 3, 5, 8, 12)) +
  scale_y_continuous(breaks = seq(0, 10, 2)) +
  coord_cartesian(ylim = c(-0.3, 10)) +
  scale_colour_manual(values = cols) +
  labs(x = "Pair mean clutch size (eggs, log scale)", y = "Pair mean dichromatism",
       colour = NULL) +
  theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        strip.background = element_blank(), strip.text = element_text(size = 9, hjust = 0),
        legend.position = "bottom", legend.text = element_text(size = 8),
        panel.spacing = grid::unit(0.8, "lines"))

# Methods:
# 1. 510 sister pairs (present in all 100 Cooney et al. 2017 trees) with clutch size and handbook dichromatism for both species; pair mean dichromatism = mean of the two species' summed five-region scores (negatives set to 0).
# 2. Lines: phylogenetic mixed model (glmmTMB, MCC tree of 100 BirdTree trees, one tip per pair) of pair mean dichromatism on log clutch x sympatric/allopatric x centred log(1 + pair age), adjusting for latitude, migration, passerine status and clutch data source; predictions at the 10th, 50th and 90th percentile of pair age with covariates held at typical values and the phylogenetic effect at zero. No confidence bands are drawn: with the phylogeny in the model the overall height of the lines is very uncertain, which would hide the slopes; the slope comparison and its uncertainty are given in each panel's label.
# 3. Points: observed pairs in the youngest, middle and oldest third of pair age, jittered slightly.
# 4. Panel labels: difference in clutch slope (sympatric minus allopatric) at that age, pooled over 25 BirdTree trees with Rubin's rules; p-values one-sided for a larger slope in sympatry.
# 5. Sympatric = any breeding-range overlap; allopatric = none.
ggsave(file.path(out_dir, "age_panels_fitted_lines.png"), p, width = 7.2, height = 3.4, units = "in", dpi = 300)
