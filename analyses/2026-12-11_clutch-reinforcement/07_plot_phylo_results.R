# =============================================================================
# 07_plot_phylo_results.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Figure of the main test (script 06): the clutch-size slope for pair mean
# dichromatism in sympatric and allopatric sister pairs, estimated
#   - without phylogeny (same covariates, ordinary least squares)
#   - with phylogeny, MCC tree (main result)
#   - with phylogeny, each of 10 individual BirdTree trees (small points)
#
# Run from the project root after 06.
# Output (output/): phylo_pairmean_slopes.png
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir <- "analyses/2026-12-11_clutch-reinforcement/output"

# ---- No-phylogeny model (same data and covariates as 06) ---------------------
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
         pair_mean_dichro = (pmax(ds_a, 0) + pmax(ds_b, 0)) / 2,
         pair_clutch_source = factor(pair_clutch_source, levels = c("Both_GV", "Mixed", "Both_MH")))
m0 <- lm(pair_mean_dichro ~ biog + biog:log_mean_clutch + la + latitude_abs +
           migration + passerine + pair_clutch_source, data = pairs)
cf0 <- coef(summary(m0)); k <- grep(":log_mean_clutch", rownames(cf0))
no_phylo <- tibble(group = c("Allopatric", "Sympatric"),
                   clutch_slope = cf0[k, 1],
                   ci_low = cf0[k, 1] - qt(0.975, m0$df.residual) * cf0[k, 2],
                   ci_high = cf0[k, 1] + qt(0.975, m0$df.residual) * cf0[k, 2],
                   p = cf0[k, 4],
                   model = "Without phylogeny")

# ---- Phylogenetic results from 06 --------------------------------------------
mcc   <- read_csv(file.path(out_dir, "phylo_pairmean_results.csv"), show_col_types = FALSE) |>
  transmute(group, clutch_slope, ci_low, ci_high, p, model = "With phylogeny (MCC tree)")
trees <- read_csv(file.path(out_dir, "phylo_pairmean_tree_check.csv"), show_col_types = FALSE) |>
  mutate(model = "With phylogeny (MCC tree)")
n_pairs <- count(pairs, biog) |> deframe()

est <- bind_rows(no_phylo, mcc) |>
  mutate(model = factor(model, levels = c("Without phylogeny", "With phylogeny (MCC tree)")),
         group_lab = factor(sprintf("%s pairs\n(n = %d)", group, n_pairs[group]),
                            levels = rev(sprintf("%s pairs\n(n = %d)", c("Sympatric", "Allopatric"),
                                                 n_pairs[c("Sympatric", "Allopatric")]))),
         lab = case_when(p < 0.001 ~ "p < 0.001",
                         p < 0.01  ~ sprintf("p = %.3f", p),
                         TRUE      ~ sprintf("p = %.2f", p)))
trees <- trees |> mutate(group_lab = factor(sprintf("%s pairs\n(n = %d)", group, .env$n_pairs[group]),
                                            levels = levels(est$group_lab)))

cols <- c("Without phylogeny" = "#9a9a9a", "With phylogeny (MCC tree)" = "#1f5f8b")
dodge <- position_dodge(width = 0.55)

p <- ggplot(est, aes(x = clutch_slope, y = group_lab, colour = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  # 10 individual trees, drawn at the "with phylogeny" position
  geom_point(data = trees, aes(x = clutch_slope, y = group_lab),
             inherit.aes = FALSE, colour = "#1f5f8b", shape = 1, size = 1.3, alpha = 0.8,
             position = position_nudge(y = 0.25)) +
  annotate("text", x = max(trees$clutch_slope[trees$group == "Sympatric"]) + 0.05,
           y = 2.25, label = "10 individual trees", hjust = 0, size = 7 / .pt, colour = "#1f5f8b") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.7,
                orientation = "y", position = dodge) +
  geom_point(size = 2.4, position = dodge) +
  geom_text(aes(x = ci_high, label = lab), hjust = -0.15, size = 7 / .pt,
            position = dodge, show.legend = FALSE) +
  scale_colour_manual(values = cols, breaks = names(cols)) +
  scale_x_continuous(limits = c(-1.4, 2.0), breaks = seq(-1, 2, 0.5)) +
  labs(x = "Change in pair mean dichromatism per unit log clutch size\n(slope, 95% CI)",
       y = NULL,
       title = "With phylogeny, clutch size no longer predicts dichromatism in sympatry") +
  guides(colour = guide_legend(reverse = TRUE)) +
  theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.text.y = element_text(size = 9),
        plot.title = element_text(size = 9, hjust = 0),
        legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 8),
        axis.line.y = element_blank(), axis.ticks.y = element_blank())

# Methods:
# 1. 510 sister pairs found in all 100 replicate Jetz et al. trees (Cooney et al. 2017) with clutch size (Gonzalez-Voyer 2022, gaps from Myhrvold 2015) and handbook dichromatism (Gonzalez-Voyer 2022) for both species; pair mean dichromatism = mean of the two species' summed five-region scores, negative sums set to 0.
# 2. Model: pair mean dichromatism ~ sympatric/allopatric + a separate log clutch slope for each group + log(1 + pair age) + latitude + migration + passerine + clutch data source.
# 3. Grey: fitted by least squares without phylogeny. Blue filled: fitted with glmmTMB including a phylogenetic random effect from the maximum clade credibility tree of 100 BirdTree trees (Hackett backbone), one tip per pair.
# 4. Bars are 95% confidence intervals; open blue circles are the same phylogenetic model refitted on 10 individual BirdTree trees.
# 5. Sympatric = any breeding-range overlap; allopatric = none.
ggsave(file.path(out_dir, "phylo_pairmean_slopes.png"), p, width = 7.2, height = 3.2, units = "in", dpi = 300)
