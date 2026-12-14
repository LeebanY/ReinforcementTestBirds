# =============================================================================
# 05_dichromatism_clutch_sympatry.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Question: is sexual dichromatism (proxy for strength of sexual selection /
# mate preference) higher in sister pairs that invest more in reproduction
# (larger clutches), when the two species are sympatric, but not when they
# are allopatric?
#
# Dichromatism: Gonzalez-Voyer et al. 2022 handbook scores (= Cooney et al.
# 2022): five body regions each scored -2..2; here the SUM of the five
# (whole numbers, mostly 0-10). 61% of species score 0. Negative sums
# (female brighter; 2.5% of species) are set to 0 in the main analysis.
#
# Parts
#   A. Pair-level measures compared (linear / logistic models):
#      pair mean, lower of the two species, both species dichromatic (0/1),
#      absolute difference; each with and without order/family random effects.
#   B. Species-level two-part (hurdle) model, glmmTMB:
#      part 1 - is the species dichromatic at all? (binomial)
#      part 2 - if so, how strongly? (truncated negative binomial)
#      Clutch split into the pair's mean (between-pair effect) and the
#      species' deviation from it (within-pair effect = independent contrast).
#      Random effects: pair; pair + family.
#   C. Discordant pairs: where only one sister is dichromatic, is it the
#      sister with the larger clutch? (sign test by biogeography)
#   D. Figure.
#
# All controls: log(1 + pair age), absolute latitude, migration, passerine.
# NOT YET PHYLOGENETIC (taxonomic random effects only). Next: MCMCglmm on a
# species-level tree.
#
# Run from the project root after 01 (03 adds colour, not needed here).
# Outputs (output/): dichro_pair_measures.csv, dichro_hurdle.csv,
#   dichro_discordant_pairs.csv, dichro_clutch_sympatry.png
# =============================================================================

suppressPackageStartupMessages({library(tidyverse); library(lme4); library(glmmTMB)})

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir <- "analyses/2026-12-11_clutch-reinforcement/output"

regions <- c("pl.head", "pl.back", "pl.belly", "pl.wings", "pl.tail")
gv <- read_csv("Gonzalez_Voyer_2022.csv", show_col_types = FALSE,
               name_repair = "unique_quiet", guess_max = 20000) |>
  transmute(species, order = str_trim(order), family = str_trim(family),
            dichro_sum = rowSums(across(all_of(regions))))

pairs <- read_csv(file.path(out_dir, "pairs_stable.csv"), show_col_types = FALSE) |>
  filter(!is.na(clutch_a), !is.na(clutch_b)) |>
  left_join(gv |> select(species, order, family), by = c("species_a" = "species")) |>
  left_join(gv |> select(species, ds_a = dichro_sum), by = c("species_a" = "species")) |>
  left_join(gv |> select(species, ds_b = dichro_sum), by = c("species_b" = "species")) |>
  filter(!is.na(ds_a), !is.na(ds_b)) |>
  mutate(biog = factor(if_else(range_overlap > 0, "Sympatric", "Allopatric")),
         la = log1p(pair_age_mean_my),
         ya = pmax(ds_a, 0), yb = pmax(ds_b, 0),
         d_mean = (ya + yb) / 2, d_min = pmin(ya, yb),
         d_both = as.integer(ya > 0 & yb > 0), d_absdiff = abs(ya - yb))

cat("Pairs:", nrow(pairs), "| species used twice:",
    sum(duplicated(c(pairs$species_a, pairs$species_b))), "\n")

controls <- "la + latitude_abs + migration + passerine"

# -----------------------------------------------------------------------------
# A. Pair-level measures
# -----------------------------------------------------------------------------
fit_pair <- function(resp, relatedness, binom = FALSE) {
  re <- if (relatedness) "+ (1 | order/family)" else ""
  f_nest <- as.formula(paste(resp, "~ biog + biog:log_mean_clutch +", controls, re))
  f_add  <- as.formula(paste(resp, "~ biog + log_mean_clutch +", controls, re))
  f_int  <- as.formula(paste(resp, "~ biog * log_mean_clutch +", controls, re))
  fit <- function(f) {
    if (binom && relatedness) glmer(f, pairs, family = binomial)
    else if (binom) glm(f, pairs, family = binomial)
    else if (relatedness) lmer(f, pairs, REML = FALSE)
    else lm(f, pairs)
  }
  m <- fit(f_nest); cf <- coef(summary(m)); r <- grep(":log_mean_clutch", rownames(cf))
  pcol <- grep("Pr\\(", colnames(cf))
  p <- if (length(pcol)) cf[r, pcol] else 2 * pnorm(-abs(cf[r, 3]))
  a <- if (binom && !relatedness) anova(fit(f_add), fit(f_int), test = "Chisq") else anova(fit(f_add), fit(f_int))
  tibble(response = resp, relatedness_term = if (relatedness) "order/family" else "none",
         allopatric_slope = cf[r[1], 1], allopatric_p = p[1],
         sympatric_slope = cf[r[2], 1], sympatric_p = p[2],
         p_slopes_differ = tail(na.omit(a[[grep("Pr\\(", names(a))[1]]]), 1))
}
pair_res <- map_dfr(c("d_mean", "d_min", "d_absdiff"),
                    \(v) bind_rows(fit_pair(v, FALSE), fit_pair(v, TRUE))) |>
  bind_rows(fit_pair("d_both", FALSE, TRUE), fit_pair("d_both", TRUE, TRUE))
write_csv(pair_res, file.path(out_dir, "dichro_pair_measures.csv"))
print(pair_res |> mutate(across(where(is.double), ~ signif(.x, 3))), width = Inf)

# -----------------------------------------------------------------------------
# B. Species-level two-part (hurdle) model
# -----------------------------------------------------------------------------
species <- bind_rows(
  pairs |> transmute(pair_id, species = species_a, clutch = clutch_a, y = ya, ds = ds_a,
                     biog, la, latitude_abs, migration, passerine, family),
  pairs |> transmute(pair_id, species = species_b, clutch = clutch_b, y = yb, ds = ds_b,
                     biog, la, latitude_abs, migration, passerine, family)) |>
  mutate(lc = log(clutch)) |>
  group_by(pair_id) |> mutate(lc_pair = mean(lc), lc_dev = lc - lc_pair) |> ungroup()

fit_hurdle <- function(re, data = species) {
  fx <- "biog + biog:lc_pair + biog:lc_dev"
  glmmTMB(as.formula(paste("y ~", fx, "+", controls, "+", re)),
          ziformula = as.formula(paste("~", fx, "+", controls, "+", re)),
          family = truncated_nbinom2, data = data)
}
tidy_hurdle <- function(m, label) {
  s <- summary(m)$coefficients
  bind_rows(
    as_tibble(s$zi[grep(":lc_", rownames(s$zi)), c(1, 2, 4)], rownames = "term") |>
      mutate(part = "1 dichromatic at all (zero part: negative = MORE likely dichromatic)"),
    as_tibble(s$cond[grep(":lc_", rownames(s$cond)), c(1, 2, 4)], rownames = "term") |>
      mutate(part = "2 how strongly, if dichromatic")) |>
    rename(estimate = Estimate, se = `Std. Error`, p = `Pr(>|z|)`) |>
    mutate(model = label, .before = 1)
}
hurdle_res <- bind_rows(
  tidy_hurdle(fit_hurdle("(1 | pair_id)"), "pair"),
  tidy_hurdle(fit_hurdle("(1 | pair_id) + (1 | family)"), "pair + family"),
  tidy_hurdle(fit_hurdle("(1 | pair_id) + (1 | family)", filter(species, ds >= 0)),
              "pair + family, female-biased species dropped"))
write_csv(hurdle_res, file.path(out_dir, "dichro_hurdle.csv"))
print(hurdle_res |> mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)

# -----------------------------------------------------------------------------
# C. Discordant pairs (pure within-pair contrast)
# -----------------------------------------------------------------------------
disc <- pairs |>
  filter((ya > 0) != (yb > 0), clutch_a != clutch_b) |>
  mutate(larger_clutch_is_dichromatic = if_else(clutch_a > clutch_b, ya > 0, yb > 0))
disc_res <- disc |>
  group_by(biog) |>
  summarise(n_pairs = n(), k = sum(larger_clutch_is_dichromatic),
            share = k / n_pairs,
            ci_low = binom.test(k, n_pairs)$conf.int[1],
            ci_high = binom.test(k, n_pairs)$conf.int[2],
            p_sign_test = binom.test(k, n_pairs, 0.5)$p.value, .groups = "drop")
write_csv(disc_res, file.path(out_dir, "dichro_discordant_pairs.csv"))
print(disc_res)

# -----------------------------------------------------------------------------
# D. Figure
# -----------------------------------------------------------------------------
cols <- c(Allopatric = "#4d4d4d", Sympatric = "#c0392b")
base_theme <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        legend.text = element_text(size = 8), legend.title = element_blank(),
        plot.title = element_text(size = 9, hjust = 0),
        plot.tag = element_text(size = 10, face = "bold"))

# a: share of species that are dichromatic, by pair clutch size (quintiles within group)
bins <- species |>
  group_by(biog) |>
  mutate(bin = ntile(lc_pair, 5)) |>
  group_by(biog, bin) |>
  summarise(x = exp(mean(lc_pair)), k = sum(y > 0), n = n(), .groups = "drop") |>
  rowwise() |>
  mutate(p = k / n, lo = binom.test(k, n)$conf.int[1], hi = binom.test(k, n)$conf.int[2]) |>
  ungroup()
grid <- species |> group_by(biog) |>
  summarise(lc_pair = list(seq(min(lc_pair), max(lc_pair), length.out = 60)), .groups = "drop") |>
  unnest(lc_pair)
grid$fit <- predict(glm(I(y > 0) ~ biog * lc_pair, binomial, species), grid, type = "response")

p_a <- ggplot() +
  geom_line(data = grid, aes(exp(lc_pair), fit, colour = biog), linewidth = 0.7) +
  geom_pointrange(data = bins, aes(x, p, ymin = lo, ymax = hi, colour = biog),
                  size = 0.25, linewidth = 0.4) +
  scale_x_log10(breaks = c(1, 2, 3, 5, 8, 12)) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  scale_colour_manual(values = cols) +
  labs(x = "Pair mean clutch size (eggs)", y = "Species that are dichromatic",
       title = "Is a species dichromatic at all?", tag = "a") +
  base_theme + theme(legend.position = c(0.25, 0.9))

# b: among dichromatic species, how strongly
p_b <- ggplot(filter(species, y > 0), aes(exp(lc_pair), y, colour = biog)) +
  geom_point(shape = 16, size = 1, alpha = 0.4,
             position = position_jitter(width = 0.02, height = 0.15, seed = 1)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.7) +
  scale_x_log10(breaks = c(1, 2, 3, 5, 8, 12)) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = "Pair mean clutch size (eggs)",
       y = "Dichromatism score (sum of 5 regions)",
       title = "If dichromatic, how strongly?", tag = "b") +
  base_theme

# c: discordant pairs
p_c <- ggplot(disc_res, aes(biog, share, colour = biog)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_pointrange(aes(ymin = ci_low, ymax = ci_high), size = 0.35, linewidth = 0.5) +
  geom_text(aes(label = paste0("n = ", n_pairs), y = ci_low - 0.06), size = 7 / .pt, colour = "black") +
  scale_y_continuous(limits = c(0.2, 1), labels = scales::percent) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = NULL, y = "Larger-clutch sister is the\ndichromatic one",
       title = "Within pairs", tag = "c") +
  base_theme

# Methods:
# 1. Sister pairs present in all 100 replicate Jetz et al. trees (Cooney et al. 2017) with clutch size (Gonzalez-Voyer 2022, gaps from Myhrvold 2015) and handbook dichromatism scores (Gonzalez-Voyer 2022) for both species; each species is one data point.
# 2. Dichromatism = sum of five body-region scores (each -2 to 2); negative sums set to 0; a species counts as dichromatic if its sum is above 0.
# 3. Sympatric = any breeding-range overlap; allopatric = none.
# 4. Panel a: points are the share of dichromatic species within fifths of pair mean clutch size, with exact binomial 95% intervals; lines are simple logistic fits for display (the reported tests come from the hurdle models with pair and family random effects and controls).
# 5. Panel b: dichromatic species only, jittered slightly; lines are least-squares fits for display.
# 6. Panel c: pairs where exactly one sister is dichromatic and clutch sizes differ; share in which the dichromatic sister has the larger clutch, with exact binomial 95% intervals; dashed line = 50% (no association).
png(file.path(out_dir, "dichro_clutch_sympatry.png"), width = 7.2, height = 2.9, units = "in", res = 300)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 3, widths = grid::unit(c(1, 1, 0.75), "null"))))
print(p_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_b, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
print(p_c, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 3))
invisible(dev.off())

# -----------------------------------------------------------------------------
# E. Figure: the simple version - pair mean dichromatism vs pair mean clutch
# -----------------------------------------------------------------------------
pm <- filter(pair_res, response == "d_mean", relatedness_term == "none")
lab_pm <- tibble(biog = factor(c("Allopatric", "Sympatric")),
                 n = as.integer(table(pairs$biog)),
                 slope = c(pm$allopatric_slope, pm$sympatric_slope),
                 p = c(pm$allopatric_p, pm$sympatric_p),
                 zeros = as.integer(tapply(pairs$d_mean == 0, pairs$biog, sum))) |>
  mutate(txt = sprintf("n = %d pairs (%d at zero)\nslope %.2f, p = %.3f", n, zeros, slope, p))

p_pm <- ggplot(pairs, aes(mean_clutch, d_mean, colour = biog)) +
  geom_point(shape = 16, size = 1.1, alpha = 0.45,
             position = position_jitter(width = 0.02, height = 0.08, seed = 1)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.7, fill = "grey80") +
  geom_text(data = lab_pm, aes(x = 0.95, y = 9.6, label = txt), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 7 / .pt, lineheight = 0.95) +
  facet_wrap(~ biog) +
  scale_x_log10(breaks = c(1, 2, 3, 5, 8, 12)) +
  scale_y_continuous(limits = c(-0.2, 10), breaks = seq(0, 10, 2)) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = "Pair mean clutch size (eggs)",
       y = "Pair mean dichromatism\n(mean of the two species' scores)",
       title = "Pair mean dichromatism vs pair mean clutch size") +
  base_theme + theme(strip.background = element_blank(),
                     strip.text = element_text(size = 9, hjust = 0))

# Methods:
# 1. Same 510 sister pairs as above; each point is one pair.
# 2. Each species' dichromatism = sum of five body-region handbook scores (Gonzalez-Voyer 2022), negative sums set to 0; the pair value is the mean of the two species.
# 3. Sympatric = any breeding-range overlap; allopatric = none.
# 4. Lines are least-squares fits with 95% confidence bands for display; printed slopes and p-values come from the pair-level model that also adjusts for log(1 + pair age), latitude, migration, passerine status and clutch data source (no relatedness term).
# 5. Points are jittered slightly because clutch sizes and scores are often whole numbers.
ggsave(file.path(out_dir, "dichro_pair_mean_clutch.png"), p_pm,
       width = 7.2, height = 3.2, units = "in", dpi = 300)
