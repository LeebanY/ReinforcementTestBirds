# =============================================================================
# 08_overlap_age_moderators.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Follow-up to the main test (06). Same response (pair mean dichromatism),
# covariates and phylogeny (MCC tree, glmmTMB propto term, one tip per pair).
#
# Q1 RANGE OVERLAP AS A CONTINUOUS VARIABLE
#    d ~ log_clutch * overlap + covariates + phylo      (all pairs; overlap 0-1,
#        allopatric pairs = 0). Prediction: the clutch slope increases with
#        overlap (positive interaction).
#    Check: the same within sympatric pairs only (overlap > 0), separating a
#        gradient with overlap from a jump at any contact.
#
# Q2 PAIR AGE
#    d ~ log_clutch * biog * age + covariates + phylo
#        age = log(1 + pair age, Myr), centred. Prediction: the sympatric-minus-
#        allopatric difference in clutch slope is larger in young pairs
#        (negative three-way interaction).
#
# Tests of predicted directions are reported one-sided (direction specified
# by theory before the analysis) alongside two-sided p-values.
#
# Run from the project root after 06 (needs output/mcc_tree.tre).
# Outputs (output/): moderators_results.csv, moderators_slopes.png
# =============================================================================

suppressPackageStartupMessages({library(tidyverse); library(ape); library(glmmTMB)})

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir <- "analyses/2026-12-11_clutch-reinforcement/output"

# ---- Data (as in 06) ---------------------------------------------------------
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
         pair_clutch_source = factor(pair_clutch_source, levels = c("Both_GV", "Mixed", "Both_MH")))

mcc <- read.tree(file.path(out_dir, "mcc_tree.tre"))
A <- vcv(mcc, corr = TRUE)
pairs <- pairs |> mutate(pair_tip = factor(species_a, levels = rownames(A)), g = factor(1))
stopifnot(!anyNA(pairs$pair_tip))

cat("Pairs:", nrow(pairs), "\n")
cat("Range overlap among sympatric pairs: median", round(median(pairs$range_overlap[pairs$range_overlap > 0]), 2),
    "| share with overlap = 1:", round(mean(pairs$range_overlap == 1), 2), "\n")
cat("Correlation of overlap with log(1 + age):", round(cor(pairs$range_overlap, pairs$la), 2),
    "| median age (Myr) allopatric", round(median(pairs$pair_age_mean_my[pairs$biog == "Allopatric"]), 2),
    "sympatric", round(median(pairs$pair_age_mean_my[pairs$biog == "Sympatric"]), 2), "\n")

cov_base <- "latitude_abs + migration + passerine + pair_clutch_source"
phylo    <- "+ propto(0 + pair_tip | g, A_sub)"
fit <- function(rhs, data = pairs) {
  # phylogenetic correlation matrix for exactly the pairs in this model
  data <- data |> mutate(pair_tip = droplevels(pair_tip))
  A_sub <- A[levels(data$pair_tip), levels(data$pair_tip)]
  glmmTMB(as.formula(paste("pair_mean_dichro ~", rhs, phylo)), data = data)
}

# linear combination of fixed effects: estimate, SE, two-sided p
lincomb <- function(m, w) {
  b <- fixef(m)$cond; V <- vcov(m)$cond
  if (!all(names(w) %in% names(b))) stop("unknown term(s): ", paste(setdiff(names(w), names(b)), collapse = ", "))
  w_full <- setNames(numeric(length(b)), names(b)); w_full[names(w)] <- w
  est <- sum(w_full * b); se <- sqrt(drop(t(w_full) %*% V %*% w_full))
  c(estimate = est, se = se, p_two = 2 * pnorm(-abs(est / se)))
}
row_out <- function(question, quantity, lc, predicted_sign = NA) {
  tibble(question, quantity, estimate = lc[["estimate"]], se = lc[["se"]],
         ci_low = lc[["estimate"]] - 1.96 * lc[["se"]], ci_high = lc[["estimate"]] + 1.96 * lc[["se"]],
         p_two_sided = lc[["p_two"]],
         p_one_sided = if (is.na(predicted_sign)) NA_real_ else pnorm(-predicted_sign * lc[["estimate"]] / lc[["se"]]))
}

# ---- Main contrast (06), for reference ---------------------------------------
m_main <- fit(paste("biog * log_mean_clutch + la +", cov_base))
res <- row_out("Main (06)", "Clutch slope: sympatric minus allopatric",
               lincomb(m_main, c("biogSympatric:log_mean_clutch" = 1)), +1)

# ---- Q1: continuous overlap ----------------------------------------------------
m_ov <- fit(paste("log_mean_clutch * range_overlap + la +", cov_base))
res <- bind_rows(res,
  row_out("Q1 overlap (all pairs)", "Change in clutch slope from overlap 0 to 1",
          lincomb(m_ov, c("log_mean_clutch:range_overlap" = 1)), +1),
  row_out("Q1 overlap (all pairs)", "Clutch slope at overlap 0",
          lincomb(m_ov, c("log_mean_clutch" = 1))),
  row_out("Q1 overlap (all pairs)", "Clutch slope at overlap 0.5",
          lincomb(m_ov, c("log_mean_clutch" = 1, "log_mean_clutch:range_overlap" = 0.5))),
  row_out("Q1 overlap (all pairs)", "Clutch slope at overlap 1",
          lincomb(m_ov, c("log_mean_clutch" = 1, "log_mean_clutch:range_overlap" = 1))))

sym <- filter(pairs, biog == "Sympatric")
m_ov_s <- fit(paste("log_mean_clutch * range_overlap + la +", cov_base), data = sym)
res <- bind_rows(res,
  row_out("Q1 overlap (sympatric pairs only)", "Change in clutch slope from overlap 0 to 1",
          lincomb(m_ov_s, c("log_mean_clutch:range_overlap" = 1)), +1))

# Model with both a jump at contact and a gradient with overlap
m_both <- fit(paste("log_mean_clutch * (biog + range_overlap) + la +", cov_base))
res <- bind_rows(res,
  row_out("Q1 jump + gradient", "Jump in clutch slope at any contact",
          lincomb(m_both, c("log_mean_clutch:biogSympatric" = 1)), +1),
  row_out("Q1 jump + gradient", "Further change in clutch slope, overlap 0 to 1",
          lincomb(m_both, c("log_mean_clutch:range_overlap" = 1)), +1))

# ---- Q2: pair age --------------------------------------------------------------
m_age <- fit(paste("log_mean_clutch * biog * age_c +", cov_base))
q_age <- quantile(pairs$la, c(0.1, 0.5, 0.9))
diff_at <- function(a) lincomb(m_age, c("log_mean_clutch:biogSympatric" = 1,
                                        "log_mean_clutch:biogSympatric:age_c" = unname(a) - mean(pairs$la)))
res <- bind_rows(res,
  row_out("Q2 pair age", "Change in sympatric-minus-allopatric clutch slope per unit log(1+age)",
          lincomb(m_age, c("log_mean_clutch:biogSympatric:age_c" = 1)), -1),
  row_out("Q2 pair age", sprintf("Sympatric-minus-allopatric clutch slope, young pairs (10th pct, %.1f Myr)", expm1(q_age[1])),
          diff_at(q_age[1]), +1),
  row_out("Q2 pair age", sprintf("Sympatric-minus-allopatric clutch slope, median age (%.1f Myr)", expm1(q_age[2])),
          diff_at(q_age[2]), +1),
  row_out("Q2 pair age", sprintf("Sympatric-minus-allopatric clutch slope, old pairs (90th pct, %.1f Myr)", expm1(q_age[3])),
          diff_at(q_age[3]), +1))

write_csv(res, file.path(out_dir, "moderators_results.csv"))
print(res |> mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)

# ---- Figure ----------------------------------------------------------------------
ov_grid <- tibble(overlap = seq(0, 1, 0.02)) |>
  rowwise() |>
  mutate(lc = list(lincomb(m_ov, c("log_mean_clutch" = 1, "log_mean_clutch:range_overlap" = overlap)))) |>
  mutate(est = lc[["estimate"]], lo = est - 1.96 * lc[["se"]], hi = est + 1.96 * lc[["se"]]) |>
  ungroup()
age_grid <- tibble(la = seq(quantile(pairs$la, 0.02), quantile(pairs$la, 0.98), length.out = 60)) |>
  rowwise() |>
  mutate(lc = list(diff_at(la))) |>
  mutate(est = lc[["estimate"]], lo = est - 1.96 * lc[["se"]], hi = est + 1.96 * lc[["se"]],
         age_my = expm1(la)) |>
  ungroup()

base_theme <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 9, hjust = 0),
        plot.tag = element_text(size = 10, face = "bold"))
blue <- "#1f5f8b"
pq <- function(r) { p <- r$p_one_sided; if (p < 0.001) "p < 0.001 (one-sided)" else sprintf("p = %.3f (one-sided)", p) }

r_ov  <- filter(res, question == "Q1 overlap (all pairs)", grepl("overlap 0 to 1", quantity))
r_age <- filter(res, question == "Q2 pair age", grepl("per unit", quantity))

p_a <- ggplot(ov_grid, aes(overlap, est)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = blue, alpha = 0.18) +
  geom_line(colour = blue, linewidth = 0.8) +
  geom_rug(data = pairs, aes(x = range_overlap), inherit.aes = FALSE, sides = "b",
           alpha = 0.25, length = grid::unit(0.03, "npc")) +
  annotate("text", x = 0.02, y = Inf, vjust = 1.4, hjust = 0, size = 7 / .pt,
           label = sprintf("change 0 to 1 = %.2f\n%s", r_ov$estimate, pq(r_ov))) +
  scale_x_continuous(labels = scales::percent) +
  labs(x = "Breeding-range overlap", y = "Clutch-size slope\n(pair mean dichromatism)",
       title = "Clutch slope vs range overlap", tag = "a") +
  base_theme

p_b <- ggplot(age_grid, aes(age_my, est)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = blue, alpha = 0.18) +
  geom_line(colour = blue, linewidth = 0.8) +
  geom_rug(data = pairs, aes(x = pair_age_mean_my), inherit.aes = FALSE, sides = "b",
           alpha = 0.25, length = grid::unit(0.03, "npc")) +
  annotate("text", x = Inf, y = Inf, vjust = 1.4, hjust = 1, size = 7 / .pt,
           label = sprintf("change per log(1 + age) = %.2f\n%s", r_age$estimate, pq(r_age))) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 2, 5, 10, 20)) +
  labs(x = "Pair age (million years, log scale)",
       y = "Sympatric minus allopatric\nclutch-size slope",
       title = "Sympatry effect vs pair age", tag = "b") +
  base_theme

# Methods:
# 1. 510 sister pairs (present in all 100 Cooney et al. 2017 trees) with clutch size and handbook dichromatism for both species; response = pair mean dichromatism (mean of the two species' summed five-region scores, negatives set to 0).
# 2. All models: glmmTMB with a phylogenetic random effect from the MCC tree of 100 BirdTree trees (one tip per pair), adjusting for latitude, migration, passerine status and clutch data source.
# 3. Panel a: model with log clutch x range overlap (0 = allopatric, 1 = complete overlap) plus log(1 + pair age); line = estimated clutch slope at each overlap, band = 95% CI; rug = observed overlaps.
# 4. Panel b: model with log clutch x sympatric/allopatric x centred log(1 + pair age); line = estimated difference in clutch slope (sympatric minus allopatric) at each pair age, band = 95% CI; rug = observed pair ages.
# 5. p-values in the panels are one-sided tests of the predicted direction (panel a: slope rises with overlap; panel b: sympatry effect larger in younger pairs).
png(file.path(out_dir, "moderators_slopes.png"), width = 7.2, height = 3.1, units = "in", res = 300)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_b, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
invisible(dev.off())
