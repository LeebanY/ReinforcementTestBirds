# =============================================================================
# 06_phylo_glmmtmb_dichromatism.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# HYPOTHESIS: in sympatric sister pairs, pair mean dichromatism increases with
# pair mean clutch size; in allopatric pairs it does not.
#
# MODEL (one row per sister pair):
#   pair mean dichromatism ~ biogeography
#                            + clutch slope within sympatric pairs
#                            + clutch slope within allopatric pairs
#                            + log(1 + pair age) + latitude + migration
#                            + passerine + clutch data source
#                            + phylogeny
#   - pair mean dichromatism: mean of the two species' handbook scores
#     (sum of five body regions, Gonzalez-Voyer 2022; negative sums set to 0)
#   - clutch: log of the pair's mean clutch size
#   - sympatric = any breeding-range overlap; allopatric = none
#   - phylogeny: a random effect whose correlation between pairs is given by
#     the tree (glmmTMB propto() term), one tip per pair
#   Reported: the clutch slope in each group and a likelihood-ratio test of
#   whether the two slopes differ.
#
# TREE: maximum clade credibility (MCC) tree of 100 BirdTree trees (Jetz et
# al. 2012, Stage2 Hackett backbone; birdtree.org subset), topology from
# phangorn::maxCladeCred, node heights = mean across the 100 trees.
# Robustness: the same model on N_CHECK individual trees.
#
# Usage: put the birdtree.org file in the project root and set TREE_FILE;
# run from the project root after 01.
# Outputs (output/): mcc_tree.tre, phylo_pairmean_results.csv,
#   phylo_pairmean_tree_check.csv
# =============================================================================

suppressPackageStartupMessages({library(tidyverse); library(ape); library(phangorn); library(glmmTMB)})

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir   <- "analyses/2026-12-11_clutch-reinforcement/output"
TREE_FILE <- Sys.getenv("TREE_FILE",
  "tree-pruner-67470ed6-c0ca-43df-9502-5dd0834006f2/output.nex")  # birdtree.org, HackettStage2Full, 100 trees
N_CHECK   <- as.integer(Sys.getenv("N_CHECK", "10"))
set.seed(20261211)

# -----------------------------------------------------------------------------
# 1. Data: one row per pair
# -----------------------------------------------------------------------------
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

# -----------------------------------------------------------------------------
# 2. Trees
# -----------------------------------------------------------------------------
trees <- tryCatch(read.nexus(TREE_FILE), error = function(e) read.tree(TREE_FILE))
if (inherits(trees, "phylo")) trees <- c(trees)
all_sp <- c(pairs$species_a, pairs$species_b)
missing <- setdiff(all_sp, trees[[1]]$tip.label)
cat("Trees:", length(trees), "| tips:", Ntip(trees[[1]]),
    "| analysed species missing from the trees:", length(missing), "\n")
if (length(missing)) {
  print(head(missing, 30))
  pairs <- filter(pairs, !species_a %in% missing, !species_b %in% missing)
}

# Are the analysed pairs still sisters in these trees (among analysed species)?
sister_share <- map_dbl(trees, function(tr) {
  tr <- keep.tip(tr, c(pairs$species_a, pairs$species_b))
  pa <- tr$edge[match(match(pairs$species_a, tr$tip.label), tr$edge[, 2]), 1]
  pb <- tr$edge[match(match(pairs$species_b, tr$tip.label), tr$edge[, 2]), 1]
  mean(pa == pb)
})
cat("Analysed pairs that are sisters in each tree: median", round(median(sister_share), 3),
    "(range", round(min(sister_share), 3), "-", round(max(sister_share), 3), ")\n")

# MCC topology, branch lengths from mean node heights across the trees
keep <- pairs$species_a                                # one tip per pair
trees_pr <- lapply(trees, keep.tip, tip = keep)
class(trees_pr) <- "multiPhylo"
mcc <- maxCladeCred(trees_pr, rooted = TRUE)
clade_key <- function(tr) { pp <- prop.part(tr); sapply(pp, \(x) paste(sort(attr(pp, "labels")[x]), collapse = "|")) }
key_mcc <- clade_key(mcc)
heights <- sapply(trees_pr, function(tr) branching.times(tr)[match(key_mcc, clade_key(tr))])
node_h <- rowMeans(heights, na.rm = TRUE)
h_all <- c(rep(0, Ntip(mcc)), node_h)
mcc$edge.length <- pmax(h_all[mcc$edge[, 1]] - h_all[mcc$edge[, 2]], 1e-6)
write.tree(mcc, file.path(out_dir, "mcc_tree.tre"))
cat("MCC tree:", Ntip(mcc), "tips (one per pair)\n")

# -----------------------------------------------------------------------------
# 3. Model
# -----------------------------------------------------------------------------
controls <- "la + latitude_abs + migration + passerine + pair_clutch_source"

fit_pair_model <- function(tr, label) {
  A <- vcv(tr, corr = TRUE)
  d <- pairs |> mutate(pair_tip = factor(species_a, levels = rownames(A)), g = factor(1))
  phylo <- "+ propto(0 + pair_tip | g, A)"
  m_sep <- glmmTMB(as.formula(paste("pair_mean_dichro ~ biog + biog:log_mean_clutch +", controls, phylo)), data = d)
  m_com <- glmmTMB(as.formula(paste("pair_mean_dichro ~ biog + log_mean_clutch +", controls, phylo)), data = d)
  cf <- summary(m_sep)$coefficients$cond
  k  <- grep(":log_mean_clutch", rownames(cf))
  tibble(tree = label,
         group = sub("biog", "", sub(":log_mean_clutch", "", rownames(cf)[k])),
         n_pairs = as.integer(table(d$biog)),
         clutch_slope = cf[k, "Estimate"], se = cf[k, "Std. Error"],
         ci_low = clutch_slope - 1.96 * se, ci_high = clutch_slope + 1.96 * se,
         p = cf[k, "Pr(>|z|)"],
         p_slopes_differ = anova(m_com, m_sep)$`Pr(>Chisq)`[2])
}

res_mcc <- fit_pair_model(mcc, "MCC")
write_csv(res_mcc, file.path(out_dir, "phylo_pairmean_results.csv"))
cat("\n== Main result (MCC tree) ==\n")
print(res_mcc |> mutate(across(where(is.double), ~ signif(.x, 3))), width = Inf)

# Same model without the phylogeny, for comparison
d0 <- pairs
m0 <- lm(as.formula(paste("pair_mean_dichro ~ biog + biog:log_mean_clutch +", controls)), data = d0)
cat("\nSame model without phylogeny (slopes):\n")
print(round(coef(summary(m0))[grep(":log_mean_clutch", names(coef(m0))), ], 4))

# -----------------------------------------------------------------------------
# 4. Robustness: individual trees
# -----------------------------------------------------------------------------
idx <- sample(length(trees_pr), min(N_CHECK, length(trees_pr)))
res_check <- map_dfr(idx, \(i) fit_pair_model(trees_pr[[i]], paste0("tree_", i)))
write_csv(res_check, file.path(out_dir, "phylo_pairmean_tree_check.csv"))
cat("\n== Same model on", length(idx), "individual trees ==\n")
print(res_check |> group_by(group) |>
        summarise(median_slope = median(clutch_slope), min_slope = min(clutch_slope),
                  max_slope = max(clutch_slope), share_p_below_0.05 = mean(p < 0.05),
                  median_p_slopes_differ = median(p_slopes_differ), .groups = "drop"))
