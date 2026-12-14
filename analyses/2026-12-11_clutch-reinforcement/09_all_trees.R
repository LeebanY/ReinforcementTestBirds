# =============================================================================
# 09_all_trees.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Phylogenetic uncertainty: the three tests of scripts 06 and 08, refitted on
# each of the 100 BirdTree trees (Jetz et al. 2012, HackettStage2Full, from the
# birdtree.org pruner) instead of only the MCC tree.
#
# Per tree (glmmTMB, phylogenetic random effect, one tip per pair; covariates
# as in 06/08):
#   T1 main:    d ~ biog * log_clutch + la + covariates
#               -> sympatric minus allopatric clutch slope (and each slope)
#   T2 overlap: d ~ log_clutch * overlap + la + covariates
#               -> change in clutch slope from overlap 0 to 1
#   T3 age:     d ~ log_clutch * biog * age_c + covariates
#               -> change in the sympatry effect per log(1 + Myr); sympatry
#                  effect in young (10th pct), median and old (90th pct) pairs
# All tests use Wald z from each tree's fit.
#
# Pooling across trees (Rubin's rules, as for multiple imputation):
#   pooled estimate = mean of per-tree estimates
#   total variance  = mean within-tree variance + (1 + 1/m) x between-tree variance
#   reference distribution: normal (large residual df)
# Also reported: median, 2.5-97.5% range across trees, share of trees with
# one-sided p < 0.05 in the predicted direction.
#
# Restartable: per-tree rows are appended to output/all_trees_per_tree.csv
# and trees already done are skipped. MAX_TREES limits fitting and pooling to
# trees 1..MAX_TREES; POOL_ONLY=1 pools saved results without fitting.
# Run of 2026-12-14: stopped after 28 trees (about 2 min per tree here);
# results pooled over trees 1-25 (MAX_TREES=25, POOL_ONLY=1).
#
# Run from the project root after 06.
# Outputs (output/): all_trees_per_tree.csv, all_trees_summary.csv
# =============================================================================

suppressPackageStartupMessages({library(tidyverse); library(ape); library(glmmTMB); library(parallel)})

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir   <- "analyses/2026-12-11_clutch-reinforcement/output"
TREE_FILE <- Sys.getenv("TREE_FILE", "tree-pruner-67470ed6-c0ca-43df-9502-5dd0834006f2/output.nex")
N_CORES   <- as.integer(Sys.getenv("N_CORES", "2"))
MAX_TREES <- as.integer(Sys.getenv("MAX_TREES", "100"))  # trees 1..MAX_TREES are fitted and pooled
POOL_ONLY <- identical(Sys.getenv("POOL_ONLY"), "1")     # skip fitting; pool what is saved
per_tree_file <- file.path(out_dir, "all_trees_per_tree.csv")

# ---- Data (as in 06/08) ------------------------------------------------------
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
         g = factor(1))
q_age <- quantile(pairs$la, c(0.1, 0.5, 0.9))

trees <- tryCatch(read.nexus(TREE_FILE), error = function(e) read.tree(TREE_FILE))
if (inherits(trees, "phylo")) trees <- c(trees)
stopifnot(all(pairs$species_a %in% trees[[1]]$tip.label))
cat("Trees:", length(trees), "| pairs:", nrow(pairs), "\n")

cov_base <- "latitude_abs + migration + passerine + pair_clutch_source"

lincomb <- function(m, w) {
  b <- fixef(m)$cond; V <- vcov(m)$cond
  if (!all(names(w) %in% names(b))) stop("unknown term(s): ", paste(setdiff(names(w), names(b)), collapse = ", "))
  w_full <- setNames(numeric(length(b)), names(b)); w_full[names(w)] <- unname(w)
  c(estimate = sum(w_full * b), se = sqrt(drop(t(w_full) %*% V %*% w_full)))
}

fit_tree <- function(i) {
  tr <- keep.tip(trees[[i]], pairs$species_a)
  A  <- vcv(tr, corr = TRUE)
  d  <- pairs |> mutate(pair_tip = factor(species_a, levels = rownames(A)))
  fit <- function(rhs) glmmTMB(as.formula(paste("pair_mean_dichro ~", rhs,
                                                "+ propto(0 + pair_tip | g, A)")), data = d)
  m1 <- fit(paste("biog * log_mean_clutch + la +", cov_base))
  m2 <- fit(paste("log_mean_clutch * range_overlap + la +", cov_base))
  m3 <- fit(paste("log_mean_clutch * biog * age_c +", cov_base))
  dage <- function(a) lincomb(m3, c("log_mean_clutch:biogSympatric" = 1,
                                    "log_mean_clutch:biogSympatric:age_c" = unname(a) - mean(pairs$la)))
  rows <- list(
    c(test = "T1 main", quantity = "sympatric minus allopatric clutch slope", sign = 1,
      lincomb(m1, c("biogSympatric:log_mean_clutch" = 1))),
    c(test = "T1 main", quantity = "clutch slope, allopatric", sign = NA,
      lincomb(m1, c("log_mean_clutch" = 1))),
    c(test = "T1 main", quantity = "clutch slope, sympatric", sign = NA,
      lincomb(m1, c("log_mean_clutch" = 1, "biogSympatric:log_mean_clutch" = 1))),
    c(test = "T2 overlap", quantity = "change in clutch slope, overlap 0 to 1", sign = 1,
      lincomb(m2, c("log_mean_clutch:range_overlap" = 1))),
    c(test = "T3 age", quantity = "change in sympatry effect per log(1+Myr)", sign = -1,
      lincomb(m3, c("log_mean_clutch:biogSympatric:age_c" = 1))),
    c(test = "T3 age", quantity = "sympatry effect, young pairs (10th pct)", sign = 1, dage(q_age[1])),
    c(test = "T3 age", quantity = "sympatry effect, median age", sign = 1, dage(q_age[2])),
    c(test = "T3 age", quantity = "sympatry effect, old pairs (90th pct)", sign = 1, dage(q_age[3])))
  bind_rows(lapply(rows, \(r) as_tibble(as.list(r)))) |>
    mutate(tree = i, estimate = as.numeric(estimate), se = as.numeric(se), sign = as.numeric(sign),
           converged = isTRUE(m1$fit$convergence == 0) && isTRUE(m2$fit$convergence == 0) && isTRUE(m3$fit$convergence == 0),
           .before = 1)
}

done <- if (file.exists(per_tree_file)) unique(read_csv(per_tree_file, show_col_types = FALSE)$tree) else integer(0)
todo <- if (POOL_ONLY) integer(0) else setdiff(seq_len(min(MAX_TREES, length(trees))), done)
cat("Trees already done:", length(done), "| to do:", length(todo), "\n")
for (chunk in split(todo, ceiling(seq_along(todo) / N_CORES))) {
  t0 <- Sys.time()
  out <- mclapply(chunk, \(i) tryCatch(fit_tree(i), error = function(e) {
    tibble(tree = i, error = conditionMessage(e)) }), mc.cores = N_CORES)
  out <- bind_rows(out)
  if ("error" %in% names(out)) { print(filter(out, !is.na(error))); out <- filter(out, is.na(error)) |> select(-error) }
  write_csv(out, per_tree_file, append = file.exists(per_tree_file))
  cat(sprintf("trees %s done (%.0f s)\n", paste(chunk, collapse = ","),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# ---- Pool across trees ----------------------------------------------------------
pt <- read_csv(per_tree_file, show_col_types = FALSE) |> filter(tree <= MAX_TREES)
cat("\nTrees pooled:", n_distinct(pt$tree), "(trees 1 to", max(pt$tree), ")", "| any model not converged in",
    n_distinct(pt$tree[!pt$converged]), "trees\n")
summary_tbl <- pt |>
  group_by(test, quantity) |>
  summarise(n_trees = n(),
            sign = first(sign),
            pooled_estimate = mean(estimate),
            within_var = mean(se^2), between_var = var(estimate),
            pooled_se = sqrt(within_var + (1 + 1 / n_trees) * between_var),
            ci_low = pooled_estimate - 1.96 * pooled_se,
            ci_high = pooled_estimate + 1.96 * pooled_se,
            p_two_sided = 2 * pnorm(-abs(pooled_estimate / pooled_se)),
            p_one_sided = if (is.na(sign)) NA_real_ else pnorm(-sign * pooled_estimate / pooled_se),
            median_across_trees = median(estimate),
            q025_across_trees = quantile(estimate, 0.025),
            q975_across_trees = quantile(estimate, 0.975),
            share_trees_one_sided_p_below_0.05 =
              if (is.na(sign)) NA_real_ else mean(pnorm(-sign * estimate / se) < 0.05),
            .groups = "drop") |>
  select(-within_var, -between_var)
write_csv(summary_tbl, file.path(out_dir, "all_trees_summary.csv"))
print(summary_tbl |> mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)
