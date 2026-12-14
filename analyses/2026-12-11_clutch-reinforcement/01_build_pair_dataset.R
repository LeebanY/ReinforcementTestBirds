# =============================================================================
# 01_build_pair_dataset.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Builds the high-confidence sister-pair dataset for the reinforcement test:
#   does mean reproductive investment (clutch size) of a pair predict the
#   strength of prezygotic isolation where ranges overlap, but not in allopatry?
#
# Run from the project root (the folder holding ReinforcementBirds.Rproj),
# e.g. by opening the RStudio project and sourcing this file.
#
# Inputs (project root, unchanged):
#   Cooneyetal2017EcoLettersDataset2.csv           sister pairs x 100 Jetz trees (+ "mcc")
#   Gonzalez_Voyer_2022.csv                         clutch size (primary) + dichromatism
#   ECOL_96_269(1)/Data_Files/Amniote_Database_Aug_2015.csv   Myhrvold 2015 (clutch, clutches/yr)
#
# Outputs (output/):
#   pairs_stable.csv          one row per pair found in ALL 100 replicate trees
#   pair_age_by_tree.csv      pair age in each of the 100 trees (for per-tree PGLS later)
#   species_clutch_sources.csv  per-species clutch size from each source (used by 02)
#
# Deliberately NOT included (decision 2026-12-11):
#   - Barber et al. 2024 sexual-selection scores (not a dichromatism measure)
#   - Residual testes mass / opportunity for sexual selection (not relevant)
#   - Playback data (Weir & Price 2019; Freeman et al. 2023): kept in the
#     project root for a later, separate low-power analysis.
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
analysis_dir <- "analyses/2026-12-11_clutch-reinforcement"
out_dir <- file.path(analysis_dir, "output")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Cooney et al. 2017, dataset 2: sister pairs across replicate trees
# -----------------------------------------------------------------------------
# The Tree column holds 1-100 (replicate Jetz et al. 2012 trees) and "mcc"
# (a further 1306 rows, presumably the maximum clade credibility tree).
# Read it as text so the two kinds of value are not mixed up.
cooney_raw <- read_csv("Cooneyetal2017EcoLettersDataset2.csv",
                       col_types = cols(Tree = col_character(), .default = col_guess()),
                       show_col_types = FALSE)
stopifnot(ncol(cooney_raw) == 12)
names(cooney_raw) <- c("species_1", "species_2", "tree", "pair_age_my",
                       "dichromatism_cooney", "range_overlap", "latitude_abs",
                       "migration", "territoriality", "body_mass_log",
                       "passerine", "region")

cooney <- cooney_raw |>
  mutate(tree = str_trim(tree),
         # Order-free pair identifier: the same two species can appear as
         # species_1/species_2 in one tree and the other way round in another.
         species_a = pmin(species_1, species_2),
         species_b = pmax(species_1, species_2),
         pair_id   = paste(species_a, species_b, sep = "|"))

replicate_trees <- cooney |> filter(tree %in% as.character(1:100))
stopifnot(n_distinct(replicate_trees$tree) == 100)

trees_per_pair <- replicate_trees |>
  group_by(pair_id) |>
  summarise(n_trees = n_distinct(tree), .groups = "drop")

# High-confidence set: sister pairs recovered in 100% of the replicate trees.
stable_ids <- trees_per_pair |> filter(n_trees == 100) |> pull(pair_id)

cat("Replicate trees:", n_distinct(replicate_trees$tree), "\n")
cat("Distinct pairs across replicate trees:", nrow(trees_per_pair), "\n")
cat("Pairs present in all 100 trees:", length(stable_ids), "\n")
cat("  of which also in the mcc tree:",
    sum(stable_ids %in% cooney$pair_id[cooney$tree == "mcc"]), "\n")

# Pair age differs between trees (the trees differ in branch lengths); every
# other Cooney variable is a property of the species and is constant.
pair_age_by_tree <- replicate_trees |>
  filter(pair_id %in% stable_ids) |>
  transmute(pair_id, tree = as.integer(tree), pair_age_my) |>
  arrange(pair_id, tree)

constant_check <- replicate_trees |>
  filter(pair_id %in% stable_ids) |>
  group_by(pair_id) |>
  summarise(across(c(range_overlap, dichromatism_cooney, latitude_abs,
                     migration, territoriality, body_mass_log),
                   n_distinct), .groups = "drop")
stopifnot(all(as.matrix(constant_check[, -1]) == 1))

pairs <- replicate_trees |>
  filter(pair_id %in% stable_ids) |>
  group_by(pair_id, species_a, species_b) |>
  summarise(
    pair_age_mean_my   = mean(pair_age_my),
    pair_age_median_my = median(pair_age_my),
    pair_age_sd_my     = sd(pair_age_my),
    across(c(range_overlap, dichromatism_cooney, latitude_abs, migration,
             territoriality, body_mass_log, passerine, region), first),
    .groups = "drop") |>
  left_join(cooney |> filter(tree == "mcc") |>
              select(pair_id, pair_age_mcc_my = pair_age_my),
            by = "pair_id")

# -----------------------------------------------------------------------------
# 2. Biogeography
# -----------------------------------------------------------------------------
# Range overlap (Cooney et al. 2017) = overlap area / area of the smaller range.
# Cooney et al. found the dichromatism effect only at narrow overlap (<20%),
# so keep both the binary split and a three-level class.
pairs <- pairs |>
  mutate(
    biogeography = factor(if_else(range_overlap == 0, "Allopatric", "Overlapping"),
                          levels = c("Allopatric", "Overlapping")),
    overlap_class = factor(case_when(
      range_overlap == 0    ~ "Allopatric",
      range_overlap <= 0.20 ~ "Narrow (0-20%)",
      TRUE                  ~ "Extensive (>20%)"),
      levels = c("Allopatric", "Narrow (0-20%)", "Extensive (>20%)")))

# -----------------------------------------------------------------------------
# 3. Clutch size: Gonzalez-Voyer et al. 2022 (primary) + Myhrvold et al. 2015
# -----------------------------------------------------------------------------
gonzalez_voyer <- read_csv("Gonzalez_Voyer_2022.csv", show_col_types = FALSE,
                           guess_max = 20000, name_repair = "unique_quiet")
stopifnot(!anyDuplicated(gonzalez_voyer$species))

gv <- gonzalez_voyer |>
  transmute(species,
            clutch_gv     = if_else(clutch.size > 0, clutch.size, NA_real_),
            clutch_gv_ref = clutch.size_ref,
            # Per-species sexual dichromatism scored from Handbook of the Birds
            # of the World plates (head, back, belly, wings, tail; -2 to 2 each),
            # summarised in the 'dichro' column. Candidate response variable.
            dichromatism_gv = dichro)

myhrvold <- read_csv("ECOL_96_269(1)/Data_Files/Amniote_Database_Aug_2015.csv",
                     show_col_types = FALSE, guess_max = 30000,
                     na = c("", "NA", "-999")) |>
  filter(class == "Aves") |>
  transmute(species = paste(genus, species, sep = "_"),
            clutch_mh          = if_else(litter_or_clutch_size_n > 0,
                                         litter_or_clutch_size_n, NA_real_),
            clutches_per_yr_mh = if_else(litters_or_clutches_per_y > 0,
                                         litters_or_clutches_per_y, NA_real_))
n_dup_mh <- sum(duplicated(myhrvold$species))
if (n_dup_mh > 0) {
  warning(n_dup_mh, " duplicated Myhrvold species names; keeping the first row of each.")
  myhrvold <- distinct(myhrvold, species, .keep_all = TRUE)
}

species_traits <- full_join(gv, myhrvold, by = "species") |>
  mutate(clutch        = coalesce(clutch_gv, clutch_mh),
         clutch_source = case_when(!is.na(clutch_gv) ~ "GV",
                                   !is.na(clutch_mh) ~ "MH"))

write_csv(species_traits |>
            select(species, clutch_gv, clutch_mh, clutches_per_yr_mh) |>
            filter(!is.na(clutch_gv) | !is.na(clutch_mh)),
          file.path(out_dir, "species_clutch_sources.csv"))

add_species <- function(df, suffix) {
  key <- paste0("species_", suffix)
  df |> left_join(
    species_traits |>
      select(species, clutch, clutch_source, clutch_gv, clutch_mh,
             clutches_per_yr_mh, dichromatism_gv) |>
      rename_with(~ paste0(.x, "_", suffix), -species),
    by = setNames("species", key))
}

pairs <- pairs |>
  add_species("a") |>
  add_species("b") |>
  mutate(
    pair_clutch_source = factor(case_when(
      clutch_source_a == "GV" & clutch_source_b == "GV" ~ "Both_GV",
      clutch_source_a == "MH" & clutch_source_b == "MH" ~ "Both_MH",
      !is.na(clutch_source_a) & !is.na(clutch_source_b) ~ "Mixed"),
      levels = c("Both_GV", "Mixed", "Both_MH")),
    # Primary predictor: log of the pair's mean clutch size.
    mean_clutch     = (clutch_a + clutch_b) / 2,
    log_mean_clutch = log(mean_clutch),
    # Sensitivity predictor (Myhrvold only): total annual reproductive output.
    mean_annual_output_mh = (clutch_mh_a * clutches_per_yr_mh_a +
                             clutch_mh_b * clutches_per_yr_mh_b) / 2,
    # Dichromatism, per species (GV) -> pair summaries. Which of these is the
    # response is still to be decided; see README.
    dichromatism_gv_mean    = (dichromatism_gv_a + dichromatism_gv_b) / 2,
    dichromatism_gv_absdiff = abs(dichromatism_gv_a - dichromatism_gv_b))

write_csv(pairs, file.path(out_dir, "pairs_stable.csv"))
write_csv(pair_age_by_tree, file.path(out_dir, "pair_age_by_tree.csv"))

# -----------------------------------------------------------------------------
# 4. Coverage summary
# -----------------------------------------------------------------------------
cat("\nStable pairs with clutch size for both species:",
    sum(!is.na(pairs$mean_clutch)), "of", nrow(pairs), "\n")
print(count(filter(pairs, !is.na(mean_clutch)), pair_clutch_source))
print(count(filter(pairs, !is.na(mean_clutch)), overlap_class))
cat("Stable pairs with clutch + clutches/yr (Myhrvold) for both species:",
    sum(!is.na(pairs$mean_annual_output_mh)), "\n")
cat("Stable pairs with clutch + GV dichromatism for both species:",
    sum(!is.na(pairs$mean_clutch) & !is.na(pairs$dichromatism_gv_absdiff)), "\n")
