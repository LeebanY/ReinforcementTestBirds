# =============================================================================
# 03_hbw_colour_distance.R
# Analysis: 2026-12-11_clutch-reinforcement
#
# Between-species plumage colour distance for each stable sister pair, from
# Han, Huang & Liu (2026, Ecology 107: e70320; Dryad doi:10.5061/dryad.70rxwdc6s):
# K-means colour composition (24 colour classes) of every Handbook of the Birds
# of the World Alive illustration.
#
# Steps
#   1. Read the illustration table and colour classes straight from Data_S1.zip.
#   2. Drop colour class 14 (RGB ~255,255,255). It makes up a median ~15% of
#      every illustration, including mostly black birds, so it is mainly
#      background left after the extraction step, not plumage. Renormalise the
#      remaining 23 classes to sum to 1.
#   3. One colour profile per species and sex: adult/unspecified-age plates,
#      nominate subspecies where available, default morph where available,
#      averaged over any remaining plates. Male = "Male" plates, else
#      "Monomorphic"; female = "Female" plates, else "Monomorphic".
#   4. Map Cooney (BirdTree/Jetz) names to HBW (eBird 2019) names:
#      exact match -> Myhrvold 2015 bird synonym table -> same species epithet
#      (allowing for gender endings) within the same family. Every match is
#      labelled in output/hbw_name_crosswalk.csv for checking.
#   5. Distances between the two species, separately for males and females:
#      - Bray-Curtis dissimilarity of the colour proportions (ignores how
#        similar the colour classes are to each other);
#      - quadratic-form colour distance, where colour classes that are close
#        in CIELAB space count as partly the same colour
#        (A_ij = 1 - dE_ij / max dE).
#      Pairs whose two species map to the same HBW species (lumped in HBW)
#      get no distance.
#
# Caveats: human-visible RGB only (no UV); paintings, not specimens; colour
# proportions ignore where on the body a colour sits.
#
# Requires 01_build_pair_dataset.R. Run from the project root.
# Outputs (output/): hbw_name_crosswalk.csv, pairs_stable_colour.csv
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))

if (!file.exists("ReinforcementBirds.Rproj")) {
  stop("Run this script from the ReinforcementBirds project root.")
}
out_dir <- "analyses/2026-12-11_clutch-reinforcement/output"

# -----------------------------------------------------------------------------
# 1. Read HBW colour data from the zip
# -----------------------------------------------------------------------------
tmp <- file.path(tempdir(), "hbw")
info_f <- "Data_S1/Information_for_Illustrations_and_proportion_of_24_colors.csv"
cls_f  <- "Data_S1/RGB_values_for_color_classification.csv"
unzip("Data_S1.zip", files = c(info_f, cls_f), exdir = tmp, overwrite = TRUE)

illus <- read_csv(file.path(tmp, info_f), show_col_types = FALSE,
                  na = c("", "NA")) |>
  mutate(sp = str_replace_all(str_trim(Sci_name), "\\s+", "_"),
         Family = str_trim(Family))
classes <- read_csv(file.path(tmp, cls_f), show_col_types = FALSE) |>
  rename(class = `Color classification`)

colour_cols <- paste0("color", 1:24)
keep_cols   <- setdiff(colour_cols, "color14")

cat("color14 share per illustration: median",
    round(median(illus$color14), 3), "\n")

illus <- illus |>
  mutate(total_kept = rowSums(across(all_of(keep_cols))),
         across(all_of(keep_cols), ~ .x / total_kept))

# -----------------------------------------------------------------------------
# 2. Species x sex colour profiles
# -----------------------------------------------------------------------------
plates <- illus |>
  filter(!Age %in% c("Juvenile", "Immature")) |>
  group_by(sp, Sex) |>
  # prefer nominate subspecies, then the default morph, where they exist
  filter(if (any(Subspecies == "nominate", na.rm = TRUE)) Subspecies == "nominate" else TRUE) |>
  filter(if (any(Morph == "None", na.rm = TRUE)) Morph == "None" else TRUE) |>
  ungroup()

by_sex <- plates |>
  group_by(sp, Sex) |>
  summarise(n_plates = n(), across(all_of(keep_cols), mean), .groups = "drop")

profile_for <- function(target) {
  by_sex |>
    filter(Sex %in% c(target, "Monomorphic")) |>
    group_by(sp) |>
    # use the sex-specific plate if there is one, else the monomorphic plate
    filter(if (any(Sex == target)) Sex == target else TRUE) |>
    ungroup() |>
    rename(plate_type = Sex)
}
prof_m <- profile_for("Male")
prof_f <- profile_for("Female")

# -----------------------------------------------------------------------------
# 3. Name crosswalk: Cooney/BirdTree -> HBW/eBird 2019
# -----------------------------------------------------------------------------
pairs <- read_csv(file.path(out_dir, "pairs_stable.csv"), show_col_types = FALSE)
cooney_sp <- sort(unique(c(pairs$species_a, pairs$species_b)))
hbw_sp <- unique(illus$sp)
hbw_family <- illus |> distinct(sp, Family) |> deframe()

syn <- read_csv("ECOL_96_269(1)/Supplemental_Materials/Supplemental_Table_6_Aves_Synonyms.csv",
                show_col_types = FALSE, na = c("", "NA", "-999"),
                col_types = cols(.default = col_character())) |>
  transmute(a = paste(genus, species, sep = "_"),
            b = paste(synonymous_genus, synonymous_species, sep = "_")) |>
  filter(!str_detect(a, "NA"), !str_detect(b, "NA"), a != b) |>
  distinct()
syn <- bind_rows(syn, rename(syn, a = b, b = a)) |> distinct()

gv_family <- read_csv("Gonzalez_Voyer_2022.csv", show_col_types = FALSE,
                      name_repair = "unique_quiet", guess_max = 20000) |>
  transmute(species, family = str_trim(family)) |> deframe()

epithet <- function(x) str_split_fixed(x, "_", 2)[, 2]
stem    <- function(e) str_remove(e, "(us|a|um|is|e)$")

# Known false match from the epithet+family rule (Madagascan Bernieria vs
# Asian Fulvetta share an outdated family label in Gonzalez-Voyer 2022).
blocked <- c("Bernieria_cinereiceps")

match_one <- function(s) {
  if (s %in% hbw_sp) return(c(s, "exact"))
  cand <- intersect(syn$b[syn$a == s], hbw_sp)
  if (length(cand) > 1) cand <- cand[epithet(cand) == epithet(s)]
  if (length(cand) == 1) return(c(cand, "synonym"))
  if (s %in% blocked) return(c(NA, "blocked"))
  fam <- gv_family[s]
  cand <- hbw_sp[stem(epithet(hbw_sp)) == stem(epithet(s)) &
                   hbw_family[hbw_sp] == fam]
  cand <- cand[!is.na(cand)]
  if (length(cand) == 1) return(c(cand, "epithet+family"))
  c(NA, "unmatched")
}
xw <- map(cooney_sp, match_one)
crosswalk <- tibble(cooney_species = cooney_sp,
                    hbw_species    = map_chr(xw, 1),
                    match_type     = map_chr(xw, 2))
write_csv(crosswalk, file.path(out_dir, "hbw_name_crosswalk.csv"))
print(count(crosswalk, match_type))

# -----------------------------------------------------------------------------
# 4. Colour distances
# -----------------------------------------------------------------------------
lab <- grDevices::convertColor(as.matrix(classes[, c("R", "G", "B")]) / 255,
                               from = "sRGB", to = "Lab")
rownames(lab) <- classes$class
lab <- lab[keep_cols, ]
dE <- as.matrix(dist(lab))                 # CIELAB distance between classes
A  <- 1 - dE / max(dE)                     # similarity matrix for the QF distance

bray_curtis <- function(p, q) sum(abs(p - q)) / 2
qf_distance <- function(p, q) { d <- p - q; sqrt(max(0, drop(t(d) %*% A %*% d))) }

pair_distances <- function(prof, sex_label) {
  m <- as.matrix(prof[, keep_cols]); rownames(m) <- prof$sp
  pt <- deframe(prof[, c("sp", "plate_type")])
  pairs |>
    select(pair_id, species_a, species_b) |>
    left_join(crosswalk, by = c("species_a" = "cooney_species")) |>
    rename(hbw_a = hbw_species, match_a = match_type) |>
    left_join(crosswalk, by = c("species_b" = "cooney_species")) |>
    rename(hbw_b = hbw_species, match_b = match_type) |>
    mutate(ok = !is.na(hbw_a) & !is.na(hbw_b) & hbw_a != hbw_b &
                hbw_a %in% rownames(m) & hbw_b %in% rownames(m)) |>
    rowwise() |>
    mutate(bc = if (ok) bray_curtis(m[hbw_a, ], m[hbw_b, ]) else NA_real_,
           qf = if (ok) qf_distance(m[hbw_a, ], m[hbw_b, ]) else NA_real_,
           plate_a = if (ok) pt[[hbw_a]] else NA_character_,
           plate_b = if (ok) pt[[hbw_b]] else NA_character_) |>
    ungroup() |>
    select(pair_id, hbw_a, hbw_b, match_a, match_b, bc, qf, plate_a, plate_b) |>
    rename_with(~ paste0(.x, "_", sex_label), c(bc, qf, plate_a, plate_b))
}

dist_m <- pair_distances(prof_m, "male")
dist_f <- pair_distances(prof_f, "female") |> select(pair_id, ends_with("_female"))

pairs_colour <- pairs |>
  left_join(dist_m, by = "pair_id") |>
  left_join(dist_f, by = "pair_id") |>
  rename(colour_dist_bc_male = bc_male, colour_dist_qf_male = qf_male,
         colour_dist_bc_female = bc_female, colour_dist_qf_female = qf_female)
write_csv(pairs_colour, file.path(out_dir, "pairs_stable_colour.csv"))

# -----------------------------------------------------------------------------
# 5. Coverage and a sanity check
# -----------------------------------------------------------------------------
n_lumped <- sum(!is.na(pairs_colour$hbw_a) & pairs_colour$hbw_a == pairs_colour$hbw_b, na.rm = TRUE)
cat("\nPairs whose two species are one species in HBW (no distance):", n_lumped, "\n")
cat("Stable pairs with male colour distance:",
    sum(!is.na(pairs_colour$colour_dist_qf_male)), "of", nrow(pairs_colour), "\n")
cat("  ... and clutch size:",
    sum(!is.na(pairs_colour$colour_dist_qf_male) & !is.na(pairs_colour$mean_clutch)), "\n")
print(pairs_colour |>
        filter(!is.na(colour_dist_qf_male), !is.na(mean_clutch)) |>
        count(overlap_class))

# Sanity check: within-species male-female colour distance should rise with
# the handbook dichromatism score (species with separate male and female plates).
both <- inner_join(prof_m |> filter(plate_type == "Male"),
                   prof_f |> filter(plate_type == "Female"),
                   by = "sp", suffix = c("_m", "_f"))
mf <- tibble(sp = both$sp,
             mf_qf = map_dbl(seq_len(nrow(both)), \(i)
               qf_distance(unlist(both[i, paste0(keep_cols, "_m")]),
                           unlist(both[i, paste0(keep_cols, "_f")]))))
gv_dichro <- read_csv("Gonzalez_Voyer_2022.csv", show_col_types = FALSE,
                      name_repair = "unique_quiet", guess_max = 20000) |>
  select(species, dichro) |> deframe()
mf$dichro <- unname(gv_dichro[mf$sp])
ok <- !is.na(mf$dichro)
cat("\nSanity check: male-female distance vs handbook dichromatism (Spearman rho) =",
    round(cor(mf$mf_qf[ok], mf$dichro[ok], method = "spearman"), 3),
    "on", sum(ok), "species with separate male and female plates\n")
