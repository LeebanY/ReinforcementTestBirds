# ============================================================================
# Reinforcement in Birds: Data Integration & Preliminary Analysis
# ============================================================================
#
# HYPOTHESIS: Average reproductive investment (clutch size) should positively
# predict the strength of prezygotic reproductive isolation (RI) in parapatric
# species pairs, but not in allopatric pairs. This tests the prediction that
# species with more to lose from hybridisation are under stronger selection
# to avoid it — a direct cost-of-gametic-wastage argument for reinforcement.
#
# DESIGN: Species-pair level analysis using the Cooney et al. 2017 sister
# species dataset as backbone. Clutch size added from two external datasets.
#
# RESPONSE VARIABLE — IMPORTANT NOTE:
# The true response variable is between-species PLUMAGE DIVERGENCE, calculated
# from raw spectrophotometric colour measurements (UV-Vis) provided by
# C. Cooney (pers. comm.), accounting for avian tetrachromatic visual
# sensitivities. This is a measure of how different two species look to each
# other, and serves as the proxy for prezygotic RI / species recognition.
#
# This is DISTINCT from within-species sexual dichromatism (male vs. female
# of the same species), which is what the 'Dichromatism' column in the Cooney
# 2017 dataset measures. That variable reflects sexual selection intensity
# within a species, not species recognition between species.
#
# The plumage divergence data has not yet been integrated. Sections 7–9
# currently use 'Dichromatism' from Cooney 2017 as a temporary placeholder
# only, to allow the pipeline to run end-to-end. Once Chris's colour data
# are available, replace 'Dichromatism' with 'PlumageDivergence_Pair'
# throughout (see Section 6: Plumage Divergence Integration, below).
#
# ANALYSIS APPROACH: Models are run across all 100 replicate Jetz et al.
# phylogenetic trees in the Cooney dataset, propagating phylogenetic
# uncertainty. Effect sizes are summarised across trees.
#
# NOTE ON STATISTICAL MODEL: The lm() calls below are placeholders for
# initial exploration. Before finalising, replace with PGLS (phylogenetic
# generalised least squares, e.g. via 'caper' package) to properly account
# for phylogenetic non-independence of species pairs.
# ============================================================================

library(tidyverse)
library(ggpubr)

# ============================================================================
# 1. LOAD DATA
# ============================================================================

# --- 1a. Backbone: Cooney et al. 2017 avian sister species pairs ---
# 1306 sister species pairs across 100 replicate Jetz et al. phylogenetic
# trees. Contains: pair age (MY), range overlap, dichromatism, latitude,
# migration, territoriality, body mass, passerine/non-passerine, region.
# Cooney CR et al. (2017) Ecology Letters 20: 863–871. doi:10.1111/ele.12780
Cooney2017 <- read.csv("Cooneyetal2017EcoLettersDataset2.csv")

# --- 1b. Clutch size – PRIMARY source: Gonzalez-Voyer et al. 2022 ---
# Larger species coverage (~5682 bird species with clutch data).
# Also contains a suite of parental care variables retained here
# in case they are useful as covariates in later analyses.
# Gonzalez-Voyer A et al. (2022) Ecology Letters 25: 647–660.
# doi:10.1111/ele.13938
GonzalezVoyer2022 <- read.csv("Gonzalez_Voyer_2022.csv")

# --- 1c. Clutch size – SUPPLEMENTARY source: Myhrvold et al. 2015 ---
# Amniote life-history database. Smaller bird coverage but also contains
# clutches-per-year, which is used in sensitivity analyses (see end of script).
# Myhrvold NP et al. (2015) Ecology 96: 3109. doi:10.1890/15-0846R.1
Myhrvold2015 <- read.csv("ECOL_96_269(1)/Data_Files/Amniote_Database_Aug_2015.csv") %>%
  filter(class == "Aves") %>%
  mutate(full_name = gsub(" ", "_", paste(genus, species)))

# ============================================================================
# 2. MATCH CLUTCH SIZE DATA TO COONEY PAIRS
# ============================================================================

# --- 2a. GonzalezVoyer2022 (primary) ---
GV_clutch <- GonzalezVoyer2022 %>%
  filter(clutch.size > 0) %>%
  select(species, clutch.size, clutch.size_ref)

Cooney2017$ClutchSize_Sp1_GV   <- GV_clutch$clutch.size[match(Cooney2017$Species.1, GV_clutch$species)]
Cooney2017$ClutchSize_Sp2_GV   <- GV_clutch$clutch.size[match(Cooney2017$Species.2, GV_clutch$species)]
Cooney2017$ClutchSizeRef_Sp1_GV <- GV_clutch$clutch.size_ref[match(Cooney2017$Species.1, GV_clutch$species)]
Cooney2017$ClutchSizeRef_Sp2_GV <- GV_clutch$clutch.size_ref[match(Cooney2017$Species.2, GV_clutch$species)]

# --- 2b. Myhrvold2015 (supplementary) ---
Cooney2017$ClutchSize_Sp1_MH <- Myhrvold2015$litter_or_clutch_size_n[match(Cooney2017$Species.1, Myhrvold2015$full_name)]
Cooney2017$ClutchSize_Sp2_MH <- Myhrvold2015$litter_or_clutch_size_n[match(Cooney2017$Species.2, Myhrvold2015$full_name)]

# Clutches-per-year from Myhrvold only — retained for sensitivity analyses
# (see Section S1 at end of script). Not used in main analysis.
Cooney2017$ClutchesPerYear_Sp1_MH <- Myhrvold2015$litters_or_clutches_per_y[match(Cooney2017$Species.1, Myhrvold2015$full_name)]
Cooney2017$ClutchesPerYear_Sp2_MH <- Myhrvold2015$litters_or_clutches_per_y[match(Cooney2017$Species.2, Myhrvold2015$full_name)]

# ============================================================================
# 3. BUILD COMBINED CLUTCH SIZE VARIABLE WITH DATA SOURCE COVARIATE
# ============================================================================
#
# Strategy: GonzalezVoyer2022 is the primary source (larger coverage).
# Where GV is missing for a species, fill with Myhrvold2015.
# A 'PairDataSource' covariate records where the data came from for each pair.
# This should be included as a fixed effect in models to absorb any
# systematic differences in clutch size estimates between datasets.
# Categories: "Both_GV" (reference), "Mixed", "Both_MH".

Cooney2017 <- Cooney2017 %>%
  mutate(
    # Per-species combined clutch size and source label
    ClutchSize_Sp1 = case_when(
      !is.na(ClutchSize_Sp1_GV) & ClutchSize_Sp1_GV > 0 ~ ClutchSize_Sp1_GV,
      !is.na(ClutchSize_Sp1_MH) & ClutchSize_Sp1_MH > 0 ~ ClutchSize_Sp1_MH,
      TRUE ~ NA_real_
    ),
    ClutchSize_Sp1_Source = case_when(
      !is.na(ClutchSize_Sp1_GV) & ClutchSize_Sp1_GV > 0 ~ "GV",
      !is.na(ClutchSize_Sp1_MH) & ClutchSize_Sp1_MH > 0 ~ "MH",
      TRUE ~ NA_character_
    ),
    ClutchSize_Sp2 = case_when(
      !is.na(ClutchSize_Sp2_GV) & ClutchSize_Sp2_GV > 0 ~ ClutchSize_Sp2_GV,
      !is.na(ClutchSize_Sp2_MH) & ClutchSize_Sp2_MH > 0 ~ ClutchSize_Sp2_MH,
      TRUE ~ NA_real_
    ),
    ClutchSize_Sp2_Source = case_when(
      !is.na(ClutchSize_Sp2_GV) & ClutchSize_Sp2_GV > 0 ~ "GV",
      !is.na(ClutchSize_Sp2_MH) & ClutchSize_Sp2_MH > 0 ~ "MH",
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(
    # Pair-level data source covariate
    PairDataSource = case_when(
      ClutchSize_Sp1_Source == "GV" & ClutchSize_Sp2_Source == "GV" ~ "Both_GV",
      ClutchSize_Sp1_Source == "MH" & ClutchSize_Sp2_Source == "MH" ~ "Both_MH",
      !is.na(ClutchSize_Sp1_Source) & !is.na(ClutchSize_Sp2_Source) ~ "Mixed",
      TRUE ~ NA_character_
    ),
    # Set reference level to the most common category
    PairDataSource = factor(PairDataSource, levels = c("Both_GV", "Mixed", "Both_MH"))
  )

# ============================================================================
# 4. CALCULATE PAIR-LEVEL AVERAGE CLUTCH SIZE (PRIMARY PREDICTOR)
# ============================================================================
#
# Average clutch size across both species in a pair, log-transformed.
# Log transformation is appropriate because clutch size is right-skewed
# and the reinforcement cost-of-hybridisation argument operates on a
# proportional (multiplicative) scale.
# This is the main predictor variable (X axis) in the analysis.

Cooney2017 <- Cooney2017 %>%
  mutate(
    MeanClutchSize_Pair    = (ClutchSize_Sp1 + ClutchSize_Sp2) / 2,
    LogMeanClutchSize_Pair = log(MeanClutchSize_Pair)
  )

# ============================================================================
# 5. DEFINE BIOGEOGRAPHY (BINARY)
# ============================================================================
#
# Allopatric:  Range.overlap == 0
# Parapatric:  Range.overlap > 0  (any non-zero overlap, including narrow contact)
#
# Note: following Cooney et al. (2017), "sympatry" in this dataset really
# refers to parapatry — narrow range overlap between recently diverged sister
# species. The dichromatism effect in Cooney et al. was significant only for
# narrow (<20%) range overlap, not extensive sympatry. We use a binary
# allopatric/parapatric distinction throughout as our primary variable.

Cooney2017 <- Cooney2017 %>%
  mutate(
    Biogeography = case_when(
      Range.overlap == 0 ~ "Allopatric",
      Range.overlap >  0 ~ "Parapatric",
      TRUE ~ NA_character_
    ),
    Biogeography = factor(Biogeography, levels = c("Allopatric", "Parapatric"))
  )

# An additional step is obviously pruning the data to see how many pairs I have appropriate clutch size data for.
Cooney2017 <- Cooney2017 %>%
  filter(!is.na(MeanClutchSize_Pair))

Cooney2017_tr1<-Cooney2017 %>%
  filter(Tree == "1")

# I want to do a quick test of log(average clutch size) between allopatry and parapatry.
ggplot(Cooney2017_tr1, aes(x=Biogeography, y=LogMeanClutchSize_Pair, colour=Biogeography))+
  geom_boxplot()+
  geom_jitter(alpha=0.25, size=0.5)+
  theme_bw()

ggplot(Cooney2017_tr1, aes(x=LogMeanClutchSize_Pair, fill=Biogeography))+
  geom_histogram(alpha=0.6)+
  theme_bw()



# ============================================================================
# 6. PLUMAGE DIVERGENCE: IMPORT AND CALCULATE (RESPONSE VARIABLE)
# ============================================================================
#
# Data source: raw spectrophotometric colour measurements from museum
# specimens, provided by C. Cooney (pers. comm.; see also Cooney et al. 2017
# dataset 1 for a subset of passerines). The full dataset covers many
# thousands of species, predominantly passerines, with measurements for
# both sexes.
#
# The file is expected to be a CSV with one row per species, containing:
#   - A species name column matching BirdTree taxonomy (check with Cooney)
#   - Colour measurement columns for males and females separately
#     (likely principal component scores or raw reflectance values across
#      wavelength bands in the UV-Vis spectrum, e.g. PC1–PC4 or nm channels)
#
# CONTACT CHRIS before proceeding to confirm:
#   (a) exact file format and column names
#   (b) whether the data are already in a colour space that accounts for
#       avian visual sensitivities, or whether that transformation is needed
#   (c) species name taxonomy used (BirdTree? IOC? HBW?) — must match
#       the taxonomy in Cooney2017 (Species.1, Species.2 columns)
#
# The code below is structured but uses PLACEHOLDER column names.
# Update the column name variables at the top of this section once
# the file format is confirmed.
# ----------------------------------------------------------------------------

# --- 6a. Load raw colour data ---

# UPDATE THIS PATH when the file is received:
# ColourData_Raw <- read.csv("ChrisCooney_ColourData.csv")

# Quick inspection — run this first to understand structure:
# str(ColourData_Raw)
# head(ColourData_Raw)
# names(ColourData_Raw)

# --- 6b. Define column name placeholders ---
# UPDATE THESE to match actual column names in Chris's file:

# SPECIES_COL  <- "Scientific.name.BirdTree"  # species name column
# MALE_COLS    <- paste0("Male_PC", 1:4)       # male colour axes (e.g. PC1-4)
# FEMALE_COLS  <- paste0("Female_PC", 1:4)     # female colour axes

# --- 6c. Calculate between-species plumage divergence ---
#
# Divergence is calculated as the Euclidean distance between species in
# colour space. This can be done for males, females, or both combined.
# Chris mentioned that multiple variants may be used in the final analysis
# (e.g. male-only, female-only, or an average). We calculate all three
# here and retain them as separate columns for flexibility.
#
# Note on colour space: if the raw data are reflectance values across
# wavelength channels (not already in a colour space), you will need to
# first convert to a cone-catch or perceptual colour space that accounts
# for avian tetrachromacy (UV, SWS, MWS, LWS cones). The 'pavo' R package
# provides tools for this (Maia et al. 2019; doi:10.1111/2041-210X.13298).
# If the data are already in PC space derived from such a transformation,
# Euclidean distance in that space is appropriate.

# euclidean_distance <- function(v1, v2) {
#   sqrt(sum((v1 - v2)^2, na.rm = FALSE))
# }
#
# # Standardise species names to match Cooney2017 taxonomy
# ColourData_Raw <- ColourData_Raw %>%
#   mutate(species_clean = gsub(" ", "_", .data[[SPECIES_COL]]))
#
# # For each species pair in Cooney2017, look up colour vectors and
# # calculate divergence. This is done on Tree == 1 to get the unique
# # species list (pairs are the same across trees; only tree topology differs).
# pairs_unique <- Cooney2017 %>%
#   filter(Tree == 1) %>%
#   select(Species.1, Species.2)
#
# plumage_divergence <- pairs_unique %>%
#   rowwise() %>%
#   mutate(
#
#     # --- Male colour vectors for each species ---
#     Male_Sp1 = list(
#       unlist(ColourData_Raw[ColourData_Raw$species_clean == Species.1, MALE_COLS])
#     ),
#     Male_Sp2 = list(
#       unlist(ColourData_Raw[ColourData_Raw$species_clean == Species.2, MALE_COLS])
#     ),
#
#     # --- Female colour vectors for each species ---
#     Female_Sp1 = list(
#       unlist(ColourData_Raw[ColourData_Raw$species_clean == Species.1, FEMALE_COLS])
#     ),
#     Female_Sp2 = list(
#       unlist(ColourData_Raw[ColourData_Raw$species_clean == Species.2, FEMALE_COLS])
#     ),
#
#     # --- Divergence metrics ---
#     # Male plumage divergence between the two species
#     PlumageDivergence_Male = if (
#       length(Male_Sp1[[1]]) == length(MALE_COLS) &
#       length(Male_Sp2[[1]]) == length(MALE_COLS)
#     ) euclidean_distance(Male_Sp1[[1]], Male_Sp2[[1]]) else NA_real_,
#
#     # Female plumage divergence between the two species
#     PlumageDivergence_Female = if (
#       length(Female_Sp1[[1]]) == length(FEMALE_COLS) &
#       length(Female_Sp2[[1]]) == length(FEMALE_COLS)
#     ) euclidean_distance(Female_Sp1[[1]], Female_Sp2[[1]]) else NA_real_,
#
#     # Average divergence across sexes — use as primary response variable.
#     # The rationale is that species recognition can involve both male and
#     # female signals, and averaging gives a balanced pair-level measure.
#     PlumageDivergence_Pair = mean(
#       c(PlumageDivergence_Male, PlumageDivergence_Female), na.rm = TRUE
#     )
#   ) %>%
#   ungroup() %>%
#   select(Species.1, Species.2,
#          PlumageDivergence_Male, PlumageDivergence_Female, PlumageDivergence_Pair)
#
# # --- 6d. Join divergence metrics back to Cooney2017 ---
# # Since divergence is a species-pair property (not tree-specific),
# # join on Species.1 + Species.2 across all trees.
# Cooney2017 <- Cooney2017 %>%
#   left_join(plumage_divergence, by = c("Species.1", "Species.2"))
#
# # --- 6e. Coverage check ---
# # How many pairs have plumage divergence data?
# cat("\n--- Plumage divergence coverage (Tree 1) ---\n")
# Cooney2017 %>%
#   filter(Tree == 1) %>%
#   summarise(
#     Total_Pairs     = n(),
#     With_Divergence = sum(!is.na(PlumageDivergence_Pair)),
#     Pct_Coverage    = round(100 * mean(!is.na(PlumageDivergence_Pair)), 1)
#   ) %>%
#   print()
#
# # Coverage will likely be lower for non-passerines (Chris's data are
# # predominantly passerines). Check breakdown by passerine/non-passerine:
# Cooney2017 %>%
#   filter(Tree == 1) %>%
#   group_by(Passerine...non.passerine) %>%
#   summarise(
#     Total       = n(),
#     With_Div    = sum(!is.na(PlumageDivergence_Pair)),
#     Pct_Coverage = round(100 * mean(!is.na(PlumageDivergence_Pair)), 1)
#   ) %>%
#   print()
#
# # --- 6f. IMPORTANT: Once 6a–6e are running, update the response variable ---
# # In Sections 7, 8, and 9 below, replace:
# #   Dichromatism   ->   PlumageDivergence_Pair
# # in all model calls and plot aesthetics.
# # Also update the y-axis labels accordingly.

# ============================================================================
# 7. DATA COMPLETENESS SUMMARY
# ============================================================================

# *** PLACEHOLDER: models below use 'Dichromatism' (within-species sexual
# dichromatism from Cooney et al.) as a stand-in for the response variable.
# Once Section 6 is complete, replace with 'PlumageDivergence_Pair'. ***

# How many complete pairs (both species have clutch data) per tree?
completeness_summary <- Cooney2017 %>%
  filter(!is.na(MeanClutchSize_Pair)) %>%
  group_by(Tree) %>%
  tally() %>%
  summarise(
    Min_Pairs  = min(n),
    Max_Pairs  = max(n),
    Mean_Pairs = round(mean(n), 1)
  )

cat("--- Pairs with complete clutch size data (across 100 trees) ---\n")
print(completeness_summary)

# Breakdown by data source and biogeography (Tree == 1 as a representative snapshot)
cat("\n--- Data source breakdown (Tree 1) ---\n")
Cooney2017 %>%
  filter(Tree == 1, !is.na(MeanClutchSize_Pair)) %>%
  count(PairDataSource) %>%
  print()

cat("\n--- Biogeography breakdown (Tree 1, complete pairs only) ---\n")
Cooney2017 %>%
  filter(Tree == 1, !is.na(MeanClutchSize_Pair)) %>%
  count(Biogeography) %>%
  print()

# ============================================================================
# 8. ANALYSIS ACROSS ALL 100 TREES
# ============================================================================
#
# Running the model across all 100 replicate Jetz et al. trees properly
# propagates phylogenetic uncertainty rather than arbitrarily selecting one.
# Effect sizes and p-values are stored for each tree, then summarised.
#
# MODEL: Dichromatism ~ LogMeanClutchSize_Pair + PairDataSource
#   Response:   Dichromatism (pair-level average from Cooney et al.;
#               proxy for sexual selection strength / prezygotic RI)
#   Predictor:  Log mean clutch size (reproductive investment)
#   Covariate:  PairDataSource (controls for dataset of origin)
#
# Models are run separately for allopatric and parapatric pairs.
# The key prediction is a positive effect in parapatric pairs only.
#
# *** IMPORTANT: Replace lm() with pgls() from the 'caper' package once
# phylogenetic tree objects are available for each replicate tree.
# The current lm() does not account for shared evolutionary history. ***

results_across_trees <- map_dfr(unique(Cooney2017$Tree), function(tree_id) {
  
  df <- Cooney2017 %>%
    filter(
      Tree == tree_id,
      !is.na(LogMeanClutchSize_Pair),
      !is.na(Dichromatism),
      !is.na(Biogeography),
      !is.na(PairDataSource)
    )
  
  map_dfr(c("Allopatric", "Parapatric"), function(geo) {
    
    df_geo <- df %>% filter(Biogeography == geo)
    
    # Skip if fewer than 10 pairs in this biogeographic category for this tree
    if (nrow(df_geo) < 10) return(NULL)
    
    mod <- lm(Dichromatism ~ LogMeanClutchSize_Pair + PairDataSource,
              data = df_geo)
    
    cs <- summary(mod)$coefficients
    
    # Guard: skip if key coefficient is missing (e.g. singular fit)
    if (!"LogMeanClutchSize_Pair" %in% rownames(cs)) return(NULL)
    
    tibble(
      Tree         = tree_id,
      Biogeography = geo,
      N            = nrow(df_geo),
      Estimate     = cs["LogMeanClutchSize_Pair", "Estimate"],
      SE           = cs["LogMeanClutchSize_Pair", "Std. Error"],
      t_value      = cs["LogMeanClutchSize_Pair", "t value"],
      p_value      = cs["LogMeanClutchSize_Pair", "Pr(>|t|)"]
    )
  })
})

# ============================================================================
# 9. SUMMARISE RESULTS ACROSS TREES
# ============================================================================

results_summary <- results_across_trees %>%
  group_by(Biogeography) %>%
  summarise(
    Trees_run      = n(),
    Mean_N         = round(mean(N), 1),
    Mean_Estimate  = round(mean(Estimate), 4),
    SD_Estimate    = round(sd(Estimate), 4),
    Mean_SE        = round(mean(SE), 4),
    Median_p       = round(median(p_value), 4),
    # Proportion of trees where the effect is nominally significant
    # (p < 0.05). A high proportion suggests a consistent signal.
    Prop_sig_p05   = round(mean(p_value < 0.05), 3),
    .groups = "drop"
  )

cat("\n--- Effect of log mean clutch size on dichromatism (across 100 trees) ---\n")
print(results_summary)

# Distribution of regression estimates across trees, by biogeography
# A rightward shift in parapatric (vs. allopatric) pairs would support
# the reinforcement prediction.
ggplot(results_across_trees, aes(x = Estimate, fill = Biogeography)) +
  geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~Biogeography, ncol = 1) +
  scale_fill_manual(values = c("Allopatric" = "#4393c3", "Parapatric" = "#d6604d")) +
  labs(
    title = "Distribution of clutch size effect across 100 phylogenetic trees",
    subtitle = "Predictor: log mean pair clutch size | Response: dichromatism",
    x = "Regression estimate",
    y = "Count of trees"
  ) +
  theme_classic() +
  theme(legend.position = "none")

# ============================================================================
# 10. VISUALISATION (Tree == 1 as representative illustration)
# ============================================================================

plot_data <- Cooney2017 %>%
  filter(
    Tree == 1,
    !is.na(LogMeanClutchSize_Pair),
    !is.na(Dichromatism),
    !is.na(Biogeography)
  )

ggscatter(plot_data,
          x         = "LogMeanClutchSize_Pair",
          y         = "Dichromatism",
          facet.by  = "Biogeography",
          add       = "reg.line",
          conf.int  = TRUE,
          color     = "PairDataSource",
          alpha     = 0.5,
          palette   = c("Both_GV" = "#1b7837",
                        "Mixed"   = "#762a83",
                        "Both_MH" = "#e08214")) +
  stat_cor(label.x.npc = "left") +
  labs(
    title  = "Log mean clutch size vs. dichromatism (Tree 1, illustrative)",
    x      = "Log mean clutch size (pair average)",
    y      = "Dichromatism (proxy for prezygotic RI)",
    colour = "Data source"
  )


# ============================================================================
# SENSITIVITY ANALYSES
# (Commented out — annotated for future use)
# ============================================================================

# ----------------------------------------------------------------------------
# S1. CLUTCHES-PER-YEAR: DOES ITS OMISSION MATTER?
# ----------------------------------------------------------------------------
#
# Total reproductive output (clutch size × clutches/year) is a more complete
# measure of reproductive investment than clutch size alone. However, this
# variable is only available from Myhrvold2015, reducing the dataset to
# ~150 pairs — too small for the primary analysis.
#
# BEFORE running the full sensitivity model below, first run the diagnostic
# check (S1a) to assess whether pairs differ meaningfully in clutches/year.
# Logic:
#   - If the within-pair DIFFERENCE in clutches/year is small (e.g. median
#     difference < 0.5), the variable adds little variance and its omission
#     is unlikely to bias the main result.
#   - If the difference is large, or if it differs systematically between
#     allopatric and parapatric pairs (suggesting clutch rate co-varies with
#     biogeography), then the full model below becomes important.
#
# ----------------------------------------------------------------------------

# # S1a. Diagnostic: within-pair difference in clutches/year by biogeography
#
# clutch_rate_check <- Cooney2017 %>%
#   filter(
#     Tree == 1,
#     !is.na(ClutchesPerYear_Sp1_MH), ClutchesPerYear_Sp1_MH > 0,
#     !is.na(ClutchesPerYear_Sp2_MH), ClutchesPerYear_Sp2_MH > 0,
#     !is.na(Biogeography)
#   ) %>%
#   mutate(
#     ClutchRate_Diff = abs(ClutchesPerYear_Sp1_MH - ClutchesPerYear_Sp2_MH)
#   ) %>%
#   group_by(Biogeography) %>%
#   summarise(
#     N           = n(),
#     Mean_Diff   = mean(ClutchRate_Diff,   na.rm = TRUE),
#     Median_Diff = median(ClutchRate_Diff, na.rm = TRUE),
#     SD_Diff     = sd(ClutchRate_Diff,     na.rm = TRUE)
#   )
# print(clutch_rate_check)

# ----------------------------------------------------------------------------

# # S1b. Full sensitivity model using total reproductive output
# #
# # Builds total reproductive output (TRO) = clutch size × clutches/year
# # using Myhrvold2015 only (GV does not have clutches/year).
# # Runs the same across-tree analysis as Section 7, replacing the
# # predictor with LogMeanTRO. Compare direction and effect size to main results.
#
# sens_results_across_trees <- map_dfr(unique(Cooney2017$Tree), function(tree_id) {
#
#   df <- Cooney2017 %>%
#     filter(
#       Tree == tree_id,
#       !is.na(ClutchSize_Sp1_MH),     ClutchSize_Sp1_MH > 0,
#       !is.na(ClutchSize_Sp2_MH),     ClutchSize_Sp2_MH > 0,
#       !is.na(ClutchesPerYear_Sp1_MH), ClutchesPerYear_Sp1_MH > 0,
#       !is.na(ClutchesPerYear_Sp2_MH), ClutchesPerYear_Sp2_MH > 0,
#       !is.na(Dichromatism),
#       !is.na(Biogeography)
#     ) %>%
#     mutate(
#       TRO_Sp1        = ClutchSize_Sp1_MH * ClutchesPerYear_Sp1_MH,
#       TRO_Sp2        = ClutchSize_Sp2_MH * ClutchesPerYear_Sp2_MH,
#       LogMeanTRO     = log((TRO_Sp1 + TRO_Sp2) / 2)
#     )
#
#   map_dfr(c("Allopatric", "Parapatric"), function(geo) {
#
#     df_geo <- df %>% filter(Biogeography == geo)
#     if (nrow(df_geo) < 10) return(NULL)
#
#     # Note: no PairDataSource covariate here since both species come
#     # from Myhrvold2015 only in this sensitivity dataset.
#     mod <- lm(Dichromatism ~ LogMeanTRO, data = df_geo)
#     cs  <- summary(mod)$coefficients
#     if (!"LogMeanTRO" %in% rownames(cs)) return(NULL)
#
#     tibble(
#       Tree         = tree_id,
#       Biogeography = geo,
#       N            = nrow(df_geo),
#       Estimate     = cs["LogMeanTRO", "Estimate"],
#       SE           = cs["LogMeanTRO", "Std. Error"],
#       t_value      = cs["LogMeanTRO", "t value"],
#       p_value      = cs["LogMeanTRO", "Pr(>|t|)"]
#     )
#   })
# })
#
# # Summarise sensitivity results and compare to main analysis
# sens_results_summary <- sens_results_across_trees %>%
#   group_by(Biogeography) %>%
#   summarise(
#     Trees_run     = n(),
#     Mean_N        = round(mean(N), 1),
#     Mean_Estimate = round(mean(Estimate), 4),
#     SD_Estimate   = round(sd(Estimate), 4),
#     Median_p      = round(median(p_value), 4),
#     Prop_sig_p05  = round(mean(p_value < 0.05), 3),
#     .groups = "drop"
#   )
# print(sens_results_summary)