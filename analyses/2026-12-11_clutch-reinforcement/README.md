# 2026-12-11_clutch-reinforcement

**Question.** Does a sister pair's mean reproductive investment (clutch size)
predict the strength of prezygotic isolation where the two species' ranges
overlap, but not in allopatry (selection against wasted reproductive effort under
reinforcement)?

**Naming convention.** `analyses/YYYY-MM-DD_short-topic/`, numbered scripts
(`01_`, `02_`, …) run in order from the project root, results in `output/`.
Raw data stay in the project root, unchanged. Old drafts are in `archive/`.

## Scripts

| Script | Does | Writes |
|---|---|---|
| `01_build_pair_dataset.R` | Cooney et al. 2017 pairs → keep pairs present in all 100 replicate trees → add clutch size (Gonzalez-Voyer 2022 first, Myhrvold 2015 fills gaps), clutches/yr, per-species dichromatism (Gonzalez-Voyer), biogeography | `output/pairs_stable.csv`, `output/pair_age_by_tree.csv`, `output/species_clutch_sources.csv` |
| `02_clutch_source_agreement.R` | Checks that the two clutch-size sources agree (species and pair level) | `output/clutch_agreement_summary.csv`, `output/clutch_source_agreement.png` |
| `03_hbw_colour_distance.R` | Male–male and female–female plumage colour distance per pair from HBW illustration colour composition (Han, Huang & Liu 2026, `Data_S1.zip`); BirdTree→HBW name crosswalk | `output/hbw_name_crosswalk.csv`, `output/pairs_stable_colour.csv` |

| `04_test_clutch_colour_sympatry.R` | First (non-phylogenetic) test: male colour distance ~ log mean clutch × sympatry, + pair age, passerine, data source; six robustness checks | `output/sympatry_test_results.csv`, `output/sympatry_test_clutch_colour.png` |

| `05_dichromatism_clutch_sympatry.R` | Dichromatism (handbook score) as response: pair-level measures compared; species-level hurdle model (dichromatic at all / how strongly) with clutch split into between- and within-pair parts; discordant-pair sign test; figure | `output/dichro_pair_measures.csv`, `output/dichro_hurdle.csv`, `output/dichro_discordant_pairs.csv`, `output/dichro_clutch_sympatry.png`, `output/dichro_pair_mean_clutch.png` |

| `06_phylo_glmmtmb_dichromatism.R` | MAIN TEST: pair mean dichromatism ~ clutch slope in sympatry + clutch slope in allopatry + covariates + phylogeny (glmmTMB, MCC tree of 100 BirdTree Hackett Stage2 trees, one tip per pair); same model on 10 individual trees | `output/mcc_tree.tre`, `output/phylo_pairmean_results.csv`, `output/phylo_pairmean_tree_check.csv` |

| `07_plot_phylo_results.R` | Figure of the main test: clutch slope in sympatric and allopatric pairs, with and without phylogeny, plus 10 individual trees | `output/phylo_pairmean_slopes.png` |
| `08_overlap_age_moderators.R` | Follow-ups (phylogenetic, MCC tree): range overlap as a continuous moderator of the clutch slope; sympatry x clutch x pair age. One-sided tests for predicted directions | `output/moderators_results.csv`, `output/moderators_slopes.png` |
| `09_all_trees.R` | Tree uncertainty: tests of 06 and 08 refitted on individual BirdTree trees and pooled with Rubin's rules (run stopped at 28 trees; trees 1-25 pooled) | `output/all_trees_per_tree.csv`, `output/all_trees_summary.csv` |
| `10_plot_age_panels.R` | Figure: fitted allopatric and sympatric lines (pair mean dichromatism vs clutch) for young, median-age and old pairs, from the phylogenetic age model (MCC tree), labelled with 25-tree pooled slope differences | `output/age_panels_fitted_lines.png` |

**Result of 06 (2026-12-11; 510 pairs; MCC of 100 BirdTree Hackett Stage2 trees from the
birdtree.org pruner, folder `tree-pruner-67470ed6-…`):** with phylogeny controlled, clutch size
does NOT predict pair mean dichromatism in sympatric pairs (slope 0.06, 95% CI −0.61 to 0.73,
p = 0.85). Allopatric slope −0.56 (−1.20 to 0.08, p = 0.09); slopes differ at p = 0.05, but
because the allopatric slope is negative, not because the sympatric one is positive. Same on
10 individual trees (sympatric slopes −0.02 to 0.16; none p < 0.05). Without phylogeny the
sympatric slope was 1.02 (p = 0.002): the earlier pattern reflects shared ancestry.

**Result of 05 (2026-12-11):** in sympatric pairs, the larger the pair's clutch, the more
likely its species are dichromatic (hurdle zero part, pair + family random effects,
p = 0.035); no such trend in allopatry (p = 0.73); difference between groups not
significant (pair-level models p ≈ 0.07; hurdle LRT p = 0.18). Clutch does not predict how
strongly dichromatic a species is. Within pairs there is no sympatry-specific pattern.
Taxonomic random effects only; phylogenetic model (MCMCglmm) still to do.

**Result of 04 (2026-12-11):** no association in either group (486 pairs; sympatric
slope 0.03, 95% CI −0.15 to 0.20; allopatric 0.06, −0.12 to 0.23; interaction p = 0.81),
and no robustness check changed this. Not yet phylogenetic.

## Decisions (2026-12-11)

- **High-confidence pairs:** only pairs recovered as sisters in 100% of the 100
  replicate trees: 804 pairs (all also in the "mcc" tree). 512 have clutch size for both species
  (241 allopatric, 93 narrow overlap ≤20%, 178 extensive overlap >20%).
- **Pair age** varies between trees; per-tree ages are kept in
  `pair_age_by_tree.csv`, and the mean, median, SD and MCC age are in the pair table.
- **Clutch size:** GV and Myhrvold combined (GV first). They agree closely
  (see `02`), and `pair_clutch_source` is kept as a covariate.
- **Removed:** Barber et al. 2024 sexual-selection scores and the testes-mass /
  opportunity-for-selection metrics.
- **Kept for later:** playback data (Weir & Price 2019; Freeman et al. 2023,
  project root) for a separate, low-power analysis.

## Still open

1. **Phylogeny.** Cooney et al. 2017 used the Jetz et al. 2012 BirdTree trees.
   The exact 100 trees (and MCC tree) should come from Chris Cooney; otherwise
   take a sample from birdtree.org (state which backbone was used). The model
   becomes PGLS per tree.
2. **Response variable.** Leading candidate (2026-12-11): `colour_dist_qf_male`
   in `pairs_stable_colour.csv` (751 pairs; 486 with clutch size). It is human-visible
   colour from handbook paintings (no UV), so check it against bird-vision measures
   (Chris Cooney's photo data; BirdColorBase spectra) on shared pairs.
   Earlier candidates in `pairs_stable.csv`:
   `dichromatism_cooney` (Cooney's handbook-based score), `dichromatism_gv_a`/`_b`
   with `_mean` and `_absdiff` (Gonzalez-Voyer per-species score). See the chat notes of
   2026-12-11 on why a measure of how different the two species look is still the better target.

**Result of 08 (2026-12-14):** main contrast (sympatric minus allopatric clutch slope) 0.62,
one-sided p = 0.026. Continuous overlap: clutch slope rises from −0.42 at 0% to 0.41 at 100%
overlap (change 0.83, 95% CI −0.23 to 1.89, one-sided p = 0.063); within sympatric pairs only
0.25 (p = 0.37); cannot separate "any contact" from a gradient. Pair age: the sympatry effect
declines with age (−0.92 per log(1 + Myr), 95% CI −1.81 to −0.03, one-sided p = 0.022);
young pairs (0.5 Myr) 1.23 (0.34 to 2.11, one-sided p = 0.003), median age (2.7 Myr) 0.42
(p = 0.11), old pairs (8.9 Myr) −0.48 (p = 0.78).

**Result of 09 (2026-12-14; trees 1-25 pooled, Rubin's rules; all fits converged):**
sympatric minus allopatric clutch slope 0.63 (95% CI 0.003 to 1.26, one-sided p = 0.025; one-sided
p < 0.05 in 25/25 trees). Continuous overlap 0 to 1: 0.84 (−0.23 to 1.91, one-sided p = 0.062; 3/25
trees). Age: sympatry effect declines by −0.89 per log(1 + Myr) (−1.78 to 0.005, one-sided p = 0.026;
25/25 trees); young pairs 1.23 (0.33 to 2.12, one-sided p = 0.004), median age 0.44 (p = 0.095),
old pairs −0.43 (p = 0.76). Estimates vary little between trees (e.g. main contrast 0.58 to 0.68).
