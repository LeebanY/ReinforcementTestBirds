# Reinforcement and reproductive investment in birds

Does selection against costly hybridisation (reinforcement) shape sexual signals more strongly in
sister species that invest more in reproduction? If hybridising wastes more when clutches are
large, then in **sympatric** sister pairs (ranges overlap) sexual dichromatism should rise with
clutch size, while in **allopatric** pairs (no overlap) it should not. The effect should be
strongest in **young** pairs, where hybridisation is still possible.

## Pipeline

All scripts are in `analyses/2026-12-11_clutch-reinforcement/` and are run in order **from the
repository root** (open `ReinforcementBirds.Rproj` in RStudio, then `source()` each script).
Every script writes to `analyses/2026-12-11_clutch-reinforcement/output/`.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_build_pair_dataset.R` | Sister pairs from Cooney et al. (2017), kept only if they are sisters in all 100 replicate trees (804 pairs). Adds clutch size (Gonzalez-Voyer et al. 2022, gaps filled from Myhrvold et al. 2015), dichromatism scores and range overlap. |
| 2 | `02_clutch_source_agreement.R` | Checks that the two clutch-size sources agree before combining them. |
| 3 | `03_hbw_colour_distance.R` | Between-species plumage colour distance from handbook illustrations (Han et al. 2026). |
| 4 | `04_test_clutch_colour_sympatry.R` | Colour distance vs clutch size by sympatry (no association; colour distance has little resolution at the sister-pair level). |
| 5 | `05_dichromatism_clutch_sympatry.R` | Dichromatism as the response, without phylogeny: measures compared, hurdle models, figures. |
| 6 | `06_phylo_glmmtmb_dichromatism.R` | **Main test.** Pair mean dichromatism ~ clutch slope in sympatry + clutch slope in allopatry + covariates + phylogeny (glmmTMB, MCC tree of 100 BirdTree trees, one tip per pair). |
| 7 | `07_plot_phylo_results.R` | Figure: clutch slopes with and without phylogeny. |
| 8 | `08_overlap_age_moderators.R` | Range overlap as a continuous moderator; sympatry x clutch x pair age. |
| 9 | `09_all_trees.R` | Tree uncertainty: tests of 6 and 8 on individual BirdTree trees, pooled with Rubin's rules. Restartable. |
| 10 | `10_plot_age_panels.R` | Figure: fitted allopatric and sympatric lines for young, median-age and old pairs. |

`analyses/2026-12-11_clutch-reinforcement/README.md` records the decisions and results of each step.
`archive/` holds earlier (2026-03) draft scripts, kept for the record.

## Data (not included; place in the repository root)

| File expected | Source |
|---|---|
| `Cooneyetal2017EcoLettersDataset2.csv` | Cooney, Tobias, Weir et al. 2017, *Ecology Letters*, [doi:10.1111/ele.12780](https://doi.org/10.1111/ele.12780), dataset 2 (sister pairs across 100 trees) |
| `Gonzalez_Voyer_2022.csv` | Gonzalez-Voyer, Thomas, Liker et al. 2022, *Ecology Letters*, [doi:10.1111/ele.13938](https://doi.org/10.1111/ele.13938) (clutch size, dichromatism scores) |
| `ECOL_96_269(1)/` (unzipped archive) | Myhrvold et al. 2015, *Ecology*, [doi:10.1890/15-0846r.1](https://doi.org/10.1890/15-0846r.1) (Amniote life-history database, Ecological Archives E096-269) |
| `Data_S1.zip` | Han, Huang & Liu 2026, *Ecology* 107: e70320; Dryad [doi:10.5061/dryad.70rxwdc6s](https://doi.org/10.5061/dryad.70rxwdc6s) (only for steps 3-4) |
| `tree-pruner-67470ed6-c0ca-43df-9502-5dd0834006f2/output.nex` | 100 trees from [birdtree.org](https://birdtree.org) (Jetz et al. 2012, *Nature*, [doi:10.1038/nature11631](https://doi.org/10.1038/nature11631)), HackettStage2Full, pruned to the species in `output/birdtree_species_list.txt`. Any 100-tree sample of the same set works; set `TREE_FILE` to its path. |

## Software

R 4.5 with tidyverse, ape, phangorn, glmmTMB (with its `propto()` phylogenetic term) and lme4.

## Main results so far (pooled over 25 trees; one-sided tests of the predicted direction)

- **Sympatric minus allopatric clutch slope:** 0.63 (95% CI 0.003 to 1.26), p = 0.025.
- **Pair age:** the sympatry effect is strong in young pairs (0.5 Myr: 1.23, 95% CI 0.33 to 2.12,
  p = 0.004) and declines with age (p = 0.026); absent in old pairs.
- **Range overlap (continuous):** in the predicted direction but not significant (p = 0.062).

These results are being audited before publication (reproducibility rerun, data spot-checks,
model diagnostics, a second fitting package and sensitivity analyses); figures will be rebuilt.
