# RStudio drafts, March 2026 (archived 2026-12-11)

These two scripts were open in RStudio as unsaved buffers and existed only in
RStudio's session cache (`.Rproj.user/`). They are saved here unchanged so the
history of the analysis is kept.

| File | RStudio buffer | Notes |
|---|---|---|
| `pipeline_draft_v1.R` | Untitled2 | First cleaned-up pipeline: GV + Myhrvold combined clutch size, data-source covariate, plumage-divergence placeholder (section 6), lm() across 100 trees, sensitivity analyses commented out. |
| `pipeline_draft_v2.R` | Untitled3 | Same as v1, plus a filter to pairs with clutch data and boxplot/histogram of log mean clutch by biogeography (tree 1). Newest draft. |

Superseded by `analyses/2026-12-11_clutch-reinforcement/`. Known issues in these
drafts (fixed there): the Tree column also contains `"mcc"`; `Dichromatism`
used as a stand-in response; `lm()` ignores the phylogeny; Barber 2024
sexual-selection and testes-mass measures are not relevant to the question.

The earlier notebook `DataIntegrationLY.Rmd` (project root, 2023-2024) is left
where it is.
