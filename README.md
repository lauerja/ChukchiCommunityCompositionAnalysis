# ChukchiCommunityCompositionAnalysis

R analysis code for the phytoplankton community composition paper from the 2023 Chukchi Sea cruise. PlanktoScope images, classified in EcoTaxa, are converted to biovolume. The analysis then aggregates them to genus level, clusters the samples (Bray-Curtis, PCoA, average-linkage hierarchical clustering), and compares diversity and environmental variables across ice-cover groups and clusters (Welch's ANOVA with Games-Howell post-hoc tests).

`community_composition_statistical_methods_v2.docx` describes the statistical methods in full.

## Running the analysis

Run the scripts **from inside `src/`**, because all paths are relative (`../data`, `../results`, `../plots`). Run them in numeric order. Each script reads the outputs of the earlier ones.

| # | Script | Main inputs | Main outputs |
|---|---|---|---|
| 1 | `1_prepareDilutionFactors.R` | PlanktoScope log sheets | `results/planktoscope_dilution_factors.csv` |
| 2 | `2_readEcotaxaComputeBiovolume.R` | `data/ecotaxa_data_CTD/*.tsv`, `data/ecotaxa_data_iceCore/*.tsv`, dilution factors | `results/{ctd,iceCore}_ecotaxa_export_with_biovolume*.csv` |
| 3 | `3_ecotaxa_analysis_from_biovolume_ccPaper_simplified.R` | threshold-0.97 biovolume files, station/bottle metadata | `results/ecotaxa_streamlined_for_pcoa.csv` |
| 4 | `4_cluster_analysis.R` | streamlined genus table, bottle file, `env_data_by_sample.csv` | `results/bray_curtis_distance_matrix.csv`, `plots/all_samples/`, cluster figures in `plots/final_figs/` |
| 5 | `5_cluster_evaluation_statistics.R` | Bray-Curtis distance matrix | `plots/cluster_evaluation/`, `plots/final_figs/cluster_evaluation.png` |
| 6 | `6_env_statistics_all_Welch.R` | streamlined genus table, bottle file, `env_data_by_sample.csv` | diversity/environment ANOVA and summary tables in `results/`, `plots/diversity_by_env/`, `plots/environmental_boxplots/`, `plots/env_boxplots_with_stats/`, environmental figures in `plots/final_figs/` |
| 7 | `7_groupingSpecific_stackedBars.R` | streamlined genus table | `plots/stacked_bar_plots/`, stacked-bar figures in `plots/final_figs/` |
| 8 | `8_genus_regressions.R` (supplementary) | streamlined genus table, bottle file, `env_data_by_sample.csv` | `results/{absolute,relative}_bv_regressions.csv`, `plots/env_vars_regressions/` |

`src/shared_functions.R` holds the functions used by more than one script. Scripts 4 and 6 load it with `source()`.

Note: `optimal_k <- 4` in script 4 is the number of clusters chosen by the gap statistic in script 5. Script 5 needs the distance matrix that script 4 writes. If the input data change, run script 4, then script 5, then update `optimal_k` and run script 4 again.

Script 2 processes about 850 MB of EcoTaxa exports and writes about 1.2 GB of CSVs. Only the `*_threshold97_method.csv` files are used downstream.

## Input data (`data/`)

| File | Description |
|---|---|
| `ecotaxa_data_CTD/`, `ecotaxa_data_iceCore/` | EcoTaxa per-sample exports (`.tsv`) for CTD and ice-core samples |
| `PlanktoScope Log Sheet - Source Samples-2.csv` | PlanktoScope sample log (sample IDs, stations, dilution factors) |
| `PlanktoScope Log Sheet - Sample Adjustments.csv` | Concentration/dilution adjustments for re-run samples |
| `stacani.csv` | CTD station / cast / bottle (Niskin) / sample-number key |
| `bridge_cam_ice_labels_updated072425.csv` | Ice class (ice / MIZ / open water) per station, from bridge camera observations |
| `final_qc_bottle_file_cleanFlags.csv` | Quality-controlled CTD bottle file (hydrography, nutrients, chlorophyll) |
| `env_data_by_sample.csv` | Additional per-sample environmental data, merged with the bottle file |

These data files are not tracked in git (see `.gitignore`).

## Outputs

- `results/`: intermediate tables and statistics tables.
- `plots/final_figs/`: the figures used in the manuscript.
- The other folders in `plots/` hold supporting and exploratory figures.

## Requirements

Written with R 4.3. Packages: `tidyverse`, `vegan`, `cluster`, `dendextend`, `pals`, `multcompView`, `rstatix`, `ggpattern`, `patchwork`.

```r
install.packages(c("tidyverse", "vegan", "cluster", "dendextend", "pals",
                   "multcompView", "rstatix", "ggpattern", "patchwork"))
```
