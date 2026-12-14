# Androgen receptor signaling and drug response in neuroendocrine prostate cancer

R code and figure data for a drug screen comparing parental LASCPC-01 cells with LASCPC-AR cells expressing the androgen receptor (AR), with LNCaP as the comparator for viability. The analyses cover reporter activity, cell viability, RNA expression, dose response and drug combinations with enzalutamide.

## Reproduce a figure

1. Clone or download this repository. From its top-level directory, follow the [data and R setup instructions](data/README.md).
2. Run the analysis needed for your figure, then its plotting script. For example, to reproduce Figure 3:

```sh
Rscript code/analysis/08_reporter_calibration.R
Rscript code/plotting/Figure_3.R
```

The PNGs appear in `results/figures/Figure_3/`. Panel 3e compares the reporter signals at 1,250, 2,500 and 5,000 cells per well.

| Figure | Subject | Run first |
| --- | --- | --- |
| 1 | Cell models and clinical expression profiles | `10_CDHu40_expression.R` |
| 2 | RNA-seq contrasts and AR and neuroendocrine programs | `07_model_UCell_ANOVA.R` |
| 3 | Compound selection and reporter calibration | `08_reporter_calibration.R` |
| 4 | Drug selectivity and dose response | `03_reporter_screen.R` |
| 5 | Reporter hits, qPCR and drug combinations | Uses supplied inputs directly |
| S1–S4 | RNA-seq quality control and pathways, dose response, HDAC expression, and combination responses, respectively | Use supplied inputs directly |

## Reproduce all analyses and plots

Run these commands in a shell from the repository root:

```sh
set -e
for script in code/analysis/*.R; do Rscript "$script"; done
for script in code/plotting/*.R; do Rscript "$script"; done
```

[Analysis scripts](code/analysis) write tables and fitted objects under `results/`. Each [plotting script](code/plotting) draws one figure’s quantitative panels. Some panels use saved R objects for the original layout and labels. The [panel index](figures/panels.tsv) connects each [reference PNG](figures/panels) to its source tables and script. It also identifies the immunoblots and schematics in Figures 1 and 3, which are supplied as images.

## Screen and HDAC analyses

Run `03_reporter_screen.R` to generate `results/reporter_screen/screen_all_870.tsv` and `screen_all_268_parents.csv`. The viability contrast is LNCaP minus LASCPC-01 in percentage points. The primary reporter test compares normalized activity with 1. Benjamini–Hochberg adjustment includes 870 drug groups and three NTC groups for reporter activity and 870 drug groups for viability. Only treated groups contribute to the hit counts.

For Supplementary Figure S3, `09_HDAC_class_contrasts.R` calculates contrasts for cell models (b) and patient specimens (d). Panel c displays Labrecque specimens. Extract the figure tables into an empty directory before running the scripts.
