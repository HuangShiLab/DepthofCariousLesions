# Microbiome signatures across the depth of carious lesions

How does the microbial community change from enamel to the pulp, and do those changes differ between teeth with reversible and irreversible pulpitis? **DepthofCariousLesions** contains the R analyses and figures for *Microbiome Signatures Across the Depth of Carious Lesions: Disease State, Spatial Gradient, and Within-Tooth Paired Analysis*.

The study includes **209 samples from 48 patients**. Each patient contributed one affected tooth, and 46 also contributed a healthy control tooth. In the primary paired analysis, 28 affected teeth had samples from both shallow dentin and the near-pulp layer. Eight had reversible pulpitis (REV) and 20 had irreversible pulpitis (IRR).

[Run the analyses](#run-the-analyses) · [Find a figure](#figure-index) · [Compare results](#reproduction-notes)

![Mean Bray–Curtis dissimilarity from each patient's healthy control tooth and Shannon diversity across the four sampled layers](Results/Figures/fig6_depth_gradient.png)

*Manuscript Figure 4.* Dissimilarity from the patient's own healthy tooth increases with lesion depth. The right panel shows the distribution of Shannon diversity at each layer.

> **Reproducibility.** Scripts 1–6 reproduced the manuscript PNGs byte for byte in the tested environment. Scripts 7–12 independently recalculate the paired analyses from abundance tables and clinical metadata. Some estimates differ from the manuscript, and many cross-validation fits did not converge. See the [comparison](#reproduction-notes) before using these estimates.

## Run the analyses

### 1. Prepare the inputs

Place the tab-delimited files in `Data/` with the names below. The workflow starts from abundance profiles and clinical metadata. It does not process raw sequencing reads.

| Input | Contents | Required for |
|---|---|---|
| `LU_merged_abundance_table_species.txt` | Species abundances with a database annotation above the column names | All figures |
| `metadata.txt` | Sample IDs, patient IDs, diagnoses, sampling layers and clinical variables | All figures |
| `gene_family_feature_table_UniRef90_relab.tsv.gz` | UniRef90 gene family relative abundances | Scripts 10–12 |

Scripts 10–12 read the compressed table directly with `data.table` and `R.utils`. If the compressed file is absent, they also accept the uncompressed `.tsv` file.

The species table contains 210 sample columns. Matching column names to `Sample_id` leaves 209 samples, including 163 lesion samples and 46 controls. The [matching log](Results/Tables/unmatched_samples.csv) lists the excluded sample.

**Data privacy.** The shared table omits medical record numbers and retains coded patient and sample identifiers. Use authorized data and review the input tables, sample-level outputs and figure labels for identifying information before public release.

### 2. Install R packages

The figure scripts were tested with R 4.3.3. Run the following commands in R. Script 4 uses a specific revision of `crossRanger` from GitHub.

```r
install.packages(c(
  "data.table", "dplyr", "foreach", "ggplot2", "matrixStats",
  "patchwork", "pheatmap", "ragg", "RColorBrewer", "remotes",
  "R.utils", "scales", "tibble", "tidyr", "vegan", "zCompositions"
))
remotes::install_github(
  "shihuang047/crossRanger@e1191635f0d307bb5f66fecc227de7d32de96390",
  upgrade = "never"
)
```

<details>
<summary>Package versions used for the reference run</summary>

| Package | Version | Package | Version |
|---|---|---|---|
| crossRanger | 0.1.0 | data.table | 1.17.8 |
| dplyr | 1.1.4 | foreach | 1.5.2 |
| ggplot2 | 3.5.2 | matrixStats | 1.5.0 |
| patchwork | 1.3.1 | pheatmap | 1.0.13 |
| ragg | 1.4.0 | RColorBrewer | 1.1.3 |
| scales | 1.4.0 | tibble | 3.3.0 |
| tidyr | 1.3.1 | vegan | 2.7.1 |
| zCompositions | 1.5.0.5 | | |

The installation commands use the configured package repository for CRAN packages. Versions can differ from those above. Fonts and graphics devices can also affect PNG rendering.

</details>

### 3. Generate figures

Run these commands from the repository root. The [batch script](Scripts/make_report_figs.R) accepts **script numbers** from 1 to 12. They follow the Chinese draft numbering. For example, manuscript Figure 4 corresponds to script 6.

```sh
# Start with the depth gradient shown above
Rscript --vanilla Scripts/Figures/fig6_depth_gradient.R

# Generate the four main manuscript figures in order
Rscript --vanilla Scripts/make_report_figs.R 1 3 4 6

# Generate all main and supplementary figures
Rscript --vanilla Scripts/make_report_figs.R
```

Each figure runs in a separate R process. The batch script writes to [Results/rerun/Figures](Results/rerun/Figures). Rerunning a figure replaces its generated files and may refresh shared analysis tables under `Results/rerun/`. The [archived manuscript figures](Results/Figures) remain unchanged.

## Figure index

The **Manuscript** column links to the archived PNG. **Output** links to the corresponding result from the R workflow. The script numbers also identify the figures in the Chinese draft.

| Manuscript | Analysis | R script | Output |
|---|---|---|---|
| [Fig. 1](Results/Figures/fig1_design.png) | Sampling design and completeness | [fig1_design.R](Scripts/Figures/fig1_design.R) | [Matched](Results/rerun/Figures/fig1_design.png) |
| [Fig. 2](Results/Figures/fig3_pcoa_traj.png) | Bray–Curtis ordination and patient trajectories | [fig3_pcoa_traj.R](Scripts/Figures/fig3_pcoa_traj.R) | [Matched](Results/rerun/Figures/fig3_pcoa_traj.png) |
| [Fig. 3](Results/Figures/fig4_markers_heatmap.png) | Top 30 species across diagnostic groups | [fig4_markers_heatmap.R](Scripts/Figures/fig4_markers_heatmap.R) | [Matched](Results/rerun/Figures/fig4_markers_heatmap.png) |
| [Fig. 4](Results/Figures/fig6_depth_gradient.png) | Dissimilarity and diversity across layers | [fig6_depth_gradient.R](Scripts/Figures/fig6_depth_gradient.R) | [Matched](Results/rerun/Figures/fig6_depth_gradient.png) |
| [Fig. S1](Results/Figures/fig2_permanova_factors.png) | Variation explained by clinical and sampling factors | [fig2_permanova_factors.R](Scripts/Figures/fig2_permanova_factors.R) | [Matched](Results/rerun/Figures/fig2_permanova_factors.png) |
| [Fig. S2](Results/Figures/fig5_pc1_box.png) | First ordination axis by sampling layer | [fig5_pc1_box.R](Scripts/Figures/fig5_pc1_box.R) | [Matched](Results/rerun/Figures/fig5_pc1_box.png) |
| [Fig. S3](Results/Figures/fig7_paired_change.png) | Within-tooth trajectories and change in community composition | [fig7_paired_change.R](Scripts/Figures/fig7_paired_change.R) | [Recalculated](Results/rerun/Figures/fig7_paired_change.png) |
| [Fig. S4](Results/Figures/fig8_dclr_direction.png) | Direction of change and sensitivity to layer selection | [fig8_dclr_direction.R](Scripts/Figures/fig8_dclr_direction.R) | [Recalculated](Results/rerun/Figures/fig8_dclr_direction.png) |
| [Fig. S5](Results/Figures/fig9_species_candidates.png) | Species ranked by the group difference in ΔCLR | [fig9_species_candidates.R](Scripts/Figures/fig9_species_candidates.R) | [Recalculated](Results/rerun/Figures/fig9_species_candidates.png) |
| [Fig. S6](Results/Figures/fig10_gene_retest.png) | Reassessment of 14 candidate gene families | [fig10_gene_retest.R](Scripts/Figures/fig10_gene_retest.R) | [Recalculated](Results/rerun/Figures/fig10_gene_retest.png) |
| [Fig. S7](Results/Figures/fig11_genefam_scan.png) | Screen of all eligible UniRef90 gene families | [fig11_genefam_scan.R](Scripts/Figures/fig11_genefam_scan.R) | [Recalculated](Results/rerun/Figures/fig11_genefam_scan.png) |
| [Fig. S8](Results/Figures/fig12_nested_cv.png) | Cross-validation and feature selection frequency | [fig12_nested_cv.R](Scripts/Figures/fig12_nested_cv.R) | [Recalculated](Results/rerun/Figures/fig12_nested_cv.png) |

Figure S1 displays 18 factors. The [full PERMANOVA table](Results/Tables/permanova_by_factor.csv) also includes electric pulp test readings for the affected and control teeth. The [R Markdown report](Scripts/Lu_microbiome_report.Rmd) documents the broader cohort analysis and the [original summary tables](Results/Tables). Rendering that report is optional.

## Reproduction notes

The original plotting programs for Figures S3–S8 were unavailable. The scripts recalculate the paired analyses from the input profiles. The manuscript did not specify how to handle zeros, so the reimplementation uses multiplicative replacement before the log transformation. For each tooth, **ΔCLR** is the centered log-ratio profile of the near-pulp sample minus that of the shallow dentin sample.

| Figure | Quantity | Manuscript | Recalculation |
|---|---|---|---|
| S3 | Median Bray–Curtis distance, REV / IRR | 0.281 / 0.377 | [0.280 / 0.377](Results/rerun/PlotData/fig7_paired_change_summary.csv) |
| S4 | PERMANOVA for ΔCLR by diagnosis | R² = 0.030, P = 0.776 | [R² = 0.031, P = 0.693](Results/rerun/PlotData/fig8_dclr_direction_permanova.csv) |
| S5 | Eligible species and adjusted P for *Dialister pneumosintes* | 252 species, q = 0.373 | [253 species, q = 0.129](Results/rerun/PlotData/fig9_species_candidates_effects.csv) |
| S6 | Adjusted P for G9YET4 / G9YHY6 | 0.199 / 0.199 | [0.185 / 0.125](Results/rerun/PlotData/fig10_gene_retest.csv) |
| S7 | UniRef90 families passing the filter | 58,379, none with q < 0.05 | [58,379, minimum q = 0.982](Results/rerun/PlotData/fig11_genefam_scan_effects.csv) |
| S8 | Mean AUC, species / UniRef90 | 0.567 / 0.475 | [0.686 / 0.506](Results/rerun/PlotData/fig12_nested_cv_repeats.csv) |

**Model convergence in Figure S8.** Logistic regression failed to converge in **10 of 40 species fits** and **35 of 40 UniRef90 fits**. The plotted means include all folds. These estimates cannot establish reliable discrimination between REV and IRR. The [fold-level table](Results/rerun/PlotData/fig12_nested_cv_folds.csv) records convergence, boundary predictions, selected features, AUC and balanced accuracy.

<details>
<summary>Paired analysis methods and supporting files</summary>

- [Species and layer comparisons](Scripts/paired_dclr_reimplementation/partA_species_dclr.R) use the tooth as the unit of analysis. The observed median distance was 0.096 higher in IRR than in REV (Mann–Whitney P = 0.381, Cliff’s δ = 0.225). The [sensitivity analysis](Results/rerun/PlotData/fig8_dclr_direction_layers.csv) uses the available pairs for each layer contrast and 10,000 bootstrap resamples within diagnosis.
- [Gene family tests](Scripts/paired_dclr_reimplementation/partB_genefam_dclr.R) apply Benjamini–Hochberg correction separately to the 13 evaluable candidates and to the full scan. P62593 failed the abundance filter.
- [Cross-validation](Scripts/paired_dclr_reimplementation/partC_nested_cv.R) uses 10 repeats of stratified four-fold splits by tooth. Each training fold determines the detection limits, filters and ranks features, and fits a three-feature logistic regression. Each plotted point averages four held-out AUCs within one repeat. [Selection frequency](Results/rerun/PlotData/fig12_nested_cv_selection.csv) uses all 40 training folds as the denominator.
- [Plotting functions](Scripts/paired_dclr_reimplementation/plot_helpers.R) select the 15 lowest unadjusted P values for Figures S5 and S7, breaking ties by feature name. The heatmap color scale stops at ±5. The [species matrix](Results/rerun/PlotData/fig9_species_candidates_matrix.csv) and [gene family matrix](Results/rerun/PlotData/fig11_genefam_scan_matrix.csv) retain the full values.
- [Earlier independent calculations](Results/paired_dclr_reimplementation) provide a reference for checking the [new paired results](Results/rerun/paired). The figure scripts read the input profiles directly.

</details>
