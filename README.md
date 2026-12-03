# A role for eDNA science in climate-proofing marine fisheries and ecosystems

Data and code associated with the article **"A role for eDNA science in climate-proofing marine fisheries and ecosystems"** by Mariani et al., published in *Fish and Fisheries*.

## Contents

| File | Description |
|---|---|
| `Figure_1.R` | R script to generate the maps in Figure 1. |
| `Figures_2_S2-3-4.R` | R script to generate the barplot and scatterplot in Figure 2, the boxplots in Supplementary Figures S2 and S4, and the PCA in Supplementary Figure S3. |
| `Figures_3_4.R` | R script to generate the PCoA and heatmap in Figure 3 and the associated statistical analyses, and to download GBIF occurrence data and generate the boxplots in Figure 4. |
| `Figure_S1.R` | R script to generate the interactive map in Figure S1. |
| `FaF_data_long.rData` | R data object (long format) used to generate all figures and statistical analyses. |
| `FaF_dataset.csv` | Full dataset of all species and their abundances across the samples from the studies included in the analyses, after filtering. |
| `Eco_Info.xlsx` | Ecological information for all detected species. |

## Requirements

The scripts were run in R (4.6.1). Run each script from the folder containing the data files.

## GBIF data
`Figures_3_4.R` retrieves occurrence data from GBIF with the `rgbif` package. GBIF credentials, if needed, should be set in your own `.Renviron` file and are **not** included in this repository.

## Contact
- Stefano Mariani — s.mariani@ljmu.ac.uk
- Giulia Maiello — giulia.maiello@outlook.com
