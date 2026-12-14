

# Single-cell RNA Sequencing (scRNA-seq) Analysis of Non-neuronal Cell Populations in Alzheimer's Disease

## Project Overview

This project aims to investigate transcriptomic changes in non-neuronal cell populations associated with Alzheimer's disease (AD) progression using single-cell RNA sequencing (scRNA-seq) data.

## Repository Structure

- **`TFM_BioInfo_ADF_Code.R`**: Main R script containing the code used to perform the analyses and generate the results.

- **`Data/`**: Contains the input datasets used throughout the analyses:
  
  1. **Differential gene expression data:** Processed datasets serving as the basis for the transcriptomic analyses.
     - **Analysis A:** Comparison 2 vs. 1 (early changes) and comparison 3 vs. 2 (late changes).
     - **Analysis B:** Comparisons between extreme phenotypes.
  
  2. **Genetic association data:** Table containing genetic loci associated with increased risk or potential protective effects against Alzheimer's disease.

- **`Results/`**: Contains the outputs of the analyses, including lists of genes identified as differentially expressed according to the established significance criteria (logFC and adjusted p-value).

---

**Author:** Ángel Deprada Fernández
