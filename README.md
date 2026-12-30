# Development of a Disease Specificity Scoring Tool for Gut Microbiome Markers of Colorectal Cancer

## Project Overview

This project focuses on evaluating the disease specificity of gut microbiome markers associated with colorectal cancer (CRC). The aim is to investigate whether microbial taxa associated with CRC are also associated with other diseases, helping identify potentially more disease-specific biomarkers.

## Project Objectives

- Identify gut microbial taxa associated with colorectal cancer.
- Analyse microbial associations across different disease conditions.
- Compare microbial abundance patterns between disease cases and controls.
- Develop a framework for evaluating the disease specificity of potential CRC biomarkers.

## Repository Contents

| File | Description |
|---|---|
| `code.R` | Main R script containing the project's analysis workflow. |
| GMrepo notebooks | Jupyter notebooks used for supplementary data exploration and analysis involving GMrepo. |

## Data Sources

- **curatedMetagenomicData:** Primary source of microbiome datasets.
- **GMrepo:** Supplementary source for microbiome data exploration.

## Methodology

The analysis includes:

1. Dataset selection and preprocessing.
2. Sample and taxonomic quality control.
3. Zero replacement and centred log-ratio (CLR) transformation.
4. Effect-size estimation using Hedges' g.
5. Statistical testing using Welch's t-test.
6. Multiple-testing correction using the Benjamini–Hochberg FDR method.
7. Covariate-adjusted analyses and sensitivity analysis.
8. Comparative evaluation of microbial associations across diseases.

## Tools and Technologies

- R
- Python / Jupyter Notebook
- curatedMetagenomicData
- GMrepo

## Project Status

Research and development project. The disease specificity scoring framework is under development and requires further validation.

## Disclaimer

This project is intended for academic and research purposes. The analyses and findings are not intended for direct clinical diagnosis or treatment.
