# README

This repository contains the scripts for the P7 semester project at Aalborg University by group MS7-01.

The project compares Non-Negative Matrix Factorization (NMF) and Minimum-Volume NMF (Min-Vol NMF) with respect to uniqueness and identifiability when extracting mutational signatures from mutation counts of 24 lung adenocarcinoma patients (the Lung A. dataset).

## Repository Structure

| File / folder | Description |
|---|---|
| `Utils/` | All functions used in the R Markdown files below (NMF and Min-Vol NMF algorithms, BIC, residuals, cosine similarity, plotting, etc.). |
| `LungA.Rmd` | Full pipeline for the analysis of the Lung A. dataset: hyperparameter selection ($k$ and $\tilde \lambda$), NMF and Min-Vol NMF extraction, residual analysis, SFS approximation, and comparison with COSMIC signatures. |
| `normalized_LungA.Rmd` | Full pipeline for the sensitivity analysis of Min-Vol NMF on the Lung A. dataset with patient profiles normalized to unit $l_1$-norm. |


## Data and Sources

- The Lung A. dataset (24 lung adenocarcinoma genomes, 96 mutation types) is sourced from [Alexandrov et al.](https://pubmed.ncbi.nlm.nih.gov/23945592/)
- Reference signatures (SBS, version 3.6) are sourced from the [COSMIC Mutational Signatures catalogue](https://cancer.sanger.ac.uk/signatures/sbs/) (accessed 2 December 2026).
- The sampling algorithm for approximating the SFS is sourced from the R package [SFS](https://github.com/ragnhildlaursen/SFS).
- The figures of signatures and exposures are inspired by [R. Laursen](https://github.com/ragnhildlaursen/SFS).
