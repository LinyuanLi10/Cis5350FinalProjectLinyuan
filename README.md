# p53 Promoter Binding and Nutlin-3a Response in HepG2 Cells

**BIOM/CIS/MTR 5350 — Final Project**  
**Author:** Linyuan Li

## Overview

This repository contains a reproducible pipeline testing whether p53 binding at gene promoters is associated with transcriptional up-regulation after Nutlin-3a treatment in HepG2 cells.

## Research question

Do expressed genes with a p53 ChIP-seq peak at their promoter show greater Nutlin-3a-induced up-regulation than expressed genes without a promoter peak?

## Data

The analysis integrates two public datasets from the same study (Shanel et al., *Nucleic Acids Research*, 2025):

- RNA-seq: GEO GSE278979
- p53 ChIP-seq: GEO GSE278977

The RNA-seq data compare HepG2 cells treated with control or 20 µM Nutlin-3a for 4 hours, with two biological replicates per condition.

## Main result

Among 16,759 expressed genes, 762 had a promoter p53 peak and 15,997 did not. Genes with a promoter peak had a higher median Nutlin-induced log₂ fold-change (+0.15) than genes without one (−0.02). This difference was significant by a one-sided Wilcoxon rank-sum test (P = 4.6 × 10⁻⁴⁵).

## Key outputs

- `results/figure_main.png` — Main figure
- `docs/final_report.md` — Final report