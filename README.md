# Local Epitope Availability Across Parenchymal Aβ42 and Cerebrovascular Aβ40 Fibrils — Reproducibility Repository

**Author:** Benjamin Goodluck Otuya  
**Affiliation:** Department of Human Physiology, Ahmadu Bello University, Zaria, Nigeria  
**Contact:** otuyabenjamin2000@gmail.com  
**Target Journal:** *Biochimica et Biophysica Acta (BBA) - Proteins and Proteomics* (Review Article)

---

## Overview
This repository contains the complete, auditable datasets and Python scripts underlying our structured review and exploratory Phase 3 quantitative synthesis of epitope-dependent ARIA-E and ARIA-H risk across anti-amyloid-β (Aβ) monoclonal antibody trials.

## Repository Contents
| File | Description |
| :--- | :--- |
| `corpus_cleaned_v2.csv` | Cleaned EuropePMC structured literature harvest (139 retained DOI+PMID records, incl. 22 *BBA* papers; combined with 21 targeted 2011–2026 core studies = 160 total records, of which 142 are cited). |
| `master_refs_v2.json` | 100%-DOI-verified bibliographic registry with PubMed-backfilled volume, issue, and page numbers. |
| `single_source_of_truth.json` | Single-source-of-truth quantitative output (exact $N = 12,220$ across 10 Phase 3 trials / 7 antibody programs; Mantel–Haenszel ARIA-E & ARIA-H ORs, 95% CIs, $I^2$, Leave-One-Out, and $\ge 5$ events/cell sensitivity checks). |
| `v2_rct_summary.csv` | Tabular Phase 3 ARIA-E extraction table with per-trial ORs, RRs, risk differences, and NNHs. |
| `run_v2_quantitative_synthesis.py` | Reproduces `corpus_cleaned_v2.csv`, `single_source_of_truth.json`, and `v2_rct_summary.csv` from scratch. |
| `make_v2_figures.py` | Reproduces all 4 publication-grade 300-DPI figures (`figures/Fig1`–`Fig4`) directly from `single_source_of_truth.json`. |
| `figures/` | Generated 300-DPI conceptual and forest-plot figures. |

## Quick Reproduction
```bash
pip install -r requirements.txt
python run_v2_quantitative_synthesis.py
python make_v2_figures.py
```

## License
MIT License — free to reuse with attribution.
