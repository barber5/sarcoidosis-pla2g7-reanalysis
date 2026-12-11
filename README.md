# *PLA2G7* (Lp-PLA₂) in Fibrotic Pulmonary Sarcoidosis — Multi-Omic Reanalysis & Reproducibility Package

> **Research-Use-Only Notice:** This repository contains an exploratory, AI-assisted computational reanalysis of publicly deposited human sarcoidosis, tuberculosis, and IPF datasets for academic research discussion. It is **not** clinical advice, diagnosis, or a treatment recommendation. Darapladib (`SB-480848`) is an investigational small molecule not approved by the FDA for any indication.

---

## Core Biological Question

**Does Lp-PLA₂—the macrophage-secreted phospholipase encoded by *PLA2G7*—actively help recruited *SPP1*-high macrophages stimulate fibroblast collagen production in fibrotic sarcoidosis, or does it simply mark a profibrotic macrophage state?**

---

## Documents & Figures

| Deliverable | Best For | File |
|---|---|---|
| **One-Page Research Discussion Note** | 60-second overview of the hypothesis, caveats, and proposed validation | [`reports/PLA2G7_Sarcoidosis_OnePage_Note_For_Dr_Koth.pdf`](reports/PLA2G7_Sarcoidosis_OnePage_Note_For_Dr_Koth.pdf) |
| **Two-Page Research Brief** | Expanded summary including spatial cohorts, `PDB 5I9I`, and Phase III safety | [`reports/PLA2G7_Fibrotic_Sarcoidosis_Brief_For_Dr_Koth.pdf`](reports/PLA2G7_Fibrotic_Sarcoidosis_Brief_For_Dr_Koth.pdf) |
| **Full Technical Monograph (v3, 19 pp.)** | Complete methods, all 6 plates, full tables, and 56 verified references | [`reports/Sarcoidosis_MultiOmic_Technical_Monograph_v3.pdf`](reports/Sarcoidosis_MultiOmic_Technical_Monograph_v3.pdf) |
| **High-Resolution Plates (1–6)** | Standalone PNG figures from the monograph | [`figures/`](figures/) |

![Multi-disease spatial, single-cell, and darapladib structural overview](figures/plate6_multidisease_scrna_darapladib.png)

---

## Quick-Start Guide for Single-Cell CITE-seq DEG Teams

The machine-readable tables in [`results/`](results/) are formatted to drop directly into **Seurat** or **Scanpy** workflows comparing fibrotic vs. non-fibrotic pulmonary sarcoidosis:

1. **Intersect your fibrotic vs. non-fibrotic DEGs with full QC-filtered GRADS BAL rankings (`12,222` genes):**
   - [`results/grads_qc_bal_stage4_vs_stage23_12222.csv`](results/grads_qc_bal_stage4_vs_stage23_12222.csv) — Stage IV (`n = 29`) vs. Stages II–III (`n = 69`), including separate untreated and treated subgroup effect sizes.
   - [`results/grads_qc_bal_stage4_vs_remitting_12222.csv`](results/grads_qc_bal_stage4_vs_remitting_12222.csv) — Stage IV (`n = 29`) vs. Remitting (`n = 34`), plus untreated Scadding `0 → IV` Spearman correlations (`n = 120`).
2. **Score the prioritized macrophage & granuloma gene modules (`28` genes):**
   - [`results/citeseq_candidate_panel.csv`](results/citeseq_candidate_panel.csv) — curated panel combining `PLA2G7`, the *Moore et al.* (2026) profibrotic macrophage markers (`SPP1`, `MMP9`, `CHI3L1`, `MARCKS`), granuloma-core spatial markers (`CTSK`, `CYP27A1`, `CYP27B1`, `PSAP`, `GPNMB`), lipid/scar-associated macrophage markers (`TREM2`, `CD9`, `FABP5`), and homeostatic alveolar (`FABP4`, `MRC1`) / IFN-γ (`STAT1`, `CXCL10`, `GBP1`) controls.
3. **Key test uniquely enabled by fibrotic vs. non-fibrotic CITE-seq (Abundance vs. Within-State Upregulation):**
   - In bulk GRADS BAL, adjusting for the 4-gene *Moore et al.* macrophage score attenuates—but does not eliminate—the `PLA2G7` signal (see table below).
   - In CITE-seq, testing **donor-level pseudobulk DE of `PLA2G7` *restricted within* the `SPP1`-high / `CD9+`/`TREM2+`/`CD163+` recruited macrophage subcluster** (fibrotic vs. non-fibrotic donors) cleanly separates **expansion of that macrophage population** from **cell-intrinsic `PLA2G7` upregulation** inside those cells.
4. **Inspect donor-level `GSE296682` single-cell reference values (`24/24` donors):**
   - [`results/gse296682_within_donor_pla2g7.csv`](results/gse296682_within_donor_pla2g7.csv) — per-donor `PLA2G7` detection %, mean `log1p(CP10K)`, and pseudobulk `CP10K` across `Alveolar macrophage` vs. `SPP1hi MLM`.

---

## Summary of Audited Multi-Omic Results

| Evidence Layer | Dataset / Scope | Key Verified Finding | Important Caveat |
|---|---|---|---|
| **GRADS BAL Extremes** | `GSE109516` (`190/198` QC BAL via Zenodo `23485914`, `12,222` genes) | Stage IV (`29`) vs. Remitting (`34`): `PLA2G7` **Rank `#1`**, Hedges' `g = +1.35` (95% CI `0.81–1.90`), asymptotic MW `p = 2.49 × 10⁻⁶` (exact `6.09 × 10⁻⁷`), **`BH q = 0.0258`**; Rank `#1` in `60/63` LOO runs (`63/63` at `q < 0.05`) | Rediscovers *Vukmirovic et al.* (2021) Scadding/reticulation association; CIs unadjusted for selection |
| **GRADS Closer Comparator** | `GSE109516` QC BAL (`n = 98`) | Stage IV (`29`) vs. Stages II–III (`69`): `g = +0.69` (`0.25–1.14`), `BH q = 0.516`, **Rank `#16`**; directionally consistent in untreated (`g = +0.70`) and treated (`g = +0.64`) subgroups | Much more modest separation against established pulmonary sarcoidosis |
| **Macrophage-State Covariate Check** | `GSE109516` QC BAL (`n = 63` & `n = 98`) | Adjusting for *Moore et al.* 4-gene score (`SPP1`, `MMP9`, `CHI3L1`, `MARCKS`; `r = 0.79`): Stage IV vs. remitting `β` moves `1.14 → 0.52` SDs (`p = 0.0028`); Stage IV vs. II–III (+ corticosteroid adjustment) moves `+0.67 → +0.36` SDs (HC3 95% CI `+0.12` to `+0.60`, `p = 0.0033`) | Exploratory bulk-expression proxy; cannot establish causal mediation or separate cell fraction from per-cell activity |
| **Human BAL scRNA-seq** | `GSE296682` (*Zhang et al.* 2026; `24` male donors, `92,164` cells) | **`24/24` donors** show higher `PLA2G7` in `SPP1hi MLM` than `Alveolar macrophage` (median detection `4.6% → 49.2%`, Wilcoxon `p = 1.19 × 10⁻⁷`); `4` sarcoidosis donors: `22/40` (`55.0%`) vs. `441/11,777` (`3.7%`) | Only `4` sarcoidosis donors (`40` `SPP1hi` cells); underpowered for cross-disease pseudobulk DE (`0` genes `< FDR 0.10`) |
| **Lung Spatial Transcriptomics** | `4` cohorts (`26` true 10x Visium sections, `87,428` QC spots) | Leave-gene-out `PLA2G7` enrichment in sarcoidosis granuloma cores (`GSE288607` `231` BFS cores: `+0.937`; Top10/Bot50: `+0.836`), `GSE262998` (`14.73×` linear CP10K vs. control), TB granulomas (`GSE296400`: `+0.742`), and IPF myeloid niches (`+0.672` across `3` donors) — **absent in IPF fibroblastic foci** (`−0.026`) | Cross-sectional spatial localization; cannot prove paracrine causality without perturbation |
| **Structural & Preclinical Basis** | `PDB 5I9I` (`2.70 Å`, darapladib `5HV`); mouse models + Phase III CAD trials | `20` chain A contacts `≤ 4.0 Å`; darapladib reduces lung fibrosis in mouse silicosis (*Li et al.* 2025) and bleomycin (*Wang et al.* 2022); `28,719`-patient safety set neutral on overall SAEs (`43.9%` vs. `45.0%`) | `STABILITY` showed elevated serious renal failure (`HR 1.35`, `1.03–1.78`) and higher AE discontinuations (`18.5%` vs. `12.9%`); safety with sarcoidosis immunosuppressants is untested |
| **Plasma Proteomics Mapping** | SomaScan 11K panel (`Shastry et al.` 2026) | `PLA2G7` maps to SomaScan 11K analyte **`PAFAH`** (**SeqId `5015-15`**, SomaId `SL003440`, UniProt `Q13093`) | Not present in the published filtered `Shastry et al.` analyte list; plasma protein abundance does not directly measure lung enzymatic activity |

---

## Repository Structure

```text
sarcoidosis-pla2g7-reanalysis/
├── README.md
├── DATA_SOURCES.md                   # Exact GEO, Zenodo, and RCSB PDB download instructions
├── requirements.txt                  # Python dependencies
├── LICENSE                           # MIT License
├── reports/
│   ├── PLA2G7_Sarcoidosis_OnePage_Note_For_Dr_Koth.pdf
│   ├── PLA2G7_Fibrotic_Sarcoidosis_Brief_For_Dr_Koth.pdf
│   └── Sarcoidosis_MultiOmic_Technical_Monograph_v3.pdf
├── figures/
│   ├── plate1_granuloma_ecosystems.png
│   ├── plate2_trial_forensics.png
│   ├── plate3_compartment_map.png
│   ├── plate4_grads_progression_repurposing.png
│   ├── plate5_genetics_alphagenome.png
│   └── plate6_multidisease_scrna_darapladib.png
├── results/
│   ├── citeseq_candidate_panel.csv
│   ├── grads_qc_bal_stage4_vs_remitting_12222.csv
│   ├── grads_qc_bal_stage4_vs_stage23_12222.csv
│   ├── grads_pla2g7_covariate_models.csv
│   ├── gse296682_within_donor_pla2g7.csv
│   ├── specimen_manifest_v2.csv
│   └── v2_verified_audit_results.json
└── scripts/
    ├── run_reproducibility_audit.py  # Reproduces 4-cohort spatial, BFS, scRNA, GRADS QC & PDB 5I9I
    └── export_grads_deg_tables.py    # Exports all 12,222-gene GRADS CSVs & covariate models
```

---

## Reproducing From Public Raw Data

Raw third-party datasets (GEO/Zenodo/PDB) are not committed to this repository. See [`DATA_SOURCES.md`](DATA_SOURCES.md) for exact public URLs and expected directory layout under `data/`, then run:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# 1. Run full spatial (87,428 spots + BFS), scRNA-seq (92,164 cells), GRADS QC (190 BAL), and PDB 5I9I audit
python scripts/run_reproducibility_audit.py --data-dir data --out-dir results

# 2. Export full 12,222-gene GRADS DEG tables and covariate sensitivity CSVs
python scripts/export_grads_deg_tables.py --data-dir data --results-dir results
```

---

## Key References

1. Vukmirovic M, Yan X, Gibson KF, *et al.* Transcriptomics of bronchoalveolar lavage cells identifies new molecular endotypes of sarcoidosis. *Eur Respir J*. 2021. [PMID: 34083402](https://pubmed.ncbi.nlm.nih.gov/34083402/)
2. Zhang LY, Allen PC, Lutzky VP, *et al.* Single-cell transcriptomics of bronchoalveolar lavage reveals divergent macrophage subpopulations and trajectories in interstitial lung disease. *PLOS ONE*. 2026. [PMID: 42054404](https://pubmed.ncbi.nlm.nih.gov/42054404/)
3. Moore CM, Liao SY, Wood C, *et al.* Single cell transcriptome signatures and cell-cell interactions associated with sarcoidosis in lung immune cell populations. *Front Immunol*. 2026. [PMID: 42273700](https://pubmed.ncbi.nlm.nih.gov/42273700/)
4. Christian L, Yilmaz H, Ruwisch J, *et al.* Spatial transcriptomics uncovers hybrid, proinflammatory, and profibrotic cellular niches in pulmonary granuloma of patients with chronic sarcoidosis. *AJRCCM*. 2026. [PMID: 41738160](https://pubmed.ncbi.nlm.nih.gov/41738160/)
5. Watanabe N, Yoshida M, Hirano Y, *et al.* Integrated spatial and single-cell transcriptomics reveal PAK kinase as a therapeutic target in fibroblastic foci and dense fibrosis of IPF. *Eur Respir J*. 2025. [PMID: 40675771](https://pubmed.ncbi.nlm.nih.gov/40675771/)
6. Shastry V, Leach SM, Elicker BM, *et al.* Pilot study identifying distinct circulating proteomic profiles associated with longitudinal CT-defined fibrotic and inflammatory sarcoidosis. *Front Immunol*. 2026. [PMID: 42676660](https://pubmed.ncbi.nlm.nih.gov/42676660/)
7. Li S, Xu H, Liu S, *et al.* Targeting Lp-PLA2 inhibits profibrotic monocyte-derived macrophages in silicosis through restoring cardiolipin-mediated mitophagy. *Cell Mol Immunol*. 2025. [PMID: 40389600](https://pubmed.ncbi.nlm.nih.gov/40389600/)
8. Wang J, Jiang M, Xiong A, *et al.* Integrated analysis of single-cell and bulk RNA sequencing reveals pro-fibrotic PLA2G7high macrophages in pulmonary fibrosis. *Pharmacol Res*. 2022. [PMID: 35662628](https://pubmed.ncbi.nlm.nih.gov/35662628/)
9. STABILITY Investigators. Darapladib for preventing ischemic events in stable coronary heart disease. *N Engl J Med*. 2014. [PMID: 24678955](https://pubmed.ncbi.nlm.nih.gov/24678955/)
10. O'Donoghue ML, Braunwald E, White HD, *et al.* Effect of darapladib on major coronary events after an acute coronary syndrome (SOLID-TIMI 52). *JAMA*. 2014. [PMID: 25173516](https://pubmed.ncbi.nlm.nih.gov/25173516/)

*PubMed citations are subject to the [NCBI PubMed Disclaimer](https://pubmed.ncbi.nlm.nih.gov/disclaimer/) and [NCBI Data Policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).*
