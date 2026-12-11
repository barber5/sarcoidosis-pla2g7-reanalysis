# Public Data Sources & Expected Directory Layout

All analyses in `scripts/run_reproducibility_audit.py` and `scripts/export_grads_deg_tables.py` run directly on publicly deposited datasets. Because these raw files total several gigabytes and belong to their original authors, they are excluded from Git.

To reproduce all audited outputs locally, download the public files below into `data/` using the following layout:

| Dataset | Accession / Source | Expected Path under `--data-dir` (default: `data/`) | Notes |
|---|---|---|---|
| **GRADS BAL Processed Matrix & QC Table** | Zenodo [`23485914`](https://zenodo.org/records/23485914) (Gibson / GRADS) | `data/sarcoidosis_blood_bal/zenodo_23485914/GSE109516_BAL_gene.tsv.gz`<br>`data/sarcoidosis_blood_bal/zenodo_23485914/sample_qc.tsv` | Enforces `matrix_tag == "GSE109516_BAL"` and `qc_pass == TRUE` (`190/198` BAL, `179` QC-paired PBMC+BAL) |
| **GRADS Phenotype Metadata** | NCBI GEO [`GSE109516`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109516) | `data/sarcoidosis_blood_bal/geo_GSE109516/GSE109516_series_matrix.txt.gz` | Provides phenotype group & Scadding stage annotations |
| **Human ILD/Sarcoidosis BAL scRNA-seq** | NCBI GEO [`GSE296682`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296682) (*Zhang et al.*, 2026) | `data/sarcoidosis_phase4/sarc_bal_scrna_GSE296682/GSE296682_BAL_FINAL.h5ad` | `24` male donors (`92,164` cells) + `25`-donor sensitivity (`92,271` cells) |
| **Pulmonary Sarcoidosis 10x Visium (9 lungs)** | NCBI GEO [`GSE288607`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288607) (*Christian et al.*, 2026) | `data/sarcoidosis_spatial/lung_GSE288607/<sample_dir>/` (`*_matrix.mtx.gz`, `*_features.tsv.gz`, `*_barcodes.tsv.gz`, `*tissue_positions*`, `*scalefactors*.json.gz`) | `34,494` QC spots (`in_tissue == 1`, `UMI >= 300`); `231` BFS granuloma cores |
| **Pulmonary Sarcoidosis 10x Visium (3 sarc + 1 ctrl)** | NCBI GEO [`GSE262998`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262998) | `data/sarcoidosis_phase4/sarc_psap_GSE262998/` (`*filtered_feature_bc_matrix.h5`) | `4,961` QC spots; exact linear CP10K ratios |
| **Human TB Granuloma 10x Visium (4 lungs)** | NCBI GEO [`GSE296400`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296400) (*Pyle et al.*, 2025) | `data/sarcoidosis_phase4/tb_visium_GSE296400/` (`*filtered_feature_bc_matrix.h5`) | `26,523` QC spots |
| **IPF 10x Visium (9 sections / 3 donors)** | NCBI GEO [`GSE285246`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285246) (*Watanabe et al.*, 2025) | `data/sarcoidosis_phase4/ipf_visium_GSE285246/raw_extracted/` | Script filters strictly to the `9` true Visium sections (`JKPF1–3`, `21,450` QC spots) and excludes the `3` scRNA-seq files |
| **Human Lp-PLA₂ + Darapladib Co-Crystal** | RCSB PDB [`5I9I`](https://www.rcsb.org/structure/5I9I) (ligand `5HV`, `2.70 Å`) | `data/pdb/pdb_00005i9i.cif` | Download `5I9I.cif` from RCSB PDB and save as `pdb_00005i9i.cif` |

## Additional Datasets Referenced in Monograph v3

- **Cardiac Sarcoidosis Visium CytAssist (`12` sections, non-granulomatous myocardium):** [`GSE314910`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE314910) (*Foong et al.*, 2026)
- **Cutaneous Sarcoidosis Visium (`20` sections):** [`GSE192460`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE192460) (*Krausgruber et al.*, 2023)
- **Sarcoidosis Blood/BAL Meta-Analysis & Independent Cohorts:** `GSE174659`, `GSE19314`, `GSE37912`, `GSE42826`, Zenodo `23841240`
- **SomaLogic 11K Plasma Assay Mapping:** `example_data_v5.0_plasma.adat` ([SomaLogic-Data](https://github.com/SomaLogic/SomaLogic-Data/blob/main/example_data_v5.0_plasma.adat)): `PLA2G7` / `PAFAH` / `SeqId 5015-15` / `SomaId SL003440` / `UniProt Q13093`
