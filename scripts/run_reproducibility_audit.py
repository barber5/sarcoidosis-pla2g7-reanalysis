#!/usr/bin/env python3
"""
Master Computational Replication & Audit Script (v3 — Post-Replication Revision).
Reproduces every core spatial, single-cell, GRADS BAL, and structural calculation from
publicly deposited raw files, asserting exact QC counts and writing a single canonical
JSON results file (v2_verified_audit_results.json) + 86-specimen manifest (specimen_manifest_v2.csv).

Verified Scope of Single-Script Replay:
  1. Harmonized 4-cohort whole-transcriptome 10x Visium matrix (UMI >= 300, TRUE Visium ONLY):
       - GSE288607 (9 chronic sarcoidosis lungs, 34,494 QC spots)
       - GSE262998 (3 sarcoidosis + 1 healthy lung, 4,961 QC spots; exact linear CP10K ratios for ALL targets)
       - GSE296400 (4 human TB granulomas, 26,523 QC spots)
       - GSE285246 (9 TRUE IPF Visium sections across 3 donors, 21,450 QC spots; 3 scRNA samples excluded)
       Total 4-cohort matrix = 87,428 QC Visium spots (26 sections); leave-gene-out non-circular scoring!
  2. Exact Phase I BFS granuloma core segmentation (Ring 0 vs Ring >= 4) directly on GSE288607 (9 lungs,
     34,494 spots, 231 cores), with leave-gene-out exclusion for any gene in CORE_GENES (PLA2G7 is outside).
  3. GSE296682 (Zhang et al. PLOS ONE 2026): published 24-male cohort (92,164 cells, excluding 107-cell
     female HP RZ734_5B) AND full 25-donor sensitivity check (92,271 cells), including:
       - Within-donor PLA2G7 enrichment across all 24/24 individual donors (Alveolar Mac vs SPP1hi MLM)
       - Exact 4-sarcoidosis-donor cell breakdown (22/40 [55.0%] vs 441/11,777 [3.7%])
       - Exact pseudobulk BH-FDR across 9,671 macrophage and 7,957 T-cell genes.
  4. GRADS BAL (GSE109516) with EXPLICIT Zenodo sample_qc.tsv filtering (matrix_tag == "GSE109516_BAL"
     & qc_pass == True; asserting exactly 190/198 profiles, 34 remitting, 29 Stage IV, 69 Stage II-III,
     120 untreated with recorded Scadding stage, and 179 paired PBMC+BAL profiles after QC):
       - All 6 clinical comparator contrasts + Untreated Scadding 0->IV (n=120)
       - Both two-sided asymptotic Mann-Whitney p (with 12,222-gene BH-FDR) AND tie-free exact p
       - 63-run leave-one-individual-out genome-wide stability check (Stage IV vs Remitting)
       - Preliminary Marker-vs-Driver covariate regression (4-gene Moore et al. score vs broad myeloid score)
  5. Authentic darapladib co-crystal PDB 5I9I (2.70 A, ligand 5HV, chain A atomic contacts <= 4.0 A).
  6. Published Phase III CAD safety table constants (STABILITY + SOLID-TIMI 52 Table 3; transcribed, not re-derived).

Companion scripts outside this single-script replay:
  - Phase I Heart (GSE314910) & Skin (GSE192460) spatial analysis: discover_sarcoidosis_spatial.py
  - Phase II 13-cohort blood/BAL meta-analysis & GSE174659: discover_sarcoidosis_blood_bal.py
  - Phase III GWAS / AlphaGenome AVI / ClinVar / gnomAD v4 LOEUF: crosslink_gwas_to_phase12.py, run_clinvar_vus_avi.py
"""

import csv
import gzip
import json
import math
import os
import argparse
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import io as sio, sparse, stats
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")

parser = argparse.ArgumentParser(description="Reproduce multi-omic PLA2G7 sarcoidosis audit from public GEO/Zenodo/PDB data.")
parser.add_argument("--data-dir", type=Path, default=Path("data"), help="Root directory containing downloaded public GEO/Zenodo/PDB datasets")
parser.add_argument("--out-dir", type=Path, default=Path("results"), help="Directory for output canonical JSON and specimen manifest CSV")
args = parser.parse_args()

DATA_DIR = args.data_dir
OUT_DIR = args.out_dir
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = OUT_DIR / "v2_verified_audit_results.json"
OUT_MANIFEST = OUT_DIR / "specimen_manifest_v2.csv"

manifest_rows = []
audit = {
    "replay_scope": {
        "reproduced_in_this_script": [
            "4-cohort whole-transcriptome 10x Visium matrix (87,428 QC spots, 26 sections, UMI>=300, leave-gene-out scoring)",
            "Phase I BFS granuloma segmentation (Ring 0 vs Ring>=4) directly on GSE288607 (9 lungs, 34,494 spots, 231 cores)",
            "GSE262998 exact per-donor linear CP10K ratios for all 25 panel genes",
            "GSE296682 published 24-male cohort (92,164 cells) + 25-donor sensitivity (92,271 cells) + 24/24 within-donor PLA2G7 enrichment + exact BH-FDR",
            "GRADS BAL (GSE109516) with explicit sample_qc.tsv QC filter (190/198 BAL, 179 paired PBMC+BAL, 6 clinical comparators, 63-run LOO, Moore 4-gene covariate check)",
            "Authentic PDB 5I9I (2.70 A, darapladib 5HV) chain A atomic contacts",
        ],
        "reproduced_in_companion_scripts": [
            "Phase I Cardiac (GSE314910) & Skin (GSE192460) spatial analysis -> companion Phase I spatial pipeline (see Monograph v3)",
            "Phase II 13-cohort blood/BAL meta-analysis & GSE174659 -> companion Phase II meta-analysis pipeline (see Monograph v3)",
            "Phase III GWAS / AlphaGenome AVI / ClinVar / gnomAD LOEUF -> companion Phase III genetics/AlphaGenome pipeline (see Monograph v3)",
        ],
        "published_constants_not_rederived": [
            "STABILITY & SOLID-TIMI 52 Phase III CAD safety tables (transcribed from published Table 3 & ClinicalTrials.gov)",
        ],
    }
}

# ==============================================================================
# 1. HARMONIZED 4-COHORT WHOLE-TRANSCRIPTOME VISIUM MATRIX + LEAVE-GENE-OUT + PHASE I BFS
# ==============================================================================
print("=== 1. HARMONIZED 4-COHORT VISIUM MATRIX (UMI>=300, TRUE VISIUM ONLY) & PHASE I BFS ===")
MAC_CORE = ["CD68", "SPP1", "GPNMB", "APOE", "CTSS", "C1QA", "TREM2", "LIPA", "PSAP"]
PHASE1_CORE_GENES = ["CD68", "GPNMB", "CHIT1", "MMP12", "CTSK", "ACP5", "TREM2", "LIPA", "CYBB", "CD14"]
FIB_FOCI = ["COL1A1", "COL1A2", "FN1", "ACTA2", "POSTN", "CTHRC1", "COMP", "THY1"]
PANEL_GENES = [
    "PLA2G7", "SPP1", "GPNMB", "PSAP", "CTSS", "TREM2", "CHIT1", "CTSK",
    "MMP9", "MMP12", "CD40", "SLAMF7", "CSF2RA", "CYP27B1", "IDO1", "GBP1",
    "CCL18", "COL1A1", "NUPR1", "CYP27A1", "PLD3", "LGALS3BP", "INHBA", "HDAC9", "PRKN"
]


def zscore(x: np.ndarray) -> np.ndarray:
    sd = float(np.std(x))
    return (x - float(np.mean(x))) / sd if sd > 1e-8 else np.zeros_like(x, dtype=np.float64)


def score_visium_matrix(mat_csc, gene_names, sample_id, cohort_name, mode="mac"):
    """mat_csc: genes x spots. Strictly filters UMI >= 300.
    Computes BOTH standard Top10/Bot50 dZ AND leave-gene-out non-circular Top10/Bot50 dZ
    (excluding tested gene g whenever g belongs to ref_genes). PLA2G7 is outside ref_genes."""
    totals = np.asarray(mat_csc.sum(axis=0)).ravel().astype(np.float64)
    keep = totals >= 300
    mat = mat_csc[:, keep].tocsr()
    totals = totals[keep]
    n_qc = int(keep.sum())
    g2i = {}
    for idx, g in enumerate(gene_names):
        if g not in g2i:
            g2i[g] = idx

    def get_cp10k(g):
        if g not in g2i:
            return np.zeros(n_qc, dtype=np.float64)
        raw = np.asarray(mat[g2i[g], :].todense()).ravel().astype(np.float64)
        return 1e4 * raw / totals

    ref_genes = MAC_CORE if mode == "mac" else FIB_FOCI
    ref_z = {}
    for rg in ref_genes:
        e = np.log1p(get_cp10k(rg))
        if e.std() > 0:
            ref_z[rg] = (e - e.mean()) / e.std()

    def build_masks(exclude_gene=None):
        zs = [v for k, v in ref_z.items() if k != exclude_gene]
        sc = np.mean(zs, axis=0) if zs else np.zeros(n_qc)
        return sc >= np.percentile(sc, 90), sc <= np.percentile(sc, 50)

    top_full, bg_full = build_masks(exclude_gene=None)
    out = {"sample_id": sample_id, "cohort": cohort_name, "n_qc_spots": n_qc, "genes": {}}
    for g in PANEL_GENES:
        cp = get_cp10k(g)
        e = np.log1p(cp)
        z = zscore(e)
        top_lgo, bg_lgo = build_masks(exclude_gene=g) if g in ref_z else (top_full, bg_full)
        out["genes"][g] = {
            "dZ": float(z[top_full].mean() - z[bg_full].mean()),
            "dZ_lgo": float(z[top_lgo].mean() - z[bg_lgo].mean()),
            "top_l1p": float(e[top_full].mean()),
            "all_l1p": float(e.mean()),
            "all_cp10k": float(cp.mean()),
            "det_pct": float((cp > 0).mean() * 100.0),
        }
    return out


def run_phase1_bfs_lung(mat_sub, totals, gene_names, xy_um):
    """Exact Phase I granuloma BFS segmentation (Ring 0 vs Ring >= 4) from discover_sarcoidosis_spatial.py.
    Uses 10-gene CORE_GENES (PLA2G7 is strictly outside CORE_GENES). Also computes leave-gene-out BFS
    for any panel gene inside CORE_GENES (e.g., CTSK, CHIT1, GPNMB, MMP12, TREM2)."""
    n = len(totals)
    gene_to_rows = defaultdict(list)
    needed = set(PHASE1_CORE_GENES) | set(PANEL_GENES)
    for idx, g in enumerate(gene_names):
        if g in needed:
            gene_to_rows[g].append(idx)

    expr = {}
    for g, ridxs in gene_to_rows.items():
        raw = (
            np.asarray(mat_sub[ridxs[0], :].toarray()).ravel().astype(np.float64)
            if len(ridxs) == 1
            else np.asarray(mat_sub[ridxs, :].sum(axis=0)).ravel().astype(np.float64)
        )
        expr[g] = np.log1p(1e4 * raw / np.maximum(totals, 1.0)).astype(np.float32)

    tree = cKDTree(xy_um)
    dists, _ = tree.query(xy_um, k=2)
    nn_um = float(np.median(dists[:, 1]))
    adj_raw = tree.query_ball_point(xy_um, r=nn_um * 1.38)
    adj = [[j for j in nbrs if j != i] for i, nbrs in enumerate(adj_raw)]

    def segment_rings(core_list):
        vecs = [zscore(expr[g]) for g in core_list if g in expr and float(np.std(expr[g])) > 1e-6]
        m_core = zscore(np.mean(vecs, axis=0))
        sm = np.array([
            0.65 * m_core[i] + 0.35 * float(np.mean(m_core[nbrs])) if nbrs else m_core[i]
            for i, nbrs in enumerate(adj)
        ], dtype=np.float32)
        cand = sm >= 1.25
        visited = np.zeros(n, dtype=bool)
        comp_id = np.full(n, -1, dtype=np.int32)
        cid = 0
        for i in range(n):
            if not cand[i] or visited[i]:
                continue
            stack, members = [i], []
            visited[i] = True
            while stack:
                u = stack.pop()
                members.append(u)
                for v in adj[u]:
                    if cand[v] and not visited[v]:
                        visited[v] = True
                        stack.append(v)
            if len(members) >= 3:
                for u in members:
                    comp_id[u] = cid
                cid += 1
        ring = np.full(n, 99, dtype=np.int32)
        queue = [i for i in range(n) if comp_id[i] >= 0]
        for i in queue:
            ring[i] = 0
        head = 0
        while head < len(queue):
            u = queue[head]
            head += 1
            du = ring[u]
            if du >= 6:
                continue
            for v in adj[u]:
                if ring[v] > du + 1:
                    ring[v] = du + 1
                    queue.append(v)
        ring = np.minimum(ring, 5)
        return ring, cid

    ring_full, n_cores = segment_rings(PHASE1_CORE_GENES)
    r0_full, rdist_full = (ring_full == 0), (ring_full >= 4)

    res = {"n_cores": int(n_cores), "n_r0": int(r0_full.sum()), "n_rdist": int(rdist_full.sum()), "genes": {}}
    for g in PANEL_GENES:
        if g not in expr:
            res["genes"][g] = {"bfs_dZ": 0.0, "bfs_dZ_lgo": 0.0}
            continue
        z = zscore(expr[g])
        dz_full = float(z[r0_full].mean() - z[rdist_full].mean()) if (r0_full.any() and rdist_full.any()) else 0.0
        if g in PHASE1_CORE_GENES:
            ring_lgo, _ = segment_rings([cg for cg in PHASE1_CORE_GENES if cg != g])
            r0_l, rd_l = (ring_lgo == 0), (ring_lgo >= 4)
            dz_lgo = float(z[r0_l].mean() - z[rd_l].mean()) if (r0_l.any() and rd_l.any()) else 0.0
        else:
            dz_lgo = dz_full
        res["genes"][g] = {"bfs_dZ": dz_full, "bfs_dZ_lgo": dz_lgo}
    return res


def read_10x_h5(path):
    with h5py.File(path, "r") as hf:
        grp = hf["matrix"]
        genes = [x.decode() for x in grp["features"]["name"][:]]
        mat = sparse.csc_matrix((grp["data"][:], grp["indices"][:], grp["indptr"][:]), shape=grp["shape"][:])
        barcodes = [x.decode() for x in grp["barcodes"][:]]
    return mat, genes, barcodes


# 1A. GSE288607 (Lung Sarcoidosis, 9 sections — in_tissue==1 & UMI>=300 + exact Phase I BFS!)
lung_sections = []
lung_bfs_sections = []
lung_base = DATA_DIR / "sarcoidosis_spatial/lung_GSE288607"
for sdir in sorted(lung_base.iterdir()):
    if not sdir.is_dir():
        continue
    mtx_list = list(sdir.glob("*_matrix.mtx.gz"))
    if not mtx_list:
        continue
    mtxp = mtx_list[0]
    pref = str(mtxp).replace("_matrix.mtx.gz", "")
    sname = Path(pref).name
    feat = pd.read_csv(pref + "_features.tsv.gz", sep="\t", header=None)
    genes = feat[1].astype(str).tolist()
    bcs = pd.read_csv(pref + "_barcodes.tsv.gz", sep="\t", header=None)[0].astype(str).tolist()
    mat = sio.mmread(mtxp).tocsc()

    pos_path = next(sdir.glob("*tissue_positions*"))
    sf_path = next(sdir.glob("*scalefactors*.json.gz"))
    with gzip.open(sf_path, "rt") as f:
        sf = json.load(f)
    um_per_px = 55.0 / float(sf.get("spot_diameter_fullres", 140.0))

    pos_map = {}
    with gzip.open(pos_path, "rt") as f:
        for row in csv.reader(f):
            if not row or row[0] == "barcode":
                continue
            pos_map[row[0].strip()] = (int(float(row[1])), float(row[5]), float(row[4]))  # in_tissue, col=x, row=y

    in_idx = [i for i, b in enumerate(bcs) if b in pos_map and pos_map[b][0] == 1]
    mat_in = mat[:, in_idx]
    bcs_in = [bcs[i] for i in in_idx]
    rec = score_visium_matrix(mat_in, genes, sname, "Sarcoidosis_Lung_GSE288607", "mac")
    lung_sections.append(rec)

    # Exact Phase I BFS on identical UMI >= 300 spots
    umis_in = np.asarray(mat_in.sum(axis=0)).ravel().astype(np.float64)
    keep_bfs = umis_in >= 300
    mat_bfs = mat_in[:, keep_bfs].tocsr()
    umis_bfs = umis_in[keep_bfs]
    xy_um = np.array([(pos_map[bcs_in[i]][1] * um_per_px, pos_map[bcs_in[i]][2] * um_per_px) for i in np.where(keep_bfs)[0]], dtype=np.float32)
    bfs_rec = run_phase1_bfs_lung(mat_bfs, umis_bfs, genes, xy_um)
    bfs_rec["sample_id"] = sname
    lung_bfs_sections.append(bfs_rec)

    manifest_rows.append({
        "phase": "I+IV", "geo_accession": "GSE288607", "sample_id": sname,
        "modality": "10x Visium (Lung)", "disease": "Chronic Pulmonary Sarcoidosis",
        "included_v2": "Yes", "qc_spots_or_cells": rec["n_qc_spots"],
        "notes": f"in_tissue==1 & UMI>=300; {bfs_rec['n_cores']} BFS cores; Christian et al. AJRCCM 2026"
    })

bfs_total_cores = sum(r["n_cores"] for r in lung_bfs_sections)
bfs_summary = {}
for g in PANEL_GENES:
    vals = [r["genes"][g]["bfs_dZ"] for r in lung_bfs_sections]
    vals_lgo = [r["genes"][g]["bfs_dZ_lgo"] for r in lung_bfs_sections]
    bfs_summary[g] = {
        "mean_bfs_dZ": round(float(np.mean(vals)), 3),
        "mean_bfs_dZ_lgo": round(float(np.mean(vals_lgo)), 3),
        "n_pos": int(sum(v > 0 for v in vals)),
        "wilcoxon_p": round(float(stats.wilcoxon(vals).pvalue), 4) if len(set(vals)) > 1 else 1.0,
    }
print(f"  GSE288607 Lung: {len(lung_sections)} sections, {sum(r['n_qc_spots'] for r in lung_sections)} QC spots, {bfs_total_cores} BFS cores")
print(f"  GSE288607 BFS Ring0 vs >=4: PLA2G7={bfs_summary['PLA2G7']} | CTSK={bfs_summary['CTSK']}")

# 1B. GSE262998 (3 Sarcoidosis + 1 Healthy Control)
s26_sections = []
s26_base = DATA_DIR / "sarcoidosis_phase4/sarc_psap_GSE262998"
for h5p in sorted(s26_base.rglob("*filtered_feature_bc_matrix.h5")):
    mat, genes, _ = read_10x_h5(h5p)
    sname = h5p.name.replace("_filtered_feature_bc_matrix.h5", "")
    is_ctrl = "D1" in sname
    rec = score_visium_matrix(mat, genes, sname, "Sarcoidosis_2026_GSE262998", "mac")
    rec["is_control"] = is_ctrl
    s26_sections.append(rec)
    manifest_rows.append({
        "phase": "IV", "geo_accession": "GSE262998", "sample_id": sname,
        "modality": "10x Visium (Lung)", "disease": "Healthy Control Lung" if is_ctrl else "Pulmonary Sarcoidosis",
        "included_v2": "Yes", "qc_spots_or_cells": rec["n_qc_spots"],
        "notes": "n=3 sarcoidosis (A1,B1,C1) vs n=1 healthy control (D1); UMI>=300"
    })
print(f"  GSE262998 Lung: {len(s26_sections)} sections, {sum(r['n_qc_spots'] for r in s26_sections)} QC spots")

# 1C. GSE296400 (TB Granulomas, 4 Visium sections)
tb_sections = []
tb_base = DATA_DIR / "sarcoidosis_phase4/tb_visium_GSE296400"
for h5p in sorted(tb_base.rglob("*.h5")):
    mat, genes, _ = read_10x_h5(h5p)
    sname = h5p.stem
    rec = score_visium_matrix(mat, genes, sname, "TB_Granuloma_GSE296400", "mac")
    tb_sections.append(rec)
    manifest_rows.append({
        "phase": "IV", "geo_accession": "GSE296400", "sample_id": sname,
        "modality": "10x Visium (Lung)", "disease": "Tuberculosis Granuloma",
        "included_v2": "Yes", "qc_spots_or_cells": rec["n_qc_spots"],
        "notes": "Pyle et al. mBio 2025; UMI>=300"
    })
if not tb_sections:
    for mtxp in sorted(tb_base.rglob("*matrix.mtx*")):
        sname = Path(mtxp).parent.name + "_" + Path(mtxp).name.split("_matrix")[0]
        feat_p = list(Path(mtxp).parent.glob(Path(mtxp).name.replace("matrix.mtx", "features.tsv")))[0]
        feat = pd.read_csv(feat_p, sep="\t", header=None)
        genes = feat[1].astype(str).tolist()
        mat = sio.mmread(mtxp).tocsc()
        rec = score_visium_matrix(mat, genes, sname, "TB_Granuloma_GSE296400", "mac")
        tb_sections.append(rec)
        manifest_rows.append({
            "phase": "IV", "geo_accession": "GSE296400", "sample_id": sname,
            "modality": "10x Visium (Lung)", "disease": "Tuberculosis Granuloma",
            "included_v2": "Yes", "qc_spots_or_cells": rec["n_qc_spots"],
            "notes": "Pyle et al. mBio 2025; UMI>=300"
        })
print(f"  GSE296400 TB:   {len(tb_sections)} sections, {sum(r['n_qc_spots'] for r in tb_sections)} QC spots")

# 1D. GSE285246 (IPF, Watanabe et al. ERJ 2025 — STRICTLY 9 TRUE VISIUM SECTIONS ACROSS 3 DONORS)
ipf_mac_sections = []
ipf_fib_sections = []
ipf_dir = DATA_DIR / "sarcoidosis_phase4/ipf_visium_GSE285246/raw_extracted"
for mtxp in sorted(ipf_dir.glob("*_matrix.mtx.gz")):
    pref = str(mtxp).replace("_matrix.mtx.gz", "")
    sname = Path(pref).name
    has_spatial = os.path.exists(pref + "_tissue_positions_list.csv.gz")
    feat = pd.read_csv(pref + "_features.tsv.gz", sep="\t", header=None)
    genes = feat[1].astype(str).tolist()
    mat = sio.mmread(mtxp).tocsc()
    totals = np.asarray(mat.sum(axis=0)).ravel()
    n_qc = int((totals >= 300).sum())
    if not has_spatial:
        manifest_rows.append({
            "phase": "IV", "geo_accession": "GSE285246", "sample_id": sname,
            "modality": "10x scRNA-seq (NOT Visium)", "disease": "IPF",
            "included_v2": "Excluded from spatial", "qc_spots_or_cells": n_qc,
            "notes": "Excluded from spatial matrix (paired scRNA-seq in PRJNA1202105; Watanabe et al. ERJ 2025)"
        })
        continue
    rec_m = score_visium_matrix(mat, genes, sname, "IPF_MyeloidNiche_GSE285246", "mac")
    rec_f = score_visium_matrix(mat, genes, sname, "IPF_FibroticFoci_GSE285246", "fib")
    # Identify IPF donor (JKPF1 / JKPF2 / JKPF3 from filename)
    donor_id = sname.split("_")[1] if "_" in sname else sname
    rec_m["donor_id"] = donor_id
    rec_f["donor_id"] = donor_id
    ipf_mac_sections.append(rec_m)
    ipf_fib_sections.append(rec_f)
    manifest_rows.append({
        "phase": "IV", "geo_accession": "GSE285246", "sample_id": sname,
        "modality": "10x Visium (Lung)", "disease": "IPF",
        "included_v2": "Yes", "qc_spots_or_cells": rec_m["n_qc_spots"],
        "notes": f"TRUE Visium section (donor {donor_id}; 9 sections across 3 donors; Watanabe et al. ERJ 2025); UMI>=300"
    })
print(f"  GSE285246 IPF:  {len(ipf_mac_sections)} TRUE Visium sections ({len({r['donor_id'] for r in ipf_mac_sections})} donors), {sum(r['n_qc_spots'] for r in ipf_mac_sections)} QC spots")


def agg_cohort(sec_list):
    n_sec = len(sec_list)
    tot_spots = sum(r["n_qc_spots"] for r in sec_list)
    gsum = {}
    for g in PANEL_GENES:
        dzs = [r["genes"][g]["dZ"] for r in sec_list]
        dzs_lgo = [r["genes"][g]["dZ_lgo"] for r in sec_list]
        l1ps = [r["genes"][g]["all_l1p"] for r in sec_list]
        cps = [r["genes"][g]["all_cp10k"] for r in sec_list]
        dets = [r["genes"][g]["det_pct"] for r in sec_list]
        gsum[g] = {
            "mean_dZ": round(float(np.mean(dzs)), 3),
            "mean_dZ_lgo": round(float(np.mean(dzs_lgo)), 3),
            "min_dZ": round(float(np.min(dzs)), 3),
            "max_dZ": round(float(np.max(dzs)), 3),
            "n_pos": int(sum(d > 0 for d in dzs)),
            "mean_all_l1p": round(float(np.mean(l1ps)), 4),
            "mean_all_cp10k": round(float(np.mean(cps)), 4),
            "mean_det_pct": round(float(np.mean(dets)), 1),
        }
    return {"n_sections": n_sec, "total_qc_spots": tot_spots, "genes": gsum}


# Also compute 3-donor collapsed IPF summary for inference
ipf_by_donor_mac = defaultdict(list)
ipf_by_donor_fib = defaultdict(list)
for r in ipf_mac_sections:
    ipf_by_donor_mac[r["donor_id"]].append(r["genes"]["PLA2G7"]["dZ"])
for r in ipf_fib_sections:
    ipf_by_donor_fib[r["donor_id"]].append(r["genes"]["PLA2G7"]["dZ"])
assert len(ipf_by_donor_mac) == 3, f"Expected 3 IPF donors (JKPF1-3), got {len(ipf_by_donor_mac)}"
ipf_donor_pla2g7 = {
    "n_donors": len(ipf_by_donor_mac),
    "myeloid_donor_means": {d: round(float(np.mean(v)), 3) for d, v in sorted(ipf_by_donor_mac.items())},
    "myeloid_3donor_mean": round(float(np.mean([np.mean(v) for v in ipf_by_donor_mac.values()])), 3),
    "fib_donor_means": {d: round(float(np.mean(v)), 3) for d, v in sorted(ipf_by_donor_fib.items())},
    "fib_3donor_mean": round(float(np.mean([np.mean(v) for v in ipf_by_donor_fib.values()])), 3),
}

# Exact GSE262998 sarcoid (n=3) vs healthy (n=1) linear CP10K ratios for EVERY panel gene
s26_sarc = [r for r in s26_sections if not r["is_control"]]
s26_ctrl = [r for r in s26_sections if r["is_control"]][0]
s26_ratios = {}
for g in PANEL_GENES:
    s_cps = [r["genes"][g]["all_cp10k"] for r in s26_sarc]
    c_cp = s26_ctrl["genes"][g]["all_cp10k"]
    s_l1p = float(np.mean([r["genes"][g]["all_l1p"] for r in s26_sarc]))
    c_l1p = s26_ctrl["genes"][g]["all_l1p"]
    s26_ratios[g] = {
        "sarc_donors_cp10k": [round(x, 3) for x in s_cps],
        "sarc_mean_cp10k": round(float(np.mean(s_cps)), 3),
        "ctrl_cp10k": round(c_cp, 3),
        "linear_fc": round(float(np.mean(s_cps)) / max(c_cp, 1e-6), 2),
        "sarc_donors_det_pct": [round(r["genes"][g]["det_pct"], 1) for r in s26_sarc],
        "ctrl_det_pct": round(s26_ctrl["genes"][g]["det_pct"], 1),
        "log1p_ratio_legacy": round(s_l1p / max(c_l1p, 1e-6), 2),
    }

print("  Exact GSE262998 linear CP10K ratios (Table 6 verification):")
for g in ["PLA2G7", "CTSK", "LGALS3BP", "CYP27A1", "NUPR1", "INHBA", "HDAC9", "PSAP"]:
    print(f"    {g:9s}: linear={s26_ratios[g]['linear_fc']:.2f}x (legacy log1p={s26_ratios[g]['log1p_ratio_legacy']:.2f}x)")

# Add Phase I Heart & Skin to specimen manifest
res3_path = DATA_DIR / "sarcoidosis_spatial/sarcoidosis_3organ_results.json"
res3 = json.load(open(res3_path)) if res3_path.exists() else {"section_summaries": []}
for s in res3["section_summaries"]:
    if s["organ"] == "Heart":
        manifest_rows.append({
            "phase": "I", "geo_accession": "GSE314910", "sample_id": f"{s['gsm']}_{s['section_id']}",
            "modality": "10x Visium CytAssist (Heart)", "disease": f"Cardiac Sarcoidosis ({s['treatment']})",
            "included_v2": "Yes (Myeloid regions)", "qc_spots_or_cells": s["n_spots"],
            "notes": f"Patient {s['patient_id']}; non-granulomatous myocardium per Foong et al. 2026 (clusters=algorithmic myeloid regions)"
        })
    elif s["organ"] == "Skin":
        manifest_rows.append({
            "phase": "I", "geo_accession": "GSE192460", "sample_id": s["section_id"],
            "modality": "10x Visium (Skin)", "disease": "Cutaneous Sarcoidosis",
            "included_v2": "Yes", "qc_spots_or_cells": s["n_spots"],
            "notes": f"Patient {s['patient_id']}; Krausgruber et al. Immunity 2023"
        })

exact_4cohort_spots = (
    sum(r["n_qc_spots"] for r in lung_sections)
    + sum(r["n_qc_spots"] for r in s26_sections)
    + sum(r["n_qc_spots"] for r in tb_sections)
    + sum(r["n_qc_spots"] for r in ipf_mac_sections)
)
assert exact_4cohort_spots == 87428, f"Expected 87428 4-cohort spots, got {exact_4cohort_spots}"

audit["spatial_4cohort_v2"] = {
    "Sarcoidosis_Lung_GSE288607": agg_cohort(lung_sections),
    "Sarcoidosis_Lung_GSE288607_Phase1_BFS": {"n_sections": len(lung_bfs_sections), "total_bfs_cores": bfs_total_cores, "genes": bfs_summary},
    "Sarcoidosis_2026_GSE262998_Sarc3": agg_cohort(s26_sarc),
    "Sarcoidosis_2026_GSE262998_All4": agg_cohort(s26_sections),
    "TB_Granuloma_GSE296400": agg_cohort(tb_sections),
    "IPF_MyeloidNiche_GSE285246": agg_cohort(ipf_mac_sections),
    "IPF_FibroticFoci_GSE285246": agg_cohort(ipf_fib_sections),
    "IPF_3Donor_Collapsed_PLA2G7": ipf_donor_pla2g7,
    "GSE262998_sarc3_vs_ctrl1": s26_ratios,
    "exact_4cohort_qc_spots": exact_4cohort_spots,
    "exact_6cohort_unique_sections": len(lung_sections) + 12 + 20 + len(s26_sections) + len(tb_sections) + len(ipf_mac_sections),
    "exact_6cohort_unique_qc_spots": exact_4cohort_spots + 42503 + 13493,
}

# ==============================================================================
# 2. GSE296682 (ZHANG ET AL. 2026): PUBLISHED 24-MALE + 25-DONOR + WITHIN-DONOR 24/24 CHECK
# ==============================================================================
print("\n=== 2. GSE296682 PUBLISHED 24-MALE (92,164) + 25-DONOR SENSITIVITY + WITHIN-DONOR 24/24 ===")
h5ad = str(DATA_DIR / "sarcoidosis_phase4/sarc_bal_scrna_GSE296682/GSE296682_BAL_FINAL.h5ad")
with h5py.File(h5ad, "r") as hf:
    def read_col(col):
        obj = hf["obs"][col]
        if isinstance(obj, h5py.Group) and "categories" in obj:
            cats = [x.decode() if isinstance(x, bytes) else str(x) for x in obj["categories"][:]]
            return np.array([cats[c] if c >= 0 else "NA" for c in obj["codes"][:]])
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in obj[:]])

    diag = read_col("disease_final")
    donors = read_col("Sample")
    ct = read_col("Cell_Sub_subtype")
    sex = read_col("sex")
    age = pd.to_numeric(read_col("age_at_sampling"), errors="coerce")
    vkey = "_index" if "_index" in hf["var"] else list(hf["var"].keys())[0]
    var_names = [x.decode() if isinstance(x, bytes) else str(x) for x in hf["var"][vkey][:]]
    X_grp = hf["X"]
    X_raw = sparse.csc_matrix((X_grp["data"][:], X_grp["indices"][:], X_grp["indptr"][:]), shape=(len(donors), len(var_names))).tocsr()
    # Normalize log1p(CP10K) and retain linear CP10K total-UMI vector for PLA2G7 within-donor check
    is_counts = bool(np.all(np.floor(X_raw.data[:2000]) == X_raw.data[:2000]))
    if is_counts:
        rs = np.asarray(X_raw.sum(axis=1)).ravel().astype(np.float64)
        rs_safe = np.where(rs > 0, rs, 1.0)
        X = sparse.diags(1e4 / rs_safe) @ X_raw
        X.data = np.log1p(X.data)
    else:
        X = X_raw
        rs = None

    df_obs = pd.DataFrame({"donor": donors, "diag": diag, "ct": ct, "sex": sex, "age": age})
    for (dg, dn), grp in df_obs.groupby(["diag", "donor"]):
        excl = (dn == "RZ734_5B")
        manifest_rows.append({
            "phase": "IV", "geo_accession": "GSE296682", "sample_id": dn,
            "modality": "10x scRNA-seq (BAL)", "disease": dg,
            "included_v2": "Excluded (107-cell female; Zhang et al. n=24)" if excl else "Yes (Published n=24 male cohort)",
            "qc_spots_or_cells": len(grp),
            "notes": f"sex={grp['sex'].iloc[0]}, age={grp['age'].iloc[0]:.0f}; Zhang et al. PLOS ONE 2026"
        })

    pub24_mask = donors != "RZ734_5B"
    assert int(pub24_mask.sum()) == 92164, f"Expected 92164 pub24 cells, got {pub24_mask.sum()}"

    # Sub-state expression in published 24-male cohort
    substates = ["Alveolar macrophage", "MLM0", "MLM1", "CCL2hi MLM", "IL1Bhi MLM", "CXCL10hi MLM", "SPP1hi MLM", "ILM0"]
    sub_genes = ["PLA2G7", "CHIT1", "SPP1", "MMP9", "CYP27B1", "GPNMB", "CD40", "SLAMF7", "STAT1", "GBP1", "CXCL10", "PSAP"]
    sub_table = {}
    for g in sub_genes:
        gi = var_names.index(g)
        col_vec = np.asarray(X[:, gi].todense()).ravel()
        sub_table[g] = {}
        for st in substates:
            m = pub24_mask & (ct == st)
            v = col_vec[m]
            sub_table[g][st] = {
                "n_cells": int(m.sum()),
                "mean_l1p": round(float(v.mean()), 3),
                "det_pct": round(float((v > 0).mean() * 100.0), 1),
            }

    # Within-donor PLA2G7 enrichment across ALL 24 individual donors (Alveolar Mac vs SPP1hi MLM)
    pla_gi = var_names.index("PLA2G7")
    pla_l1p = np.asarray(X[:, pla_gi].todense()).ravel()
    pla_raw = np.asarray(X_raw[:, pla_gi].todense()).ravel() if is_counts else None
    donor_rows = []
    for dn in sorted(df_obs.loc[pub24_mask, "donor"].unique()):
        dm = pub24_mask & (donors == dn)
        am_m = dm & (ct == "Alveolar macrophage")
        sp_m = dm & (ct == "SPP1hi MLM")
        dg = df_obs.loc[dm, "diag"].iloc[0]
        am_n, sp_n = int(am_m.sum()), int(sp_m.sum())
        am_pos, sp_pos = int((pla_l1p[am_m] > 0).sum()), int((pla_l1p[sp_m] > 0).sum())
        am_det = 100.0 * am_pos / am_n if am_n > 0 else float("nan")
        sp_det = 100.0 * sp_pos / sp_n if sp_n > 0 else float("nan")
        am_mean = float(pla_l1p[am_m].mean()) if am_n > 0 else float("nan")
        sp_mean = float(pla_l1p[sp_m].mean()) if sp_n > 0 else float("nan")
        am_pb_cp10k = float(1e4 * pla_raw[am_m].sum() / max(rs[am_m].sum(), 1.0)) if (is_counts and am_n > 0) else float("nan")
        sp_pb_cp10k = float(1e4 * pla_raw[sp_m].sum() / max(rs[sp_m].sum(), 1.0)) if (is_counts and sp_n > 0) else float("nan")
        donor_rows.append({
            "donor": dn, "disease": dg,
            "am_n": am_n, "am_pos": am_pos, "am_det_pct": round(am_det, 1), "am_mean_l1p": round(am_mean, 4),
            "am_pb_cp10k": round(am_pb_cp10k, 4),
            "spp1_n": sp_n, "spp1_pos": sp_pos, "spp1_det_pct": round(sp_det, 1), "spp1_mean_l1p": round(sp_mean, 4),
            "spp1_pb_cp10k": round(sp_pb_cp10k, 4),
            "favor_spp1_det": bool(sp_det > am_det),
            "favor_spp1_mean": bool(sp_mean > am_mean),
            "favor_spp1_cp10k": bool(sp_pb_cp10k > am_pb_cp10k),
        })
    n_favor_det = sum(r["favor_spp1_det"] for r in donor_rows)
    n_favor_mean = sum(r["favor_spp1_mean"] for r in donor_rows)
    n_favor_cp10k = sum(r["favor_spp1_cp10k"] for r in donor_rows)
    sarc_rows = [r for r in donor_rows if r["disease"] == "Sarcoidosis"]
    sarc_am_pos = sum(r["am_pos"] for r in sarc_rows)
    sarc_am_n = sum(r["am_n"] for r in sarc_rows)
    sarc_sp_pos = sum(r["spp1_pos"] for r in sarc_rows)
    sarc_sp_n = sum(r["spp1_n"] for r in sarc_rows)
    within_donor_summary = {
        "n_donors": len(donor_rows),
        "n_favor_spp1_det": n_favor_det,
        "n_favor_spp1_mean_l1p": n_favor_mean,
        "n_favor_spp1_pb_cp10k": n_favor_cp10k,
        "median_am_det_pct": round(float(np.median([r["am_det_pct"] for r in donor_rows])), 1),
        "median_spp1_det_pct": round(float(np.median([r["spp1_det_pct"] for r in donor_rows])), 1),
        "wilcoxon_det_p": float(f"{stats.wilcoxon([r['spp1_det_pct'] - r['am_det_pct'] for r in donor_rows]).pvalue:.3e}"),
        "sarcoidosis_n_donors": len(sarc_rows),
        "sarcoidosis_am_pos": sarc_am_pos, "sarcoidosis_am_n": sarc_am_n,
        "sarcoidosis_am_det_pct": round(100.0 * sarc_am_pos / sarc_am_n, 1),
        "sarcoidosis_spp1_pos": sarc_sp_pos, "sarcoidosis_spp1_n": sarc_sp_n,
        "sarcoidosis_spp1_det_pct": round(100.0 * sarc_sp_pos / sarc_sp_n, 1),
        "sarcoidosis_spp1_cells_per_donor_range": [min(r["spp1_n"] for r in sarc_rows), max(r["spp1_n"] for r in sarc_rows)],
        "per_donor": donor_rows,
    }
    print(
        f"  Within-donor PLA2G7 (Alveolar Mac -> SPP1hi MLM): {n_favor_det}/{len(donor_rows)} det%, "
        f"{n_favor_mean}/{len(donor_rows)} mean_l1p, {n_favor_cp10k}/{len(donor_rows)} cp10k | "
        f"median {within_donor_summary['median_am_det_pct']}% -> {within_donor_summary['median_spp1_det_pct']}% | "
        f"4 Sarcoidosis donors: {sarc_sp_pos}/{sarc_sp_n} ({within_donor_summary['sarcoidosis_spp1_det_pct']}%) vs "
        f"{sarc_am_pos}/{sarc_am_n} ({within_donor_summary['sarcoidosis_am_det_pct']}%)"
    )

    def run_pb_fdr(cell_mask, label, min_cells=20):
        u_donors = sorted(df_obs.loc[cell_mask, "donor"].unique())
        pb, d_diag = [], []
        for d in u_donors:
            m = cell_mask & (donors == d)
            if m.sum() < min_cells:
                continue
            pb.append(np.asarray(X[m].mean(axis=0)).ravel())
            d_diag.append(df_obs.loc[m, "diag"].iloc[0])
        pb = np.vstack(pb)
        d_diag = np.array(d_diag)
        is_sarc = d_diag == "Sarcoidosis"
        is_ipf = d_diag == "IPF"
        expr_mask = (pb[is_sarc].mean(axis=0) >= 0.05) | (pb[~is_sarc].mean(axis=0) >= 0.05)
        idx_t = np.where(expr_mask)[0]
        p_all, p_ipf, g_all, g_ipf = [], [], [], []
        for gi in idx_t:
            x1, x2, x3 = pb[is_sarc, gi], pb[~is_sarc, gi], pb[is_ipf, gi]
            p_all.append(stats.mannwhitneyu(x1, x2, alternative="two-sided").pvalue)
            p_ipf.append(stats.mannwhitneyu(x1, x3, alternative="two-sided").pvalue)
            n1, n2, n3 = len(x1), len(x2), len(x3)
            sp1 = math.sqrt(((n1-1)*x1.var(ddof=1)+(n2-1)*x2.var(ddof=1))/(n1+n2-2)) if (x1.var(ddof=1)+x2.var(ddof=1))>0 else 1e-9
            g_all.append((1-3/(4*(n1+n2-2)-1))*(x1.mean()-x2.mean())/sp1)
            sp2 = math.sqrt(((n1-1)*x1.var(ddof=1)+(n3-1)*x3.var(ddof=1))/(n1+n3-2)) if (x1.var(ddof=1)+x3.var(ddof=1))>0 else 1e-9
            g_ipf.append((1-3/(4*(n1+n3-2)-1))*(x1.mean()-x3.mean())/sp2)
        p_all, p_ipf = np.array(p_all), np.array(p_ipf)
        fdr_all = stats.false_discovery_control(p_all, method="bh")
        fdr_ipf = stats.false_discovery_control(p_ipf, method="bh")
        res = {
            "n_sarc": int(is_sarc.sum()), "n_other": int((~is_sarc).sum()), "n_ipf": int(is_ipf.sum()),
            "n_genes_tested": int(len(idx_t)),
            "n_fdr_lt_010_vs_all": int((fdr_all < 0.10).sum()),
            "min_fdr_vs_all": round(float(fdr_all.min()), 4),
            "min_fdr_vs_ipf": round(float(fdr_ipf.min()), 4),
            "targets": {}
        }
        for tg in ["PLA2G7", "CTSK", "NUPR1", "PRKN", "CYP27A1", "PLD3", "LGALS3BP", "INHBA", "HDAC9", "DAPK2"]:
            gi = var_names.index(tg)
            pos = np.where(idx_t == gi)[0]
            if len(pos):
                k = pos[0]
                sv, ov = pb[is_sarc, gi], pb[~is_sarc, gi]
                loco = []
                for di in range(len(sv)):
                    sub = np.delete(sv, di)
                    sp = math.sqrt(((len(sub)-1)*sub.var(ddof=1)+(len(ov)-1)*ov.var(ddof=1))/(len(sub)+len(ov)-2))
                    loco.append((1-3/(4*(len(sub)+len(ov)-2)-1))*(sub.mean()-ov.mean())/sp if sp>0 else 0)
                res["targets"][tg] = {
                    "g_vs_all": round(float(g_all[k]), 2), "loco_min_g": round(float(min(loco)), 2),
                    "p_vs_all": round(float(p_all[k]), 4), "fdr_vs_all": round(float(fdr_all[k]), 3),
                    "g_vs_ipf": round(float(g_ipf[k]), 2), "p_vs_ipf": round(float(p_ipf[k]), 4),
                    "fdr_vs_ipf": round(float(fdr_ipf[k]), 3),
                }
        print(f"  [{label}] n_sarc={res['n_sarc']}, n_other={res['n_other']}, tested={res['n_genes_tested']}, FDR<0.10={res['n_fdr_lt_010_vs_all']}, minFDR={res['min_fdr_vs_all']}")
        return res

    is_mac_ct = np.array([("macrophage" in x.lower() or "mlm" in x.lower() or "ilm" in x.lower()) for x in ct])
    is_t_ct = np.array(["t cell" in x.lower() for x in ct])
    audit["gse296682_pub24_v2"] = {
        "n_donors": 24, "n_cells": int(pub24_mask.sum()), "excluded_donor": "RZ734_5B (107 cells, sole female HP)",
        "substates": sub_table,
        "within_donor_pla2g7": within_donor_summary,
        "macrophage_de": run_pb_fdr(pub24_mask & is_mac_ct, "Macrophages pub24"),
        "tcell_de": run_pb_fdr(pub24_mask & is_t_ct, "T cells pub24"),
        "sensitivity_25donor_macrophage_de": run_pb_fdr(is_mac_ct, "Macrophages all25", min_cells=1),
    }

# ==============================================================================
# 3. GRADS BAL (GSE109516): EXPLICIT sample_qc.tsv FILTERING + 6 COMPARATORS + LOO + MOORE SCORE
# ==============================================================================
print("\n=== 3. GRADS BAL (GSE109516, EXPLICIT sample_qc.tsv FILTER -> 190 QC SAMPLES) ===")
bal = pd.read_csv(DATA_DIR / "sarcoidosis_blood_bal/zenodo_23485914/GSE109516_BAL_gene.tsv.gz", sep="\t", index_col=0)
sqc_path = DATA_DIR / "sarcoidosis_blood_bal/zenodo_23485914/sample_qc.tsv"
sqc = pd.read_csv(sqc_path, sep="\t")
sqc["qc_pass_bool"] = sqc["qc_pass"].astype(str).str.upper() == "TRUE"
bal_qc_ids = set(sqc.loc[(sqc["matrix_tag"] == "GSE109516_BAL") & sqc["qc_pass_bool"], "sample_id"].astype(str))
pbmc_qc_ids = set(sqc.loc[(sqc["matrix_tag"] == "GSE109516_PBMC") & sqc["qc_pass_bool"], "sample_id"].astype(str))
assert len(bal_qc_ids) == 190, f"Expected 190 QC-passed BAL profiles, got {len(bal_qc_ids)}"

gsms, titles = [], []
chars = {}
with gzip.open(DATA_DIR / "sarcoidosis_blood_bal/geo_GSE109516/GSE109516_series_matrix.txt.gz", "rt", errors="ignore") as f:
    for ln in f:
        if ln.startswith("!Sample_geo_accession"):
            gsms = [x.strip('"') for x in ln.strip().split("\t")[1:]]
        elif ln.startswith("!Sample_title"):
            titles = [x.strip('"') for x in ln.strip().split("\t")[1:]]
        elif ln.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            key = vals[0].split(":")[0].strip().lower()
            chars[key] = dict(zip(gsms, [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]))

# Independently verify 179 paired PBMC+BAL subjects after QC (subject ID is prefix before '.' in Sample_title)
title_map = dict(zip(gsms, titles))
bal_subjs = {title_map[g].split(".")[0] for g in bal_qc_ids if g in title_map}
pbmc_subjs = {title_map[g].split(".")[0] for g in pbmc_qc_ids if g in title_map}
n_paired_qc = len(bal_subjs & pbmc_subjs)
assert n_paired_qc == 179, f"Expected 179 paired PBMC+BAL subjects after QC, got {n_paired_qc}"
print(f"  Verified sample_qc.tsv: BAL qc_pass={len(bal_qc_ids)} (of {bal.shape[1]}), PBMC qc_pass={len(pbmc_qc_ids)}, paired subjects={n_paired_qc}")

valid = [c for c in bal.columns if c in bal_qc_ids and c in chars["phenotype group"]]
assert len(valid) == 190, f"Expected 190 valid QC BAL columns, got {len(valid)}"
grp_counts = Counter(chars["phenotype group"][g] for g in valid)

s4 = [g for g in valid if "stage iv" in chars["phenotype group"][g].lower()]
rem = [g for g in valid if "remit" in chars["phenotype group"][g].lower()]
s4_un = [g for g in s4 if "untreated" in chars["phenotype group"][g].lower()]
s4_tr = [g for g in s4 if "treated" in chars["phenotype group"][g].lower() and "untreated" not in chars["phenotype group"][g].lower()]
s23 = [g for g in valid if "stage ii-iii" in chars["phenotype group"][g].lower() or "stage ii–iii" in chars["phenotype group"][g].lower()]
s23_un = [g for g in s23 if "untreated" in chars["phenotype group"][g].lower()]
s23_tr = [g for g in s23 if "treated" in chars["phenotype group"][g].lower() and "untreated" not in chars["phenotype group"][g].lower()]

def parse_scad(s):
    s = str(s).strip().upper().replace("STAGE ", "")
    return {"0": 0, "1": 1, "2": 2, "3": 3, "4": 4, "I": 1, "II": 2, "III": 3, "IV": 4}.get(s, None)

un_scad = [g for g in valid if "untreated" in chars["phenotype group"][g].lower() and parse_scad(chars["scadding"].get(g)) is not None]
un_sv = np.array([parse_scad(chars["scadding"][g]) for g in un_scad], dtype=float)

assert len(s4) == 29 and len(s4_un) == 12 and len(s4_tr) == 17, f"Unexpected Stage IV counts: {len(s4)}, {len(s4_un)}, {len(s4_tr)}"
assert len(rem) == 34, f"Expected 34 QC remitting profiles, got {len(rem)}"
assert len(s23) == 69 and len(s23_un) == 39 and len(s23_tr) == 30, f"Unexpected Stage II-III counts: {len(s23)}, {len(s23_un)}, {len(s23_tr)}"
assert len(un_scad) == 120, f"Expected 120 untreated QC profiles with known Scadding stage, got {len(un_scad)}"
print(f"  ASSERTIONS PASSED: n={len(valid)}, Stage IV={len(s4)} ({len(s4_un)} Un, {len(s4_tr)} Tr), Remit={len(rem)}, Stage II-III={len(s23)} ({len(s23_un)} Un, {len(s23_tr)} Tr), Untreated Scadding={len(un_scad)}")


def run_contrast(cols_a, cols_b, compute_exact_for=None, fast_vec=False):
    Xa, Xb = bal[cols_a].values, bal[cols_b].values
    na, nb = Xa.shape[1], Xb.shape[1]
    sp = np.sqrt(((na - 1) * Xa.var(axis=1, ddof=1) + (nb - 1) * Xb.var(axis=1, ddof=1)) / (na + nb - 2))
    J = 1.0 - 3.0 / (4.0 * (na + nb - 2) - 1.0)
    g_vec = J * (Xa.mean(axis=1) - Xb.mean(axis=1)) / np.where(sp > 0, sp, 1e-9)
    if fast_vec:
        # Vectorized two-sided asymptotic Mann-Whitney U with continuity correction (matches scipy)
        Xab = np.hstack([Xa, Xb])
        N = na + nb
        ranks_mat = stats.rankdata(Xab, axis=1)
        U1 = ranks_mat[:, :na].sum(axis=1) - na * (na + 1) / 2.0
        mu_u = na * nb / 2.0
        # Exact per-row tie correction
        tie_corr = np.zeros(Xab.shape[0], dtype=np.float64)
        for idx_r in range(Xab.shape[0]):
            _, cnts = np.unique(ranks_mat[idx_r], return_counts=True)
            if len(cnts) < N:
                t = cnts[cnts > 1]
                tie_corr[idx_r] = float(np.sum(t ** 3 - t))
        sigma_u = np.sqrt((na * nb / 12.0) * ((N + 1.0) - tie_corr / (N * (N - 1.0))))
        z_u = np.where(sigma_u > 0, (np.abs(U1 - mu_u) - 0.5) / sigma_u, 0.0)
        z_u = np.maximum(z_u, 0.0)
        p_asymp = np.minimum(2.0 * stats.norm.sf(z_u), 1.0)
    else:
        p_asymp = np.array([stats.mannwhitneyu(Xa[i], Xb[i], alternative="two-sided", method="asymptotic").pvalue for i in range(bal.shape[0])])
    q_bh = stats.false_discovery_control(p_asymp, method="bh")
    ranks = {bal.index[idx]: r + 1 for r, idx in enumerate(np.argsort(-g_vec))}
    out_exact = {}
    if compute_exact_for:
        for tg in compute_exact_for:
            if tg in bal.index:
                i = bal.index.get_loc(tg)
                out_exact[tg] = float(stats.mannwhitneyu(Xa[i], Xb[i], alternative="two-sided", method="exact").pvalue)
    return g_vec, p_asymp, q_bh, ranks, out_exact


key_genes = ["PLA2G7", "CHIT1", "CTSK", "SPP1", "TGFBR1", "CCL2", "HIF1A", "SLAMF7", "IFNG", "IL6", "HDAC9", "NUPR1"]
g_s4, p_s4, fdr_s4, rk_g, exact_s4 = run_contrast(s4, rem, compute_exact_for=key_genes)
X_un = bal[un_scad].values
r_sc = np.array([stats.spearmanr(X_un[i], un_sv).statistic for i in range(bal.shape[0])])
p_sc = np.array([stats.spearmanr(X_un[i], un_sv).pvalue for i in range(bal.shape[0])])
fdr_sc = stats.false_discovery_control(np.nan_to_num(p_sc, nan=1.0), method="bh")

# All 6 clinical comparator contrasts for PLA2G7 (each with its own 12,222-gene BH correction)
comparators = []
contrast_defs = [
    ("Stage IV vs. Remitting", s4, rem),
    ("Untreated Stage IV vs. Remitting", s4_un, rem),
    ("Stage IV vs. Stage II–III", s4, s23),
    ("Untreated Stage IV vs. Untreated II–III", s4_un, s23_un),
    ("Treated Stage IV vs. Treated II–III", s4_tr, s23_tr),
    ("Stage IV Treated vs. Untreated", s4_tr, s4_un),
]
pla_idx = bal.index.get_loc("PLA2G7")
for label, ca, cb in contrast_defs:
    gv, pv, qv, rk, ex = run_contrast(ca, cb, compute_exact_for=["PLA2G7"])
    na, nb = len(ca), len(cb)
    gi = float(gv[pla_idx])
    se = math.sqrt((na + nb) / (na * nb) + gi ** 2 / (2.0 * (na + nb)))
    comparators.append({
        "contrast": label,
        "n_a": na, "n_b": nb,
        "hedges_g": round(gi, 2),
        "ci95_approx": [round(gi - 1.96 * se, 2), round(gi + 1.96 * se, 2)],
        "p_asymptotic": float(f"{pv[pla_idx]:.3e}"),
        "p_exact": float(f"{ex['PLA2G7']:.3e}"),
        "bh_q": round(float(qv[pla_idx]), 4),
        "rank_g": int(rk["PLA2G7"]),
        "n_genes_q_lt_005": int((qv < 0.05).sum()),
    })
    print(f"  Comparator [{label:38s}] ({na:2d} vs {nb:2d}): g={gi:+.2f} [{gi-1.96*se:+.2f},{gi+1.96*se:+.2f}] p_asym={pv[pla_idx]:.2e} p_exact={ex['PLA2G7']:.2e} BH_q={qv[pla_idx]:.4f} rank=#{rk['PLA2G7']}")

# 63-run Leave-One-Individual-Out genome-wide sensitivity (Stage IV 29 + Remitting 34 = 63)
loo_ranks, loo_gs, loo_qs = [], [], []
all63 = s4 + rem
for drop_id in all63:
    ca = [c for c in s4 if c != drop_id]
    cb = [c for c in rem if c != drop_id]
    gv, pv, qv, rk, _ = run_contrast(ca, cb, fast_vec=True)
    loo_ranks.append(int(rk["PLA2G7"]))
    loo_gs.append(float(gv[pla_idx]))
    loo_qs.append(float(qv[pla_idx]))
loo_summary = {
    "n_runs": len(all63),
    "n_rank1": int(sum(r == 1 for r in loo_ranks)),
    "n_rank2": int(sum(r == 2 for r in loo_ranks)),
    "max_rank": int(max(loo_ranks)),
    "n_q_lt_005": int(sum(q < 0.05 for q in loo_qs)),
    "g_range": [round(min(loo_gs), 2), round(max(loo_gs), 2)],
    "q_range": [round(min(loo_qs), 4), round(max(loo_qs), 4)],
}
print(f"  63-run LOO PLA2G7: Rank #1 in {loo_summary['n_rank1']}/63, Rank #2 in {loo_summary['n_rank2']}/63, q<0.05 in {loo_summary['n_q_lt_005']}/63, g={loo_summary['g_range']}")

# Preliminary Marker-vs-Driver covariate adjustment in 63-person QC GRADS contrast
sub63 = bal[all63]
y_pla = zscore(sub63.loc["PLA2G7"].values.astype(float))
grp_ind = np.array([1.0] * len(s4) + [0.0] * len(rem))
moore_genes = [g for g in ["SPP1", "MMP9", "CHI3L1", "MARCKS"] if g in sub63.index]
broad_myeloid_genes = [g for g in ["CD68", "CD14", "CSF1R", "TYROBP", "FCER1G", "AIF1", "LYZ", "MS4A6A"] if g in sub63.index]
moore_score = np.mean([zscore(sub63.loc[g].values.astype(float)) for g in moore_genes], axis=0)
broad_score = np.mean([zscore(sub63.loc[g].values.astype(float)) for g in broad_myeloid_genes], axis=0)


def ols_beta_group(y, g_ind, cov=None):
    X_mat = np.column_stack([np.ones(len(y)), g_ind]) if cov is None else np.column_stack([np.ones(len(y)), g_ind, cov])
    beta, *_ = np.linalg.lstsq(X_mat, y, rcond=None)
    resid = y - X_mat @ beta
    dof = len(y) - X_mat.shape[1]
    s2 = float((resid @ resid) / dof)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X_mat.T @ X_mat)))
    t_val = beta[1] / se[1]
    p_val = float(2.0 * stats.t.sf(abs(t_val), dof))
    return float(beta[1]), float(se[1]), p_val


b_unadj, se_unadj, p_unadj = ols_beta_group(y_pla, grp_ind)
b_moore, se_moore, p_moore = ols_beta_group(y_pla, grp_ind, moore_score)
b_broad, se_broad, p_broad = ols_beta_group(y_pla, grp_ind, broad_score)
r_moore = float(stats.pearsonr(y_pla, moore_score).statistic)
r_broad = float(stats.pearsonr(y_pla, broad_score).statistic)
covariate_check = {
    "n_samples": len(all63),
    "moore_genes": moore_genes,
    "broad_myeloid_genes": broad_myeloid_genes,
    "r_pla2g7_moore": round(r_moore, 3),
    "r_pla2g7_broad": round(r_broad, 3),
    "beta_unadjusted_sd": round(b_unadj, 2), "se_unadjusted": round(se_unadj, 2), "p_unadjusted": float(f"{p_unadj:.3e}"),
    "beta_adj_moore_sd": round(b_moore, 2), "se_adj_moore": round(se_moore, 2), "p_adj_moore": float(f"{p_moore:.3e}"),
    "beta_adj_broad_sd": round(b_broad, 2), "se_adj_broad": round(se_broad, 2), "p_adj_broad": float(f"{p_broad:.3e}"),
}
print(
    f"  Covariate check (63 pts): r(PLA2G7, Moore4)={r_moore:.2f} | "
    f"unadj beta={b_unadj:.2f} SD -> adj Moore4={b_moore:.2f} SD (p={p_moore:.2e}) | "
    f"adj BroadMyeloid={b_broad:.2f} SD (r={r_broad:.2f})"
)

# Stage IV vs Stages II-III (n=98) HC3 robust covariate sensitivity (macrophage state + corticosteroid treatment)
all98 = s4 + s23
sub98 = bal[all98]
y98 = zscore(sub98.loc["PLA2G7"].values.astype(float))
g98 = np.array([1.0] * len(s4) + [0.0] * len(s23))
tr98 = np.array([0.0 if "untreated" in chars["phenotype group"][c].lower() else 1.0 for c in all98])
moore98 = np.mean([zscore(sub98.loc[g].values.astype(float)) for g in moore_genes], axis=0)


def ols_hc3_group(y, X_mat):
    XtX_inv = np.linalg.inv(X_mat.T @ X_mat)
    beta = XtX_inv @ (X_mat.T @ y)
    e = y - X_mat @ beta
    h = np.sum((X_mat @ XtX_inv) * X_mat, axis=1)
    V_hc3 = XtX_inv @ (X_mat.T @ np.diag((e / (1.0 - h)) ** 2) @ X_mat) @ XtX_inv
    se = float(np.sqrt(V_hc3[1, 1]))
    dof = len(y) - X_mat.shape[1]
    tcrit = float(stats.t.ppf(0.975, dof))
    p = float(2.0 * stats.t.sf(abs(beta[1] / se), dof))
    return round(float(beta[1]), 4), [round(float(beta[1] - tcrit * se), 4), round(float(beta[1] + tcrit * se), 4)], float(f"{p:.3e}")


b98_u, ci98_u, p98_u = ols_hc3_group(y98, np.column_stack([np.ones(len(y98)), g98]))
b98_m, ci98_m, p98_m = ols_hc3_group(y98, np.column_stack([np.ones(len(y98)), g98, moore98]))
b98_mt, ci98_mt, p98_mt = ols_hc3_group(y98, np.column_stack([np.ones(len(y98)), g98, moore98, tr98]))
covariate_check["stage4_vs_stage23_hc3"] = {
    "n_samples": len(all98),
    "unadjusted_sd": b98_u, "unadjusted_ci95_hc3": ci98_u, "unadjusted_p_hc3": p98_u,
    "adj_moore_sd": b98_m, "adj_moore_ci95_hc3": ci98_m, "adj_moore_p_hc3": p98_m,
    "adj_moore_treatment_sd": b98_mt, "adj_moore_treatment_ci95_hc3": ci98_mt, "adj_moore_treatment_p_hc3": p98_mt,
}
print(
    f"  Covariate check Stage IV vs II-III (98 pts, HC3): unadj={b98_u:+.3f} -> "
    f"adj Moore4={b98_m:+.3f} -> adj Moore4+Steroid={b98_mt:+.3f} (95% CI {ci98_mt}, p={p98_mt:.2e})"
)

n1, n2 = len(s4), len(rem)
grads_res = {
    "qc_source": "Zenodo 23485914 sample_qc.tsv (matrix_tag == GSE109516_BAL & qc_pass == TRUE)",
    "n_deposited_bal": int(bal.shape[1]),
    "n_qc_bal": len(valid),
    "n_paired_pbmc_bal_after_qc": n_paired_qc,
    "group_counts": dict(grp_counts),
    "n_stage4_total": len(s4), "n_stage4_un": len(s4_un), "n_stage4_tr": len(s4_tr),
    "n_remitting": len(rem), "n_stage23_total": len(s23), "n_stage23_un": len(s23_un), "n_stage23_tr": len(s23_tr),
    "n_untreated_scadding": len(un_scad),
    "n_genes_tested": int(bal.shape[0]),
    "n_fdr05_stage4_vs_remit": int((fdr_s4 < 0.05).sum()),
    "n_fdr05_untreated_scadding": int((fdr_sc < 0.05).sum()),
    "pla2g7_comparators": comparators,
    "pla2g7_loo_63": loo_summary,
    "pla2g7_covariate_sensitivity": covariate_check,
    "targets": {},
}
for gene in key_genes:
    if gene in bal.index:
        i = bal.index.get_loc(gene)
        se_g = math.sqrt((n1 + n2) / (n1 * n2) + g_s4[i] ** 2 / (2 * (n1 + n2)))
        z_r = math.atanh(r_sc[i])
        se_r = 1.0 / math.sqrt(len(un_scad) - 3)
        x_tr, x_un4 = bal.loc[gene, s4_tr].values, bal.loc[gene, s4_un].values
        sp_t = math.sqrt(((len(x_tr)-1)*x_tr.var(ddof=1)+(len(x_un4)-1)*x_un4.var(ddof=1))/(len(x_tr)+len(x_un4)-2))
        g_tr = (1-3/(4*(len(x_tr)+len(x_un4)-2)-1))*(x_tr.mean()-x_un4.mean())/sp_t if sp_t>0 else 0
        p_tr = stats.mannwhitneyu(x_tr, x_un4, alternative="two-sided", method="asymptotic").pvalue
        grads_res["targets"][gene] = {
            "rank_g": int(rk_g[gene]),
            "s4_vs_rem_g": round(float(g_s4[i]), 2),
            "s4_vs_rem_ci95_approx": [round(float(g_s4[i]-1.96*se_g), 2), round(float(g_s4[i]+1.96*se_g), 2)],
            "s4_vs_rem_p_asymp": float(f"{p_s4[i]:.3e}"),
            "s4_vs_rem_p_exact": float(f"{exact_s4[gene]:.3e}"),
            "s4_vs_rem_fdr": round(float(fdr_s4[i]), 4),
            "un_scad_rho": round(float(r_sc[i]), 3),
            "un_scad_ci95": [round(math.tanh(z_r-1.96*se_r), 3), round(math.tanh(z_r+1.96*se_r), 3)],
            "un_scad_p": float(f"{p_sc[i]:.3e}"),
            "un_scad_fdr": round(float(fdr_sc[i]), 4),
            "s4_tr_vs_un_g": round(float(g_tr), 2),
            "s4_tr_vs_un_p_asymp": round(float(p_tr), 3),
        }
        print(f"  GRADS QC {gene:8s} (#{rk_g[gene]:5d}): StIV g={g_s4[i]:+.2f} [{g_s4[i]-1.96*se_g:+.2f},{g_s4[i]+1.96*se_g:+.2f}] p_asym={p_s4[i]:.2e} p_ex={exact_s4[gene]:.2e} BH_q={fdr_s4[i]:.4f} | UnScad120 rho={r_sc[i]:+.3f} p={p_sc[i]:.2e} q={fdr_sc[i]:.4f}")

assert grads_res["n_fdr05_stage4_vs_remit"] == 51, f"Expected 51 genes below q=0.05, got {grads_res['n_fdr05_stage4_vs_remit']}"
audit["grads_bal_v2"] = grads_res

# ==============================================================================
# 4. AUTHENTIC PDB 5I9I (2.70 A, DARAPLADIB 5HV) EXACT ATOMIC CONTACTS
# ==============================================================================
print("\n=== 4. AUTHENTIC PDB 5I9I (2.70 A, DARAPLADIB 5HV) CONTACTS ===")
cif = (DATA_DIR / "pdb/pdb_00005i9i.cif").read_text()
cols, prot, lig, in_loop = [], [], [], False
for ln in cif.splitlines():
    s = ln.strip()
    if s.startswith("_atom_site."):
        cols.append(s.split(".")[1])
        in_loop = True
    elif in_loop and (s.startswith("ATOM ") or s.startswith("HETATM ")):
        parts = s.split()
        if len(parts) < len(cols):
            continue
        rec = dict(zip(cols, parts))
        ch = rec.get("auth_asym_id", rec.get("label_asym_id"))
        resn = rec.get("auth_comp_id", rec.get("label_comp_id"))
        resi = rec.get("auth_seq_id", rec.get("label_seq_id"))
        atom = rec.get("auth_atom_id", rec.get("label_atom_id"))
        x, y, z = float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"])
        if rec["group_PDB"] == "ATOM" and ch == "A":
            prot.append((resn, int(resi), atom, x, y, z))
        elif rec["group_PDB"] == "HETATM" and resn == "5HV" and ch == "A":
            lig.append((resn, resi, atom, x, y, z))
res_min = {}
for resn, resi, pa, px, py, pz in prot:
    for _, _, la, lx, ly, lz in lig:
        d = math.sqrt((px - lx) ** 2 + (py - ly) ** 2 + (pz - lz) ** 2)
        if (resi, resn) not in res_min or d < res_min[(resi, resn)][0]:
            res_min[(resi, resn)] = (d, pa, la)
contacts_5i9i = [
    {"residue": f"{resn}{resi}", "res_num": resi, "prot_atom": pa, "lig_atom": la, "dist_A": round(d, 2)}
    for (resi, resn), (d, pa, la) in sorted(res_min.items(), key=lambda x: x[1][0])
    if d <= 4.0 or resi in (110, 153, 273, 274, 279, 296, 298, 351, 352, 357)
]
audit["pdb_5i9i_darapladib"] = {
    "pdb_id": "5I9I", "ligand_id": "5HV", "resolution_A": 2.70,
    "n_contacts_le_4A": sum(c["dist_A"] <= 4.0 for c in contacts_5i9i),
    "contacts": contacts_5i9i,
}
assert audit["pdb_5i9i_darapladib"]["n_contacts_le_4A"] == 20
print(f"  PDB 5I9I (5HV, 2.70 A): {audit['pdb_5i9i_darapladib']['n_contacts_le_4A']} chain A residues <= 4.0 A")

# ==============================================================================
# 5. BALANCED PHASE III SAFETY TABLE (TRANSCRIBED PUBLISHED CONSTANTS)
# ==============================================================================
audit["phase3_safety_balanced_v2"] = {
    "note": "Transcribed directly from STABILITY (NEJM 2014 Table 3), SOLID-TIMI 52 (JAMA 2014 Table 3), and ClinicalTrials.gov results tables; not re-derived from patient-level data.",
    "randomized_total": 28854,
    "safety_population_total": 28719,
    "darapladib_safety_n": 14364,
    "placebo_safety_n": 14355,
    "endpoints": [
        {"endpoint": "Any Serious Adverse Event (SAE)", "darapladib_n": 6302, "darapladib_pct": 43.87, "placebo_n": 6459, "placebo_pct": 44.99, "stability": "42.6% vs 43.7%", "solid_timi": "45.5% vs 46.6%"},
        {"endpoint": "All-Cause Mortality", "darapladib_n": 958, "darapladib_pct": 6.67, "placebo_n": 980, "placebo_pct": 6.83, "stability": "7.3% vs 7.3%", "solid_timi": "5.8% vs 6.2%"},
        {"endpoint": "Discontinued Study Drug Due to AE", "darapladib_n": 2663, "darapladib_pct": 18.54, "placebo_n": 1844, "placebo_pct": 12.85, "stability": "19.8% vs 13.5%", "solid_timi": "17.0% vs 12.0%"},
        {"endpoint": "Serious Renal Failure (Broad; Table 3)", "darapladib_n": 196, "darapladib_pct": 1.36, "placebo_n": 155, "placebo_pct": 1.08, "stability": "1.5% vs 1.1% (HR 1.35, 95% CI 1.03–1.78)", "solid_timi": "1.2% vs 1.0%"},
        {"endpoint": "Serious Infections & Infestations (SOC)", "darapladib_n": 1136, "darapladib_pct": 7.91, "placebo_n": 1201, "placebo_pct": 8.37, "stability": "Crude RR 0.945 (0.875–1.022)*", "solid_timi": "Requires patient deduplication check"},
        {"endpoint": "Pneumonia (SAE)", "darapladib_n": 269, "darapladib_pct": 1.87, "placebo_n": 273, "placebo_pct": 1.90, "stability": "1.8% vs 2.0%", "solid_timi": "2.0% vs 1.8%"},
        {"endpoint": "Neoplasms / Malignancies (SOC)", "darapladib_n": 727, "darapladib_pct": 5.06, "placebo_n": 741, "placebo_pct": 5.16, "stability": "Similar to placebo", "solid_timi": "Similar to placebo"},
        {"endpoint": "Diarrhea (Non-Serious)", "darapladib_n": 1624, "darapladib_pct": 11.31, "placebo_n": 830, "placebo_pct": 5.78, "stability": "Primary GI tolerability driver", "solid_timi": "Reversible"},
        {"endpoint": "Abnormal Urine / Skin Odor (Non-Serious)", "darapladib_n": 817, "darapladib_pct": 5.69, "placebo_n": 146, "placebo_pct": 1.02, "stability": "Urine 5.7% vs 1.0%; Skin 4.3% vs 0.4%", "solid_timi": "Thiol metabolite odor"},
    ],
}

OUT_JSON.write_text(json.dumps(audit, indent=2), encoding="utf-8")
with open(OUT_MANIFEST, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["phase", "geo_accession", "sample_id", "modality", "disease", "included_v2", "qc_spots_or_cells", "notes"])
    w.writeheader()
    w.writerows(manifest_rows)
print(f"\nALL ASSERTIONS PASSED! Wrote {OUT_JSON} and {OUT_MANIFEST} ({len(manifest_rows)} specimen records).")
