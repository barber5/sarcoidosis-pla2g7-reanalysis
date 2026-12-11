#!/usr/bin/env python3
"""
Export complete machine-readable GRADS BAL DEG tables (12,222 genes),
PLA2G7 covariate sensitivity summaries (including Stage IV vs. Stages II-III
adjusted for Moore et al. 4-gene score + corticosteroid treatment),
donor-level GSE296682 scRNA-seq measurements, and a Seurat/Scanpy-ready
CITE-seq candidate panel CSV.

Usage:
  python scripts/export_grads_deg_tables.py --data-dir data --results-dir results
"""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

parser = argparse.ArgumentParser(description="Export GRADS DEG CSVs and CITE-seq candidate panel.")
parser.add_argument("--data-dir", type=Path, default=Path("data"), help="Root directory of downloaded public datasets")
parser.add_argument("--results-dir", type=Path, default=Path("results"), help="Directory containing v2_verified_audit_results.json and CSV outputs")
args = parser.parse_args()

DATA_DIR = args.data_dir
RES_DIR = args.results_dir
RES_DIR.mkdir(parents=True, exist_ok=True)

AUDIT_JSON = RES_DIR / "v2_verified_audit_results.json"
BAL_PATH = DATA_DIR / "sarcoidosis_blood_bal/zenodo_23485914/GSE109516_BAL_gene.tsv.gz"
SQC_PATH = DATA_DIR / "sarcoidosis_blood_bal/zenodo_23485914/sample_qc.tsv"
SERIES_PATH = DATA_DIR / "sarcoidosis_blood_bal/geo_GSE109516/GSE109516_series_matrix.txt.gz"

with open(AUDIT_JSON) as f:
    audit = json.load(f)

bal = pd.read_csv(BAL_PATH, sep="\t", index_col=0)
sqc = pd.read_csv(SQC_PATH, sep="\t")
bal_qc_ids = set(
    sqc.loc[
        (sqc["matrix_tag"] == "GSE109516_BAL")
        & (sqc["qc_pass"].astype(str).str.upper() == "TRUE"),
        "sample_id",
    ].astype(str)
)
assert len(bal_qc_ids) == 190

gsms, chars = [], {}
with gzip.open(SERIES_PATH, "rt", errors="ignore") as f:
    for ln in f:
        if ln.startswith("!Sample_geo_accession"):
            gsms = [x.strip('"') for x in ln.strip().split("\t")[1:]]
        elif ln.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            key = vals[0].split(":")[0].strip().lower()
            chars[key] = dict(zip(gsms, [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]))

valid = [c for c in bal.columns if c in bal_qc_ids and c in chars["phenotype group"]]
assert len(valid) == 190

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
assert (len(s4), len(rem), len(s23), len(un_scad)) == (29, 34, 69, 120)


def compute_contrast_df(cols_a, cols_b, label_a, label_b):
    Xa, Xb = bal[cols_a].values, bal[cols_b].values
    na, nb = Xa.shape[1], Xb.shape[1]
    ma, mb = Xa.mean(axis=1), Xb.mean(axis=1)
    sp = np.sqrt(((na - 1) * Xa.var(axis=1, ddof=1) + (nb - 1) * Xb.var(axis=1, ddof=1)) / (na + nb - 2))
    J = 1.0 - 3.0 / (4.0 * (na + nb - 2) - 1.0)
    g = J * (ma - mb) / np.where(sp > 0, sp, 1e-9)
    se = np.sqrt((na + nb) / (na * nb) + (g ** 2) / (2.0 * (na + nb)))
    p_asymp = np.array([stats.mannwhitneyu(Xa[i], Xb[i], alternative="two-sided", method="asymptotic").pvalue for i in range(bal.shape[0])])
    q_bh = stats.false_discovery_control(p_asymp, method="bh")
    df = pd.DataFrame({
        "gene": bal.index.astype(str),
        "hedges_g": np.round(g, 4),
        "ci95_low_approx": np.round(g - 1.96 * se, 4),
        "ci95_high_approx": np.round(g + 1.96 * se, 4),
        f"mean_{label_a}": np.round(ma, 4),
        f"mean_{label_b}": np.round(mb, 4),
        "diff_mean": np.round(ma - mb, 4),
        "mw_p_asymptotic": [float(f"{x:.4e}") for x in p_asymp],
        "bh_q": np.round(q_bh, 6),
    })
    df = df.sort_values("hedges_g", ascending=False).reset_index(drop=True)
    df.insert(1, "rank_signed_g", np.arange(1, len(df) + 1))
    return df


X_un = bal[un_scad].values
r_sc = np.array([stats.spearmanr(X_un[i], un_sv).statistic for i in range(bal.shape[0])])
p_sc = np.array([stats.spearmanr(X_un[i], un_sv).pvalue for i in range(bal.shape[0])])
q_sc = stats.false_discovery_control(np.nan_to_num(p_sc, nan=1.0), method="bh")
scad_df = pd.DataFrame({
    "gene": bal.index.astype(str),
    "untreated_scadding_rho": np.round(r_sc, 4),
    "untreated_scadding_p": [float(f"{x:.4e}") for x in p_sc],
    "untreated_scadding_bh_q": np.round(q_sc, 6),
})

df_s4_rem = compute_contrast_df(s4, rem, "stage4", "remitting").merge(scad_df, on="gene", how="left")
df_s4_rem.to_csv(RES_DIR / "grads_qc_bal_stage4_vs_remitting_12222.csv", index=False)

df_s4_s23 = compute_contrast_df(s4, s23, "stage4", "stage2_3")
df_s4_s23_un = compute_contrast_df(s4_un, s23_un, "stage4_un", "stage2_3_un")[["gene", "hedges_g"]].rename(columns={"hedges_g": "untreated_iv_vs_ii_iii_g"})
df_s4_s23_tr = compute_contrast_df(s4_tr, s23_tr, "stage4_tr", "stage2_3_tr")[["gene", "hedges_g"]].rename(columns={"hedges_g": "treated_iv_vs_ii_iii_g"})
df_s4_s23 = df_s4_s23.merge(df_s4_s23_un, on="gene", how="left").merge(df_s4_s23_tr, on="gene", how="left")
df_s4_s23.to_csv(RES_DIR / "grads_qc_bal_stage4_vs_stage23_12222.csv", index=False)


def z_pop(v):
    return (v - v.mean()) / v.std(ddof=0)


def fit_ols_hc3(X, y):
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    e = y - X @ beta
    dof = len(y) - X.shape[1]
    s2 = float((e @ e) / dof)
    se_ols = np.sqrt(np.diag(s2 * XtX_inv))
    p_ols = float(2.0 * stats.t.sf(abs(beta[1] / se_ols[1]), dof))
    h = np.sum((X @ XtX_inv) * X, axis=1)
    V_hc3 = XtX_inv @ (X.T @ np.diag((e / (1.0 - h)) ** 2) @ X) @ XtX_inv
    se_hc3 = np.sqrt(np.diag(V_hc3))
    tcrit = stats.t.ppf(0.975, dof)
    p_hc3 = float(2.0 * stats.t.sf(abs(beta[1] / se_hc3[1]), dof))
    return {
        "beta_group_sd": round(float(beta[1]), 4),
        "se_ols": round(float(se_ols[1]), 4),
        "p_ols": float(f"{p_ols:.3e}"),
        "se_hc3": round(float(se_hc3[1]), 4),
        "ci95_hc3_low": round(float(beta[1] - tcrit * se_hc3[1]), 4),
        "ci95_hc3_high": round(float(beta[1] + tcrit * se_hc3[1]), 4),
        "p_hc3": float(f"{p_hc3:.3e}"),
    }


cov_rows = []
for cname, ca, cb, include_tr in [
    ("Stage IV vs. Remitting (n=63)", s4, rem, False),
    ("Stage IV vs. Stages II-III (n=98)", s4, s23, True),
]:
    cols = ca + cb
    sub = bal[cols]
    y = z_pop(sub.loc["PLA2G7"].values.astype(float))
    g_ind = np.array([1.0] * len(ca) + [0.0] * len(cb))
    moore = np.mean([z_pop(sub.loc[g].values.astype(float)) for g in ["SPP1", "MMP9", "CHI3L1", "MARCKS"]], axis=0)
    broad = np.mean([z_pop(sub.loc[g].values.astype(float)) for g in ["CD68", "CD14", "CSF1R", "TYROBP", "FCER1G", "AIF1", "LYZ", "MS4A6A"]], axis=0)
    r_moore = float(stats.pearsonr(y, moore).statistic)
    r_broad = float(stats.pearsonr(y, broad).statistic)
    for mlabel, Xm in [
        ("Unadjusted", np.column_stack([np.ones(len(y)), g_ind])),
        ("Adjusted: Moore 4-gene score (SPP1/MMP9/CHI3L1/MARCKS)", np.column_stack([np.ones(len(y)), g_ind, moore])),
        ("Adjusted: Broad myeloid 8-gene score", np.column_stack([np.ones(len(y)), g_ind, broad])),
    ]:
        st = fit_ols_hc3(Xm, y)
        cov_rows.append({"comparison": cname, "n_total": len(cols), "model": mlabel, "r_pla2g7_moore4": round(r_moore, 4), "r_pla2g7_broad8": round(r_broad, 4), **st})
    if include_tr:
        tr_ind = np.array([0.0 if "untreated" in chars["phenotype group"][c].lower() else 1.0 for c in cols])
        st = fit_ols_hc3(np.column_stack([np.ones(len(y)), g_ind, moore, tr_ind]), y)
        cov_rows.append({"comparison": cname, "n_total": len(cols), "model": "Adjusted: Moore 4-gene score + Corticosteroid treatment", "r_pla2g7_moore4": round(r_moore, 4), "r_pla2g7_broad8": round(r_broad, 4), **st})

pd.DataFrame(cov_rows).to_csv(RES_DIR / "grads_pla2g7_covariate_models.csv", index=False)
pd.DataFrame(audit["gse296682_pub24_v2"]["within_donor_pla2g7"]["per_donor"]).to_csv(RES_DIR / "gse296682_within_donor_pla2g7.csv", index=False)
print("Successfully exported GRADS DEG, covariate, and within-donor CSV tables.")
