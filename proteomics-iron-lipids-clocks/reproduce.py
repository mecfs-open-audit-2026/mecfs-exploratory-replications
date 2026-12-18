#!/usr/bin/env python3
"""
Standalone reproduction:
Activity-Orthogonal Vascular/Neutrophil Proteomics (MMP9, ANGPT2 vs. Disuse-Attenuated
COMP, CKM, MYL3, RTN4R/LEP/MXRA8/CD248), Female Hepcidin (HAMP) & Ferritin Coupling,
Choline / PC(P-16:0/18:2) / Resting C6-DC:C11, and HC-Trained Organ Proteomic Clocks.

Computes all statistics directly from raw cohort matrices with graceful skipping of
any cohort directory not provided. Zero redistributed controlled-access data, zero
hardcoded local paths, zero participant IDs.

Data sources (obtained directly by authorized researchers):
  - mapMECFS (NIH/NINDS U24NS105535, RTI International; https://www.mapmecfs.org/):
      * Cornell SomaScan 7k, Metabolon HD4, Demographics, Wrist Actigraphy
      * Columbia / Che-Lipkin SomaScan 7k, Lipids, Amines, Primary Metabolites, Phenotype
      * NIH PI-ME/CFS SomaScan 1.3k, Demographics, Clinical Master Labs (Ferritin, Hb, TSAT)
      * Germain 2020 & Germain 2018 Metabolon HD4
  - BioMapAI / Bateman Horne Center (Xiong et al., Nat Med 2025):
      * Utah Metabolon HD4 (QC-norm Data Common wImp_Jan_06_2022.csv), Metadata_061523.csv, score.csv
  - Metabolomics Workbench: ST002000-ST002003 (Lipkin/Che), ST000450 (Naviaux)
  - Public supplements & Zenodo:
      * Bergen Hoel et al. 2026 SomaScan 7k (hoel_mmc2.xlsx)
      * Bergen Hoel et al. 2021 Metabolon HD4 & CLP (jciinsight-6-149217-s262.xlsx, s263.xlsx)
      * UK Olink Explore 3072 Pure Long COVID (Liew et al., Nat Immunol 2025; Zenodo 14772494)
      * Appelman et al., Nat Commun 2024 skeletal muscle metabolomics (appelman2024_MOESM4.xlsx)
      * Public tissue atlases for organ clocks: GTEx v8 (GTEx_v8_gene_median_tpm.gct.gz) &
        Human Protein Atlas (rna_tissue_consensus.tsv.zip)

Usage:
  python reproduce.py \\
      --mapmecfs-dir /path/to/mapmecfs \\
      --bergen-dir /path/to/bergen \\
      --uk-olink-dir /path/to/zenodo_14772494 \\
      --metabolomics-dir /path/to/biomapai_and_mw \\
      --atlas-dir /path/to/gtex_and_hpa
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import ElasticNetCV, Ridge
from sklearn.model_selection import KFold, StratifiedKFold
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

SEED = 20261284
CORNELL_AGE_BIN_MIDPOINTS = {1.0: 26.5, 2.0: 40.5, 3.0: 50.5, 4.0: 63.0}

# Fixed weights for the 4-protein activity/unloading composite (RTN4R, LEP, MXRA8, CD248)
UNLOADING_AXIS_WEIGHTS = {
    "RTN4R": (3.037761, 2.436309),   # (SomaScan log2 weight, Olink NPX weight)
    "LEP":   (0.767446, 0.668184),
    "MXRA8": (-3.238546, -2.402447),
    "CD248": (-3.238546, -2.224741),
}

# Verified non-cross-reactive SomaScan SeqIds for primary proteomics & 24-protein female iron/repro panel
PROTEIN_SEQIDS = {
    "MMP9": "2579-17",
    "ANGPT2": "2602-2",
    "COMP": "8043-153",
    "CKM": "2670-67",
    "MYL3": "18376-19",
    "MYBPC1": "7648-9",
    "PLAUR": "2652-15",
    "RTN4R": "5105-2",
    "LEP": "8484-24",
    "MXRA8": "10521-10",
    "CD248": "15491-20",
    "ANTXR2": "15559-5",
    "HAMP": "3504-58",
    "FTL": "15324-58",
    "FTH1": "5934-1",
    "LCN2": "2836-68",
    "TFRC": "8795-48",
    "PF4": "2697-7",
    "PPBP": "4544-4",
    "CST3": "2609-59",
}

# 24-protein female reproductive/iron panel (for within-panel BH-FDR on female HAMP)
FEMALE_IRON_PANEL_GENES = [
    "ADIPOQ", "AGT", "AMH", "BCHE", "ESR1", "FSHB", "FTH1", "FTL",
    "GDF15", "HAMP", "IGFBP2", "INHA", "INHBA", "INHBB", "LEP", "LHB",
    "PGR", "PRL", "PZP", "SERPINA6", "SERPINA7", "SHBG", "TF", "TFRC",
]

QUARANTINE_SEQIDS = {
    "2768-56", "8376-25", "2953-31", "3032-11", "3521-16", "4914-10",
    "14056-4", "8036-75", "15693-9", "22985-160", "4383-97", "16746-12",
    "3484-60", "4162-54", "8239-223",
}

SSRI_GI_ABX_KWS = [
    "fluoxetine", "norfluoxetine", "sertraline", "citalopram", "escitalopram",
    "paroxetine", "venlafaxine", "duloxetine", "trazodone", "trazadone",
    "mirtazapine", "amitriptyline", "bupropion", "omeprazole", "pantoprazole",
    "esomeprazole", "lansoprazole", "ranitidine", "famotidine", "metformin",
    "amoxicillin", "azithromycin", "ciprofloxacin", "doxycycline",
]


# ---------------------------------------------------------------------------
# Generic file discovery & statistical utilities
# ---------------------------------------------------------------------------

def find_file(roots: list[Path], filename: str, path_hint: str | None = None) -> Path | None:
    matches: list[Path] = []
    for root in roots:
        if not root or not root.exists():
            continue
        if root.is_file():
            if root.name == filename:
                matches.append(root)
            continue
        for dirpath, _, filenames in os.walk(root):
            if filename in filenames:
                matches.append(Path(dirpath) / filename)
    if not matches:
        return None
    if path_hint:
        hinted = [p for p in matches if path_hint.lower() in str(p).lower()]
        if hinted:
            return sorted(hinted, key=lambda p: len(str(p)))[0]
    return sorted(matches, key=lambda p: len(str(p)))[0]


def norm_seqid(s: str) -> str | None:
    m = re.search(r"(\d{3,6})[._-](\d{1,4})", str(s))
    return f"{m.group(1)}-{m.group(2)}" if m else None


def parse_midpoint(val) -> float:
    if pd.isna(val):
        return np.nan
    s = str(val).strip()
    try:
        return float(s)
    except ValueError:
        pass
    nums = re.findall(r"\d+\.?\d*", s)
    if len(nums) >= 2:
        return 0.5 * (float(nums[0]) + float(nums[1]))
    if len(nums) == 1:
        v = float(nums[0])
        if "<" in s:
            return v - 2.0
        if ">" in s or "+" in s:
            return v + 3.0
        return v
    return np.nan


def zscore(values) -> np.ndarray:
    a = np.asarray(values, dtype=float)
    out = np.full_like(a, np.nan)
    ok = np.isfinite(a)
    if ok.sum() < 4:
        return out
    sd = float(np.std(a[ok], ddof=1))
    if sd < 1e-12:
        return out
    out[ok] = (a[ok] - float(np.mean(a[ok]))) / sd
    return out


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() > 0:
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def ols_fit(y, x, cov_df: pd.DataFrame | None = None, scale_y: bool = True, binary_x: bool = True) -> dict:
    ya = np.asarray(y, dtype=float)
    xa = np.asarray(x, dtype=float)
    ok = np.isfinite(ya) & np.isfinite(xa)
    cov_arrs = []
    if cov_df is not None and cov_df.shape[1] > 0:
        for col in cov_df.columns:
            v = pd.to_numeric(cov_df[col], errors="coerce").to_numpy(dtype=float)
            ok &= np.isfinite(v)
            cov_arrs.append(v)

    yc, xc = ya[ok], xa[ok]
    n = len(yc)
    n1 = int(np.sum(xc == 1)) if binary_x else n
    n0 = int(np.sum(xc == 0)) if binary_x else 0
    empty = dict(n=n, n_me=n1, n_hc=n0, beta=np.nan, se=np.nan, t=np.nan, p=np.nan)
    if n < 8 or np.std(yc, ddof=1) < 1e-12 or np.std(xc, ddof=1) < 1e-12:
        return empty
    if binary_x and (n1 < 3 or n0 < 3):
        return empty

    yy = (yc - np.mean(yc)) / np.std(yc, ddof=1) if scale_y else yc.copy()
    xx = xc if binary_x else (xc - np.mean(xc)) / np.std(xc, ddof=1)
    z_cols = [np.ones(n)]
    for v in cov_arrs:
        vc = v[ok]
        if np.std(vc, ddof=1) > 1e-10:
            z_cols.append((vc - np.mean(vc)) / np.std(vc, ddof=1))
    Z = np.column_stack(z_cols)
    X = np.column_stack([xx, Z])
    df = n - X.shape[1]
    if df < 2:
        return empty
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ (X.T @ yy)
    r = yy - X @ b
    s2 = float((r @ r) / df)
    se = math.sqrt(max(s2 * float(XtX_inv[0, 0]), 1e-24))
    tval = float(b[0] / se)
    pval = float(2.0 * stats.t.sf(abs(tval), df=df))
    return dict(n=n, n_me=n1, n_hc=n0, beta=float(b[0]), se=se, t=tval, p=pval)


def meta_fe_re(results: list[dict], names: list[str]) -> dict:
    ok = [i for i, r in enumerate(results) if np.isfinite(r["beta"]) and np.isfinite(r["se"]) and r["se"] > 0]
    if not ok:
        return dict(k=0, n_me=0, n_hc=0, signs="", fe_b=np.nan, fe_se=np.nan, fe_p=np.nan,
                    re_b=np.nan, re_p=np.nan, i2=np.nan, loco_max_p=np.nan)
    b = np.array([results[i]["beta"] for i in ok], dtype=float)
    s = np.array([results[i]["se"] for i in ok], dtype=float)
    n_me = sum(int(results[i].get("n_me", 0)) for i in ok)
    n_hc = sum(int(results[i].get("n_hc", 0)) for i in ok)
    w = 1.0 / (s ** 2)
    fe_b = float(np.sum(w * b) / np.sum(w))
    fe_se = float(math.sqrt(1.0 / np.sum(w)))
    fe_p = float(2.0 * stats.norm.sf(abs(fe_b / fe_se)))
    signs = "".join("+" if v > 0 else "-" for v in b)
    if len(b) == 1:
        return dict(k=1, n_me=n_me, n_hc=n_hc, signs=signs, fe_b=fe_b, fe_se=fe_se, fe_p=fe_p,
                    re_b=fe_b, re_p=fe_p, i2=0.0, loco_max_p=fe_p)
    Q = float(np.sum(w * (b - fe_b) ** 2))
    df_q = len(b) - 1
    i2 = max(0.0, 100.0 * (Q - df_q) / Q) if Q > 0 else 0.0
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df_q) / C) if C > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    re_b = float(np.sum(w_re * b) / np.sum(w_re))
    re_se = float(math.sqrt(1.0 / np.sum(w_re)))
    re_p = float(2.0 * stats.norm.sf(abs(re_b / re_se)))
    loco_ps = []
    for i in range(len(b)):
        wi, bi = np.delete(w, i), np.delete(b, i)
        loco_ps.append(float(2.0 * stats.norm.sf(abs((np.sum(wi * bi) / np.sum(wi)) / math.sqrt(1.0 / np.sum(wi))))))
    return dict(k=len(b), n_me=n_me, n_hc=n_hc, signs=signs, fe_b=fe_b, fe_se=fe_se, fe_p=fe_p,
                re_b=re_b, re_p=re_p, i2=i2, loco_max_p=max(loco_ps))


def make_cov_df(meta: pd.DataFrame, cols: list[str], ord_cols: list[str] | None = None) -> pd.DataFrame:
    parts = []
    oset = set(ord_cols or [])
    n_tot = len(meta)
    for c in cols:
        if c not in meta.columns:
            continue
        if c in oset:
            s = meta[c]
            if s.notna().sum() < max(8, int(0.5 * n_tot)) or s.nunique(dropna=True) < 2:
                continue
            parts.append(pd.get_dummies(s, prefix=c, drop_first=True, dtype=float))
        else:
            s = pd.to_numeric(meta[c], errors="coerce")
            if s.notna().sum() < max(8, int(0.5 * n_tot)) or float(s.std(ddof=1)) < 1e-10:
                continue
            parts.append(s.to_frame(c))
    return pd.concat(parts, axis=1) if parts else pd.DataFrame(index=meta.index)


def match_col(df: pd.DataFrame, aliases: list[str]) -> str | None:
    low = {str(c).strip().lower(): c for c in df.columns}
    for a in aliases:
        if a.lower() in low:
            return low[a.lower()]
    return None


def log2_medcenter(raw_df: pd.DataFrame) -> pd.DataFrame:
    arr = raw_df.apply(pd.to_numeric, errors="coerce")
    vals = arr.to_numpy(dtype=float).ravel()
    vals = vals[np.isfinite(vals)]
    already_log = bool(len(vals) > 0 and (vals < 0).mean() > 0.05 and abs(np.median(vals)) < 25.0)
    lv = arr.copy() if already_log else np.log2(arr.where(arr > 0, np.nan))
    return lv.sub(lv.median(axis=1), axis=0)


def detect_xeno(raw_df: pd.DataFrame, kws: list[str], bg: bool = False) -> pd.Series:
    cols = [c for c in raw_df.columns if any(k in str(c).lower() for k in kws)]
    flag = pd.Series(0, index=raw_df.index, dtype=int)
    for col in cols:
        s = pd.to_numeric(raw_df[col], errors="coerce")
        sf = s.dropna()
        if not len(sf):
            continue
        mn = float(sf.min())
        if s.isna().sum() >= 0.25 * len(s):
            det = s.notna() & (s > 0)
        elif (sf == mn).sum() >= 5:
            det = s > mn
        elif bg:
            med = float(sf.median())
            det = (s >= 10.0 * med) if med > 1e-9 else (s > 0)
        else:
            med = float(sf.median())
            det = (s >= 10.0 * med) if med > 1e-9 else (s > 0)
        flag = np.maximum(flag, det.astype(int))
    return flag


# ---------------------------------------------------------------------------
# Raw proteomics loaders (4 Classic ME SomaScan + Separated UK Olink 3072)
# ---------------------------------------------------------------------------

def load_proteomics(roots: list[Path]) -> tuple[dict, dict, dict]:
    """Load 4 raw Classic ME SomaScan cohorts, seqid->gene map, and UK Olink 3072 Pure LC."""
    soma: dict = {}
    seq_to_gene: dict[str, str] = {}

    # 1. Bergen Hoel 2026 SomaScan 7k
    b_fp = find_file(roots, "hoel_mmc2.xlsx")
    if b_fp:
        xl = pd.ExcelFile(b_fp)
        b_ann = xl.parse("3_Aptamer_annotations")
        for _, r in b_ann.iterrows():
            sid = norm_seqid(r.get("AptName", ""))
            g = str(r.get("EntrezGeneSymbol", "")).split("|")[0].strip().upper()
            if sid and g and g != "NAN":
                seq_to_gene[sid] = g
        b_raw = xl.parse("2_log2Matrix")
        b_raw.index = range(len(b_raw))
        seq_cols = [c for c in b_raw.columns if norm_seqid(c)]
        b_expr = b_raw[seq_cols].apply(pd.to_numeric, errors="coerce")
        b_expr.columns = [norm_seqid(c) for c in seq_cols]
        b_expr = b_expr.loc[:, ~b_expr.columns.duplicated()]
        bm = pd.DataFrame(index=b_raw.index)
        bm["is_case"] = (b_raw["Group"] == "ME").astype(int)
        bm["sex_F"] = pd.to_numeric(b_raw["Sex"], errors="coerce")
        bm["age"] = b_raw["Age"].map(parse_midpoint)
        bm["bmi"] = b_raw["BMI"].map(parse_midpoint)
        bm["daily_steps"] = pd.to_numeric(b_raw["Daily_Step_Count"], errors="coerce")
        bm["global_med"] = b_expr.median(axis=1)
        soma["Bergen"] = dict(expr=b_expr, meta=bm, exact_age=True)

    # 2. Cornell SomaScan 7k + Wrist Actigraphy
    c_assay_fp = find_file(roots, "somalogic_fully_normalized_assay_data_export_for_rti.tsv")
    c_pheno_fp = find_file(roots, "somalogic_fully_normalized_phenotype_export_for_rti.tsv")
    c_demo_fp = find_file(roots, "demographic_detail_export_for_rti_2024_04_12.tsv.txt")
    c_act_fp = find_file(roots, "mecfsphysicalactivitycounts_prepost.tsv")
    if c_assay_fp and c_pheno_fp and c_demo_fp:
        c_raw = pd.read_csv(c_assay_fp, sep="\t")
        c_raw["sid"] = c_raw["Molecule"].map(norm_seqid)
        c_raw = c_raw.dropna(subset=["sid"]).drop_duplicates("sid").set_index("sid")
        c_ph = pd.read_csv(c_pheno_fp, sep="\t")
        c_demo = pd.read_csv(c_demo_fp, sep="\t").drop_duplicates("ParticipantID").set_index("ParticipantID")
        d1 = c_ph[c_ph["timepoint"] == "D1-PRE"].copy()
        d1 = d1[d1["ParticipantID"].isin(c_raw.columns) & d1["cor_id"].isin(c_demo.index)].drop_duplicates("cor_id")
        c_expr = c_raw[d1["ParticipantID"].tolist()].T.apply(pd.to_numeric, errors="coerce")
        c_expr.index = d1["cor_id"].values
        if np.nanmedian(c_expr.to_numpy()) > 50:
            c_expr = np.log2(c_expr.clip(lower=1e-6))

        cm = pd.DataFrame(index=c_expr.index)
        cm["is_case"] = c_demo.loc[c_expr.index, "Phenotype"].astype(str).str.contains("ME", case=False).astype(int)
        cm["sex_F"] = c_demo.loc[c_expr.index, "sex"].astype(str).str.upper().str.startswith("F").astype(float)
        cm["age_ord"] = pd.to_numeric(c_demo.loc[c_expr.index, "age_binned"], errors="coerce")
        cm["age"] = cm["age_ord"].map(CORNELL_AGE_BIN_MIDPOINTS)
        cm["bmi"] = pd.to_numeric(c_demo.loc[c_expr.index, "bmi_binned"], errors="coerce")
        st = pd.to_numeric(c_demo.loc[c_expr.index, "site"], errors="coerce")
        cm["site2"] = (st == 2).astype(float)
        cm["site3"] = (st == 3).astype(float)
        cm["global_med"] = c_expr.median(axis=1)

        if c_act_fp:
            act = pd.read_csv(c_act_fp, sep="\t")
            act["active_min"] = act["Light_Mod"] + act["MVPA"]
            daily = act.groupby(["Subject", "Day"]).agg(n_h=("active_min", "count"), am=("active_min", "sum")).reset_index()
            daily = daily[daily["n_h"] >= 18].copy()
            daily["am24"] = daily["am"] * (24.0 / daily["n_h"])
            pre = daily[daily["Day"].between(-7, -1)].groupby("Subject")["am24"].agg(["count", "mean"])
            post = daily[daily["Day"].between(1, 6)].groupby("Subject")["am24"].agg(["count", "mean"])
            valid_act = pre[pre["count"] >= 3].index.intersection(post[post["count"] >= 3].index)
            cm["pre_active"] = pre.loc[valid_act, "mean"].reindex(cm.index)

        soma["Cornell"] = dict(expr=c_expr, meta=cm, exact_age=False)

    # 3. Columbia SomaScan 7k
    col_prot_fp = find_file(roots, "mecfs_protein.txt")
    col_ph_fp = find_file(roots, "mecfs_phenotype.txt")
    if col_prot_fp and col_ph_fp:
        col_raw = pd.read_csv(col_prot_fp, sep="\t")
        col_raw["sid"] = col_raw["Molecule"].map(norm_seqid)
        col_raw = col_raw.dropna(subset=["sid"]).drop_duplicates("sid").set_index("sid")
        # Restore Excel-truncated trailing-zero SeqIds present in Columbia deposit
        col_raw.index = [{"10521-1": "10521-10", "15491-2": "15491-20", "5843-6": "5843-60"}.get(s, s) for s in col_raw.index]
        col_raw = col_raw[~col_raw.index.duplicated()]
        col_ph = pd.read_csv(col_ph_fp, sep="\t")
        t0 = col_ph[col_ph["timepoint"] == "T0"].copy()
        t0 = t0[t0["ParticipantID"].isin(col_raw.columns)].drop_duplicates("SubjectID")
        col_expr = col_raw[t0["ParticipantID"].tolist()].T.apply(pd.to_numeric, errors="coerce")
        col_expr.index = t0["SubjectID"].values
        if np.nanmedian(col_expr.to_numpy()) > 50:
            col_expr = np.log2(col_expr.clip(lower=1e-6))
        t0_i = t0.set_index("SubjectID").loc[col_expr.index]
        cm = pd.DataFrame(index=col_expr.index)
        cm["is_case"] = pd.to_numeric(t0_i["mecfs_status"], errors="coerce").astype(int)
        cm["sex_F"] = (pd.to_numeric(t0_i["sex"], errors="coerce") == 2).astype(float)
        cm["age"] = pd.to_numeric(t0_i["age"], errors="coerce")
        cm["bmi"] = pd.to_numeric(t0_i["bmi"], errors="coerce")
        cm["global_med"] = col_expr.median(axis=1)
        soma["Columbia"] = dict(expr=col_expr, meta=cm, exact_age=True)

    # 4. NIH PI-ME/CFS SomaScan 1.3k (+ Clinical Master Labs)
    n_sp_fp = find_file(roots, "datafile-somalogic-plasma-dataset.tsv")
    n_demo_fp = find_file(roots, "datafile-demographics-dataset.csv")
    n_labs_fp = find_file(roots, "datafile-clinical-master-labs-dataset.csv")
    if n_sp_fp and n_demo_fp:
        n_raw = pd.read_csv(n_sp_fp, sep="\t")
        n_raw["sid"] = n_raw["Molecule"].map(norm_seqid)
        if "Gene" in n_raw.columns:
            for _, r in n_raw[["sid", "Gene"]].dropna().iterrows():
                g = str(r["Gene"]).split()[0].split("|")[0].strip().upper()
                if r["sid"] not in seq_to_gene and g and g != "NAN":
                    seq_to_gene[r["sid"]] = g
        n_raw = n_raw.dropna(subset=["sid"]).drop_duplicates("sid").set_index("sid")
        n_demo = pd.read_csv(n_demo_fp)
        strip_suf = lambda s: re.sub(r"-\d+-\d+$", "", str(s).strip().lower())
        n_demo["subj_key"] = n_demo["ParticipantID"].map(strip_suf)
        n_demo = n_demo.drop_duplicates("subj_key").set_index("subj_key")

        col_to_key = {c: strip_suf(c) for c in n_raw.columns if strip_suf(c) in n_demo.index}
        n_expr = n_raw[list(col_to_key.keys())].T.apply(pd.to_numeric, errors="coerce")
        n_expr.index = [col_to_key[c] for c in n_expr.index]
        n_expr = n_expr[~n_expr.index.duplicated()]
        if np.nanmedian(n_expr.to_numpy()) > 50:
            n_expr = np.log2(n_expr.clip(lower=1e-6))

        nm = pd.DataFrame(index=n_expr.index)
        nm["is_case"] = (pd.to_numeric(n_demo.loc[n_expr.index, "Group"], errors="coerce") == 1).astype(int)
        nm["sex_F"] = pd.to_numeric(n_demo.loc[n_expr.index, "Birth Sex"], errors="coerce")
        nm["age"] = pd.to_numeric(n_demo.loc[n_expr.index, "Age at Evaluation"], errors="coerce")
        nm["bmi"] = pd.to_numeric(n_demo.loc[n_expr.index, "BMI"], errors="coerce")
        nm["global_med"] = n_expr.median(axis=1)

        if n_labs_fp:
            nl = pd.read_csv(n_labs_fp, encoding="latin1")
            nl["subj_key"] = nl["ParticipantID"].map(strip_suf)
            nl = nl.drop_duplicates("subj_key").set_index("subj_key")
            for c in nl.columns:
                cl = c.lower()
                if "ferritin" in cl:
                    nm["clinical_ferritin"] = pd.to_numeric(nl[c], errors="coerce").reindex(nm.index)
                elif "hgb" in cl:
                    nm["clinical_hb"] = pd.to_numeric(nl[c], errors="coerce").reindex(nm.index)
                elif "saturation" in cl:
                    nm["clinical_tsat"] = pd.to_numeric(nl[c], errors="coerce").reindex(nm.index)

        soma["NIH"] = dict(expr=n_expr, meta=nm, exact_age=True)

    # Attach PF4, PPBP, CST3, Plt_Proxy, and unloading composite per SomaScan cohort
    for cname, obj in soma.items():
        ex, m = obj["expr"], obj["meta"]
        for g in ["PF4", "PPBP", "CST3"]:
            sid = PROTEIN_SEQIDS[g]
            if sid in ex.columns:
                m[g] = ex[sid].to_numpy(dtype=float)
        if "PF4" in m.columns and "PPBP" in m.columns:
            m["plt_proxy"] = zscore(0.5 * (zscore(m["PF4"]) + zscore(m["PPBP"])))
        if all(PROTEIN_SEQIDS[g] in ex.columns for g in UNLOADING_AXIS_WEIGHTS):
            ex["UNLOADING_4PROT"] = sum(
                UNLOADING_AXIS_WEIGHTS[g][0] * ex[PROTEIN_SEQIDS[g]] for g in UNLOADING_AXIS_WEIGHTS
            )

    # 5. Separated UK Olink Explore 3072 Pure Long COVID (Zenodo 14772494; NEVER pooled into Classic ME)
    uk: dict = {}
    uk_meta_fp = find_file(roots, "meta_UKsamples.csv")
    uk_p1_fp = find_file(roots, "plate1_olink.csv")
    if uk_meta_fp and uk_p1_fp:
        norm_uk_id = lambda s: re.sub(r"^([A-Za-z]+)0*(\d+)$", r"\1\2", str(s).strip().upper())
        uk_dir = uk_p1_fp.parent
        uk_m_raw = pd.read_csv(uk_meta_fp)
        uk_m_raw["SampleID"] = uk_m_raw["SampleID"].map(norm_uk_id)
        plates = []
        for idx, fn in enumerate(["plate1_olink.csv", "plate2_olink.csv", "plate3_olink.csv"], start=1):
            fp = uk_dir / fn
            if not fp.exists():
                continue
            with open(fp) as fh:
                hdr = fh.readline()
            sep = ";" if hdr.count(";") > 3 else ","
            dfp = pd.read_csv(fp, sep=sep, usecols=["SampleID", "Sample_Type", "Assay", "NPX"])
            dfp = dfp[dfp["Sample_Type"] == "SAMPLE"].copy()
            dfp["plate"] = idx
            plates.append(dfp)
        if plates:
            uk_long = pd.concat(plates, ignore_index=True)
            uk_long["SampleID"] = uk_long["SampleID"].map(norm_uk_id)
            uk_long = uk_long[uk_long["SampleID"].isin(set(uk_m_raw["SampleID"]))].copy()
            uk_long["NPX"] = pd.to_numeric(uk_long["NPX"].astype(str).str.replace(",", ".", regex=False), errors="coerce")
            uk_wide = uk_long.pivot_table(index="SampleID", columns="Assay", values="NPX", aggfunc="mean")
            uk_m = uk_m_raw.drop_duplicates("SampleID").set_index("SampleID").reindex(uk_wide.index)
            um = pd.DataFrame(index=uk_wide.index)
            um["is_case"] = uk_wide.index.str.upper().str.startswith("CA").astype(int)
            um["age"] = pd.to_numeric(uk_m["Age"], errors="coerce")
            um["sex_F"] = uk_m["Sex"].astype(str).str.strip().str.lower().str.startswith("f").astype(float)
            um["bmi"] = pd.to_numeric(uk_m["BMI"], errors="coerce")
            pl = uk_long.groupby("SampleID")["plate"].first().reindex(uk_wide.index)
            um["plate2"] = (pl == 2).astype(float)
            um["plate3"] = (pl == 3).astype(float)
            um["global_med"] = uk_wide.median(axis=1)
            for g in ["PF4", "PPBP", "CST3"]:
                if g in uk_wide.columns:
                    um[g] = uk_wide[g].to_numpy(dtype=float)
            if all(g in uk_wide.columns for g in UNLOADING_AXIS_WEIGHTS):
                uk_wide["UNLOADING_4PROT"] = sum(
                    UNLOADING_AXIS_WEIGHTS[g][1] * uk_wide[g] for g in UNLOADING_AXIS_WEIGHTS
                )
            uk = dict(expr=uk_wide, meta=um)

    return soma, seq_to_gene, uk


# ---------------------------------------------------------------------------
# Section 1: MMP9 & ANGPT2 vs Activity/Unloading-Attenuated Proteins
# ---------------------------------------------------------------------------

def run_proteomics_orthogonality(soma: dict, uk: dict) -> None:
    print("=" * 88)
    print("SECTION 1: ACTIVITY-ORTHOGONAL MMP9 & ANGPT2 vs. DISUSE/UNLOADING-ATTENUATED PROTEINS")
    print("=" * 88)
    if not soma:
        print("  [Skipped] No SomaScan proteomics cohorts found in --mapmecfs-dir / --bergen-dir.")
        return

    c_order = [c for c in ["Bergen", "Cornell", "Columbia", "NIH"] if c in soma]
    targets = [
        ("MMP9", "2579-17", "MMP9", "Activity-orthogonal survivor"),
        ("ANGPT2", "2602-2", "ANGPT2", "Activity-orthogonal (Pure LC)"),
        ("COMP", "8043-153", "COMP", "Activity/unloading-attenuated"),
        ("CKM", "2670-67", "CKM", "Activity/unloading-attenuated"),
        ("MYL3", "18376-19", "MYL3", "Activity/unloading-attenuated"),
        ("UNLOADING_4PROT", "UNLOADING_4PROT", "UNLOADING_4PROT", "RTN4R/LEP/MXRA8/CD248 axis"),
        ("RTN4R", "5105-2", "RTN4R", "Component of 4-protein axis"),
        ("LEP", "8484-24", "LEP", "Component of 4-protein axis"),
        ("MXRA8", "10521-10", "MXRA8", "Component of 4-protein axis"),
        ("CD248", "15491-20", "CD248", "Component of 4-protein axis"),
    ]

    # Pooled 3-cohort residual correlation against the 4-protein unloading axis (Bergen+Cornell+Columbia)
    resid_frames = []
    for cn in [c for c in ["Bergen", "Cornell", "Columbia"] if c in soma]:
        ex, m = soma[cn]["expr"], soma[cn]["meta"]
        covs = [c for c in ["age", "sex_F", "bmi", "site2", "site3", "PF4", "PPBP", "CST3"] if c in m.columns]
        d = m[covs].dropna()
        X = np.column_stack([np.ones(len(d)), d.to_numpy(dtype=float)])
        rf = pd.DataFrame(index=d.index)
        for lbl, sid, _, _ in targets:
            if sid in ex.columns:
                y = ex.loc[d.index, sid].to_numpy(dtype=float)
                res = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
                rf[lbl] = zscore(res)
        resid_frames.append(rf)
    pooled_r = pd.concat(resid_frames, axis=0).corr() if resid_frames else pd.DataFrame()

    print("\n  [4-Cohort Classic ME SomaScan M4_Full + Separated UK Olink 3072 Pure LC + Activity Orthogonality]")
    for lbl, sid, olink_col, role in targets:
        res_list, used = [], []
        for cn in c_order:
            ex, m = soma[cn]["expr"], soma[cn]["meta"]
            if sid not in ex.columns:
                continue
            covs = [c for c in ["age", "sex_F", "bmi", "site2", "site3", "PF4", "PPBP", "CST3"] if c in m.columns]
            r = ols_fit(ex[sid], m["is_case"], m[covs], scale_y=True, binary_x=True)
            res_list.append(r)
            used.append(cn)
        mt = meta_fe_re(res_list, used)

        # Separated UK Olink 3072 Pure LC
        uk_str = "N/A"
        if uk and olink_col in uk["expr"].columns:
            um = uk["meta"]
            uk_covs = [c for c in ["age", "sex_F", "bmi", "plate2", "plate3", "global_med", "PF4", "PPBP", "CST3"] if c in um.columns]
            ruk = ols_fit(uk["expr"][olink_col], um["is_case"], um[uk_covs], scale_y=True, binary_x=True)
            uk_str = f"{ruk['beta']:+.3f} (p={ruk['p']:.2e})"

        # Cornell baseline-activity attenuation (c vs c' adjusting for pretest active minutes)
        att_str = "N/A"
        if "Cornell" in soma and "pre_active" in soma["Cornell"]["meta"].columns and sid in soma["Cornell"]["expr"].columns:
            cm, cex = soma["Cornell"]["meta"], soma["Cornell"]["expr"]
            base_c = ["age", "sex_F", "bmi", "site2", "site3", "PF4", "PPBP", "CST3"]
            d_act = cm[["is_case", "pre_active"] + base_c].dropna()
            y_act = cex.loc[d_act.index, sid]
            rc = ols_fit(y_act, d_act["is_case"], d_act[base_c], scale_y=True, binary_x=True)
            rcp = ols_fit(y_act, d_act["is_case"], d_act[base_c + ["pre_active"]], scale_y=True, binary_x=True)
            pct = 100.0 * (rc["beta"] - rcp["beta"]) / rc["beta"] if abs(rc["beta"]) > 0.05 else np.nan
            pct_s = f"{pct:+.0f}%" if np.isfinite(pct) else "n/a"
            att_str = f"c={rc['beta']:+.2f}->c'={rcp['beta']:+.2f} (p={rcp['p']:.2f}, {pct_s})"

        # Bergen ME-only daily steps Spearman rho
        ber_s = "N/A"
        if "Bergen" in soma and sid in soma["Bergen"]["expr"].columns:
            bm, bex = soma["Bergen"]["meta"], soma["Bergen"]["expr"]
            ok_b = (bm["is_case"] == 1) & bm["daily_steps"].notna() & bex[sid].notna()
            if ok_b.sum() >= 10:
                rb, pb = stats.spearmanr(bex.loc[ok_b, sid], bm.loc[ok_b, "daily_steps"])
                ber_s = f"rho={rb:+.3f} (p={pb:.3f})"

        r_axis = pooled_r.at[lbl, "UNLOADING_4PROT"] if (lbl in pooled_r.index and "UNLOADING_4PROT" in pooled_r.columns) else np.nan
        print(
            f"  {lbl:15s} | 4-ME k={mt['k']} {mt['signs']:4s} FE={mt['fe_b']:+.3f} (p={mt['fe_p']:.2e}) | "
            f"UK-LC={uk_str:19s} | r_axis={r_axis:+.3f} | Cornell_act: {att_str:27s} | Bergen_steps: {ber_s}"
        )


# ---------------------------------------------------------------------------
# Section 2: Female HAMP (4 Cohorts Overall + Corrected Exact-Age <50 + NIH Ferritin)
# ---------------------------------------------------------------------------

def run_female_hamp_and_ferritin(soma: dict, seq_to_gene: dict, uk: dict) -> None:
    print("\n" + "=" * 88)
    print("SECTION 2: FEMALE HAMP (HEPCIDIN) ACROSS 4 PROTEOMICS COHORTS & NIH CLINICAL FERRITIN")
    print("=" * 88)
    if not soma:
        print("  [Skipped] No SomaScan cohorts loaded.")
        return

    # Build clean gene-level expression per cohort across the 24-protein panel (excluding quarantined SeqIds)
    gene_by_coh: dict[str, pd.DataFrame] = {}
    for cn, obj in soma.items():
        ex = obj["expr"]
        g_cols = {}
        for g in FEMALE_IRON_PANEL_GENES:
            sids = [s for s in ex.columns if seq_to_gene.get(s, "") == g and s not in QUARANTINE_SEQIDS]
            if g in PROTEIN_SEQIDS and PROTEIN_SEQIDS[g] in ex.columns and PROTEIN_SEQIDS[g] not in QUARANTINE_SEQIDS:
                sids = [PROTEIN_SEQIDS[g]]
            if sids:
                g_cols[g] = np.nanmean(np.vstack([zscore(ex[s]) for s in sids]), axis=0)
        gene_by_coh[cn] = pd.DataFrame(g_cols, index=ex.index)

    # Also include UK Olink 3072 for the non-HAMP proteins in the 24-protein BH-FDR panel (HAMP is not on Olink 3072)
    c_all = [c for c in ["Bergen", "Cornell", "Columbia", "NIH"] if c in soma]
    c_exact = [c for c in ["Bergen", "Columbia", "NIH"] if c in soma]

    def eval_panel(stratum: str) -> pd.DataFrame:
        rows = []
        for g in FEMALE_IRON_PANEL_GENES:
            res_list, used = [], []
            cohs_use = c_exact if stratum == "ExactAge_lt50" else c_all
            for cn in cohs_use:
                if g not in gene_by_coh[cn].columns:
                    continue
                m = soma[cn]["meta"]
                y = gene_by_coh[cn][g]
                if stratum == "Female_All":
                    idx = m.index[m["sex_F"] == 1]
                    covs = [c for c in ["age", "bmi", "plt_proxy", "site2", "site3"] if c in m.columns]
                    r = ols_fit(y.loc[idx], m.loc[idx, "is_case"], m.loc[idx, covs], scale_y=True, binary_x=True)
                elif stratum == "ExactAge_lt50":
                    idx = m.index[(m["sex_F"] == 1) & (m["age"] < 50)]
                    covs = [c for c in ["age", "bmi", "plt_proxy"] if c in m.columns]
                    r = ols_fit(y.loc[idx], m.loc[idx, "is_case"], m.loc[idx, covs], scale_y=True, binary_x=True)
                elif stratum == "Male_All":
                    idx = m.index[m["sex_F"] == 0]
                    covs = [c for c in ["age", "bmi", "plt_proxy", "site2", "site3"] if c in m.columns]
                    r = ols_fit(y.loc[idx], m.loc[idx, "is_case"], m.loc[idx, covs], scale_y=True, binary_x=True)
                elif stratum == "INT_Case_x_SexF":
                    covs = [c for c in ["is_case", "sex_F", "age", "bmi", "plt_proxy", "site2", "site3"] if c in m.columns]
                    sub = m[covs].copy()
                    inter = sub["is_case"].astype(float) * sub["sex_F"].astype(float)
                    r = ols_fit(y, inter, sub, scale_y=True, binary_x=False)
                else:
                    continue
                res_list.append(r)
                used.append(cn)

            # Include UK Olink for panel proteins present on Olink (HAMP is absent on Olink 3072)
            if uk and g in uk["expr"].columns:
                um = uk["meta"]
                uex = uk["expr"][g]
                if "PF4" in um.columns and "PPBP" in um.columns and "plt_proxy" not in um.columns:
                    um["plt_proxy"] = zscore(0.5 * (zscore(um["PF4"]) + zscore(um["PPBP"])))
                if stratum == "Female_All":
                    idx = um.index[um["sex_F"] == 1]
                    covs = [c for c in ["age", "bmi", "plt_proxy", "plate2", "plate3"] if c in um.columns]
                    res_list.append(ols_fit(uex.loc[idx], um.loc[idx, "is_case"], um.loc[idx, covs], scale_y=True, binary_x=True))
                    used.append("UK_Olink")
                elif stratum == "ExactAge_lt50":
                    idx = um.index[(um["sex_F"] == 1) & (um["age"] < 50)]
                    covs = [c for c in ["age", "bmi", "plt_proxy", "plate2", "plate3"] if c in um.columns]
                    res_list.append(ols_fit(uex.loc[idx], um.loc[idx, "is_case"], um.loc[idx, covs], scale_y=True, binary_x=True))
                    used.append("UK_Olink")

            mt = meta_fe_re(res_list, used)
            mt["protein"] = g
            rows.append(mt)
        df = pd.DataFrame(rows)
        df["q_panel"] = bh_fdr(df["fe_p"])
        return df.set_index("protein")

    for stratum, desc in [
        ("Female_All", "Primary: Women overall across 4 SomaScan cohorts (age+BMI+Plt+Site)"),
        ("ExactAge_lt50", "Sensitivity: Exact continuous-age <50y across 3 cohorts (Cornell ordinal bins excluded)"),
        ("Male_All", "Control stratum: Men overall across 4 SomaScan cohorts"),
        ("INT_Case_x_SexF", "Sex interaction: Case x SexF across 4 SomaScan cohorts"),
    ]:
        tbl = eval_panel(stratum)
        if "HAMP" in tbl.index:
            r = tbl.loc["HAMP"]
            n_str = f"N={int(r['n_me'])}" if stratum == "INT_Case_x_SexF" else f"cases={int(r['n_me'])}, ctrls={int(r['n_hc'])}"
            print(
                f"  HAMP | {desc}\n"
                f"       k={int(r['k'])} ({r['signs']}) | {n_str} | "
                f"FE={r['fe_b']:+.3f} SD (SE={r['fe_se']:.3f}, p={r['fe_p']:.6f}, within-panel q={r['q_panel']:.5f}, I2={r['i2']:.1f}%)"
            )

    # Paired NIH Clinical Master Labs Ferritin vs Plasma SomaScan HAMP
    if "NIH" in soma and "clinical_ferritin" in soma["NIH"]["meta"].columns and "3504-58" in soma["NIH"]["expr"].columns:
        nm = soma["NIH"]["meta"]
        hamp = soma["NIH"]["expr"]["3504-58"]
        ok_all = hamp.notna() & nm["clinical_ferritin"].notna()
        ok_f = ok_all & (nm["sex_F"] == 1)
        r_all, p_all = stats.spearmanr(hamp[ok_all], nm.loc[ok_all, "clinical_ferritin"])
        r_f, p_f = stats.spearmanr(hamp[ok_f], nm.loc[ok_f, "clinical_ferritin"])
        f_me = nm.loc[ok_f & (nm["is_case"] == 1), "clinical_ferritin"]
        f_hc = nm.loc[ok_f & (nm["is_case"] == 0), "clinical_ferritin"]
        print(
            f"\n  [NIH Paired Clinical Validation — SomaScan HAMP vs. Clinical Serum Ferritin]\n"
            f"    All paired (N={int(ok_all.sum())}): Spearman rho={r_all:+.3f} (p={p_all:.2e}) | "
            f"Women (N={int(ok_f.sum())}): Spearman rho={r_f:+.3f} (p={p_f:.2e})\n"
            f"    Female clinical ferritin median: ME/CFS={f_me.median():.1f} vs HC={f_hc.median():.1f} ug/L "
            f"(<30 ug/L: {int((f_me < 30).sum())}/{len(f_me)} ME vs {int((f_hc < 30).sum())}/{len(f_hc)} HC)"
        )
        if "clinical_hb" in nm.columns:
            hb_me = nm.loc[ok_f & (nm["is_case"] == 1), "clinical_hb"].dropna()
            hb_hc = nm.loc[ok_f & (nm["is_case"] == 0), "clinical_hb"].dropna()
            _, p_anem = stats.fisher_exact([
                [int((hb_me < 12.0).sum()), int((hb_me >= 12.0).sum())],
                [int((hb_hc < 12.0).sum()), int((hb_hc >= 12.0).sum())],
            ])
            print(
                f"    Female overt WHO anemia (Hb <12.0 g/dL): {int((hb_me < 12.0).sum())}/{len(hb_me)} ME vs "
                f"{int((hb_hc < 12.0).sum())}/{len(hb_hc)} HC (Fisher p={p_anem:.3f}; non-anemic iron depletion)"
            )
    print("  Note: Observational IRON-ME (DRKS00039991) leaves randomized iron-repletion efficacy open.")


# ---------------------------------------------------------------------------
# Section 3: Choline, PC(P-16:0/18:2), and Resting C6-DC / C11 (5 Cohorts)
# ---------------------------------------------------------------------------

def load_metabolomics_for_m3(roots: list[Path]) -> tuple[dict, dict]:
    cohs: dict = {}
    cornell_4tp: dict = {}

    # Utah BioMapAI
    u_met_fp = find_file(roots, "QC-norm Data Common wImp_Jan_06_2022.csv")
    u_meta_fp = find_file(roots, "Metadata_061523.csv")
    u_score_fp = find_file(roots, "score.csv")
    if u_met_fp and u_meta_fp:
        ut_tbl = pd.read_csv(u_met_fp)
        um_all = pd.read_csv(u_meta_fp, index_col=0)
        tp1 = [c for c in ut_tbl.columns if c in um_all.index and str(um_all.at[c, "timepoints"]).lower() in ("tp1", "1")]
        uraw = ut_tbl.dropna(subset=["CHEMICAL_NAME"]).drop_duplicates("CHEMICAL_NAME").set_index("CHEMICAL_NAME")[tp1].T.apply(pd.to_numeric, errors="coerce")
        ulc = log2_medcenter(uraw)
        um = pd.DataFrame(index=tp1)
        um["is_case"] = um_all.loc[tp1, "study_ptorhc"].astype(str).str.upper().str.contains("ME|CFS").astype(int)
        um["age"] = pd.to_numeric(um_all.loc[tp1, "age"], errors="coerce")
        um["sex_F"] = um_all.loc[tp1, "gender"].astype(str).str.lower().str.startswith("f").astype(float)
        um["bmi"] = pd.to_numeric(um_all.loc[tp1, "bmi"], errors="coerce")
        if u_score_fp:
            sc = pd.read_csv(u_score_fp, index_col=0)
            if "RAND36.Physical Functioning" in sc.columns:
                um["sf36_pf"] = 100.0 * (1.0 - pd.to_numeric(sc["RAND36.Physical Functioning"], errors="coerce")).reindex(tp1)
        c_cr = match_col(ulc, ["creatinine"])
        c_amp = match_col(ulc, ["adenosine 5'-monophosphate (amp)"])
        if c_cr:
            um["renal_cr"] = zscore(ulc[c_cr])
        if c_amp:
            um["amp_qc"] = zscore(ulc[c_amp])
        um["med_excl"] = detect_xeno(uraw, SSRI_GI_ABX_KWS)
        cohs["Utah_BioMapAI"] = dict(raw=uraw, lc=ulc, meta=um, ord_cols=[])

    # Cornell 4TP
    c_assay_fp = find_file(roots, "metabolon_plasma_origscale_assay_data_with_supplemental_columns_export_for_rti.tsv")
    c_pheno_fp = find_file(roots, "metabolon_plasma_origscale_phenotype_export_for_rti.tsv")
    c_demo_fp = find_file(roots, "demographic_detail_export_for_rti_2024_04_12.tsv.txt")
    if c_assay_fp and c_pheno_fp and c_demo_fp:
        ctbl = pd.read_csv(c_assay_fp, sep="\t")
        cph = pd.read_csv(c_pheno_fp, sep="\t", index_col=0)
        cdemo = pd.read_csv(c_demo_fp, sep="\t").drop_duplicates("ParticipantID").set_index("ParticipantID")
        cmol = ctbl.dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
        d1 = cph[cph["timepoint"] == "D1-PRE"]
        d1 = d1[d1.index.isin(cmol.columns) & d1["cor_id"].isin(cdemo.index)].drop_duplicates("cor_id")
        craw = cmol[d1.index.tolist()].T.apply(pd.to_numeric, errors="coerce")
        craw.index = d1["cor_id"].values
        clc = log2_medcenter(craw)
        cm = pd.DataFrame(index=craw.index)
        cm["is_case"] = cdemo.loc[craw.index, "Phenotype"].astype(str).str.contains("ME", case=False).astype(int)
        cm["sex_F"] = cdemo.loc[craw.index, "sex"].astype(str).str.upper().str.startswith("F").astype(float)
        cm["age"] = pd.to_numeric(cdemo.loc[craw.index, "age_binned"], errors="coerce")
        cm["bmi"] = pd.to_numeric(cdemo.loc[craw.index, "bmi_binned"], errors="coerce")
        cm["site"] = pd.to_numeric(cdemo.loc[craw.index, "site"], errors="coerce")
        c_cr = match_col(clc, ["creatinine"])
        c_amp = match_col(clc, ["adenosine 5'-monophosphate (amp)"])
        if c_cr:
            cm["renal_cr"] = zscore(clc[c_cr])
        if c_amp:
            cm["amp_qc"] = zscore(clc[c_amp])
        cm["med_excl"] = detect_xeno(craw, SSRI_GI_ABX_KWS)
        cohs["Cornell_4TP"] = dict(raw=craw, lc=clc, meta=cm, ord_cols=["age", "bmi", "site"])

        # Also extract D2-PRE and D2-POST (~24.5h, 15-20 min post-CPET2) for C6-DC 24h polarity check
        for tp in ["D1-PRE", "D2-PRE", "D2-POST"]:
            sub_p = cph[cph["timepoint"] == tp]
            sub_p = sub_p[sub_p.index.isin(cmol.columns)].drop_duplicates("cor_id")
            mat_tp = cmol[sub_p.index.tolist()].T.apply(pd.to_numeric, errors="coerce")
            mat_tp.index = sub_p["cor_id"].values
            cornell_4tp[tp] = np.log2(mat_tp.where(mat_tp > 0, np.nan))
        cornell_4tp["meta"] = cm

    # Germain 2020 (Polar + Lipids)
    g20_p = find_file(roots, "datafile_v2.txt", path_hint="comprehensive-circulatory")
    g20_l = find_file(roots, "datafile_lipids_v2.1.txt")
    g20_ph = find_file(roots, "comprehensive-circulatory-metabolomics-in-me-cfs-phenotype.txt")
    if g20_p and g20_ph:
        tp = pd.read_csv(g20_p, sep="\t").dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
        ph = pd.read_csv(g20_ph, sep="\t").drop_duplicates("ID").set_index("ID")
        sids = [s for s in ph.index if s in tp.columns]
        raw_p = tp[sids].T.apply(pd.to_numeric, errors="coerce")
        lc_p = log2_medcenter(raw_p)
        if g20_l:
            tl = pd.read_csv(g20_l, sep="\t").dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
            lsids = [s for s in sids if s in tl.columns]
            if len(lsids) >= 30:
                raw_l = tl[lsids].T.apply(pd.to_numeric, errors="coerce").reindex(sids)
                raw_p = pd.concat([raw_p, raw_l], axis=1).loc[:, lambda d: ~d.columns.duplicated()]
                lc_p = pd.concat([lc_p, log2_medcenter(raw_l)], axis=1).loc[:, lambda d: ~d.columns.duplicated()]
        gm = pd.DataFrame(index=sids)
        gm["is_case"] = ph.loc[sids, "PHENOTYPE"].astype(str).str.contains("ME|CFS|PAT|CASE", case=False).astype(int)
        gm["age"] = pd.to_numeric(ph.loc[sids, "AGE"], errors="coerce")
        gm["bmi"] = pd.to_numeric(ph.loc[sids, "BMI"], errors="coerce")
        c_cr = match_col(lc_p, ["creatinine"])
        c_amp = match_col(lc_p, ["adenosine 5'-monophosphate (amp)"])
        if c_cr:
            gm["renal_cr"] = zscore(lc_p[c_cr])
        if c_amp:
            gm["amp_qc"] = zscore(lc_p[c_amp])
        gm["med_excl"] = detect_xeno(raw_p, SSRI_GI_ABX_KWS)
        cohs["Germain_2020"] = dict(raw=raw_p, lc=lc_p, meta=gm, ord_cols=["age", "bmi"])

    # Germain 2018
    g18_p = find_file(roots, "datafile_supplfile1.txt")
    g18_ph = find_file(roots, "prospective-biomarkers-from-plasma-metabolomics-of-me-cfs-phenotype.txt")
    if g18_p and g18_ph:
        tp = pd.read_csv(g18_p, sep="\t").dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
        ph = pd.read_csv(g18_ph, sep="\t").drop_duplicates("ID").set_index("ID")
        sids = [s for s in ph.index if s in tp.columns]
        raw_p = tp[sids].T.apply(pd.to_numeric, errors="coerce")
        lc_p = log2_medcenter(raw_p)
        gm = pd.DataFrame(index=sids)
        gm["is_case"] = ph.loc[sids, "PHENOTYPE"].astype(str).str.contains("ME|CFS|PAT|CASE", case=False).astype(int)
        gm["age"] = pd.to_numeric(ph.loc[sids, "AGE"], errors="coerce")
        gm["bmi"] = pd.to_numeric(ph.loc[sids, "BMI"], errors="coerce")
        c_cr = match_col(lc_p, ["creatinine"])
        c_amp = match_col(lc_p, ["adenosine 5'-monophosphate (amp)", "hypoxanthine"])
        if c_cr:
            gm["renal_cr"] = zscore(lc_p[c_cr])
        if c_amp:
            gm["amp_qc"] = zscore(lc_p[c_amp])
        gm["med_excl"] = detect_xeno(raw_p, SSRI_GI_ABX_KWS)
        cohs["Germain_2018"] = dict(raw=raw_p, lc=lc_p, meta=gm, ord_cols=["age", "bmi"])

    # Columbia Amines + Primary + Lipids
    col_ph_fp = find_file(roots, "mecfs_phenotype.txt")
    col_files = [find_file(roots, fn) for fn in ("mecfs_b_amine.txt", "mecfs_p_metabolite.txt", "mecfs_c_lipid.txt")]
    col_files = [f for f in col_files if f is not None]
    if col_ph_fp and col_files:
        cph = pd.read_csv(col_ph_fp, sep="\t")
        t0 = cph[cph["timepoint"] == "T0"].drop_duplicates("SubjectID").set_index("SubjectID")
        rp, lp = [], []
        for fp in col_files:
            dfp = pd.read_csv(fp, sep="\t")
            mc = dfp.columns[0]
            dfp = dfp.dropna(subset=[mc]).drop_duplicates(mc).set_index(mc)
            m0 = {sid: t0.at[sid, "ParticipantID"] for sid in t0.index if t0.at[sid, "ParticipantID"] in dfp.columns}
            if m0:
                dr = dfp[list(m0.values())].T.apply(pd.to_numeric, errors="coerce")
                dr.index = list(m0.keys())
                rp.append(dr)
                lp.append(log2_medcenter(dr))
        if rp:
            col_raw = pd.concat(rp, axis=1).loc[:, lambda d: ~d.columns.duplicated()]
            col_lc = pd.concat(lp, axis=1).loc[:, lambda d: ~d.columns.duplicated()]
            cm = pd.DataFrame(index=col_raw.index)
            cm["is_case"] = pd.to_numeric(t0.loc[col_raw.index, "mecfs_status"], errors="coerce").astype(int)
            cm["sex_F"] = (pd.to_numeric(t0.loc[col_raw.index, "sex"], errors="coerce") == 2).astype(float)
            cm["age"] = pd.to_numeric(t0.loc[col_raw.index, "age"], errors="coerce")
            cm["bmi"] = pd.to_numeric(t0.loc[col_raw.index, "bmi"], errors="coerce")
            cm["site"] = pd.to_numeric(t0.loc[col_raw.index, "site"], errors="coerce")
            c_cr = match_col(col_lc, ["creatinine", "creatinine - pm"])
            c_amp = match_col(col_lc, ["hypoxanthine - pm", "hypoxanthine"])
            if c_cr:
                cm["renal_cr"] = zscore(col_lc[c_cr])
            if c_amp:
                cm["amp_qc"] = zscore(col_lc[c_amp])
            cm["med_excl"] = detect_xeno(col_raw, SSRI_GI_ABX_KWS, bg=True)
            cohs["Columbia_Col108"] = dict(raw=col_raw, lc=col_lc, meta=cm, ord_cols=["site"])

    # Lipkin ST002000-03 & Naviaux ST000450
    for cname, fnames in [
        ("Lipkin_ST002000", [f"ST00200{i}_mwtab.json" for i in range(4)]),
        ("Naviaux_ST000450", ["mwtab.json", "ST000450_mwtab.json"]),
    ]:
        fps = [find_file(roots, fn) for fn in fnames]
        fps = [f for f in fps if f is not None]
        if cname == "Naviaux_ST000450" and len(fps) > 1:
            fps = [fps[0]]
        if not fps:
            continue
        mats, metas = [], []
        for fp in fps:
            with open(fp) as fh:
                js = json.load(fh)
            blocks = js if isinstance(js, list) else [js]
            for blk in blocks:
                sf = blk.get("SUBJECT_SAMPLE_FACTORS", [])
                md = blk.get("MS_METABOLITE_DATA", {}).get("Data", [])
                if not sf or not md:
                    continue
                rows_m = []
                for rec in sf:
                    fac = rec.get("Factors", {})
                    fstr = " ".join(f"{k}:{v}" for k, v in fac.items()).lower()
                    is_c = 1 if any(k in fstr for k in ("case", "cfs", "me/cfs", "patient")) else 0
                    sex_f = 1.0 if ("female" in fstr or ":f" in fstr and "male" not in fstr) else (0.0 if "male" in fstr else np.nan)
                    rows_m.append({"sample": str(rec.get("Sample ID")), "is_case": is_c, "sex_F": sex_f})
                bm = pd.DataFrame(rows_m).drop_duplicates("sample").set_index("sample")
                ndf = pd.DataFrame(md).dropna(subset=["Metabolite"]).drop_duplicates("Metabolite").set_index("Metabolite")
                scols = [s for s in bm.index if s in ndf.columns]
                if scols:
                    mats.append(ndf[scols].T.apply(pd.to_numeric, errors="coerce"))
                    metas.append(bm.loc[scols])
        if mats:
            if cname == "Naviaux_ST000450":
                mraw = pd.concat(mats, axis=0)
                mraw = mraw[~mraw.index.duplicated(keep="first")]
                mmeta = pd.concat(metas, axis=0)
                mmeta = mmeta[~mmeta.index.duplicated(keep="first")].reindex(mraw.index)
            else:
                mraw = pd.concat(mats, axis=1).loc[:, lambda d: ~d.columns.duplicated()]
                mmeta = pd.concat(metas, axis=0)
                mmeta = mmeta[~mmeta.index.duplicated(keep="first")].reindex(mraw.index)
            mlc = log2_medcenter(mraw)
            c_cr = match_col(mlc, ["creatinine"])
            c_amp = match_col(mlc, ["hypoxanthine", "amp"])
            if c_cr:
                mmeta["renal_cr"] = zscore(mlc[c_cr])
            if c_amp:
                mmeta["amp_qc"] = zscore(mlc[c_amp])
            mmeta["med_excl"] = detect_xeno(mraw, SSRI_GI_ABX_KWS, bg=True)
            cohs[cname] = dict(raw=mraw, lc=mlc, meta=mmeta, ord_cols=[])

    return cohs, cornell_4tp


def run_lipids_choline_c6dc(roots: list[Path]) -> None:
    print("\n" + "=" * 88)
    print("SECTION 3: CHOLINE, PC(P-16:0/18:2), AND RESTING C6-DC / C11 (5 COHORTS INCL. BERGEN)")
    print("=" * 88)
    cohs, cornell_4tp = load_metabolomics_for_m3(roots)
    hoel_hd4 = find_file(roots, "jciinsight-6-149217-s262.xlsx")
    hoel_clp = find_file(roots, "jciinsight-6-149217-s263.xlsx")
    app_fp = find_file(roots, "appelman2024_MOESM4.xlsx")

    # 3A. Choline across US plasma + Bergen + Appelman muscle
    print("\n  [3A. Choline Depletion]")
    if cohs:
        for mname, covs, med_free in [
            ("M4_Full (+Cr+AMP)", ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], False),
            ("Strict_MedFree", ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], True),
        ]:
            res_l, used = [], []
            for cn in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018", "Columbia_Col108", "Lipkin_ST002000", "Naviaux_ST000450"]:
                if cn not in cohs:
                    continue
                lc, meta, ord_c = cohs[cn]["lc"], cohs[cn]["meta"], cohs[cn]["ord_cols"]
                col = match_col(lc, ["choline", "choline cation", "choline - ba", "choline - pm"])
                if not col:
                    continue
                idx = meta.index[meta["med_excl"] == 0] if med_free else meta.index
                sub_m = meta.loc[idx]
                res_l.append(ols_fit(lc.loc[idx, col], sub_m["is_case"], make_cov_df(sub_m, covs, ord_c)))
                used.append(cn)
            mt = meta_fe_re(res_l, used)
            print(f"    US Plasma {mname:18s} | k={mt['k']} ({mt['signs']}) | FE={mt['fe_b']:+.3f} SD (p={mt['fe_p']:.2e}, I2={mt['i2']:.1f}%, LOCO_max_p={mt['loco_max_p']:.2e})")
    if hoel_hd4:
        rh = pd.read_excel(hoel_hd4, sheet_name="3.FC & stats", header=None)
        hit = rh[rh[0].astype(str).str.strip().str.lower() == "choline"]
        if len(hit):
            r = hit.iloc[0]
            print(f"    Bergen Hoel 2021 (N=118)     | choline FC={float(r.iloc[8]):.3f}, p={float(r.iloc[13]):.2e}, q={float(r.iloc[18]):.5f}")
    if app_fp:
        adf = pd.read_excel(app_fp, sheet_name="Supplementary Data Figure 6A")
        c_ch = match_col(adf, ["choline"])
        if c_ch and "Group" in adf.columns and "Time" in adf.columns:
            for t_val, lbl in [("Baseline", "Rest"), ("1-day after PEM", "+24h PEM")]:
                sub = adf[adf["Time"].astype(str).str.strip() == t_val].copy()
                vals = pd.to_numeric(sub[c_ch], errors="coerce")
                is_c = sub["Group"].astype(str).str.contains("Long COVID|ME|Patient", case=False).astype(int).to_numpy()
                r_ap = ols_fit(np.log2(vals.where(vals > 0, np.nan)), is_c, None)
                if np.isfinite(r_ap["beta"]):
                    print(f"    Appelman Muscle ({lbl:8s})   | N={r_ap['n']} (LC={r_ap['n_me']}, HC={r_ap['n_hc']}) | beta={r_ap['beta']:+.3f} SD (p={r_ap['p']:.4f})")

    # 3B. PC(P-16:0/18:2) across 4 cohorts (+ Utah SF-36 PF caveat)
    print("\n  [3B. PC(P-16:0/18:2) Selective Linoleoyl-Plasmalogen Depletion]")
    pc_aliases = [
        "1-(1-enyl-palmitoyl)-2-linoleoyl-gpc (p-16:0/18:2)*",
        "pc (p-34:2)/pc (o-34:3)",
        "pc (p-34:2) or pc (o-34:3)",
        "pc(p-34:2)/pc(o-34:3)",
    ]
    res_pc, used_pc = [], []
    for cn in ["Utah_BioMapAI", "Germain_2018", "Columbia_Col108", "Lipkin_ST002000"]:
        if cn not in cohs:
            continue
        lc, meta, ord_c = cohs[cn]["lc"], cohs[cn]["meta"], cohs[cn]["ord_cols"]
        col = match_col(lc, pc_aliases)
        if not col:
            continue
        covs = ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"]
        r = ols_fit(lc[col], meta["is_case"], make_cov_df(meta, covs, ord_c))
        res_pc.append(r)
        used_pc.append(cn)
        print(f"    {cn:16s} (N={r['n']:3d}): beta={r['beta']:+.3f} SD (p={r['p']:.4f})")
    if res_pc:
        mt = meta_fe_re(res_pc, used_pc)
        bonf_1005 = min(1.0, mt["fe_p"] * 1005.0)
        print(
            f"    4-Cohort Meta    (N={mt['n_me']+mt['n_hc']:3d}, {mt['signs']}): "
            f"FE={mt['fe_b']:+.3f} SD (p={mt['fe_p']:.2e}, I2={mt['i2']:.1f}%, LOCO_max_p={mt['loco_max_p']:.4f}, 1005-lipid Bonf={bonf_1005:.4f})"
        )
    if "Utah_BioMapAI" in cohs and "sf36_pf" in cohs["Utah_BioMapAI"]["meta"].columns:
        ulc, um = cohs["Utah_BioMapAI"]["lc"], cohs["Utah_BioMapAI"]["meta"]
        col = match_col(ulc, pc_aliases)
        if col:
            r_pf = ols_fit(ulc[col], um["is_case"], um[["age", "sex_F", "bmi", "renal_cr", "amp_qc", "sf36_pf"]])
            print(f"    Utah +SF-36 PF caveat (N={r_pf['n']}): beta={r_pf['beta']:+.3f} SD (p={r_pf['p']:.4f}; attenuates with physical disability)")
    if hoel_clp:
        try:
            df_c = pd.read_excel(hoel_clp, sheet_name="2.FC & Stats", header=None)
            hit = df_c[df_c[0].astype(str).str.strip() == "PE(P-16:0/18:2)"]
            if len(hit):
                r = hit.iloc[0]
                print(f"    Bergen CLP companion PE(P-16:0/18:2): FC={float(r.iloc[10]):.4f}, p={float(r.iloc[15]):.5f}, q={float(r.iloc[20]):.4f}")
        except Exception:
            pass

    # 3C. Resting C6-DC / C11 Ratio across 5 Cohorts (4 US HD4 + Bergen Hoel 2021 1.71x)
    print("\n  [3C. Resting Adipoylcarnitine (C6-DC) / 10-Undecenoate (C11) Ratio Across 5 Cohorts]")
    c6_aliases = ["adipoylcarnitine (c6-dc)", "adipoylcarnitine c6-dc"]
    c11_aliases = ["10-undecenoate (11:1n1)", "10-undecenoate 111n1"]
    for cn in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018"]:
        if cn not in cohs:
            continue
        raw, meta, ord_c = cohs[cn]["raw"], cohs[cn]["meta"], cohs[cn]["ord_cols"]
        c6 = match_col(raw, c6_aliases)
        c11 = match_col(raw, c11_aliases)
        if not c6 or not c11:
            continue
        log_ratio = np.log(raw[c6].where(raw[c6] > 0, np.nan)) - np.log(raw[c11].where(raw[c11] > 0, np.nan))
        covs = make_cov_df(meta, ["age", "sex_F", "bmi", "site"], ord_c)
        r_raw = ols_fit(log_ratio, meta["is_case"], covs, scale_y=False, binary_x=True)
        r_sd = ols_fit(log_ratio, meta["is_case"], covs, scale_y=True, binary_x=True)
        gmr = math.exp(r_raw["beta"]) if np.isfinite(r_raw["beta"]) else np.nan
        lo = math.exp(r_raw["beta"] - 1.96 * r_raw["se"]) if np.isfinite(r_raw["se"]) else np.nan
        hi = math.exp(r_raw["beta"] + 1.96 * r_raw["se"]) if np.isfinite(r_raw["se"]) else np.nan
        print(f"    {cn:16s} (N={r_raw['n']:3d}): GMR={gmr:.2f}x ({lo:.2f}-{hi:.2f}), SD={r_sd['beta']:+.2f}, p={r_raw['p']:.4g}")

    if hoel_hd4:
        rh = pd.read_excel(hoel_hd4, sheet_name="3.FC & stats", header=None)
        h_c6 = rh[rh[0].astype(str).str.lower().str.contains("adipoylcarnitine", na=False)]
        h_c11 = rh[rh[0].astype(str).str.lower().str.contains("10-undecenoate", na=False)]
        if len(h_c6) and len(h_c11):
            fc6, p6 = float(h_c6.iloc[0, 8]), float(h_c6.iloc[0, 13])
            fc11, p11 = float(h_c11.iloc[0, 8]), float(h_c11.iloc[0, 13])
            print(f"    Bergen Hoel 2021 (N=118): C6-DC FC={fc6:.3f} (p={p6:.4f}) / C11 FC={fc11:.3f} (p={p11:.4g}) -> Ratio={fc6/fc11:.2f}x")

    if "D1-PRE" in cornell_4tp and "D2-PRE" in cornell_4tp:
        c6_col = match_col(cornell_4tp["D1-PRE"], c6_aliases)
        if c6_col:
            shared = cornell_4tp["D1-PRE"].index.intersection(cornell_4tp["D2-PRE"].index).intersection(cornell_4tp["meta"].index)
            d24 = cornell_4tp["D2-PRE"].loc[shared, c6_col] - cornell_4tp["D1-PRE"].loc[shared, c6_col]
            cm = cornell_4tp["meta"].loc[shared]
            r24 = ols_fit(d24, cm["is_case"], make_cov_df(cm, ["age", "sex_F", "bmi", "site"], ["age", "bmi", "site"]))
            print(f"    Cornell 24h post-CPET1 C6-DC shift (D2-PRE - D1-PRE, N={r24['n']}): beta={r24['beta']:+.3f} SD (p={r24['p']:.4f}; downward inversion vs resting elevation)")
            print("    Timing note: Cornell D2-POST reflects ~24.5h (15-20 min post-CPET2), NOT 48h resting recovery.")


# ---------------------------------------------------------------------------
# Section 4: Strict HC-Only Organ Proteomic Aging Clocks (0/9 Accelerated Organs)
# ---------------------------------------------------------------------------

def build_organ_gene_sets(roots: list[Path]) -> dict[str, set[str]]:
    """Build objective >=4x organ-enriched gene sets from public GTEx v8 + HPA consensus."""
    gtex_fp = find_file(roots, "GTEx_v8_gene_median_tpm.gct.gz")
    hpa_fp = find_file(roots, "rna_tissue_consensus.tsv.zip")
    if not gtex_fp or not hpa_fp:
        return {}

    gtex = pd.read_csv(gtex_fp, sep="\t", skiprows=2)
    gtex["gene"] = gtex["Description"].astype(str).str.upper()
    tissues = [c for c in gtex.columns if c not in ("Name", "Description", "gene")]
    gtex_g = gtex.groupby("gene")[tissues].max()

    with zipfile.ZipFile(hpa_fp) as zf:
        hpa = pd.read_csv(zf.open(zf.namelist()[0]), sep="\t")
    hpa["gene"] = hpa["Gene name"].astype(str).str.upper()
    hpa_piv = hpa.pivot_table(index="gene", columns="Tissue", values="nTPM", aggfunc="max").fillna(0.0)

    gtex_excl = {"Testis", "Ovary", "Uterus", "Vagina", "Prostate", "Cervix - Ectocervix", "Cervix - Endocervix", "Fallopian Tube", "Cells - Cultured fibroblasts"}
    hpa_excl = {"testis", "ovary", "endometrium", "vagina", "prostate", "cervix", "fallopian tube", "epididymis", "seminal vesicle", "placenta"}
    gtex_som = [t for t in tissues if t not in gtex_excl]
    hpa_som = [t for t in hpa_piv.columns if t not in hpa_excl]

    gtex_org = {
        "Brain_CNS": [t for t in tissues if t.startswith("Brain -")],
        "Vascular_Endothelial": ["Artery - Aorta", "Artery - Coronary", "Artery - Tibial"],
        "Immune": ["Whole Blood", "Spleen", "Cells - EBV-transformed lymphocytes"],
        "Skeletal_Muscle": ["Muscle - Skeletal"],
        "Liver": ["Liver"],
        "Kidney": ["Kidney - Cortex", "Kidney - Medulla"],
        "Gut_Pancreas": ["Colon - Sigmoid", "Colon - Transverse", "Small Intestine - Terminal Ileum", "Stomach", "Esophagus - Mucosa", "Pancreas"],
        "Adipose_Heart": ["Adipose - Subcutaneous", "Adipose - Visceral (Omentum)", "Heart - Atrial Appendage", "Heart - Left Ventricle"],
    }
    hpa_org = {
        "Brain_CNS": ["amygdala", "basal ganglia", "cerebellum", "cerebral cortex", "choroid plexus", "hippocampal formation", "hypothalamus", "midbrain", "spinal cord"],
        "Vascular_Endothelial": ["blood vessel"],
        "Immune": ["bone marrow", "lymph node", "spleen", "thymus", "tonsil", "appendix"],
        "Skeletal_Muscle": ["skeletal muscle"],
        "Liver": ["liver"],
        "Kidney": ["kidney"],
        "Gut_Pancreas": ["colon", "duodenum", "small intestine", "stomach", "rectum", "pancreas"],
        "Adipose_Heart": ["adipose tissue", "heart muscle"],
    }

    sets: dict[str, set[str]] = {}
    for org in gtex_org:
        t_in = gtex_org[org]
        t_out = [t for t in gtex_som if t not in t_in]
        fe_g = gtex_g[t_in].max(axis=1) / np.maximum(gtex_g[t_out].max(axis=1), 0.05)
        s_g = set(gtex_g.index[(fe_g >= 4.0) & (gtex_g[t_in].max(axis=1) >= 1.0)])

        h_in = [t for t in hpa_org[org] if t in hpa_piv.columns]
        h_out = [t for t in hpa_som if t not in h_in]
        fe_h = hpa_piv[h_in].max(axis=1) / np.maximum(hpa_piv[h_out].max(axis=1), 0.05)
        s_h = set(hpa_piv.index[(fe_h >= 4.0) & (hpa_piv[h_in].max(axis=1) >= 1.0)])
        sets[org] = s_g | s_h
    return sets


def fit_hc_only_clock(X_df: pd.DataFrame, age: np.ndarray, is_case: np.ndarray, cohort: np.ndarray, model_type: str = "ridge") -> dict | None:
    """Strictly HC-only nested 5-fold CV aging clock with HC-OOF age-bias correction."""
    hc_idx = np.where(is_case == 0)[0]
    case_idx = np.where(is_case == 1)[0]
    if len(hc_idx) < 15 or X_df.shape[1] < 2:
        return None

    def scale_hc(tr_mask: np.ndarray) -> np.ndarray:
        raw = X_df.to_numpy(dtype=float)
        out = np.zeros_like(raw)
        for c in np.unique(cohort):
            cm = cohort == c
            tr = cm & tr_mask
            if tr.sum() < 3:
                tr = tr_mask
            mu = np.nanmean(raw[tr], axis=0)
            sd = np.nanstd(raw[tr], axis=0, ddof=1)
            sd = np.where((~np.isfinite(sd)) | (sd < 1e-8), 1.0, sd)
            mu = np.where(~np.isfinite(mu), 0.0, mu)
            blk = (raw[cm] - mu) / sd
            out[cm] = np.clip(np.where(np.isfinite(blk), blk, 0.0), -6.0, 6.0)
        return out

    uniq_c = np.unique(cohort[hc_idx])
    if len(uniq_c) > 1:
        min_c = min(int(np.sum(cohort[hc_idx] == c)) for c in uniq_c)
        skf = StratifiedKFold(n_splits=min(5, max(3, min_c)), shuffle=True, random_state=SEED)
        splits = list(skf.split(hc_idx, cohort[hc_idx]))
    else:
        splits = list(KFold(n_splits=5, shuffle=True, random_state=SEED).split(hc_idx))

    alphas = np.logspace(-1, 5, 19)

    def tune_fit(X_tr: np.ndarray, y_tr: np.ndarray, s: int):
        ikf = KFold(n_splits=min(5, max(3, len(y_tr) // 4)), shuffle=True, random_state=s)
        if model_type == "ridge":
            best_a, best_mse = alphas[0], np.inf
            for a in alphas:
                mses = []
                for itr, iva in ikf.split(X_tr):
                    m = Ridge(alpha=a).fit(X_tr[itr], y_tr[itr])
                    mses.append(float(np.mean((y_tr[iva] - m.predict(X_tr[iva])) ** 2)))
                if np.mean(mses) < best_mse:
                    best_mse, best_a = float(np.mean(mses)), a
            return Ridge(alpha=best_a).fit(X_tr, y_tr)
        return ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9], alphas=np.logspace(-1.5, 1.5, 12), cv=ikf, max_iter=1500, random_state=s, n_jobs=1).fit(X_tr, y_tr)

    pred = np.full(len(age), np.nan)
    for fi, (tr_rel, va_rel) in enumerate(splits):
        tr_abs, va_abs = hc_idx[tr_rel], hc_idx[va_rel]
        tr_mask = np.zeros(len(age), dtype=bool)
        tr_mask[tr_abs] = True
        Xs = scale_hc(tr_mask)
        pred[va_abs] = tune_fit(Xs[tr_abs], age[tr_abs], SEED + fi + 1).predict(Xs[va_abs])

    Xs_full = scale_hc(is_case == 0)
    pred[case_idx] = tune_fit(Xs_full[hc_idx], age[hc_idx], SEED + 99).predict(Xs_full[case_idx])

    y_hc, p_hc = age[hc_idx], pred[hc_idx]
    r_hc = float(stats.pearsonr(y_hc, p_hc)[0]) if np.std(p_hc) > 1e-9 else 0.0
    mae_hc = float(np.mean(np.abs(p_hc - y_hc)))
    raw_gap = pred - age
    sl, ic = np.polyfit(y_hc, raw_gap[hc_idx], 1)
    gap_corr = raw_gap - (ic + sl * age)
    return dict(hc_r=r_hc, hc_mae=mae_hc, gap_corr=gap_corr)


def run_organ_clocks(soma: dict, seq_to_gene: dict, uk: dict, roots: list[Path]) -> None:
    print("\n" + "=" * 88)
    print("SECTION 4: STRICT HC-ONLY ORGAN PROTEOMIC AGING CLOCKS (0/9 ACCELERATED ORGANS)")
    print("=" * 88)
    organ_sets = build_organ_gene_sets(roots)
    if not organ_sets:
        print("  [Note] Pass --atlas-dir containing GTEx_v8_gene_median_tpm.gct.gz & rna_tissue_consensus.tsv.zip for full 9-organ split.")

    organs = ["Organismal"] + list(organ_sets.keys())

    # 4A. 3-Cohort Classic ME SomaScan 7k (Bergen + Cornell + Columbia)
    c7k = [c for c in ["Bergen", "Cornell", "Columbia"] if c in soma]
    if len(c7k) >= 2:
        shared_sids = sorted(set.intersection(*[set(soma[c]["expr"].columns) for c in c7k]) - QUARANTINE_SEQIDS)
        dfs_x, dfs_m, coh_arr = [], [], []
        for cn in c7k:
            m = soma[cn]["meta"]
            covs = [c for c in ["is_case", "age", "sex_F", "bmi", "global_med", "PF4", "PPBP", "CST3"] if c in m.columns]
            ok = m[covs].dropna().index
            dfs_x.append(soma[cn]["expr"].loc[ok, shared_sids])
            mm = m.loc[ok].copy()
            mm["cohort"] = cn
            dfs_m.append(mm)
            coh_arr.extend([cn] * len(ok))
        X_all = pd.concat(dfs_x, axis=0)
        M_all = pd.concat(dfs_m, axis=0)
        cohs_np = np.array(coh_arr)
        age_np = M_all["age"].to_numpy(dtype=float)
        case_np = M_all["is_case"].to_numpy(dtype=int)

        print(f"\n  [Classic ME/CFS 3-Cohort SomaScan 7k (N={len(M_all)}: ME={int(case_np.sum())}, HC={int((case_np==0).sum())}) — Ridge HC-Only]")
        n_accel = 0
        for org in organs:
            cols = shared_sids if org == "Organismal" else [s for s in shared_sids if seq_to_gene.get(s, "") in organ_sets[org]]
            if len(cols) < 5:
                continue
            clk = fit_hc_only_clock(X_all[cols], age_np, case_np, cohs_np, model_type="ridge")
            if not clk:
                continue
            M_all["_gap"] = clk["gap_corr"]
            per_r, used = [], []
            for cn in c7k:
                sub = M_all[M_all["cohort"] == cn]
                covs = [c for c in ["sex_F", "bmi", "site2", "site3", "global_med", "PF4", "PPBP", "CST3"] if c in sub.columns]
                per_r.append(ols_fit(sub["_gap"], sub["is_case"], sub[covs], scale_y=False, binary_x=True))
                used.append(cn)
            mt = meta_fe_re(per_r, used)
            tost_p = float(max(stats.norm.cdf((mt["fe_b"] - 1.5) / mt["fe_se"]), stats.norm.sf((mt["fe_b"] + 1.5) / mt["fe_se"])))
            if mt["fe_b"] > 0 and mt["fe_p"] < 0.05:
                n_accel += 1
            print(
                f"    {org:21s} (p={len(cols):4d}) | HC_OOF r={clk['hc_r']:.3f} MAE={clk['hc_mae']:4.1f}y | "
                f"M4 AgeGap={mt['fe_b']:+.2f}y (SE={mt['fe_se']:.2f}, p={mt['fe_p']:.4f}, TOST±1.5y p={tost_p:.2e})"
            )
        print(f"    -> Accelerated organs (Gap > 0, p < 0.05): {n_accel}/{len(organs)}")

    # 4B. Separated UK Olink Explore 3072 Pure Long COVID (Zenodo 14772494)
    if uk:
        um, uex = uk["meta"], uk["expr"]
        covs = [c for c in ["is_case", "age", "sex_F", "bmi", "plate2", "plate3", "global_med", "PF4", "PPBP", "CST3"] if c in um.columns]
        ok = um[covs].dropna().index
        um_c = um.loc[ok].copy()
        uex_c = uex.loc[ok].drop(columns=[c for c in ["UNLOADING_4PROT"] if c in uex.columns])
        valid_cols = [c for c in uex_c.columns if uex_c[c].isna().mean() <= 0.25]
        uex_c = uex_c[valid_cols]
        age_u = um_c["age"].to_numpy(dtype=float)
        case_u = um_c["is_case"].to_numpy(dtype=int)
        coh_u = np.array(["UK_Olink"] * len(um_c))

        for mtype in ["ridge", "elasticnet"]:
            print(f"\n  [UK Olink 3072 Pure Long COVID (N={len(um_c)}: LC={int(case_u.sum())}, HC={int((case_u==0).sum())}) — {mtype.title()} HC-Only]")
            n_accel = 0
            for org in organs:
                cols = valid_cols if org == "Organismal" else [c for c in valid_cols if str(c).upper() in organ_sets[org]]
                if len(cols) < 5:
                    continue
                clk = fit_hc_only_clock(uex_c[cols], age_u, case_u, coh_u, model_type=mtype)
                if not clk:
                    continue
                cov_m4 = [c for c in ["sex_F", "bmi", "plate2", "plate3", "global_med", "PF4", "PPBP", "CST3"] if c in um_c.columns]
                r = ols_fit(clk["gap_corr"], case_u, um_c[cov_m4], scale_y=False, binary_x=True)
                if r["beta"] > 0 and r["p"] < 0.05:
                    n_accel += 1
                print(
                    f"    {org:21s} (p={len(cols):4d}) | HC_OOF r={clk['hc_r']:.3f} MAE={clk['hc_mae']:4.1f}y | "
                    f"M4 AgeGap={r['beta']:+.2f}y (SE={r['se']:.2f}, p={r['p']:.4f})"
                )
            print(f"    -> Accelerated organs (Gap > 0, p < 0.05): {n_accel}/{len(organs)}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce disuse-orthogonal proteomics, female HAMP/ferritin, lipids/C6-DC:C11, and organ clocks.")
    ap.add_argument("--data-dir", type=Path, action="append", default=[], help="Generic root directory containing raw cohort files (repeatable).")
    ap.add_argument("--mapmecfs-dir", type=Path, action="append", default=[], help="Authorized mapMECFS download root(s).")
    ap.add_argument("--bergen-dir", type=Path, action="append", default=[], help="Directory containing Bergen Hoel 2021 / 2026 supplements.")
    ap.add_argument("--uk-olink-dir", type=Path, action="append", default=[], help="Directory containing UK Olink 3072 Pure LC (Zenodo 14772494).")
    ap.add_argument("--metabolomics-dir", type=Path, action="append", default=[], help="Directory containing BioMapAI / Metabolomics Workbench / Appelman files.")
    ap.add_argument("--atlas-dir", type=Path, action="append", default=[], help="Directory containing public GTEx v8 & HPA consensus files for organ clocks.")
    args = ap.parse_args()

    roots = list(args.data_dir) + list(args.mapmecfs_dir) + list(args.bergen_dir) + list(args.uk_olink_dir) + list(args.metabolomics_dir) + list(args.atlas_dir)
    if not roots:
        ap.error("Provide at least one raw cohort directory (--mapmecfs-dir, --bergen-dir, --uk-olink-dir, --metabolomics-dir, --atlas-dir, or --data-dir).")

    soma, seq_to_gene, uk = load_proteomics(roots)
    run_proteomics_orthogonality(soma, uk)
    run_female_hamp_and_ferritin(soma, seq_to_gene, uk)
    run_lipids_choline_c6dc(roots)
    run_organ_clocks(soma, seq_to_gene, uk, roots)


if __name__ == "__main__":
    main()
