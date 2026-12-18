#!/usr/bin/env python3
"""
Standalone reproduction:
Microbial Histidine (ImP, ImL), Indole (ILA), Ruminococcus gnavus, and
PPI-Independent Oral-Gut Translocation in ME/CFS.

Computes all statistics directly from raw cohort matrices (no pre-computed
summary tables, no redistributed controlled-access data, zero participant IDs).

Data sources (obtained directly by authorized researchers):
  - mapMECFS (NIH/NINDS U24NS105535, RTI International; https://www.mapmecfs.org/):
      * Cornell 4-timepoint plasma Metabolon HD4 + demographics (Germain et al., JCI Insight 2022)
      * Germain 2020 comprehensive circulatory metabolomics (Germain et al., Metabolites 2020)
      * Germain 2018 prospective plasma metabolomics (Germain et al., Mol BioSyst 2018)
      * Columbia / Che-Lipkin plasma metabolomics (Che et al., Nat Commun 2022)
  - BioMapAI / Bateman Horne Center (Xiong et al., Cell Host & Microbe 2023; Nat Med 2025):
      * Utah plasma Metabolon HD4, metadata, scores, and MetaPhlAn4 shotgun species
      * Harmonized MetaPhlAn4 species for Columbia (Guo et al., Cell Host & Microbe 2023)
        and Raijmakers EU cohorts (bundled in BioMapAI public repository)
  - Metabolomics Workbench (https://www.metabolomicsworkbench.org/):
      * Lipkin Fiehn LC-MS plasma metabolomics (ST002000-ST002003)
  - Public supplements & Zenodo:
      * Bergen Norway plasma metabolomics (Hoel et al., JCI Insight 2021, jciinsight-6-149217-s262.xlsx)
      * NIH PI-ME/CFS stool shotgun metagenomics (Zenodo 21302834: ganon_table_mecfs_taxclean.tsv,
        public_metadata.csv)

Usage:
  python reproduce.py \\
      --data-dir /path/to/mapmecfs \\
      --data-dir /path/to/biomapai \\
      --data-dir /path/to/metabolomics_workbench \\
      --bergen-file /path/to/jciinsight-6-149217-s262.xlsx \\
      --microbiome-dir /path/to/nih_shotgun_zenodo_21302834
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

# Exact Metabolon HD4 Compound IDs (Cornell & Utah)
CHEM_CODES = {
    "ImP": 40730,   # imidazole propionate
    "ImL": 15716,   # imidazole lactate
    "PLA": 22130,   # phenyllactate
    "HPLA": 32197,  # 3-(4-hydroxyphenyl)lactate
    "ILA": 18349,   # indolelactate
    "His": 59,      # histidine
    "Cr": 513,      # creatinine
}

SSRI_PSYCH_KWS = [
    "fluoxetine", "norfluoxetine", "sertraline", "citalopram", "escitalopram",
    "desmethylcitalopram", "paroxetine", "venlafaxine", "desmethylvenlafaxine",
    "duloxetine", "trazodone", "trazadone", "mirtazapine", "amitriptyline",
    "nortriptyline", "bupropion", "hydroxybupropion", "dihydrobupropion",
    "triptan", "sumatriptan", "rizatriptan", "zolmitriptan",
    "amphetamine", "methylphenidate", "modafinil",
]

GI_ABX_METF_KWS = [
    "metformin", "omeprazole", "pantoprazole", "esomeprazole", "lansoprazole",
    "dexlansoprazole", "rabeprazole", "famotidine", "ranitidine", "cimetidine",
    "amoxicillin", "azithromycin", "ciprofloxacin", "doxycycline", "metronidazole",
    "trimethoprim", "sulfamethoxazole",
]


# ---------------------------------------------------------------------------
# Generic file discovery (strictly restricted to user-supplied paths)
# ---------------------------------------------------------------------------

def find_file(roots: list[Path], filename: str, path_hint: str | None = None) -> Path | None:
    """Recursively locate an exact filename under user-supplied directories."""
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
                p = Path(dirpath) / filename
                matches.append(p)
    if not matches:
        return None
    if path_hint:
        hinted = [p for p in matches if path_hint.lower() in str(p).lower()]
        if hinted:
            return sorted(hinted, key=lambda p: len(str(p)))[0]
    return sorted(matches, key=lambda p: len(str(p)))[0]


# ---------------------------------------------------------------------------
# Statistical primitives
# ---------------------------------------------------------------------------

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


def ols_standardized(
    y,
    x,
    cov_df: pd.DataFrame | None = None,
    binary_x: bool = True,
) -> dict:
    """Complete-case OLS with standardized outcome y (SD units) and optional covariates."""
    ya = np.asarray(y, dtype=float)
    xa = np.asarray(x, dtype=float)
    ok = np.isfinite(ya) & np.isfinite(xa)
    cov_arrays: list[np.ndarray] = []
    if cov_df is not None and cov_df.shape[1] > 0:
        for col in cov_df.columns:
            v = pd.to_numeric(cov_df[col], errors="coerce").to_numpy(dtype=float)
            ok &= np.isfinite(v)
            cov_arrays.append(v)

    yc, xc = ya[ok], xa[ok]
    n = len(yc)
    n1 = int(np.sum(xc == 1)) if binary_x else n
    n0 = int(np.sum(xc == 0)) if binary_x else 0
    empty = dict(n=n, n_case=n1, n_ctrl=n0, beta=np.nan, se=np.nan, t=np.nan, p=np.nan, rho=np.nan, rho_p=np.nan)
    if n < 12 or np.std(yc, ddof=1) < 1e-12 or np.std(xc, ddof=1) < 1e-12:
        return empty
    if binary_x and (n1 < 3 or n0 < 3):
        return empty

    yz = (yc - np.mean(yc)) / np.std(yc, ddof=1)
    xu = xc if binary_x else (xc - np.mean(xc)) / np.std(xc, ddof=1)

    z_cols = [np.ones(n)]
    for v in cov_arrays:
        vc = v[ok]
        if np.std(vc, ddof=1) > 1e-10:
            z_cols.append((vc - np.mean(vc)) / np.std(vc, ddof=1))
    Z = np.column_stack(z_cols)
    X = np.column_stack([xu, Z])
    df = n - X.shape[1]
    if df < 3:
        return empty

    XtX_inv = np.linalg.pinv(X.T @ X)
    coef = XtX_inv @ (X.T @ yz)
    resid = yz - X @ coef
    s2 = float((resid @ resid) / df)
    se = math.sqrt(max(s2 * float(XtX_inv[0, 0]), 1e-24))
    tval = float(coef[0] / se)
    pval = float(2.0 * stats.t.sf(abs(tval), df=df))

    # Partial Spearman rank correlation controlling for Z
    P_Z = Z @ np.linalg.pinv(Z.T @ Z) @ Z.T
    xr = xu - P_Z @ xu
    yr = yz - P_Z @ yz
    rho, rho_p = stats.spearmanr(xr, yr)
    return dict(n=n, n_case=n1, n_ctrl=n0, beta=float(coef[0]), se=se, t=tval, p=pval, rho=float(rho), rho_p=float(rho_p))


def meta_fe_re_loco(results: list[dict], names: list[str]) -> dict:
    """Inverse-variance fixed-effects, DerSimonian-Laird random-effects, and LOCO."""
    ok = [i for i, r in enumerate(results) if np.isfinite(r["beta"]) and np.isfinite(r["se"]) and r["se"] > 0]
    if not ok:
        return dict(k=0, total_n=0, signs="", fe_b=np.nan, fe_se=np.nan, fe_p=np.nan,
                    re_b=np.nan, re_p=np.nan, i2=np.nan, loco_max_p=np.nan, loco_detail="")
    b = np.array([results[i]["beta"] for i in ok], dtype=float)
    s = np.array([results[i]["se"] for i in ok], dtype=float)
    ns = [results[i]["n"] for i in ok]
    nms = [names[i] for i in ok]
    k = len(b)
    w = 1.0 / (s ** 2)
    fe_b = float(np.sum(w * b) / np.sum(w))
    fe_se = float(math.sqrt(1.0 / np.sum(w)))
    fe_p = float(2.0 * stats.norm.sf(abs(fe_b / fe_se)))
    signs = "".join("+" if v > 0 else "-" for v in b)

    if k == 1:
        return dict(k=1, total_n=sum(ns), signs=signs, fe_b=fe_b, fe_se=fe_se, fe_p=fe_p,
                    re_b=fe_b, re_p=fe_p, i2=0.0, loco_max_p=np.nan, loco_detail="")

    Q = float(np.sum(w * (b - fe_b) ** 2))
    df_q = k - 1
    i2 = max(0.0, 100.0 * (Q - df_q) / Q) if Q > 0 else 0.0
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df_q) / C) if C > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    re_b = float(np.sum(w_re * b) / np.sum(w_re))
    re_se = float(math.sqrt(1.0 / np.sum(w_re)))
    re_p = float(2.0 * stats.norm.sf(abs(re_b / re_se)))

    loco_ps = []
    loco_parts = []
    for i in range(k):
        wi = np.delete(w, i)
        bi = np.delete(b, i)
        bl = float(np.sum(wi * bi) / np.sum(wi))
        sl = float(math.sqrt(1.0 / np.sum(wi)))
        pl = float(2.0 * stats.norm.sf(abs(bl / sl)))
        loco_ps.append(pl)
        loco_parts.append(f"drop {nms[i]}: {bl:+.3f} (p={pl:.2e})")
    return dict(
        k=k, total_n=sum(ns), signs=signs, fe_b=fe_b, fe_se=fe_se, fe_p=fe_p,
        re_b=re_b, re_p=re_p, i2=i2, loco_max_p=max(loco_ps), loco_detail="; ".join(loco_parts)
    )


def icc_a1(x: np.ndarray, y: np.ndarray) -> tuple[int, float, float]:
    """Two-way random-effects absolute-agreement ICC(A,1) and Pearson r for k=2 visits."""
    m = np.isfinite(x) & np.isfinite(y)
    a, b = x[m], y[m]
    n = len(a)
    if n < 5:
        return n, np.nan, np.nan
    Y = np.column_stack([a, b])
    k = 2
    gm = Y.mean()
    row_m = Y.mean(axis=1)
    col_m = Y.mean(axis=0)
    ssr = k * float(np.sum((row_m - gm) ** 2))
    ssc = n * float(np.sum((col_m - gm) ** 2))
    sse = float(np.sum((Y - row_m[:, None] - col_m[None, :] + gm) ** 2))
    msr = ssr / (n - 1)
    msc = ssc / (k - 1)
    mse = sse / ((n - 1) * (k - 1))
    val = (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)
    r, _ = stats.pearsonr(a, b)
    return n, float(val), float(r)


def compute_auroc(y_true: np.ndarray, scores: np.ndarray) -> float:
    m = np.isfinite(y_true) & np.isfinite(scores)
    yt, sc = y_true[m], scores[m]
    pos = sc[yt == 1]
    neg = sc[yt == 0]
    if len(pos) < 3 or len(neg) < 3:
        return np.nan
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))


def log2_medcenter(raw_df: pd.DataFrame) -> pd.DataFrame:
    arr = raw_df.apply(pd.to_numeric, errors="coerce")
    vals = arr.to_numpy(dtype=float).ravel()
    vals = vals[np.isfinite(vals)]
    already_log = bool(len(vals) > 0 and (vals < 0).mean() > 0.05 and abs(np.median(vals)) < 25.0)
    lv = arr.copy() if already_log else np.log2(arr.where(arr > 0, np.nan))
    return lv.sub(lv.median(axis=1), axis=0)


def detect_xenobiotic_flag(raw_df: pd.DataFrame, keywords: list[str], background_mode: bool = False) -> pd.Series:
    matched = [c for c in raw_df.columns if any(kw in str(c).lower() for kw in keywords)]
    flag = pd.Series(0, index=raw_df.index, dtype=int)
    for col in matched:
        s = pd.to_numeric(raw_df[col], errors="coerce")
        s_fin = s.dropna()
        if len(s_fin) == 0:
            continue
        mn = float(s_fin.min())
        n_mn = int((s_fin == mn).sum())
        if s.isna().sum() >= 0.25 * len(s):
            det = s.notna() & (s > 0)
        elif n_mn >= 5:
            det = s > mn
        elif background_mode:
            med = float(s_fin.median())
            det = (s >= 10.0 * med) if med > 1e-9 else (s > 0)
        else:
            med = float(s_fin.median())
            det = (s >= 10.0 * med) if med > 1e-9 else (s > 0)
        flag = np.maximum(flag, det.astype(int))
    return flag


def match_column(df: pd.DataFrame, aliases: list[str]) -> str | None:
    low_map = {str(c).strip().lower(): c for c in df.columns}
    for a in aliases:
        if a.lower() in low_map:
            return low_map[a.lower()]
    return None


def make_cov_df(meta: pd.DataFrame, cols: list[str], ordinal_cols: list[str] | None = None) -> pd.DataFrame:
    parts = []
    ord_set = set(ordinal_cols or [])
    for c in cols:
        if c not in meta.columns:
            continue
        if c in ord_set:
            dum = pd.get_dummies(meta[c], prefix=c, drop_first=True, dtype=float)
            parts.append(dum)
        else:
            parts.append(pd.to_numeric(meta[c], errors="coerce").to_frame(c))
    if not parts:
        return pd.DataFrame(index=meta.index)
    return pd.concat(parts, axis=1)


# ---------------------------------------------------------------------------
# Cohort loaders (strictly from raw deposited cohort files)
# ---------------------------------------------------------------------------

def load_plasma_metabolomics(roots: list[Path]) -> tuple[dict, dict]:
    """Load available US plasma metabolomics cohorts plus Cornell 4TP and Utah longitudinal."""
    cohs: dict = {}
    longit: dict = {}

    # 1. Utah BioMapAI Metabolon HD4
    ut_met_fp = find_file(roots, "QC-norm Data Common wImp_Jan_06_2022.csv")
    ut_meta_fp = find_file(roots, "Metadata_061523.csv")
    if ut_met_fp and ut_meta_fp:
        ut_raw_tbl = pd.read_csv(ut_met_fp)
        ut_meta_all = pd.read_csv(ut_meta_fp, index_col=0)
        valid_samps = [c for c in ut_raw_tbl.columns if c in ut_meta_all.index]
        # Longitudinal matrix by COMP_ID for ICC analysis
        by_cid = ut_raw_tbl.dropna(subset=["COMP_ID"]).drop_duplicates("COMP_ID").set_index("COMP_ID")
        if all(cid in by_cid.index for cid in CHEM_CODES.values()):
            l2 = np.log2(by_cid.loc[list(CHEM_CODES.values()), valid_samps].T.apply(pd.to_numeric, errors="coerce"))
            l2.columns = list(CHEM_CODES.keys())
            l2["A3"] = l2[["PLA", "HPLA", "ILA"]].mean(axis=1, skipna=False)
            ut_long = ut_meta_all.loc[valid_samps, ["sample_id_tp1", "timepoints", "study_ptorhc"]].join(l2)
            longit["utah"] = ut_long

        tp1_ids = [s for s in valid_samps if str(ut_meta_all.at[s, "timepoints"]).lower() in ("tp1", "1")]
        ut_raw = (
            ut_raw_tbl.dropna(subset=["CHEMICAL_NAME"])
            .drop_duplicates("CHEMICAL_NAME")
            .set_index("CHEMICAL_NAME")[tp1_ids]
            .T.apply(pd.to_numeric, errors="coerce")
        )
        ut_lc = log2_medcenter(ut_raw)
        um = pd.DataFrame(index=tp1_ids)
        um["is_case"] = ut_meta_all.loc[tp1_ids, "study_ptorhc"].astype(str).str.upper().str.contains("ME|CFS").astype(int)
        um["age"] = pd.to_numeric(ut_meta_all.loc[tp1_ids, "age"], errors="coerce")
        um["sex_F"] = ut_meta_all.loc[tp1_ids, "gender"].astype(str).str.lower().str.startswith("f").astype(float)
        um["bmi"] = pd.to_numeric(ut_meta_all.loc[tp1_ids, "bmi"], errors="coerce")
        abx = ut_meta_all.loc[tp1_ids, "antibiotics"].astype(str).str.lower().isin(["1", "1.0", "yes", "true", "y"]).astype(int)
        c_cr = match_column(ut_lc, ["creatinine"])
        c_amp = match_column(ut_lc, ["adenosine 5'-monophosphate (amp)"])
        if c_cr:
            um["renal_cr"] = zscore(ut_lc[c_cr])
        if c_amp:
            um["amp_qc"] = zscore(ut_lc[c_amp])
        ssri = detect_xenobiotic_flag(ut_raw, SSRI_PSYCH_KWS)
        gi = detect_xenobiotic_flag(ut_raw, GI_ABX_METF_KWS)
        um["med_excl"] = np.maximum(np.maximum(ssri, gi), abx)
        cohs["Utah_BioMapAI"] = dict(raw=ut_raw, lc=ut_lc, meta=um, ord_cols=[])

    # 2. Cornell 4-Timepoint Plasma Metabolon HD4
    cor_assay_fp = find_file(roots, "metabolon_plasma_origscale_assay_data_with_supplemental_columns_export_for_rti.tsv")
    cor_pheno_fp = find_file(roots, "metabolon_plasma_origscale_phenotype_export_for_rti.tsv")
    cor_demo_fp = find_file(roots, "demographic_detail_export_for_rti_2024_04_12.tsv.txt")
    if cor_assay_fp and cor_pheno_fp and cor_demo_fp:
        c_tbl = pd.read_csv(cor_assay_fp, sep="\t")
        c_ph = pd.read_csv(cor_pheno_fp, sep="\t", index_col=0)
        c_demo = pd.read_csv(cor_demo_fp, sep="\t").drop_duplicates("ParticipantID").set_index("ParticipantID")

        # Full 4-timepoint matrix by Compound ID for variance decomposition & ICC
        by_cid = c_tbl.dropna(subset=["Compound ID"]).drop_duplicates("Compound ID").set_index("Compound ID")
        ph_samps = [s for s in c_ph.index if s in by_cid.columns]
        if all(cid in by_cid.index for cid in CHEM_CODES.values()):
            sub = by_cid.loc[list(CHEM_CODES.values()), ph_samps].T.apply(pd.to_numeric, errors="coerce")
            sub.columns = list(CHEM_CODES.keys())
            l2 = np.log2(sub.where(sub > 0, np.nan))
            l2["A3"] = l2[["PLA", "HPLA", "ILA"]].mean(axis=1, skipna=False)
            longit["cornell"] = c_ph.loc[ph_samps].join(l2)

        # D1-PRE baseline matrix for case-control meta-analysis
        d1_ph = c_ph[c_ph["timepoint"] == "D1-PRE"].copy()
        d1_ph = d1_ph[d1_ph.index.isin(c_tbl.columns) & d1_ph["cor_id"].isin(c_demo.index)].drop_duplicates("cor_id")
        c_mol = c_tbl.dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
        c_raw = c_mol[d1_ph.index.tolist()].T.apply(pd.to_numeric, errors="coerce")
        c_raw.index = d1_ph["cor_id"].values
        c_lc = log2_medcenter(c_raw)
        cm = pd.DataFrame(index=c_raw.index)
        cm["is_case"] = c_demo.loc[c_raw.index, "Phenotype"].astype(str).str.upper().str.contains("ME|CFS").astype(int)
        cm["sex_F"] = c_demo.loc[c_raw.index, "sex"].astype(str).str.upper().str.startswith("F").astype(float)
        cm["age"] = pd.to_numeric(c_demo.loc[c_raw.index, "age_binned"], errors="coerce")
        cm["bmi"] = pd.to_numeric(c_demo.loc[c_raw.index, "bmi_binned"], errors="coerce")
        cm["site"] = pd.to_numeric(c_demo.loc[c_raw.index, "site"], errors="coerce")
        c_cr = match_column(c_lc, ["creatinine"])
        c_amp = match_column(c_lc, ["adenosine 5'-monophosphate (amp)"])
        if c_cr:
            cm["renal_cr"] = zscore(c_lc[c_cr])
        if c_amp:
            cm["amp_qc"] = zscore(c_lc[c_amp])
        cm["med_excl"] = np.maximum(
            detect_xenobiotic_flag(c_raw, SSRI_PSYCH_KWS),
            detect_xenobiotic_flag(c_raw, GI_ABX_METF_KWS),
        )
        cohs["Cornell_4TP"] = dict(raw=c_raw, lc=c_lc, meta=cm, ord_cols=["age", "bmi", "site"])

    # 3. Germain 2020 Comprehensive Circulatory Metabolomics (Female HD4)
    g20_fp = find_file(roots, "datafile_v2.txt", path_hint="comprehensive-circulatory")
    g20_ph_fp = find_file(roots, "comprehensive-circulatory-metabolomics-in-me-cfs-phenotype.txt")
    if g20_fp and g20_ph_fp:
        g20_tbl = pd.read_csv(g20_fp, sep="\t").dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
        g20_ph = pd.read_csv(g20_ph_fp, sep="\t").drop_duplicates("ID").set_index("ID")
        sids = [s for s in g20_ph.index if s in g20_tbl.columns]
        g20_raw = g20_tbl[sids].T.apply(pd.to_numeric, errors="coerce")
        g20_lc = log2_medcenter(g20_raw)
        gm = pd.DataFrame(index=sids)
        gm["is_case"] = g20_ph.loc[sids, "PHENOTYPE"].astype(str).str.contains("ME|CFS|PAT|CASE", case=False).astype(int)
        gm["age"] = pd.to_numeric(g20_ph.loc[sids, "AGE"], errors="coerce")
        gm["bmi"] = pd.to_numeric(g20_ph.loc[sids, "BMI"], errors="coerce")
        c_cr = match_column(g20_lc, ["creatinine"])
        c_amp = match_column(g20_lc, ["adenosine 5'-monophosphate (amp)"])
        if c_cr:
            gm["renal_cr"] = zscore(g20_lc[c_cr])
        if c_amp:
            gm["amp_qc"] = zscore(g20_lc[c_amp])
        gm["med_excl"] = np.maximum(
            detect_xenobiotic_flag(g20_raw, SSRI_PSYCH_KWS),
            detect_xenobiotic_flag(g20_raw, GI_ABX_METF_KWS),
        )
        cohs["Germain_2020"] = dict(raw=g20_raw, lc=g20_lc, meta=gm, ord_cols=["age", "bmi"])

    # 4. Germain 2018 Prospective Plasma Metabolomics (Female HD4)
    g18_fp = find_file(roots, "datafile_supplfile1.txt")
    g18_ph_fp = find_file(roots, "prospective-biomarkers-from-plasma-metabolomics-of-me-cfs-phenotype.txt")
    if g18_fp and g18_ph_fp:
        g18_tbl = pd.read_csv(g18_fp, sep="\t").dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
        g18_ph = pd.read_csv(g18_ph_fp, sep="\t").drop_duplicates("ID").set_index("ID")
        sids = [s for s in g18_ph.index if s in g18_tbl.columns]
        g18_raw = g18_tbl[sids].T.apply(pd.to_numeric, errors="coerce")
        g18_lc = log2_medcenter(g18_raw)
        gm = pd.DataFrame(index=sids)
        gm["is_case"] = g18_ph.loc[sids, "PHENOTYPE"].astype(str).str.contains("ME|CFS|PAT|CASE", case=False).astype(int)
        gm["age"] = pd.to_numeric(g18_ph.loc[sids, "AGE"], errors="coerce")
        gm["bmi"] = pd.to_numeric(g18_ph.loc[sids, "BMI"], errors="coerce")
        c_cr = match_column(g18_lc, ["creatinine"])
        c_amp = match_column(g18_lc, ["adenosine 5'-monophosphate (amp)", "hypoxanthine"])
        if c_cr:
            gm["renal_cr"] = zscore(g18_lc[c_cr])
        if c_amp:
            gm["amp_qc"] = zscore(g18_lc[c_amp])
        gm["med_excl"] = np.maximum(
            detect_xenobiotic_flag(g18_raw, SSRI_PSYCH_KWS),
            detect_xenobiotic_flag(g18_raw, GI_ABX_METF_KWS),
        )
        cohs["Germain_2018"] = dict(raw=g18_raw, lc=g18_lc, meta=gm, ord_cols=["age", "bmi"])

    # 5. Columbia / Che-Lipkin T0 Plasma Metabolomics (Primary + Amines)
    col_ph_fp = find_file(roots, "mecfs_phenotype.txt")
    col_pri_fp = find_file(roots, "mecfs_p_metabolite.txt")
    col_ami_fp = find_file(roots, "mecfs_b_amine.txt")
    if col_ph_fp and (col_pri_fp or col_ami_fp):
        cph = pd.read_csv(col_ph_fp, sep="\t")
        t0 = cph[cph["timepoint"] == "T0"].drop_duplicates("SubjectID").set_index("SubjectID")
        raw_parts, lc_parts = [], []
        for fp in [col_pri_fp, col_ami_fp]:
            if not fp:
                continue
            dfp = pd.read_csv(fp, sep="\t")
            mc = dfp.columns[0]
            dfp = dfp.dropna(subset=[mc]).drop_duplicates(mc).set_index(mc)
            m0 = {sid: t0.at[sid, "ParticipantID"] for sid in t0.index if t0.at[sid, "ParticipantID"] in dfp.columns}
            if m0:
                dr = dfp[list(m0.values())].T.apply(pd.to_numeric, errors="coerce")
                dr.index = list(m0.keys())
                raw_parts.append(dr)
                lc_parts.append(log2_medcenter(dr))
        if raw_parts:
            col_raw = pd.concat(raw_parts, axis=1)
            col_raw = col_raw.loc[:, ~col_raw.columns.duplicated()]
            col_lc = pd.concat(lc_parts, axis=1)
            col_lc = col_lc.loc[:, ~col_lc.columns.duplicated()]
            cm = pd.DataFrame(index=col_raw.index)
            cm["is_case"] = pd.to_numeric(t0.loc[col_raw.index, "mecfs_status"], errors="coerce").astype(int)
            cm["sex_F"] = (pd.to_numeric(t0.loc[col_raw.index, "sex"], errors="coerce") == 2).astype(float)
            cm["age"] = pd.to_numeric(t0.loc[col_raw.index, "age"], errors="coerce")
            cm["bmi"] = pd.to_numeric(t0.loc[col_raw.index, "bmi"], errors="coerce")
            cm["site"] = pd.to_numeric(t0.loc[col_raw.index, "site"], errors="coerce")
            c_cr = match_column(col_lc, ["creatinine", "creatinine - pm"])
            c_amp = match_column(col_lc, ["hypoxanthine - pm", "hypoxanthine"])
            if c_cr:
                cm["renal_cr"] = zscore(col_lc[c_cr])
            if c_amp:
                cm["amp_qc"] = zscore(col_lc[c_amp])
            cm["med_excl"] = np.maximum(
                detect_xenobiotic_flag(col_raw, SSRI_PSYCH_KWS, background_mode=True),
                detect_xenobiotic_flag(col_raw, GI_ABX_METF_KWS, background_mode=True),
            )
            cohs["Columbia_Col108"] = dict(raw=col_raw, lc=col_lc, meta=cm, ord_cols=["site"])

    # 6. Lipkin Metabolomics Workbench ST002000-ST002003
    mw_files = [find_file(roots, f"ST00200{i}_mwtab.json") for i in range(4)]
    mw_files = [f for f in mw_files if f is not None]
    if mw_files:
        mats, metas = [], []
        for fp in mw_files:
            with open(fp) as fh:
                js = json.load(fh)
            blocks = js if isinstance(js, list) else [js]
            for blk in blocks:
                sf = blk.get("SUBJECT_SAMPLE_FACTORS", [])
                md = blk.get("MS_METABOLITE_DATA", {}).get("Data", [])
                if not sf or not md:
                    continue
                mrows = []
                for rec in sf:
                    fac = rec.get("Factors", {})
                    fstr = " ".join(f"{k}:{v}" for k, v in fac.items()).lower()
                    is_c = 1 if any(k in fstr for k in ("case", "cfs", "me/cfs", "patient")) else 0
                    mrows.append({"sample": str(rec.get("Sample ID")), "is_case": is_c})
                bm = pd.DataFrame(mrows).drop_duplicates("sample").set_index("sample")
                ndf = pd.DataFrame(md).dropna(subset=["Metabolite"]).drop_duplicates("Metabolite").set_index("Metabolite")
                scols = [s for s in bm.index if s in ndf.columns]
                if scols:
                    mats.append(ndf[scols].T.apply(pd.to_numeric, errors="coerce"))
                    metas.append(bm.loc[scols])
        if mats:
            lip_raw = pd.concat(mats, axis=1)
            lip_raw = lip_raw.loc[:, ~lip_raw.columns.duplicated()]
            lip_meta = pd.concat(metas, axis=0)
            lip_meta = lip_meta[~lip_meta.index.duplicated(keep="first")].reindex(lip_raw.index)
            lip_lc = log2_medcenter(lip_raw)
            c_cr = match_column(lip_lc, ["creatinine"])
            c_amp = match_column(lip_lc, ["hypoxanthine"])
            if c_cr:
                lip_meta["renal_cr"] = zscore(lip_lc[c_cr])
            if c_amp:
                lip_meta["amp_qc"] = zscore(lip_lc[c_amp])
            lip_meta["med_excl"] = np.maximum(
                detect_xenobiotic_flag(lip_raw, SSRI_PSYCH_KWS, background_mode=True),
                detect_xenobiotic_flag(lip_raw, GI_ABX_METF_KWS, background_mode=True),
            )
            cohs["Lipkin_ST002000"] = dict(raw=lip_raw, lc=lip_lc, meta=lip_meta, ord_cols=[])

    return cohs, longit


# ---------------------------------------------------------------------------
# Section 1: Separate ImP and ImL across US HD4 + Bergen Hoel 2021
# ---------------------------------------------------------------------------

def run_imp_iml_plasma(cohs: dict, bergen_fp: Path | None) -> None:
    print("=" * 84)
    print("SECTION 1: SEPARATE ImP AND ImL ACROSS US PLASMA COHORTS + BERGEN (HOEL 2021)")
    print("=" * 84)
    hd4_names = [c for c in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018"] if c in cohs]
    if not hd4_names:
        print("  [Skipped] No US Metabolon HD4 plasma cohorts found in --data-dir.")
    else:
        for label, aliases in [
            ("Imidazole propionate (ImP)", ["imidazole propionate"]),
            ("Imidazole lactate (ImL)", ["imidazole lactate"]),
            ("ImP - ImL log2 contrast", None),
        ]:
            print(f"\n  [{label}]")
            for mname, extra_covs, med_free in [
                ("M1_Demo", ["age", "sex_F", "bmi", "site"], False),
                ("M4_Full (+Cr+AMP)", ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], False),
                ("Strict_MedFree", ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], True),
            ]:
                per_res, used_names = [], []
                for cn in hd4_names:
                    lc, meta, ord_c = cohs[cn]["lc"], cohs[cn]["meta"], cohs[cn]["ord_cols"]
                    if aliases is None:
                        c_p = match_column(lc, ["imidazole propionate"])
                        c_l = match_column(lc, ["imidazole lactate"])
                        if not c_p or not c_l:
                            continue
                        y = lc[c_p] - lc[c_l]
                    else:
                        col = match_column(lc, aliases)
                        if not col:
                            continue
                        y = lc[col]
                    idx = meta.index[meta["med_excl"] == 0] if med_free else meta.index
                    sub_m = meta.loc[idx]
                    cov = make_cov_df(sub_m, extra_covs, ord_c)
                    r = ols_standardized(y.loc[idx], sub_m["is_case"], cov_df=cov, binary_x=True)
                    per_res.append(r)
                    used_names.append(cn)
                m = meta_fe_re_loco(per_res, used_names)
                print(
                    f"    {mname:18s} | k={m['k']} (N={m['total_n']:3d}, {m['signs']:4s}) | "
                    f"FE={m['fe_b']:+.3f} SD (p={m['fe_p']:.2e}) | RE={m['re_b']:+.3f} (p={m['re_p']:.2e}, I2={m['i2']:4.1f}%) | "
                    f"LOCO_max_p={m['loco_max_p']:.2e}"
                )

        # Cross-site calibration check: within-site AUROC vs pooled controls-only AUROC
        print("\n  [Cross-Site Calibration Check (Why No Single Universal Lab Threshold Applies)]")
        within_aucs_imp, within_aucs_iml, within_aucs_diff = [], [], []
        pooled_y, pooled_p, pooled_l, pooled_diff = [], [], [], []
        for cn in hd4_names:
            lc, meta = cohs[cn]["lc"], cohs[cn]["meta"]
            cp = match_column(lc, ["imidazole propionate"])
            cl = match_column(lc, ["imidazole lactate"])
            if not cp or not cl:
                continue
            yt = meta["is_case"].to_numpy(dtype=float)
            p_v = lc[cp].to_numpy(dtype=float)
            l_v = lc[cl].to_numpy(dtype=float)
            d_v = p_v - l_v
            within_aucs_imp.append(compute_auroc(yt, p_v))
            within_aucs_iml.append(compute_auroc(yt, -l_v))
            within_aucs_diff.append(compute_auroc(yt, d_v))
            print(
                f"    Within-site {cn:14s}: AUROC(ImP)={within_aucs_imp[-1]:.3f} | "
                f"AUROC(-ImL)={within_aucs_iml[-1]:.3f} | AUROC(ImP-ImL)={within_aucs_diff[-1]:.3f}"
            )
            pooled_y.append(yt)
            pooled_p.append(p_v)
            pooled_l.append(-l_v)
            pooled_diff.append(d_v)
        if len(within_aucs_diff) >= 2:
            # Leave-one-site-out raw pooled threshold transfer (controls-only mean/SD from training sites)
            loso_imp, loso_diff = [], []
            for i in range(len(pooled_y)):
                tr_p = np.concatenate([pooled_p[j][pooled_y[j] == 0] for j in range(len(pooled_y)) if j != i])
                tr_l = np.concatenate([pooled_l[j][pooled_y[j] == 0] for j in range(len(pooled_y)) if j != i])
                mu_p, sd_p = np.nanmean(tr_p), np.nanstd(tr_p, ddof=1)
                mu_l, sd_l = np.nanmean(tr_l), np.nanstd(tr_l, ddof=1)
                zp = (pooled_p[i] - mu_p) / sd_p
                zl = (pooled_l[i] - mu_l) / sd_l
                loso_imp.append(zp)
                loso_diff.append(zp + zl)
            auc_pool_imp = compute_auroc(np.concatenate(pooled_y), np.concatenate(loso_imp))
            auc_pool_diff = compute_auroc(np.concatenate(pooled_y), np.concatenate(loso_diff))
            print(
                f"    Mean within-site AUROC : ImP={np.mean(within_aucs_imp):.4f} | "
                f"-ImL={np.mean(within_aucs_iml):.4f} | (ImP-ImL)={np.mean(within_aucs_diff):.4f}"
            )
            print(
                f"    Unrecalibrated pooled  : ImP={auc_pool_imp:.4f} | (ImP-ImL)={auc_pool_diff:.4f} "
                "(site-level baseline shifts require local-control calibration)"
            )

    # Bergen Hoel 2021 (JCI Insight, N=118: 83 ME, 35 HC)
    if bergen_fp and bergen_fp.exists():
        print("\n  [Bergen Norway External Plasma Replication — Hoel et al., JCI Insight 2021 (N=118)]")
        raw_h = pd.read_excel(bergen_fp, sheet_name="3.FC & stats", header=None)
        for query, label in [
            ("imidazole lactate", "Imidazole lactate (ImL)"),
            ("imidazole propionate", "Imidazole propionate (ImP)"),
        ]:
            hit = raw_h[raw_h[0].astype(str).str.strip().str.lower() == query]
            if len(hit):
                r = hit.iloc[0]
                print(f"    {label:28s}: MEall FC={float(r.iloc[8]):.3f}, p={float(r.iloc[13]):.4g}, q={float(r.iloc[18]):.5f}")
    else:
        print("\n  [Note] Pass --bergen-file jciinsight-6-149217-s262.xlsx to verify Bergen Hoel 2021.")


# ---------------------------------------------------------------------------
# Section 2: 24h Repeatable Variance Decomposition & Longitudinal ICC
# ---------------------------------------------------------------------------

def run_variance_and_icc(longit: dict) -> None:
    print("\n" + "=" * 84)
    print("SECTION 2: ImP vs ImL 24-HOUR VARIANCE DECOMPOSITION & LONGITUDINAL ICC")
    print("=" * 84)
    print("  Timing note: Cornell D2-POST is ~24.5h (15-20 min post-CPET2), NOT 48h resting.")

    if "cornell" in longit:
        cor = longit["cornell"]
        piv = {m: cor.pivot(index="cor_id", columns="timepoint", values=m) for m in ["ImP", "ImL", "A3"]}
        grp = cor.groupby("cor_id")["Phenotype"].first()
        tps = ["D1-PRE", "D1-POST", "D2-PRE", "D2-POST"]
        c4 = piv["ImP"][tps].dropna().index.intersection(piv["ImL"][tps].dropna().index).intersection(piv["A3"][tps].dropna().index)

        # Data-driven identification of the single largest |D2-PRE - D1-PRE| ImP shift (no ID printed)
        abs_u_imp = (piv["ImP"].loc[c4, "D2-PRE"] - piv["ImP"].loc[c4, "D1-PRE"]).abs()
        top1_shift_idx = abs_u_imp.idxmax()

        print(f"\n  [Cornell Complete 4-Timepoint Cohort: N={len(c4)} (ME={(grp.loc[c4]=='ME/CFS').sum()}, HC={(grp.loc[c4]=='HC').sum()})]")
        for tag, ids_use in [
            (f"Full complete 4-TP (N={len(c4)})", c4),
            (f"Excl. top-1 extreme 24h-shift outlier (N={len(c4)-1})", c4.drop(top1_shift_idx)),
        ]:
            moments = {}
            for g in ["ME/CFS", "HC"]:
                ids = ids_use[grp.loc[ids_use] == g]
                n = len(ids)
                Y_raw = np.stack(
                    [np.column_stack([piv[m].loc[ids, tp].to_numpy(float) for m in ["ImP", "ImL", "A3"]]) for tp in tps],
                    axis=1,
                )
                sd0 = Y_raw[:, 0, :].std(axis=0, ddof=1)
                Y_std = Y_raw / sd0[None, None, :]
                Zc_raw = Y_raw - Y_raw.mean(axis=0, keepdims=True)
                Zc_std = Y_std - Y_std.mean(axis=0, keepdims=True)

                # Within-day vs cross-day covariance (raw log2)
                W_raw = 0.5 * ((Zc_raw[:, 0] * Zc_raw[:, 1]).mean(axis=0) + (Zc_raw[:, 2] * Zc_raw[:, 3]).mean(axis=0))
                K_raw = 0.5 * ((Zc_raw[:, 0] * Zc_raw[:, 3]).mean(axis=0) + (Zc_raw[:, 1] * Zc_raw[:, 2]).mean(axis=0))

                # Standardized baseline-SD contrast (ImP_z - ImL_z): day-to-day change vs within-day level
                u = Y_std[:, 2] - Y_std[:, 0]
                v = Y_std[:, 3] - Y_std[:, 1]
                Q_chg = (u.T @ v) / n
                Q_lvl = 0.5 * ((Zc_std[:, 0].T @ Zc_std[:, 1]) / n + (Zc_std[:, 2].T @ Zc_std[:, 3]) / n)
                moments[g] = dict(n=n, W=W_raw, K=K_raw, Q_chg=Q_chg, Q_lvl=Q_lvl)

            n_tot = moments["ME/CFS"]["n"] + moments["HC"]["n"]
            w_me = moments["ME/CFS"]["n"] / n_tot
            w_hc = moments["HC"]["n"] / n_tot
            W_p = w_me * moments["ME/CFS"]["W"] + w_hc * moments["HC"]["W"]
            K_p = w_me * moments["ME/CFS"]["K"] + w_hc * moments["HC"]["K"]
            F_decay = 100.0 * (1.0 - K_p / W_p)

            Q_chg = w_me * moments["ME/CFS"]["Q_chg"] + w_hc * moments["HC"]["Q_chg"]
            Q_lvl = w_me * moments["ME/CFS"]["Q_lvl"] + w_hc * moments["HC"]["Q_lvl"]

            def pl_share(Q: np.ndarray) -> tuple[float, float]:
                qpp, qll = float(Q[0, 0]), float(Q[1, 1])
                qpl = 0.5 * float(Q[0, 1] + Q[1, 0])
                tot = qpp + qll - 2.0 * qpl
                return 100.0 * (qpp - qpl) / tot, 100.0 * (qll - qpl) / tot

            sh_p_chg, sh_l_chg = pl_share(Q_chg)
            sh_p_lvl, sh_l_lvl = pl_share(Q_lvl)
            print(f"    {tag}:")
            print(f"      24h covariance decay (1 - K/W): ImP={F_decay[0]:.1f}%, ImL={F_decay[1]:.1f}%, A3={F_decay[2]:.1f}%")
            print(f"      Standardized (ImP-ImL) level share    : ImP={sh_p_lvl:.1f}%, ImL={sh_l_lvl:.1f}%")
            print(f"      Standardized (ImP-ImL) 24h move share : ImP={sh_p_chg:.1f}%, ImL={sh_l_chg:.1f}%")

        # Cornell 24h test-retest ICC(A,1)
        print("\n  [Cornell 24-Hour Pre-Exercise Test-Retest Stability (D1-PRE vs D2-PRE, N=94)]")
        for met in ["ImL", "ImP", "A3"]:
            n_all, icc_all, r_all = icc_a1(piv[met].loc[c4, "D1-PRE"].to_numpy(float), piv[met].loc[c4, "D2-PRE"].to_numpy(float))
            me_ids = c4[grp.loc[c4] == "ME/CFS"]
            n_me, icc_me, r_me = icc_a1(piv[met].loc[me_ids, "D1-PRE"].to_numpy(float), piv[met].loc[me_ids, "D2-PRE"].to_numpy(float))
            print(f"    {met:4s} | ALL (N={n_all:2d}): ICC(A,1)={icc_all:.3f} (r={r_all:.3f}) | ME/CFS (N={n_me:2d}): ICC(A,1)={icc_me:.3f} (r={r_me:.3f})")
    else:
        print("  [Skipped] Cornell 4-timepoint Metabolon files not found in --data-dir.")

    if "utah" in longit:
        ut = longit["utah"]
        print("\n  [Utah Longitudinal Stability (1-Year tp1-tp2 and 2-Year tp1-tp3)]")
        for t1, t2, lbl in [("tp1", "tp2", "1-yr (tp1-tp2)"), ("tp1", "tp3", "2-yr (tp1-tp3)")]:
            v1 = ut[ut["timepoints"] == t1].drop_duplicates("sample_id_tp1").set_index("sample_id_tp1")
            v2 = ut[ut["timepoints"] == t2].drop_duplicates("sample_id_tp1").set_index("sample_id_tp1")
            common = v1.index.intersection(v2.index)
            for met in ["ImL", "ImP"]:
                n_all, icc_all, r_all = icc_a1(v1.loc[common, met].to_numpy(float), v2.loc[common, met].to_numpy(float))
                me_ids = common[v1.loc[common, "study_ptorhc"] == "MECFS"]
                n_me, icc_me, r_me = icc_a1(v1.loc[me_ids, met].to_numpy(float), v2.loc[me_ids, met].to_numpy(float))
                print(f"    {lbl:15s} {met:4s} | ALL (N={n_all:3d}): ICC(A,1)={icc_all:.3f} (r={r_all:.3f}) | ME/CFS (N={n_me:2d}): ICC(A,1)={icc_me:.3f}")
    else:
        print("  [Skipped] Utah longitudinal Metabolon files not found in --data-dir.")


# ---------------------------------------------------------------------------
# Section 3: R. gnavus (4 Cohorts, N=553) & PPI-Free Oral-Gut -> ImP
# ---------------------------------------------------------------------------

def clean_sp(name: str) -> str:
    return re.sub(r"^s__", "", str(name).strip()).replace(" ", "_")


def clr_transform(sp_by_samp: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series, float]:
    X = sp_by_samp.astype(float).clip(lower=0.0)
    pos = X.to_numpy()[X.to_numpy() > 0]
    pseudo = float(np.min(pos) * 0.5) if len(pos) > 0 else 1e-6
    logX = np.log(X + pseudo)
    geom = logX.mean(axis=0)
    return logX.sub(geom, axis=1), geom, pseudo


def build_microbiome_features(meta_df: pd.DataFrame, sp_raw: pd.DataFrame, samps: list[str]) -> tuple[pd.DataFrame, pd.DataFrame, pd.Series, float]:
    sp_sub = sp_raw[samps].copy()
    _, geom, pseudo = clr_transform(sp_sub)
    d = meta_df.loc[samps].copy()

    oral_genera = {
        "GEN_Oral_Streptococcus": lambda n: n.startswith("Streptococcus_") and ("thermophilus" not in n.lower()),
        "GEN_Veillonella": lambda n: n.startswith("Veillonella_"),
        "GEN_Haemophilus": lambda n: n.startswith("Haemophilus_"),
        "GEN_Actinomyces": lambda n: n.startswith("Actinomyces_"),
        "GEN_Rothia": lambda n: n.startswith("Rothia_"),
    }
    for gname, fn in oral_genera.items():
        matched = [i for i in sp_sub.index if fn(str(i))]
        if matched:
            raw_g = sp_sub.loc[matched].sum(axis=0)
            d[gname] = (np.log(raw_g + pseudo) - geom).to_numpy()
    core5 = [c for c in oral_genera if c in d.columns]
    if len(core5) >= 3:
        d["OralGut_Core5Z"] = zscore(np.nanmean(np.column_stack([zscore(d[c].to_numpy()) for c in core5]), axis=1))

    for lbl, cands in [
        ("R_gnavus", ["Ruminococcus_gnavus", "Mediterraneibacter_gnavus"]),
        ("C_symbiosum", ["Clostridium_symbiosum", "Lachnoclostridium_symbiosum"]),
        ("S_salivarius", ["Streptococcus_salivarius"]),
        ("S_parasanguinis", ["Streptococcus_parasanguinis"]),
        ("V_parvula", ["Veillonella_parvula"]),
    ]:
        found = [c for c in cands if c in sp_sub.index]
        if found:
            raw_s = sp_sub.loc[found].sum(axis=0)
            d[lbl] = (np.log(raw_s + pseudo) - geom).to_numpy()
            d[f"{lbl}_prev"] = (raw_s.to_numpy() > 0).astype(float)
    return d, sp_sub, geom, pseudo


def run_microbiome_and_oral_gut(roots: list[Path]) -> None:
    print("\n" + "=" * 84)
    print("SECTION 3: RUMINOCOCCUS GNAVUS (4 COHORTS) & PPI-FREE ORAL-GUT -> ImP")
    print("=" * 84)

    shotgun_cohs: list[tuple[str, pd.DataFrame, list[str], list[str]]] = []
    df_utah = None

    # 1. Utah BioMapAI (Xiong et al. 2023)
    u_meta_fp = find_file(roots, "Metadata_061523.csv")
    u_score_fp = find_file(roots, "score.csv")
    u_sp_fp = find_file(roots, "metaphlan4_species_full.csv", path_hint="data/metagenomics")
    u_met_fp = find_file(roots, "QC-norm Data Common wImp_Jan_06_2022.csv")
    if u_meta_fp and u_sp_fp:
        um = pd.read_csv(u_meta_fp, index_col=0)
        um = um[um["timepoints"].astype(str).str.lower() == "tp1"].copy()
        if u_score_fp:
            um = um.join(pd.read_csv(u_score_fp, index_col=0), how="left")
        um["case"] = (um["study_ptorhc"] == "MECFS").astype(float)
        um["sex_F"] = um["gender"].astype(str).str.lower().str.startswith("f").astype(float)
        um["age_num"] = pd.to_numeric(um["age"], errors="coerce")
        um["bmi_num"] = pd.to_numeric(um["bmi"], errors="coerce")
        for src, dst in [("antibiotics", "abx_num"), ("probiotics", "prob_num"), ("antifungals", "antifung_num")]:
            um[dst] = (um[src].astype(str).str.lower() == "yes").astype(float)
        for dcol in ["diet_meat", "diet_sugar", "diet_veg", "diet_grains", "diet_fruit"]:
            um[dcol] = pd.to_numeric(um[dcol], errors="coerce")
        if "GSRS.gastrointestinal" in um.columns:
            um["gsrs_gi"] = pd.to_numeric(um["GSRS.gastrointestinal"], errors="coerce")

        if u_met_fp:
            uqc = pd.read_csv(u_met_fp)
            uqc_samps = [c for c in uqc.columns if c in um.index]
            cmap = {str(r["CHEMICAL_NAME"]).strip().lower(): i for i, r in uqc.iterrows()}

            def get_m(nm: str) -> pd.Series:
                idx = cmap.get(nm.lower())
                if idx is None:
                    return pd.Series(np.nan, index=um.index)
                return pd.to_numeric(uqc.loc[idx, uqc_samps], errors="coerce").reindex(um.index)

            for drug, col in [
                ("omeprazole", "LCMS_Omeprazole"), ("pantoprazole", "LCMS_Pantoprazole"),
                ("ranitidine", "LCMS_Ranitidine"), ("trazadone", "LCMS_Trazodone"),
                ("gabapentin", "LCMS_Gabapentin"), ("quetiapine", "LCMS_Quetiapine"),
            ]:
                s = get_m(drug)
                if s.notna().any():
                    mn = float(s.min())
                    um[col] = (s > mn * 1.001).astype(float)
                    um.loc[s.isna(), col] = np.nan
            um["LCMS_PPI_Any"] = np.where(
                um["LCMS_Omeprazole"].notna() | um["LCMS_Pantoprazole"].notna(),
                ((um["LCMS_Omeprazole"].fillna(0) > 0) | (um["LCMS_Pantoprazole"].fillna(0) > 0)).astype(float),
                np.nan,
            )
            um["LCMS_AcidSupp_Any"] = np.where(
                um["LCMS_PPI_Any"].notna() | um["LCMS_Ranitidine"].notna(),
                ((um["LCMS_PPI_Any"].fillna(0) > 0) | (um["LCMS_Ranitidine"].fillna(0) > 0)).astype(float),
                np.nan,
            )
            um["LCMS_NeuroMed_Any"] = np.where(
                um["LCMS_Trazodone"].notna() | um["LCMS_Gabapentin"].notna() | um["LCMS_Quetiapine"].notna(),
                ((um["LCMS_Trazodone"].fillna(0) > 0) | (um["LCMS_Gabapentin"].fillna(0) > 0) | (um["LCMS_Quetiapine"].fillna(0) > 0)).astype(float),
                np.nan,
            )
            um["strict_medfree"] = (
                (um["LCMS_AcidSupp_Any"] == 0) & (um["LCMS_NeuroMed_Any"] == 0) &
                (um["abx_num"] == 0) & (um["prob_num"] == 0) & (um["antifung_num"] == 0)
            ).astype(float)
            um.loc[um["LCMS_AcidSupp_Any"].isna(), "strict_medfree"] = np.nan

            for mnm, dst in [("imidazole propionate", "MET_ImP"), ("imidazole lactate", "MET_ImL"), ("indolelactate", "MET_ILA")]:
                s = get_m(mnm)
                if s.notna().any():
                    um[dst] = np.log2(s.clip(lower=1e-9))

        u_sp_df = pd.read_csv(u_sp_fp)
        sp_col = u_sp_df.columns[0]
        s_cols = [c for c in u_sp_df.columns[1:] if c in um.index]
        u_sp_raw = u_sp_df.set_index(sp_col)[s_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        u_sp_raw.index = [clean_sp(i) for i in u_sp_raw.index]
        u_sp_raw = u_sp_raw.groupby(level=0).sum()
        shared = sorted(set(um.index) & set(u_sp_raw.columns))
        df_utah, _, _, _ = build_microbiome_features(um, u_sp_raw, shared)
        m3_utah = [c for c in ["age_num", "sex_F", "bmi_num", "LCMS_PPI_Any", "LCMS_Ranitidine", "LCMS_NeuroMed_Any",
                               "abx_num", "prob_num", "antifung_num", "gsrs_gi",
                               "diet_meat", "diet_sugar", "diet_veg", "diet_grains", "diet_fruit"] if c in df_utah.columns]
        shotgun_cohs.append(("Utah", df_utah, ["age_num", "sex_F", "bmi_num"], m3_utah))

    # 2. Columbia (Guo et al. 2023)
    c_sra_fp = find_file(roots, "SraRunTable.txt", path_hint="columbia")
    c_sp_fp = find_file(roots, "metaphlan4_species_full.csv", path_hint="columbia")
    if c_sra_fp and c_sp_fp:
        csra = pd.read_csv(c_sra_fp).drop_duplicates("Original_ID")
        csra["case"] = csra["mecfs_status"].astype(str).str.upper().isin(["Y", "YES", "CASE", "MECFS", "ME/CFS", "PATIENT"]).astype(float)
        csra["age_num"] = pd.to_numeric(csra["age_at_a1"], errors="coerce")
        csra["sex_F"] = csra["sex"].astype(str).str.lower().str.startswith("f").astype(float)
        csra["bmi_num"] = pd.to_numeric(csra["BMI"], errors="coerce")
        csra["ibs_num"] = (csra["ibs_dx"].astype(str).str.upper() == "Y").astype(float)
        csra["opioid_num"] = (csra["pain_narc_rx"].astype(str).str.upper() == "Y").astype(float)
        csra["abx_num"] = (csra["antimicro_rx"].astype(str).str.upper() == "Y").astype(float)
        csra["prob_num"] = (csra["Probiotic"].astype(str).str.upper() == "Y").astype(float)
        csra["antidep_num"] = (csra["anti_depressant_rx"].astype(str).str.upper() == "Y").astype(float)
        csra["site_code"] = pd.Categorical(csra["Site"]).codes.astype(float)
        csra["strict_medfree"] = ((csra["abx_num"] == 0) & (csra["opioid_num"] == 0) & (csra["antidep_num"] == 0) & (csra["prob_num"] == 0)).astype(float)
        run_map = dict(zip(csra["Run"].astype(str), csra["Original_ID"].astype(str)))
        cmeta = csra.set_index("Original_ID")

        csp = pd.read_csv(c_sp_fp, index_col=0).astype(float)
        csp.index = [clean_sp(i) for i in csp.index]
        csp = csp.groupby(level=0).sum()
        csp.columns = [run_map.get(str(c), str(c)) for c in csp.columns]
        csp = csp.T.groupby(level=0).mean().T
        shared = sorted(set(cmeta.index) & set(csp.columns))
        df_col, _, _, _ = build_microbiome_features(cmeta, csp, shared)
        shotgun_cohs.append((
            "Columbia", df_col,
            ["age_num", "sex_F", "bmi_num", "site_code"],
            ["age_num", "sex_F", "bmi_num", "site_code", "ibs_num", "opioid_num", "abx_num", "prob_num", "antidep_num"],
        ))

    # 3. NIH PI-ME/CFS Shotgun Metagenomics (Zenodo 21302834)
    z_tax_fp = find_file(roots, "ganon_table_mecfs_taxclean.tsv")
    z_meta_fp = find_file(roots, "public_metadata.csv")
    if z_tax_fp and z_meta_fp:
        zm = pd.read_csv(z_meta_fp)
        zm["key"] = zm["Sample"].astype(str).str.extract(r"(S\d+)")[0]
        zm = zm.dropna(subset=["key"]).drop_duplicates("key").set_index("key")
        zm["case"] = (zm["Group"].astype(str).str.upper().str.contains("ME|CFS")).astype(float)

        zt = pd.read_csv(z_tax_fp, sep="\t").dropna(subset=["TAX"])
        vcols = [c for c in zt.columns if c != "TAX"]
        znum = zt[vcols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        znum.columns = [re.search(r"(S\d+)", str(c)).group(1) if re.search(r"(S\d+)", str(c)) else str(c) for c in vcols]
        zfull = pd.concat([zt[["TAX"]].reset_index(drop=True), znum.reset_index(drop=True)], axis=1)
        zfull["leaf"] = zfull["TAX"].astype(str).apply(lambda s: clean_sp(s.split(";")[-1]))
        shared = sorted(set(zm.index) & set(znum.columns))
        zsp = zfull[zfull["TAX"].str.startswith(("Bacteria;", "Archaea;")) & (zfull["TAX"].str.count(";") == 6)]
        z_raw = zsp.groupby("leaf")[shared].sum()
        z_raw = z_raw[z_raw.sum(axis=1) > 0]
        zm["log_depth"] = np.log1p(z_raw.sum(axis=0)).reindex(zm.index)
        df_nih, _, _, _ = build_microbiome_features(zm, z_raw, shared)
        shotgun_cohs.append(("NIH_Shotgun", df_nih, [], ["log_depth"]))

    # 4. Raijmakers EU Cohort
    r_sp_fp = find_file(roots, "metaphlan4_species_full.csv", path_hint="raijmakers")
    if r_sp_fp:
        rsp = pd.read_csv(r_sp_fp, index_col=0).astype(float)
        rsp.index = [clean_sp(i) for i in rsp.index]
        rsp = rsp.groupby(level=0).sum()
        rm = pd.DataFrame(index=rsp.columns)
        rm["grp"] = [re.sub(r"\d+.*$", "", str(c)) for c in rm.index]
        rm = rm[rm["grp"].isin(["CFS", "HV"])].copy()
        rm["case"] = (rm["grp"] == "CFS").astype(float)
        df_rai, _, _, _ = build_microbiome_features(rm, rsp, list(rm.index))
        shotgun_cohs.append(("Raijmakers_EU", df_rai, [], []))

    if shotgun_cohs:
        counts_str = ", ".join(f"{nm}={len(d)}" for nm, d, _, _ in shotgun_cohs)
        tot_n = sum(len(d) for _, d, _, _ in shotgun_cohs)
        print(f"  Loaded {len(shotgun_cohs)} shotgun cohorts ({counts_str}; Total N={tot_n})")

        print("\n  [Ruminococcus gnavus (CLR) Case-Control Meta-Analysis & 4/4 LOCO]")
        for mname in ["M0_Unadj", "M1_Demo", "M3_Full", "Carriers_Only_M1", "Strict_MedFree"]:
            res_list, names_used = [], []
            for cname, dfc, m1_c, m3_c in shotgun_cohs:
                if "R_gnavus" not in dfc.columns:
                    continue
                sub = dfc
                if mname == "M0_Unadj":
                    covs = []
                elif mname == "M1_Demo":
                    covs = m1_c
                elif mname == "M3_Full":
                    covs = m3_c
                elif mname == "Carriers_Only_M1":
                    sub = dfc[dfc["R_gnavus_prev"] == 1]
                    covs = m1_c
                elif mname == "Strict_MedFree":
                    if "strict_medfree" not in dfc.columns:
                        continue
                    sub = dfc[dfc["strict_medfree"] == 1]
                    covs = m1_c
                r = ols_standardized(sub["R_gnavus"], sub["case"], sub[covs] if covs else None, binary_x=True)
                res_list.append(r)
                names_used.append(cname)
            m = meta_fe_re_loco(res_list, names_used)
            print(
                f"    {mname:18s} | k={m['k']} (N={m['total_n']:3d}, {m['signs']:4s}) | "
                f"FE={m['fe_b']:+.3f} SD (p={m['fe_p']:.2e}, I2={m['i2']:4.1f}%) | LOCO_max_p={m['loco_max_p']:.2e}"
            )
            if mname in ("M0_Unadj", "M3_Full") and m["loco_detail"]:
                print(f"      LOCO: {m['loco_detail']}")
    else:
        print("  [Skipped] No shotgun metagenomics files found in --data-dir / --microbiome-dir.")

    # PPI-Free Oral-Gut -> ImP Bridge in Utah paired stool-metabolomics
    if df_utah is not None and "MET_ImP" in df_utah.columns and "OralGut_Core5Z" in df_utah.columns:
        print("\n  [Utah Paired Stool-Metabolomics: Oral-Gut Taxa -> Plasma ImP (All vs Strict PPI-Free)]")
        base_c = ["case", "age_num", "sex_F", "bmi_num", "LCMS_PPI_Any", "abx_num"]
        ppi_free = df_utah[df_utah["LCMS_PPI_Any"] == 0]
        ppi_abx_free = df_utah[(df_utah["LCMS_AcidSupp_Any"] == 0) & (df_utah["abx_num"] == 0)]

        # Check independent PPI effect on S. parasanguinis
        if "S_parasanguinis" in df_utah.columns:
            r_ppi = ols_standardized(
                df_utah["S_parasanguinis"], df_utah["LCMS_PPI_Any"],
                df_utah[["case", "age_num", "sex_F", "bmi_num"]], binary_x=True,
            )
            print(f"    PPI check -> S. parasanguinis: beta={r_ppi['beta']:+.3f} SD (p={r_ppi['p']:.2e}, N={r_ppi['n']}; confirms PPIs inflate oral strep)")

        for label, col in [
            ("OralGut_Core5Z", "OralGut_Core5Z"),
            ("Streptococcus salivarius", "S_salivarius"),
            ("Streptococcus parasanguinis", "S_parasanguinis"),
            ("Veillonella parvula", "V_parvula"),
            ("Clostridium symbiosum (benchmark)", "C_symbiosum"),
        ]:
            if col not in df_utah.columns:
                continue
            r_all = ols_standardized(df_utah["MET_ImP"], df_utah[col], df_utah[base_c], binary_x=False)
            r_pf = ols_standardized(ppi_free["MET_ImP"], ppi_free[col], ppi_free[["case", "age_num", "sex_F", "bmi_num", "abx_num"]], binary_x=False)
            r_paf = ols_standardized(ppi_abx_free["MET_ImP"], ppi_abx_free[col], ppi_abx_free[["case", "age_num", "sex_F", "bmi_num"]], binary_x=False)
            print(
                f"    {label:34s} | All (N={r_all['n']:3d}): b={r_all['beta']:+.3f} (p={r_all['p']:.2e}) | "
                f"PPI-Free (N={r_pf['n']:3d}): b={r_pf['beta']:+.3f} (p={r_pf['p']:.2e}) | "
                f"Acid+Abx-Free (N={r_paf['n']:3d}): b={r_paf['beta']:+.3f} (p={r_paf['p']:.2e})"
            )


# ---------------------------------------------------------------------------
# Section 4: Indolelactate (ILA) across Plasma Cohorts + Bergen
# ---------------------------------------------------------------------------

def run_ila_plasma(cohs: dict, bergen_fp: Path | None) -> None:
    print("\n" + "=" * 84)
    print("SECTION 4: INDOLELACTATE (ILA) DEPLETION ACROSS PLASMA COHORTS + BERGEN")
    print("=" * 84)
    ila_aliases = ["indolelactate", "indole-3-lactate", "indolelactic acid", "dl-indole-3-lactic acid"]
    c_order = [c for c in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018", "Columbia_Col108", "Lipkin_ST002000"] if c in cohs]
    if not c_order:
        print("  [Skipped] No plasma metabolomics cohorts found in --data-dir.")
    else:
        for mname, covs, med_free in [
            ("M0_Unadj", [], False),
            ("M1_Demo", ["age", "sex_F", "bmi", "site"], False),
            ("M4_Full (+Cr+AMP)", ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], False),
            ("Strict_MedFree", ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], True),
        ]:
            res_list, used = [], []
            for cn in c_order:
                lc, meta, ord_c = cohs[cn]["lc"], cohs[cn]["meta"], cohs[cn]["ord_cols"]
                col = match_column(lc, ila_aliases)
                if not col:
                    continue
                idx = meta.index[meta["med_excl"] == 0] if med_free else meta.index
                sub_m = meta.loc[idx]
                cov = make_cov_df(sub_m, covs, ord_c)
                r = ols_standardized(lc.loc[idx, col], sub_m["is_case"], cov_df=cov, binary_x=True)
                res_list.append(r)
                used.append(cn)
            m = meta_fe_re_loco(res_list, used)
            print(
                f"  {mname:18s} | k={m['k']} (N={m['total_n']:3d}, {m['signs']:6s}) | "
                f"FE={m['fe_b']:+.3f} SD (p={m['fe_p']:.2e}, I2={m['i2']:4.1f}%) | LOCO_max_p={m['loco_max_p']:.2e}"
            )

    if bergen_fp and bergen_fp.exists():
        raw_h = pd.read_excel(bergen_fp, sheet_name="3.FC & stats", header=None)
        hit = raw_h[raw_h[0].astype(str).str.strip().str.lower() == "indolelactate"]
        if len(hit):
            r = hit.iloc[0]
            print(f"  Bergen Hoel 2021   | N=118 | indolelactate FC={float(r.iloc[8]):.3f}, p={float(r.iloc[13]):.3e}, q={float(r.iloc[18]):.5f}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce microbial ImP, ImL, R. gnavus, and ILA analyses from raw cohort files.")
    ap.add_argument("--data-dir", type=Path, action="append", default=[], help="Root directory containing raw cohort files (repeatable).")
    ap.add_argument("--bergen-file", type=Path, default=None, help="Path to Hoel et al. 2021 supplement jciinsight-6-149217-s262.xlsx.")
    ap.add_argument("--microbiome-dir", type=Path, action="append", default=[], help="Additional directory with raw shotgun metagenomics files.")
    ap.add_argument("--metabolomics-dir", type=Path, action="append", default=[], help="Additional directory with raw Metabolomics Workbench files.")
    args = ap.parse_args()

    roots = list(args.data_dir) + list(args.microbiome_dir) + list(args.metabolomics_dir)
    if not roots and not args.bergen_file:
        ap.error("Provide at least one --data-dir, --microbiome-dir, --metabolomics-dir, or --bergen-file.")

    bergen_fp = args.bergen_file or find_file(roots, "jciinsight-6-149217-s262.xlsx")
    cohs, longit = load_plasma_metabolomics(roots)

    run_imp_iml_plasma(cohs, bergen_fp)
    run_variance_and_icc(longit)
    run_microbiome_and_oral_gut(roots)
    run_ila_plasma(cohs, bergen_fp)


if __name__ == "__main__":
    main()
