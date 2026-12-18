#!/usr/bin/env python3
"""
Standalone reproduction:
Resting-Plasma Null Checks and Confound Audits for Eight Widely Discussed Biomarker Panels
Across Raw Multi-Cohort Proteomics & Metabolomics Matrices.

Scope note: Resting bulk-plasma/serum protein and metabolite concentrations test average
baseline systemic differences only; they do not directly test fluorescence-microscopy
microclots, acute-flare tryptase, or single-cell/patch-clamp assays.

Panels evaluated LIVE from raw cohort files (gracefully skipping any cohort directory not passed):
  1. Microclots / Hypercoagulability / Fibrinolysis / Complement (71 markers)
  2. Commercial "Mold / CIRS" Panel (MMP9 opposite-sign; TGFB1/PAI-1/VEGF platelet-release)
  3. "Leaky Gut / LPS Endotoxemia" & Bile-Acid Malabsorption (LBP, sCD14, I-FABP, FGF19, Citrulline)
  4. "Bradykinin Storm" (KNG1, KLKB1, ACE, ACE2, SERPING1, F12, CPB2)
  5. Systemic MCAS / Basal Tryptase (TPSAB1, TPSB2, KIT, KITLG, FCER1A, AOC1, HNMT)
  6. Steroidome / Systemic Cortisol Starvation (Cortisol, Cortisone, DHEA-S, Pregnenolone-S)
  7. Peripheral Serotonin Depletion in Classic ME (SERT-SSRI/SNRI & PF4/PPBP platelet deconstruction)
  8. Out-of-Sample Category-I / II / III Amino Acid Depletion (Fluge & Mella 2016 replication check)

Zero redistributed controlled-access data, zero hardcoded local paths, zero participant IDs.

Data sources (obtained directly by authorized researchers):
  - mapMECFS (NIH/NINDS U24NS105535, RTI International; https://www.mapmecfs.org/):
      * Cornell SomaScan 7k, Metabolon HD4, Demographics
      * Columbia / Che-Lipkin SomaScan 7k, Amines, Primary Metabolites, Lipids, Phenotype
      * NIH PI-ME/CFS SomaScan 1.3k, Demographics
      * Germain 2020 & Germain 2018 Metabolon HD4
  - BioMapAI / Bateman Horne Center (Xiong et al., Nat Med 2025):
      * Utah Metabolon HD4 (QC-norm Data Common wImp_Jan_06_2022.csv), Metadata_061523.csv
  - Metabolomics Workbench: ST002000-ST002003 (Lipkin/Che), ST000450 (Naviaux)
  - Public supplements & Zenodo:
      * Bergen Hoel et al. 2026 SomaScan 7k (hoel_mmc2.xlsx)
      * Bergen Hoel et al. 2021 Metabolon HD4 (jciinsight-6-149217-s262.xlsx)
      * UK Olink Explore 3072 Pure Long COVID (Liew et al., Nat Immunol 2025; Zenodo 14772494)

Usage:
  python reproduce.py \\
      --mapmecfs-dir /path/to/mapmecfs \\
      --bergen-dir /path/to/bergen \\
      --uk-olink-dir /path/to/zenodo_14772494 \\
      --metabolomics-dir /path/to/biomapai_and_mw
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
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CORNELL_AGE_BIN_MIDPOINTS = {1.0: 26.5, 2.0: 40.5, 3.0: 50.5, 4.0: 63.0}

# Known cross-reactive or artifactual SomaScan SeqIds excluded from clean proteomics aggregation
QUARANTINE_SEQIDS = {
    "2768-56", "8376-25", "2953-31", "3032-11", "3521-16", "4914-10",
    "14056-4", "8036-75", "15693-9", "22985-160", "4383-97", "16746-12",
    "3484-60", "4162-54", "8239-223",
}
CROSS_REACTIVE_NOTES = {
    "3024-18": "SERPINF2 SomaScan aptamer cross-reacts with LCAT; inspect UK Olink SERPINF2",
}

QC_SEQIDS = {"PF4": "2697-7", "PPBP": "4544-4", "CST3": "2609-59"}

MICROCLOT_MODULES = {
    "Coagulation": [
        "FGA", "FGB", "FGG", "F2", "F5", "F7", "F8", "F9", "F10", "F11", "F12",
        "F13A1", "F13B", "PROC", "PROS1", "SERPINC1", "SERPIND1", "TFPI", "THBD",
        "PROCR", "KLKB1", "KNG1", "SERPING1",
    ],
    "Fibrinolysis": [
        "SERPINF2", "SERPINE1", "PLAT", "PLAU", "PLAUR", "PLG", "CPB2",
        "VWF", "ADAMTS13", "HRG", "ANXA2",
    ],
    "Platelet": [
        "PF4", "PPBP", "SELP", "GP1BA", "THBS1", "PDGFB", "TGFB1", "BDNF",
        "CD40LG", "CLEC1B", "GP6",
    ],
    "Complement": [
        "C1QA", "C1QC", "C1R", "C1S", "C2", "C3", "C4A", "C5", "C6", "C7",
        "C8A", "C8B", "C8G", "C9", "CFB", "CFD", "CFH", "CFI", "CFP",
        "MBL2", "MASP1", "CD55", "CD59", "C4BPA", "C4BPB", "VTN", "CLU",
    ],
}

CIRS_GENES = [
    ("MMP9", "+1 (claimed UP)"),
    ("TGFB1", "+1 (claimed UP; plt-released)"),
    ("SERPINE1", "+1 (PAI-1 claimed UP; plt-released)"),
    ("VEGFA", "-1/+1 (plt-released)"),
    ("C4A", "+1 (claimed UP)"),
    ("C3", "+1 (claimed UP)"),
    ("VIP", "-1 (claimed DOWN)"),
    ("POMC", "-1 (MSH precursor claimed DOWN)"),
    ("AVP", "-1 (ADH claimed DOWN)"),
    ("VWF", "0 (claimed abnormal)"),
]

LEAKY_GUT_GENES = ["LBP", "CD14", "FABP2", "HP", "TFF3", "FGF19"]
BRADYKININ_GENES = ["KNG1", "KLKB1", "ACE", "ACE2", "SERPING1", "F12", "CPB2", "PRCP"]
MCAS_GENES = ["TPSAB1", "TPSB2", "KIT", "KITLG", "FCER1A", "AOC1", "HNMT", "IL4", "IL5", "IL13", "CCL11"]

STEROID_ALIASES = {
    "Cortisol": ["cortisol"],
    "Cortisone": ["cortisone"],
    "Corticosterone": ["corticosterone"],
    "DHEA_S": ["dehydroepiandrosterone sulfate (dhea-s)", "dehydroisoandrosterone sulfate", "dehydroisoandrosterone 3-sulfate"],
    "Pregnenolone_Sulfate": ["pregnenolone sulfate"],
}

EXOG_STEROID_KWS = ["prednisone", "prednisolone", "dexamethasone", "hydrocortisone", "fluticasone", "budesonide", "methylprednisolone"]

PURE_SERT_SSRI_SNRI = [
    "fluoxetine", "norfluoxetine", "sertraline", "desmethylsertraline",
    "citalopram", "escitalopram", "desmethylcitalopram", "paroxetine",
    "fluvoxamine", "venlafaxine", "o-desmethylvenlafaxine", "desvenlafaxine", "duloxetine",
]

FLUGE_AA_ALIASES = {
    "Alanine": ["alanine", "l-alanine", "alanine - ba", "alanine - pm"],
    "Glycine": ["glycine"],
    "Serine": ["serine", "l-serine", "serine - ba", "serine - pm"],
    "Threonine": ["threonine", "l-threonine", "threonine - ba", "threonine - pm"],
    "Cysteine": ["cysteine", "l-cysteine"],
    "Proline": ["proline", "l-proline", "proline - ba", "proline - pm"],
    "Histidine": ["histidine", "l-histidine"],
    "Leucine": ["leucine", "l-leucine", "leucine - ba", "leucine - pm"],
    "Isoleucine": ["isoleucine", "l-isoleucine", "isoleucine - ba", "isoleucine - pm"],
    "Valine": ["valine", "l-valine"],
    "Lysine": ["lysine", "l-lysine", "lysine - ba", "lysine - pm"],
    "Phenylalanine": ["phenylalanine", "l-phenylalanine", "phenylalanine - ba", "phenylalanine - pm"],
    "Tyrosine": ["tyrosine", "l-tyrosine", "tyrosine - ba", "tyrosine - pm"],
    "Tryptophan": ["tryptophan", "l-tryptophan", "tryptophan - ba", "tryptophan - pm"],
    "Glutamate": ["glutamate", "glutamic acid", "l-glutamic acid", "glutamic acid - ba", "glutamic acid - pm"],
    "Glutamine": ["glutamine", "l-glutamine", "glutamine - ba", "glutamine - pm"],
    "Aspartate": ["aspartate", "aspartic acid", "l-aspartic acid", "aspartic acid - ba", "aspartic acid - pm"],
    "Asparagine": ["asparagine", "l-asparagine"],
}

FLUGE_COMPOSITES = {
    "CatI_7AA_PDH": ["Alanine", "Glycine", "Serine", "Threonine", "Cysteine", "Proline", "Histidine"],
    "CatI_6AA_NoCys": ["Alanine", "Glycine", "Serine", "Threonine", "Proline", "Histidine"],
    "CatII_7AA_KetoBCAA": ["Leucine", "Isoleucine", "Valine", "Lysine", "Phenylalanine", "Tyrosine", "Tryptophan"],
    "CatIII_4AA_TCA": ["Glutamate", "Glutamine", "Aspartate", "Asparagine"],
}


# ---------------------------------------------------------------------------
# Generic utilities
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
        return (v - 2.0) if "<" in s else ((v + 3.0) if (">" in s or "+" in s) else v)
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


def tost_p_norm(beta: float, se: float, bound: float = 0.25) -> float:
    if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
        return np.nan
    return float(max(stats.norm.cdf((beta - bound) / se), stats.norm.sf((beta + bound) / se)))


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


def detect_xeno(raw_df: pd.DataFrame, kws: list[str], bg: bool = False) -> tuple[pd.Series, list[str]]:
    cols = [c for c in raw_df.columns if any(k in str(c).lower() for k in kws)]
    flag = pd.Series(0, index=raw_df.index, dtype=int)
    used_cols = []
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
        if int(det.sum()) > 0:
            used_cols.append(col)
            flag = np.maximum(flag, det.astype(int))
    return flag, used_cols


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


def meta_fe_re(results: list[dict]) -> dict:
    ok = [r for r in results if np.isfinite(r["beta"]) and np.isfinite(r["se"]) and r["se"] > 0]
    if not ok:
        return dict(k=0, n_me=0, n_hc=0, signs="", fe_b=np.nan, fe_se=np.nan, fe_p=np.nan,
                    re_b=np.nan, re_p=np.nan, i2=np.nan, loco_max_p=np.nan, tost=np.nan)
    b = np.array([r["beta"] for r in ok], dtype=float)
    s = np.array([r["se"] for r in ok], dtype=float)
    w = 1.0 / (s ** 2)
    fe_b = float(np.sum(w * b) / np.sum(w))
    fe_se = float(math.sqrt(1.0 / np.sum(w)))
    fe_p = float(2.0 * stats.norm.sf(abs(fe_b / fe_se)))
    signs = "".join("+" if v > 0 else "-" for v in b)
    n_me = sum(int(r.get("n_me", 0)) for r in ok)
    n_hc = sum(int(r.get("n_hc", 0)) for r in ok)
    if len(b) == 1:
        return dict(k=1, n_me=n_me, n_hc=n_hc, signs=signs, fe_b=fe_b, fe_se=fe_se, fe_p=fe_p,
                    re_b=fe_b, re_p=fe_p, i2=0.0, loco_max_p=fe_p, tost=tost_p_norm(fe_b, fe_se))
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
                re_b=re_b, re_p=re_p, i2=i2, loco_max_p=max(loco_ps), tost=tost_p_norm(fe_b, fe_se))


# ---------------------------------------------------------------------------
# Raw cohort loaders (Proteomics + Metabolomics)
# ---------------------------------------------------------------------------

def load_proteomics(roots: list[Path]) -> tuple[dict, dict, dict]:
    soma: dict = {}
    seq_to_gene: dict[str, str] = {}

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
        bm["global_med"] = b_expr.median(axis=1)
        soma["Bergen"] = dict(expr=b_expr, meta=bm)

    c_assay_fp = find_file(roots, "somalogic_fully_normalized_assay_data_export_for_rti.tsv")
    c_pheno_fp = find_file(roots, "somalogic_fully_normalized_phenotype_export_for_rti.tsv")
    c_demo_fp = find_file(roots, "demographic_detail_export_for_rti_2024_04_12.tsv.txt")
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
        cm["age"] = pd.to_numeric(c_demo.loc[c_expr.index, "age_binned"], errors="coerce").map(CORNELL_AGE_BIN_MIDPOINTS)
        cm["bmi"] = pd.to_numeric(c_demo.loc[c_expr.index, "bmi_binned"], errors="coerce")
        st = pd.to_numeric(c_demo.loc[c_expr.index, "site"], errors="coerce")
        cm["site2"] = (st == 2).astype(float)
        cm["site3"] = (st == 3).astype(float)
        cm["global_med"] = c_expr.median(axis=1)
        soma["Cornell"] = dict(expr=c_expr, meta=cm)

    col_prot_fp = find_file(roots, "mecfs_protein.txt")
    col_ph_fp = find_file(roots, "mecfs_phenotype.txt")
    if col_prot_fp and col_ph_fp:
        col_raw = pd.read_csv(col_prot_fp, sep="\t")
        col_raw["sid"] = col_raw["Molecule"].map(norm_seqid)
        col_raw = col_raw.dropna(subset=["sid"]).drop_duplicates("sid").set_index("sid")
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
        soma["Columbia"] = dict(expr=col_expr, meta=cm)

    n_sp_fp = find_file(roots, "datafile-somalogic-plasma-dataset.tsv")
    n_demo_fp = find_file(roots, "datafile-demographics-dataset.csv")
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
        soma["NIH"] = dict(expr=n_expr, meta=nm)

    for obj in soma.values():
        ex, m = obj["expr"], obj["meta"]
        for g, sid in QC_SEQIDS.items():
            if sid in ex.columns:
                m[g] = ex[sid].to_numpy(dtype=float)
        if "PF4" in m.columns and "PPBP" in m.columns:
            m["plt_proxy"] = zscore(0.5 * (zscore(m["PF4"]) + zscore(m["PPBP"])))

    # Separated UK Olink 3072 Pure Long COVID (Zenodo 14772494)
    uk: dict = {}
    uk_meta_fp = find_file(roots, "meta_UKsamples.csv")
    uk_p1_fp = find_file(roots, "plate1_olink.csv")
    if uk_meta_fp and uk_p1_fp:
        norm_uk = lambda s: re.sub(r"^([A-Za-z]+)0*(\d+)$", r"\1\2", str(s).strip().upper())
        uk_dir = uk_p1_fp.parent
        uk_m_raw = pd.read_csv(uk_meta_fp)
        uk_m_raw["SampleID"] = uk_m_raw["SampleID"].map(norm_uk)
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
            uk_long["SampleID"] = uk_long["SampleID"].map(norm_uk)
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
            if "PF4" in um.columns and "PPBP" in um.columns:
                um["plt_proxy"] = zscore(0.5 * (zscore(um["PF4"]) + zscore(um["PPBP"])))
            uk = dict(expr=uk_wide, meta=um)

    return soma, seq_to_gene, uk


def load_metabolomics(roots: list[Path]) -> dict:
    cohs: dict = {}

    u_met_fp = find_file(roots, "QC-norm Data Common wImp_Jan_06_2022.csv")
    u_meta_fp = find_file(roots, "Metadata_061523.csv")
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
        for col_n, aliases in [("renal_cr", ["creatinine"]), ("amp_qc", ["adenosine 5'-monophosphate (amp)"])]:
            mc = match_col(ulc, aliases)
            if mc:
                um[col_n] = zscore(ulc[mc])
        cohs["Utah_BioMapAI"] = dict(raw=uraw, lc=ulc, meta=um, ord_cols=[], bg=False)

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
        for col_n, aliases in [("renal_cr", ["creatinine"]), ("amp_qc", ["adenosine 5'-monophosphate (amp)"])]:
            mc = match_col(clc, aliases)
            if mc:
                cm[col_n] = zscore(clc[mc])
        cohs["Cornell_4TP"] = dict(raw=craw, lc=clc, meta=cm, ord_cols=["age", "bmi", "site"], bg=False)

    g20_p = find_file(roots, "datafile_v2.txt", path_hint="comprehensive-circulatory")
    g20_ph = find_file(roots, "comprehensive-circulatory-metabolomics-in-me-cfs-phenotype.txt")
    if g20_p and g20_ph:
        tp = pd.read_csv(g20_p, sep="\t").dropna(subset=["Molecule"]).drop_duplicates("Molecule").set_index("Molecule")
        ph = pd.read_csv(g20_ph, sep="\t").drop_duplicates("ID").set_index("ID")
        sids = [s for s in ph.index if s in tp.columns]
        raw_p = tp[sids].T.apply(pd.to_numeric, errors="coerce")
        lc_p = log2_medcenter(raw_p)
        gm = pd.DataFrame(index=sids)
        gm["is_case"] = ph.loc[sids, "PHENOTYPE"].astype(str).str.contains("ME|CFS|PAT|CASE", case=False).astype(int)
        gm["sex_F"] = 1.0  # Germain 2020 is an all-female cohort
        gm["age"] = pd.to_numeric(ph.loc[sids, "AGE"], errors="coerce")
        gm["bmi"] = pd.to_numeric(ph.loc[sids, "BMI"], errors="coerce")
        for col_n, aliases in [("renal_cr", ["creatinine"]), ("amp_qc", ["adenosine 5'-monophosphate (amp)"])]:
            mc = match_col(lc_p, aliases)
            if mc:
                gm[col_n] = zscore(lc_p[mc])
        cohs["Germain_2020"] = dict(raw=raw_p, lc=lc_p, meta=gm, ord_cols=["age", "bmi"], bg=False)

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
        gm["sex_F"] = 1.0  # Germain 2018 is an all-female cohort
        gm["age"] = pd.to_numeric(ph.loc[sids, "AGE"], errors="coerce")
        gm["bmi"] = pd.to_numeric(ph.loc[sids, "BMI"], errors="coerce")
        for col_n, aliases in [("renal_cr", ["creatinine"]), ("amp_qc", ["adenosine 5'-monophosphate (amp)", "hypoxanthine"])]:
            mc = match_col(lc_p, aliases)
            if mc:
                gm[col_n] = zscore(lc_p[mc])
        cohs["Germain_2018"] = dict(raw=raw_p, lc=lc_p, meta=gm, ord_cols=["age", "bmi"], bg=False)

    col_ph_fp = find_file(roots, "mecfs_phenotype.txt")
    col_files = [f for f in (find_file(roots, fn) for fn in ("mecfs_b_amine.txt", "mecfs_p_metabolite.txt", "mecfs_c_lipid.txt")) if f]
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
            for col_n, aliases in [("renal_cr", ["creatinine", "creatinine - pm"]), ("amp_qc", ["hypoxanthine - pm", "hypoxanthine"])]:
                mc = match_col(col_lc, aliases)
                if mc:
                    cm[col_n] = zscore(col_lc[mc])
            cohs["Columbia_Col108"] = dict(raw=col_raw, lc=col_lc, meta=cm, ord_cols=["site"], bg=True)

    for cname, fnames in [
        ("Lipkin_ST002000", [f"ST00200{i}_mwtab.json" for i in range(4)]),
        ("Naviaux_ST000450", ["mwtab.json", "ST000450_mwtab.json"]),
    ]:
        fps = [f for f in (find_file(roots, fn) for fn in fnames) if f]
        if cname == "Naviaux_ST000450" and len(fps) > 1:
            fps = [fps[0]]
        if not fps:
            continue
        mats, metas = [], []
        for fp in fps:
            with open(fp) as fh:
                js = json.load(fh)
            for blk in (js if isinstance(js, list) else [js]):
                sf = blk.get("SUBJECT_SAMPLE_FACTORS", [])
                md = blk.get("MS_METABOLITE_DATA", {}).get("Data", [])
                if not sf or not md:
                    continue
                rows_m = []
                for rec in sf:
                    fac = rec.get("Factors", {})
                    fstr = " ".join(f"{k}:{v}" for k, v in fac.items()).lower()
                    is_c = 1 if any(k in fstr for k in ("case", "cfs", "me/cfs", "patient")) else 0
                    sex_f = 1.0 if ("female" in fstr or (":f" in fstr and "male" not in fstr)) else (0.0 if "male" in fstr else np.nan)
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
            for col_n, aliases in [("renal_cr", ["creatinine"]), ("amp_qc", ["hypoxanthine", "amp"])]:
                mc = match_col(mlc, aliases)
                if mc:
                    mmeta[col_n] = zscore(mlc[mc])
            cohs[cname] = dict(raw=mraw, lc=mlc, meta=mmeta, ord_cols=[], bg=True)

    return cohs


def gene_series_soma(obj: dict, seq_to_gene: dict[str, str], gene: str) -> pd.Series | None:
    ex = obj["expr"]
    sids = [s for s in ex.columns if seq_to_gene.get(s, "") == gene and s not in QUARANTINE_SEQIDS]
    if not sids:
        return None
    arr = np.nanmean(np.vstack([zscore(ex[s]) for s in sids]), axis=0)
    return pd.Series(arr, index=ex.index)


def eval_protein_gene(soma: dict, seq_to_gene: dict, uk: dict, gene: str, adjust_plt: bool = True) -> tuple[dict, dict | None]:
    c_order = [c for c in ["Bergen", "Cornell", "Columbia", "NIH"] if c in soma]
    res_l = []
    for cn in c_order:
        y = gene_series_soma(soma[cn], seq_to_gene, gene)
        if y is None:
            continue
        m = soma[cn]["meta"]
        base = ["age", "sex_F", "bmi", "site2", "site3"]
        if adjust_plt:
            if gene in ("PF4", "PPBP"):
                base += ["CST3", "global_med"]
            else:
                base += ["PF4", "PPBP", "CST3"]
        covs = [c for c in base if c in m.columns]
        res_l.append(ols_fit(y, m["is_case"], m[covs], scale_y=True, binary_x=True))
    mt = meta_fe_re(res_l)

    uk_res = None
    if uk and gene in uk["expr"].columns:
        um = uk["meta"]
        base_u = ["age", "sex_F", "bmi", "plate2", "plate3", "global_med"]
        if adjust_plt and gene not in ("PF4", "PPBP"):
            base_u += ["PF4", "PPBP", "CST3"]
        elif adjust_plt:
            base_u += ["CST3"]
        uk_res = ols_fit(uk["expr"][gene], um["is_case"], um[[c for c in base_u if c in um.columns]])
    return mt, uk_res


def hoel_hd4_lookup(hoel_fp: Path | None, pattern: str, exact: bool = False) -> tuple[float, float, float] | None:
    if not hoel_fp:
        return None
    rh = pd.read_excel(hoel_fp, sheet_name="3.FC & stats", header=None)
    s0 = rh[0].astype(str).str.strip().str.lower()
    hit = rh[s0 == pattern.lower()] if exact else rh[s0.str.contains(pattern.lower(), na=False)]
    if not len(hit):
        return None
    r = hit.iloc[0]
    return float(r.iloc[8]), float(r.iloc[13]), float(r.iloc[18])


# ---------------------------------------------------------------------------
# Eight resting-plasma null & confound checks
# ---------------------------------------------------------------------------

def audit_1_microclots(soma: dict, seq_to_gene: dict, uk: dict) -> None:
    print("=" * 90)
    print("PANEL 1: MICROCLOTS, HYPERCOAGULABILITY, FIBRINOLYSIS & COMPLEMENT (71 MARKERS)")
    print("=" * 90)
    if not soma:
        print("  [Skipped] No SomaScan cohorts loaded.")
        return
    all_genes = [g for gl in MICROCLOT_MODULES.values() for g in gl]
    seen, unique_genes = set(), []
    for g in all_genes:
        if g not in seen:
            seen.add(g)
            unique_genes.append(g)

    rows = []
    for g in unique_genes:
        mt, ukr = eval_protein_gene(soma, seq_to_gene, uk, g, adjust_plt=True)
        if mt["k"] > 0:
            rows.append(dict(
                gene=g, k=mt["k"], signs=mt["signs"], beta=mt["fe_b"], se=mt["fe_se"],
                p=mt["fe_p"], loco_p=mt["loco_max_p"], tost=mt["tost"],
                uk_b=ukr["beta"] if ukr else np.nan, uk_p=ukr["p"] if ukr else np.nan,
            ))
    df = pd.DataFrame(rows)
    df["q_bh"] = bh_fdr(df["p"])
    # Check how many non-cross-reactive coag/fibrinolysis/platelet/complement markers survive FDR < 0.05 & LOCO < 0.05
    n_fdr = int(((df["q_bh"] < 0.05) & (df["loco_p"] < 0.05)).sum())
    n_tost = int((df["tost"] < 0.05).sum())
    print(f"  Assayed across 4 Classic ME SomaScan cohorts: {len(df)} unique genes | Surviving M4_Full BH-q<0.05 & LOCO<0.05: {n_fdr}/{len(df)}")
    print(f"  Statistically equivalent to null (TOST |d|<0.25 SD, p<0.05): {n_tost}/{len(df)}")
    print("  Representative Microclot/Coagulation/Complement Markers (M4_Full +PF4+PPBP+CST3):")
    for g in ["FGA", "FGB", "FGG", "F2", "VWF", "PLG", "PLAT", "SERPINE1", "SERPINF2", "C3", "C4A", "PF4", "PPBP"]:
        sub = df[df["gene"] == g]
        if not len(sub):
            continue
        r = sub.iloc[0]
        uk_s = f"{r['uk_b']:+.3f} (p={r['uk_p']:.3f})" if np.isfinite(r["uk_b"]) else "N/A"
        note = " [SomaScan 3024-18 LCAT cross-reactive -> use UK Olink]" if g == "SERPINF2" else ""
        print(f"    {g:10s} | 4-ME k={int(r['k'])} {r['signs']:4s} FE={r['beta']:+.3f} (p={r['p']:.3f}, q={r['q_bh']:.3f}, TOST={r['tost']:.3f}) | UK-LC={uk_s}{note}")


def audit_2_cirs_mold(soma: dict, seq_to_gene: dict, uk: dict) -> None:
    print("\n" + "=" * 90)
    print("PANEL 2: COMMERCIAL 'MOLD / CIRS' PANEL (OPPOSITE-SIGN MMP9 & PLATELET-RELEASE ARTIFACTS)")
    print("=" * 90)
    if not soma:
        print("  [Skipped] No SomaScan cohorts loaded.")
        return
    for g, claim in CIRS_GENES:
        m1, _ = eval_protein_gene(soma, seq_to_gene, uk, g, adjust_plt=False)
        m4, ukr = eval_protein_gene(soma, seq_to_gene, uk, g, adjust_plt=True)
        # Pooled platelet correlation r_plt across SomaScan cohorts
        r_plts = []
        for obj in soma.values():
            y = gene_series_soma(obj, seq_to_gene, g)
            if y is not None and "plt_proxy" in obj["meta"].columns:
                ok = y.notna() & obj["meta"]["plt_proxy"].notna()
                if ok.sum() >= 15:
                    r_plts.append(float(stats.pearsonr(y[ok], obj["meta"].loc[ok, "plt_proxy"])[0]))
        r_p = float(np.mean(r_plts)) if r_plts else np.nan
        uk_s = f"{ukr['beta']:+.3f} (p={ukr['p']:.3f})" if (ukr and np.isfinite(ukr["beta"])) else "N/A"
        if m4["k"] == 0:
            print(f"  {g:9s} | Claim: {claim:34s} | 4-ME: not assayed on SomaScan | UK-LC={uk_s}")
        else:
            print(
                f"  {g:9s} | Claim: {claim:34s} | r_plt={r_p:+.2f} | "
                f"M1={m1['fe_b']:+.3f} (p={m1['fe_p']:.2e}) -> M4={m4['fe_b']:+.3f} (p={m4['fe_p']:.2e}) | UK-LC={uk_s}"
            )


def audit_3_leaky_gut_lps(soma: dict, seq_to_gene: dict, uk: dict, met: dict, hoel_fp: Path | None) -> None:
    print("\n" + "=" * 90)
    print("PANEL 3: 'LEAKY GUT / LPS ENDOTOXEMIA' & BILE-ACID MALABSORPTION (PROTEOMICS + CITRULLINE)")
    print("=" * 90)
    if soma:
        for g in LEAKY_GUT_GENES:
            mt, ukr = eval_protein_gene(soma, seq_to_gene, uk, g, adjust_plt=True)
            uk_s = f"{ukr['beta']:+.3f} (p={ukr['p']:.3f})" if (ukr and np.isfinite(ukr["beta"])) else "N/A"
            print(
                f"  {g:8s} | 4-ME k={mt['k']} {mt['signs']:4s} FE={mt['fe_b']:+.3f} (p={mt['fe_p']:.4f}, TOST±0.25={mt['tost']:.3f}) | UK-LC={uk_s}"
            )
    if met:
        res_l = []
        for cn in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018", "Columbia_Col108", "Lipkin_ST002000", "Naviaux_ST000450"]:
            if cn not in met:
                continue
            lc, meta, ord_c = met[cn]["lc"], met[cn]["meta"], met[cn]["ord_cols"]
            col = match_col(lc, ["citrulline", "l-citrulline", "citrulline - ba", "citrulline - pm"])
            if not col:
                continue
            covs = make_cov_df(meta, ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], ord_c)
            res_l.append(ols_fit(lc[col], meta["is_case"], covs))
        mt = meta_fe_re(res_l)
        print(
            f"  Plasma Citrulline (US M4_Full, k={mt['k']} {mt['signs']}, N={mt['n_me']+mt['n_hc']}): "
            f"FE={mt['fe_b']:+.3f} SD (p={mt['fe_p']:.4f}, I2={mt['i2']:.1f}%, TOST±0.25={mt['tost']:.4f})"
        )
    hb = hoel_hd4_lookup(hoel_fp, "citrulline", exact=True)
    if hb:
        print(f"  Bergen Hoel 2021 Citrulline (N=118): FC={hb[0]:.3f}, p={hb[1]:.4f}, q={hb[2]:.4f}")


def audit_4_bradykinin(soma: dict, seq_to_gene: dict, uk: dict) -> None:
    print("\n" + "=" * 90)
    print("PANEL 4: 'BRADYKININ STORM' (KNG1, KLKB1, ACE, ACE2, SERPING1, F12, CPB2, PRCP)")
    print("=" * 90)
    if not soma:
        print("  [Skipped] No SomaScan cohorts loaded.")
        return
    for g in BRADYKININ_GENES:
        mt, ukr = eval_protein_gene(soma, seq_to_gene, uk, g, adjust_plt=True)
        uk_s = f"{ukr['beta']:+.3f} (p={ukr['p']:.3f})" if (ukr and np.isfinite(ukr["beta"])) else "N/A"
        if mt["k"] == 0:
            print(f"  {g:9s} | 4-ME: quarantined/not assayed on SomaScan              | UK-LC={uk_s}")
        else:
            print(f"  {g:9s} | 4-ME k={mt['k']} {mt['signs']:4s} FE={mt['fe_b']:+.3f} (p={mt['fe_p']:.4f}, TOST±0.25={mt['tost']:.3f}) | UK-LC={uk_s}")


def audit_5_mcas(soma: dict, seq_to_gene: dict, uk: dict) -> None:
    print("\n" + "=" * 90)
    print("PANEL 5: SYSTEMIC MCAS / BASAL TRYPTASE & HISTAMINE METABOLISM")
    print("=" * 90)
    if not soma:
        print("  [Skipped] No SomaScan cohorts loaded.")
        return
    for g in MCAS_GENES:
        mt, ukr = eval_protein_gene(soma, seq_to_gene, uk, g, adjust_plt=True)
        uk_s = f"{ukr['beta']:+.3f} (p={ukr['p']:.3f})" if (ukr and np.isfinite(ukr["beta"])) else "N/A"
        print(f"  {g:8s} | 4-ME k={mt['k']} {mt['signs']:4s} FE={mt['fe_b']:+.3f} (p={mt['fe_p']:.4f}, TOST±0.25={mt['tost']:.3f}) | UK-LC={uk_s}")
    print("  Caveat: Resting cross-sectional proteomics cannot replace acute-flare serum tryptase or TPSAB1 ddPCR for HaT.")


def audit_6_steroidome(met: dict, hoel_fp: Path | None) -> None:
    print("\n" + "=" * 90)
    print("PANEL 6: STEROIDOME / SYSTEMIC CORTISOL STARVATION (PLASMA METABOLOMICS)")
    print("=" * 90)
    if not met and not hoel_fp:
        print("  [Skipped] No metabolomics files loaded.")
        return
    for sname, aliases in STEROID_ALIASES.items():
        res_all, res_clean = [], []
        for cn in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018"]:
            if cn not in met:
                continue
            raw, lc, meta, ord_c = met[cn]["raw"], met[cn]["lc"], met[cn]["meta"], met[cn]["ord_cols"]
            col = match_col(lc, aliases)
            if not col:
                continue
            covs = make_cov_df(meta, ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], ord_c)
            res_all.append(ols_fit(lc[col], meta["is_case"], covs))
            exog_flag, _ = detect_xeno(raw, EXOG_STEROID_KWS, bg=met[cn]["bg"])
            idx_c = meta.index[exog_flag == 0]
            res_clean.append(ols_fit(lc.loc[idx_c, col], meta.loc[idx_c, "is_case"], make_cov_df(meta.loc[idx_c], ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], ord_c)))
        mt_a = meta_fe_re(res_all)
        mt_c = meta_fe_re(res_clean)
        hb = hoel_hd4_lookup(hoel_fp, aliases[0], exact=True)
        b_s = f" | Bergen Hoel FC={hb[0]:.3f} (p={hb[1]:.3f}, q={hb[2]:.3f})" if hb else ""
        print(
            f"  {sname:21s} | US M4 k={mt_a['k']} {mt_a['signs']:4s} FE={mt_a['fe_b']:+.3f} (p={mt_a['fe_p']:.4f}, TOST={mt_a['tost']:.3f}) | "
            f"ExogSteroid-Free FE={mt_c['fe_b']:+.3f} (p={mt_c['fe_p']:.4f}){b_s}"
        )


def audit_7_serotonin_wong(met: dict, soma: dict, hoel_fp: Path | None) -> None:
    print("\n" + "=" * 90)
    print("PANEL 7: PERIPHERAL SEROTONIN DEPLETION (WONG 2023) — SSRI/SNRI & PLATELET DECONSTRUCTION")
    print("=" * 90)
    if not met and not hoel_fp:
        print("  [Skipped] No metabolomics files loaded.")
        return

    res_all, res_ssri_free, res_ssri_eff = [], [], []
    for cn in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018", "Columbia_Col108", "Lipkin_ST002000"]:
        if cn not in met:
            continue
        raw, lc, meta, ord_c = met[cn]["raw"], met[cn]["lc"], met[cn]["meta"], met[cn]["ord_cols"]
        col = match_col(lc, ["serotonin", "serotonin - ba", "serotonin - pm"])
        if not col:
            continue
        s_flag, s_cols = detect_xeno(raw, PURE_SERT_SSRI_SNRI, bg=met[cn]["bg"])
        me_ssri = int(((meta["is_case"] == 1) & (s_flag == 1)).sum())
        me_n = int((meta["is_case"] == 1).sum())
        hc_ssri = int(((meta["is_case"] == 0) & (s_flag == 1)).sum())
        hc_n = int((meta["is_case"] == 0).sum())
        _, p_fish = stats.fisher_exact([[me_ssri, me_n - me_ssri], [hc_ssri, hc_n - hc_ssri]])

        # Direct SSRI/SNRI effect on log2 serotonin (within cohort)
        r_drug = ols_fit(lc[col], s_flag, make_cov_df(meta, ["is_case", "age", "sex_F", "bmi"], ord_c), scale_y=False, binary_x=True)
        pct_drop = (1.0 - (2.0 ** r_drug["beta"])) * 100.0 if np.isfinite(r_drug["beta"]) else np.nan
        r_drug_sd = ols_fit(lc[col], s_flag, make_cov_df(meta, ["is_case", "age", "sex_F", "bmi"], ord_c), scale_y=True, binary_x=True)
        if np.isfinite(r_drug_sd["beta"]):
            res_ssri_eff.append(r_drug_sd)

        covs_all = make_cov_df(meta, ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], ord_c)
        r_a = ols_fit(lc[col], meta["is_case"], covs_all)
        res_all.append(r_a)

        idx0 = meta.index[s_flag == 0]
        r_0 = ols_fit(lc.loc[idx0, col], meta.loc[idx0, "is_case"], make_cov_df(meta.loc[idx0], ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"], ord_c))
        res_ssri_free.append(r_0)

        # Paired SomaScan PF4/PPBP variance check (Cornell & Columbia)
        plt_s = ""
        soma_key = "Cornell" if cn == "Cornell_4TP" else ("Columbia" if cn == "Columbia_Col108" else None)
        if soma_key and soma_key in soma and "plt_proxy" in soma[soma_key]["meta"].columns:
            shared = idx0.intersection(soma[soma_key]["meta"].index)
            if len(shared) >= 20:
                y_s = lc.loc[shared, col]
                p_s = soma[soma_key]["meta"].loc[shared, "plt_proxy"]
                ok = y_s.notna() & p_s.notna()
                rho, pr = stats.spearmanr(y_s[ok], p_s[ok])
                plt_s = f" | SSRI-free PF4/PPBP rho={rho:+.3f} (rho^2={100*rho**2:.1f}%, p={pr:.2e})"

        drop_s = f"-{pct_drop:.1f}% (SD={r_drug_sd['beta']:+.2f}, p={r_drug_sd['p']:.1e})" if np.isfinite(pct_drop) else "n/a (0 SSRI detected)"
        print(
            f"  {cn:15s} | SERT-SSRI: ME {me_ssri}/{me_n} vs HC {hc_ssri}/{hc_n} (p={p_fish:.3f}) | "
            f"Drug drop: {drop_s}\n"
            f"                  | All ME vs HC={r_a['beta']:+.3f} (p={r_a['p']:.3f}) -> "
            f"SSRI-Free ME vs HC (N={r_0['n']})={r_0['beta']:+.3f} (p={r_0['p']:.3f}){plt_s}"
        )

    mt_all = meta_fe_re(res_all)
    mt_free = meta_fe_re(res_ssri_free)
    mt_drug = meta_fe_re(res_ssri_eff)
    print(f"  [Meta] Direct SERT-SSRI/SNRI depletion (k={mt_drug['k']}): FE={mt_drug['fe_b']:+.3f} SD (p={mt_drug['fe_p']:.2e})")
    print(f"  [Meta] All subjects ME vs HC           (k={mt_all['k']} {mt_all['signs']}): FE={mt_all['fe_b']:+.3f} SD (p={mt_all['fe_p']:.4f})")
    print(f"  [Meta] Strict SSRI-Free ME vs HC       (k={mt_free['k']} {mt_free['signs']}, N={mt_free['n_me']+mt_free['n_hc']}): FE={mt_free['fe_b']:+.3f} SD (p={mt_free['fe_p']:.4f}, TOST±0.25={mt_free['tost']:.4f})")
    hb = hoel_hd4_lookup(hoel_fp, "serotonin", exact=True)
    if hb:
        print(f"  [External] Bergen Hoel 2021 Serotonin  (N=118): FC={hb[0]:.3f}, p={hb[1]:.4f}, q={hb[2]:.4f}")


def audit_8_fluge_cat1_aa(met: dict) -> None:
    print("\n" + "=" * 90)
    print("PANEL 8: FLUGE & MELLA 2016 CATEGORY-I AMINO ACID DEPLETION (OUT-OF-SAMPLE US COHORTS)")
    print("=" * 90)
    if not met:
        print("  [Skipped] No US metabolomics cohorts loaded.")
        return

    us_cohs = [c for c in ["Utah_BioMapAI", "Cornell_4TP", "Germain_2020", "Germain_2018", "Columbia_Col108", "Lipkin_ST002000", "Naviaux_ST000450"] if c in met]
    print(f"  Strictly out-of-sample US cohorts (Bergen excluded): {', '.join(us_cohs)}")

    for stratum, f_only in [("Women_Only (Fluge primary claim)", True), ("All_Subjects", False)]:
        print(f"\n  [{stratum}]")
        for comp_name, aa_list in FLUGE_COMPOSITES.items():
            res_l = []
            for cn in us_cohs:
                lc, meta, ord_c = met[cn]["lc"], met[cn]["meta"], met[cn]["ord_cols"]
                if f_only:
                    if "sex_F" not in meta.columns or (meta["sex_F"] == 1).sum() < 10:
                        continue
                    idx = meta.index[meta["sex_F"] == 1]
                else:
                    idx = meta.index
                z_cols = []
                for aa in aa_list:
                    c_aa = match_col(lc, FLUGE_AA_ALIASES[aa])
                    if c_aa:
                        z_cols.append(zscore(lc.loc[idx, c_aa]))
                if len(z_cols) < max(3, len(aa_list) - 2):
                    continue
                comp_score = np.nanmean(np.vstack(z_cols), axis=0)
                sub_m = meta.loc[idx]
                cov_cols = ["age", "bmi", "site", "renal_cr", "amp_qc"] if f_only else ["age", "sex_F", "bmi", "site", "renal_cr", "amp_qc"]
                res_l.append(ols_fit(comp_score, sub_m["is_case"], make_cov_df(sub_m, cov_cols, ord_c)))
            mt = meta_fe_re(res_l)
            print(
                f"    {comp_name:20s} | k={mt['k']} ({mt['signs']:7s}) N={mt['n_me']+mt['n_hc']:3d} | "
                f"FE={mt['fe_b']:+.3f} SD (SE={mt['fe_se']:.3f}, p={mt['fe_p']:.4f}, I2={mt['i2']:.1f}%, TOST±0.25={mt['tost']:.4f})"
            )


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce resting-plasma null and confound checks across raw multi-cohort matrices.")
    ap.add_argument("--data-dir", type=Path, action="append", default=[], help="Generic root directory containing raw cohort files (repeatable).")
    ap.add_argument("--mapmecfs-dir", type=Path, action="append", default=[], help="Authorized mapMECFS download root(s).")
    ap.add_argument("--bergen-dir", type=Path, action="append", default=[], help="Directory containing Bergen Hoel 2021 / 2026 supplements.")
    ap.add_argument("--uk-olink-dir", type=Path, action="append", default=[], help="Directory containing UK Olink 3072 Pure LC (Zenodo 14772494).")
    ap.add_argument("--metabolomics-dir", type=Path, action="append", default=[], help="Directory containing BioMapAI / Metabolomics Workbench files.")
    args = ap.parse_args()

    roots = list(args.data_dir) + list(args.mapmecfs_dir) + list(args.bergen_dir) + list(args.uk_olink_dir) + list(args.metabolomics_dir)
    if not roots:
        ap.error("Provide at least one raw cohort directory (--mapmecfs-dir, --bergen-dir, --uk-olink-dir, --metabolomics-dir, or --data-dir).")

    soma, seq_to_gene, uk = load_proteomics(roots)
    met = load_metabolomics(roots)
    hoel_fp = find_file(roots, "jciinsight-6-149217-s262.xlsx")

    audit_1_microclots(soma, seq_to_gene, uk)
    audit_2_cirs_mold(soma, seq_to_gene, uk)
    audit_3_leaky_gut_lps(soma, seq_to_gene, uk, met, hoel_fp)
    audit_4_bradykinin(soma, seq_to_gene, uk)
    audit_5_mcas(soma, seq_to_gene, uk)
    audit_6_steroidome(met, hoel_fp)
    audit_7_serotonin_wong(met, soma, hoel_fp)
    audit_8_fluge_cat1_aa(met)


if __name__ == "__main__":
    main()
