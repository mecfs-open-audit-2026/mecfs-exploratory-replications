#!/usr/bin/env python3
"""100% Public Standalone Reproduction: Appelman et al. 2024 (Nat Commun) Post-PEM
Skeletal Muscle & Whole-Blood Purine, FAD/SDH, NAD+, One-Carbon/SAM, and ATP/AMP Lockstep.

DATA SOURCE (100% PUBLIC — ZERO CONTROLLED-ACCESS FILES REQUIRED):
  Appelman et al., Nature Communications 15, 17 (2024), DOI: 10.1038/s41467-023-44432-3
  Source Data workbook (MOESM4_ESM.xlsx), downloaded live from Springer Nature:
  https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-44432-3/MediaObjects/41467_2023_44432_MOESM4_ESM.xlsx

PRIVACY & INTEGRITY:
  - Zero controlled-access data, zero hardcoded fallback outputs, zero participant IDs printed.
  - Verifies SHA-256 checksum of the downloaded public workbook.
  - Reports BOTH parametric (Pearson r / HC3 OLS) and non-parametric (Spearman rho) statistics,
    and explicitly disaggregates Blood Xanthine vs Blood Allantoin vs the composite so readers
    see both rank-robust couplings and leverage-sensitive caveats.

Research replication only — not clinical or medical advice.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import hashlib
from pathlib import Path
import sys
import urllib.request
from typing import Optional

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

APPELMAN_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-023-44432-3/MediaObjects/"
    "41467_2023_44432_MOESM4_ESM.xlsx"
)
APPELMAN_SHA256 = "726be4203131dad4848f7b7aef9bd3d038ad4c21d5ea55a022480a7de2d492db"
APPELMAN_FILENAME = "41467_2023_44432_MOESM4_ESM.xlsx"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_appelman_workbook(cache_dir: Path, local_xlsx: Optional[Path] = None) -> Path:
    if local_xlsx is not None:
        if not local_xlsx.exists():
            raise FileNotFoundError(f"Specified local workbook not found: {local_xlsx}")
        digest = sha256_file(local_xlsx)
        if digest != APPELMAN_SHA256:
            print(f"[WARN] Local workbook SHA-256 ({digest}) differs from expected ({APPELMAN_SHA256}).")
        return local_xlsx

    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / APPELMAN_FILENAME
    if dest.exists() and sha256_file(dest) == APPELMAN_SHA256:
        print(f"Using cached public Appelman 2024 workbook (SHA-256 verified): {dest}")
        return dest

    print(f"Downloading public Appelman 2024 MOESM4_ESM.xlsx from Springer Nature...")
    req = urllib.request.Request(APPELMAN_URL, headers={"User-Agent": "Mozilla/5.0 (mecfs-repro)"})
    with urllib.request.urlopen(req, timeout=60) as resp, dest.open("wb") as out:
        out.write(resp.read())
    digest = sha256_file(dest)
    if digest != APPELMAN_SHA256:
        raise RuntimeError(
            f"SHA-256 mismatch on downloaded Appelman workbook: got {digest}, expected {APPELMAN_SHA256}"
        )
    print(f"Downloaded & verified SHA-256 ({digest[:16]}...): {dest}")
    return dest


def zscore(series_like) -> np.ndarray:
    v = pd.to_numeric(series_like, errors="coerce").to_numpy(dtype=float)
    sd = np.nanstd(v, ddof=1)
    if not np.isfinite(sd) or sd <= 1e-12:
        return np.full_like(v, np.nan)
    return (v - np.nanmean(v)) / sd


def log2_positive_wide_pair(df_pre: pd.DataFrame, df_post: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Decide log2 transformation ONCE per variable across both visits so pre and post stay on the same scale."""
    cols_pre, cols_post = {}, {}
    shared = df_pre.columns.intersection(df_post.columns)
    for c in shared:
        v_pre = pd.to_numeric(df_pre[c], errors="coerce")
        v_post = pd.to_numeric(df_post[c], errors="coerce")
        v_all = pd.concat([v_pre, v_post], ignore_index=True)
        vmin = v_all.min()
        vmax = v_all.max()
        if pd.notna(vmin) and vmin > 0 and (vmax / (vmin + 1e-12)) > 4.0:
            cols_pre[c] = np.log2(v_pre.where(v_pre > 0))
            cols_post[c] = np.log2(v_post.where(v_post > 0))
        else:
            cols_pre[c] = v_pre
            cols_post[c] = v_post
    return pd.DataFrame(cols_pre, index=df_pre.index), pd.DataFrame(cols_post, index=df_post.index)


def split_pre_post(df: pd.DataFrame):
    d = df.copy()
    d["ID"] = d["ID"].astype(str).str.strip()
    is_pre = d["Time"].astype(str).str.contains("Base|Pre|before", case=False, na=False)
    pre = d[is_pre].groupby("ID").first(numeric_only=True)
    post = d[~is_pre].groupby("ID").first(numeric_only=True)
    return pre, post


def run_appelman_postpem(
    cache_dir: Path,
    out_dir: Optional[Path] = None,
    local_xlsx: Optional[Path] = None,
) -> int:
    print("=" * 88)
    print("PUBLIC REPRODUCTION: APPELMAN ET AL. 2024 (NAT COMMUN) POST-PEM MUSCLE & PLASMA")
    print("Source: 10.1038/s41467-023-44432-3 MOESM4_ESM.xlsx (Long COVID vs Healthy Controls)")
    print("=" * 88)

    xlsx_path = fetch_appelman_workbook(cache_dir, local_xlsx)

    t1 = pd.read_excel(xlsx_path, "Table 1")
    f1 = pd.read_excel(xlsx_path, "Figure1")
    f3 = pd.read_excel(xlsx_path, "Figure3A+B")
    sf5 = pd.read_excel(xlsx_path, "Supplementary Data Figure 5")
    sf6a = pd.read_excel(xlsx_path, "Supplementary Data Figure 6A")
    sf6b = pd.read_excel(xlsx_path, "Supplementary Data Figure 6B")

    t1["ID"] = t1["ID"].astype(str).str.strip()
    t1["case"] = t1["Group"].astype(str).str.contains("Long|LC", case=False, na=False).astype(int)
    t1["female"] = t1["sex"].astype(str).str.lower().str.startswith("f").astype(int)
    t1["bmi"] = pd.to_numeric(t1["bmi"], errors="coerce")
    f1["ID"] = f1["ID"].astype(str).str.strip()
    clin = (
        t1[["ID", "case", "female", "bmi"]]
        .merge(f1[["ID", "VO2max", "peakpoweroutput"]], on="ID", how="left")
        .set_index("ID")
    )

    f3_pre, f3_post = split_pre_post(f3)
    s5_pre, s5_post = split_pre_post(sf5)
    m_pre, m_post = split_pre_post(sf6a)
    b_pre, b_post = split_pre_post(sf6b)

    ml_pre, ml_post = log2_positive_wide_pair(m_pre, m_post)
    bl_pre, bl_post = log2_positive_wide_pair(b_pre, b_post)

    for df_m in (ml_pre, ml_post):
        df_m["ATP/AMP"] = df_m["ATP"] - df_m["AMP"]
        df_m["SAM/SAH"] = df_m["S-adenosyl methionine"] - df_m["S-adenosyl homocysteine"]
        df_m["GSH/GSSG"] = df_m["Glutathione"] - df_m["Oxiglutathione"]
        df_m["NAD+/NADH"] = df_m["NAD+"] - df_m["NADH"]
        df_m["Succ/aKG"] = df_m["Succinate"] - df_m["Alpha-Ketoglutarate"]
        df_m["Lac/Pyr"] = df_m["Lactate"] - df_m["Pyruvate"]
    for df_b in (bl_pre, bl_post):
        df_b["Lac/Pyr"] = df_b["Lactate"] - df_b["Pyruvate"]

    n_lc_tot = int((clin["case"] == 1).sum())
    n_hc_tot = int((clin["case"] == 0).sum())
    print(f"Cohort loaded: N={len(clin)} total (Long COVID={n_lc_tot}, Healthy Controls={n_hc_tot})")
    print("Note: Appelman 2024 is a Long COVID (PASC) post-PEM biopsy cohort, not an ME/CFS 2-day CPET cohort.\n")

    # -------------------------------------------------------------------------
    # 1. Case-Control (Pre, 1d Post-PEM) & Post-PEM Difference-in-Differences
    #    (Sex + BMI adjusted HC3 OLS on standardized SD scale)
    # -------------------------------------------------------------------------
    targets = [
        ("Muscle_Hist_Stain", "SDH", f3_pre, f3_post),
        ("Muscle_Hist_Stain", "OXPHOS", f3_pre, f3_post),
        ("Muscle_Respirometry", "s_linked_complex_2", s5_pre, s5_post),
        ("Muscle", "Uric acid", ml_pre, ml_post),
        ("Muscle", "Xanthine", ml_pre, ml_post),
        ("Muscle", "Hypoxanthine", ml_pre, ml_post),
        ("Muscle", "FAICAR", ml_pre, ml_post),
        ("Muscle", "FAD", ml_pre, ml_post),
        ("Muscle", "NAD+", ml_pre, ml_post),
        ("Muscle", "Citric acid", ml_pre, ml_post),
        ("Muscle", "Alpha-Ketoglutarate", ml_pre, ml_post),
        ("Muscle", "S-adenosyl methionine", ml_pre, ml_post),
        ("Muscle", "Methionine", ml_pre, ml_post),
        ("Muscle", "Glycine", ml_pre, ml_post),
        ("Muscle", "Phosphoserine", ml_pre, ml_post),
        ("Muscle", "Aspartate", ml_pre, ml_post),
        ("Muscle_Ratio", "Succ/aKG", ml_pre, ml_post),
        ("Muscle_Ratio", "ATP/AMP", ml_pre, ml_post),
        ("Plasma", "Allantoin", bl_pre, bl_post),
        ("Plasma", "Xanthine", bl_pre, bl_post),
        ("Plasma", "2-PY", bl_pre, bl_post),
        ("Plasma_Ratio", "Lac/Pyr", bl_pre, bl_post),
    ]

    def hc3_case_fit(yser: pd.Series, ids):
        df = pd.concat([yser.rename("y"), clin.loc[ids, ["case", "female", "bmi"]]], axis=1).dropna()
        X = sm.add_constant(df[["case", "female", "bmi"]].to_numpy(dtype=float))
        fit = sm.OLS(df["y"].to_numpy(dtype=float), X).fit(cov_type="HC3", use_t=True)
        return int(df["case"].sum()), int((df["case"] == 0).sum()), float(fit.params[1]), float(fit.pvalues[1])

    cc_rows = []
    for comp, col, d0, d1 in targets:
        if col not in d0.columns or col not in d1.columns:
            continue
        idx0 = d0.index.intersection(clin.index)
        idx1 = d1.index.intersection(clin.index)
        idxd = idx0.intersection(idx1)
        v0 = pd.Series(zscore(d0.loc[idx0, col]), index=idx0)
        v1 = pd.Series(zscore(d1.loc[idx1, col]), index=idx1)
        vd = pd.Series(zscore(d1.loc[idxd, col] - d0.loc[idxd, col]), index=idxd)
        nl0, nh0, b0, p0 = hc3_case_fit(v0, idx0)
        nl1, nh1, b1, p1 = hc3_case_fit(v1, idx1)
        nld, nhd, bd, pd_ = hc3_case_fit(vd, idxd)
        cc_rows.append(dict(
            compartment=comp,
            feature=col,
            n_pre_lc_hc=f"{nl0}/{nh0}",
            pre_beta_sd=b0,
            pre_p_hc3=p0,
            n_post_lc_hc=f"{nl1}/{nh1}",
            post_beta_sd=b1,
            post_p_hc3=p1,
            n_did_lc_hc=f"{nld}/{nhd}",
            did_beta_sd=bd,
            did_p_hc3=pd_,
        ))
    df_cc = pd.DataFrame(cc_rows)
    print("--- 1. CASE-CONTROL (PRE, 1d POST-PEM) & POST-PEM DiD (Sex+BMI HC3 OLS, SD Units) ---")
    print(df_cc[["compartment", "feature", "n_did_lc_hc", "pre_beta_sd", "pre_p_hc3", "post_beta_sd", "post_p_hc3", "did_beta_sd", "did_p_hc3"]].round(4).to_string(index=False))

    # -------------------------------------------------------------------------
    # 2. Within-LC Post-PEM Intramuscular Lockstep & Blood Purine Coupling
    #    (Sex + BMI + PeakPower adjusted; BOTH Pearson r and Spearman rho)
    # -------------------------------------------------------------------------
    lc_ids = clin[clin["case"] == 1].index
    sh_lc = ml_pre.index.intersection(ml_post.index).intersection(lc_ids)
    cov_lc = clin.loc[sh_lc, ["female", "bmi", "peakpoweroutput"]].copy()
    cov_lc["bmi"] = cov_lc["bmi"].fillna(cov_lc["bmi"].median())
    cov_lc["peakpoweroutput"] = cov_lc["peakpoweroutput"].fillna(cov_lc["peakpoweroutput"].median())

    def build_axes(m_df, b_df, f3_df, s5_df, idx):
        one_c_cols = ["S-adenosyl methionine", "Methionine", "Glycine", "Serine", "2-Aminobutyric acid", "Glutathione"]
        return pd.DataFrame({
            "SDH": zscore(f3_df["SDH"].reindex(idx)),
            "ComplexII_S": zscore(s5_df["s_linked_complex_2"].reindex(idx)),
            "OXPHOS": zscore(f3_df["OXPHOS"].reindex(idx)),
            "FAD": zscore(m_df["FAD"].reindex(idx)),
            "NAD_plus": zscore(m_df["NAD+"].reindex(idx)),
            "SAM": zscore(m_df["S-adenosyl methionine"].reindex(idx)),
            "OneCarbon_Full": m_df[one_c_cols].reindex(idx).apply(lambda s: pd.Series(zscore(s), index=idx)).mean(axis=1),
            "Succ_aKG": zscore(m_df["Succ/aKG"].reindex(idx)),
            "ATP_AMP": zscore(m_df["ATP/AMP"].reindex(idx)),
            "Blood_Xanthine": zscore(b_df["Xanthine"].reindex(idx)),
            "Blood_Allantoin": zscore(b_df["Allantoin"].reindex(idx)),
            "Blood_XanAllant": b_df[["Xanthine", "Allantoin"]].reindex(idx).apply(lambda s: pd.Series(zscore(s), index=idx)).mean(axis=1),
            "VO2max": zscore(clin["VO2max"].reindex(idx)),
        }, index=idx)

    A_post = build_axes(ml_post, bl_post, f3_post, s5_post, sh_lc)
    A_del = build_axes(
        ml_post.loc[sh_lc] - ml_pre.loc[sh_lc],
        bl_post.reindex(sh_lc) - bl_pre.reindex(sh_lc),
        f3_post.reindex(sh_lc) - f3_pre.reindex(sh_lc),
        s5_post.reindex(sh_lc) - s5_pre.reindex(sh_lc),
        sh_lc,
    )

    def resid_df(A_df: pd.DataFrame) -> pd.DataFrame:
        R = pd.DataFrame(index=A_df.index, columns=A_df.columns, dtype=float)
        for c in A_df.columns:
            d = pd.concat([A_df[c].rename("y"), cov_lc], axis=1).dropna()
            if len(d) < 10:
                continue
            X = sm.add_constant(d[cov_lc.columns].to_numpy(dtype=float))
            yv = d["y"].to_numpy(dtype=float)
            R.loc[d.index, c] = yv - X @ np.linalg.lstsq(X, yv, rcond=None)[0]
        return R

    R_post = resid_df(A_post)
    R_del = resid_df(A_del)

    lockstep_pairs = [
        ("PEM_Delta", "FAD", "NAD_plus"),
        ("PEM_Delta", "OneCarbon_Full", "NAD_plus"),
        ("PEM_Delta", "FAD", "OneCarbon_Full"),
        ("PEM_Delta", "FAD", "ATP_AMP"),
        ("1dPostPEM", "FAD", "ATP_AMP"),
        ("PEM_Delta", "Blood_XanAllant", "VO2max"),
        ("PEM_Delta", "Blood_XanAllant", "ATP_AMP"),
        ("PEM_Delta", "Blood_XanAllant", "SAM"),
        ("1dPostPEM", "Blood_XanAllant", "FAD"),
        ("1dPostPEM", "Blood_XanAllant", "NAD_plus"),
        ("1dPostPEM", "Blood_XanAllant", "Succ_aKG"),
    ]
    ls_rows = []
    for stg, c1, c2 in lockstep_pairs:
        R_use = R_del if stg == "PEM_Delta" else R_post
        d = R_use[[c1, c2]].dropna()
        r, p = stats.pearsonr(d[c1], d[c2])
        rho, sp = stats.spearmanr(d[c1], d[c2])
        ls_rows.append(dict(stage=stg, axis1=c1, axis2=c2, n=len(d), pearson_r=r, pearson_p=p, spearman_rho=rho, spearman_p=sp))
    df_ls = pd.DataFrame(ls_rows)
    print("\n--- 2. WITHIN-LC POST-PEM LOCKSTEP (Sex+BMI+PeakPower Adjusted; Pearson & Spearman) ---")
    print(df_ls.round(4).to_string(index=False))

    # -------------------------------------------------------------------------
    # 3. Single-Component Disaggregation (Blood Xanthine vs Blood Allantoin vs Composite)
    # -------------------------------------------------------------------------
    dis_rows = []
    for bx in ["Blood_Xanthine", "Blood_Allantoin", "Blood_XanAllant"]:
        for tgt_lbl, R_t, col_t in [
            ("Baseline_VO2max", R_del, "VO2max"),
            ("Delta_Muscle_ATP_AMP", R_del, "ATP_AMP"),
            ("Delta_Muscle_SAM", R_del, "SAM"),
            ("Delta_Muscle_FAD", R_del, "FAD"),
            ("PostPEM_Muscle_FAD", R_post, "FAD"),
            ("PostPEM_Muscle_NAD+", R_post, "NAD_plus"),
        ]:
            d = pd.concat([R_del[bx].rename("x"), R_t[col_t].rename("y")], axis=1).dropna()
            r, p = stats.pearsonr(d["x"], d["y"])
            rho, sp = stats.spearmanr(d["x"], d["y"])
            dis_rows.append(dict(
                blood_delta_predictor=bx,
                muscle_or_cpet_target=tgt_lbl,
                n=len(d),
                pearson_r=r,
                pearson_p=p,
                spearman_rho=rho,
                spearman_p=sp,
            ))
    df_dis = pd.DataFrame(dis_rows)
    print("\n--- 3. HONEST BLOOD PURINE DISAGGREGATION (ΔBlood Xanthine vs ΔBlood Allantoin vs Composite) ---")
    print(df_dis.round(4).to_string(index=False))

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        df_cc.to_csv(out_dir / "appelman2024_muscle_blood_cc_did.tsv", sep="\t", index=False)
        df_ls.to_csv(out_dir / "appelman2024_within_lc_lockstep.tsv", sep="\t", index=False)
        df_dis.to_csv(out_dir / "appelman2024_blood_purine_disaggregation.tsv", sep="\t", index=False)
        print(f"\nSaved aggregate TSVs to: {out_dir}")

    print("\nCompleted Appelman 2024 public post-PEM verification cleanly (zero participant IDs).")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Live public reproduction of Appelman 2024 post-PEM muscle/blood bioenergetics (MOESM4_ESM.xlsx)."
    )
    ap.add_argument("--cache-dir", type=Path, default=Path("./cache"), help="Directory to cache downloaded public workbook.")
    ap.add_argument("--out-dir", type=Path, default=None, help="Optional directory to write aggregate TSV tables.")
    ap.add_argument("--local-xlsx", type=Path, default=None, help="Optional pre-downloaded MOESM4_ESM.xlsx path.")
    args = ap.parse_args()
    return run_appelman_postpem(args.cache_dir, args.out_dir, args.local_xlsx)


if __name__ == "__main__":
    sys.exit(main())
