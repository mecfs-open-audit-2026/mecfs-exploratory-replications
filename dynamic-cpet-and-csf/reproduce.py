#!/usr/bin/env python3
"""Standalone Reproduction Script for Dynamic Post-CPET, Severe Metabolic Cliff, and CSF Audits.

TWO EXECUTION MODES:
  1. PUBLIC-ONLY MODE (--public-only, or --check appelman-postpem):
     Requires ZERO controlled-access files! Live-downloads the public Appelman et al. 2024
     (Nature Communications, 10.1038/s41467-023-44432-3) Source Data workbook (MOESM4_ESM.xlsx),
     verifies SHA-256, and reproduces all post-PEM skeletal muscle & whole-blood purine, FAD,
     NAD+, SAM/One-Carbon, SDH/Succinate-aKG, ATP/AMP, and 2-PY results (plus single-component
     and non-parametric Spearman disaggregation).

  2. CONTROLLED-ACCESS MODE (--mapmecfs-dir / --data-dir, repeatable):
     Bundles NO controlled-access files, NO participant identifiers, and NO hardcoded fallback
     result tables. Authorized researchers supply local copies of upstream mapMECFS / NIH /
     BioMapAI files to run any combination of controlled-access checks:
       - xanthine-caffeine  Cornell overnight ΔXanthine 15-methylxanthine variance decomposition,
                            endogenous purine & Day-1 CKM/MYBPC1/MB correlates, case-control mean
                            audit (P = 0.169), site-by-site means, and outpatient wrist actigraphy
                            null check (ρ = 0.076).
       - severe-cliffs      Utah BioMapAI severe (SF-36 PF <= 15) PDH/One-Carbon/1-MNA cliffs,
                            multi-hit (>=2 cliffs) co-occurrence, and Trimetazidine (TRI-ME)
                            Randle vs Pyruvate/Lactate congestion stratification (0/14 vs 11/14).
       - mybpc1             24h post-CPET MYBPC1 (SomaScan 7648-9) ANCOVA + TubeQC + 10k perm + WC3.
       - fumarate           ~24.5h D2-POST repeat Fumarate (D2-POST | D1-POST) vs cumulative ANCOVA
                            and 1:1 Day-1 15m-lactate-matched check.
       - seahorse           NIH intramural paired PBMC Seahorse OCR kinetics (24h, 48h, 72h).
       - csf-catecholamines Drug-free targeted HPLC CSF catecholamines (NIH 16-N-0058).
       - dual-dilution      Cornell SomaScan 149-pair dual-dilution disagreement out-of-sample R^2.

Aggregate statistics only — zero raw participant/sample IDs are stored or printed.
Research replication only — not clinical or medical advice.
"""

from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import math
from pathlib import Path
import sys
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats

try:
    import openpyxl  # noqa: F401
except ImportError:
    openpyxl = None

try:
    import statsmodels.api as sm
except ImportError:
    sm = None

from reproduce_appelman_postpem import run_appelman_postpem


REQUIRED_FILES = {
    "soma_assay": "somalogic_fully_normalized_assay_data_export_for_rti.tsv",
    "soma_pheno": "somalogic_fully_normalized_phenotype_export_for_rti.tsv",
    "soma_codebook": "somalogic_fullynormalized_codebook.tsv",
    "met_assay": "metabolon_plasma_origscale_assay_data_with_supplemental_columns_export_for_rti.tsv",
    "met_pheno": "metabolon_plasma_origscale_phenotype_export_for_rti.tsv",
    "cornell_demo": "demographic_detail_export_for_rti_2024_04_12.tsv.txt",
    "cornell_act": "mecfsphysicalactivitycounts_prepost.tsv",
    "nih_seahorse": "datafile-seahorse-mitochondrial-function_cpet.csv",
    "nih_demo": "datafile-demographics-dataset.csv",
    "aregawi_csf": "Supplementary File 1 Indiv. Data.xlsx",
    "utah_met": "QC-norm Data Common wImp_Jan_06_2022.csv",
    "utah_meta": "Metadata_061523.csv",
    "utah_s1": "bhc_2025_supplement.xlsx",
}

TUBE_QC_SEQIDS = ["2697-7", "17165-1", "2609-59", "2580-83", "2836-68"]  # PF4, PPBP, CST3, MPO, LCN2


# ---------------------------------------------------------------------------
# File discovery & access instructions
# ---------------------------------------------------------------------------

def banner(title: str) -> None:
    print("\n" + "=" * 82)
    print(title)
    print("=" * 82)


def find_authorized_file(dirs: Sequence[Path], filename: str) -> Optional[Path]:
    for root in dirs:
        if not root.exists():
            continue
        direct = root / filename
        if direct.exists():
            return direct
        matches = sorted(root.rglob(filename))
        if matches:
            return matches[0]
    return None


def print_access_instructions(missing: List[str]) -> None:
    print("\nMISSING REQUIRED CONTROLLED-ACCESS FILE(S):")
    for key in missing:
        print(f"  - {key}: {REQUIRED_FILES[key]}")
    print(
        "\nAccess instructions (authorized researchers must obtain their own copies):\n"
        "  0. Public-only mode (no credentials required):\n"
        "     python reproduce.py --public-only [--cache-dir ./cache] [--out-dir ./results]\n"
        "  1. Cornell 2-day CPET SomaScan, Metabolon HD4, demographics, and actigraphy:\n"
        "     Apply via mapMECFS (https://www.mapmecfs.org, NIH/NINDS U24NS105535).\n"
        "  2. Utah BioMapAI metabolomics, metadata, and Supplementary Table S1 (Xiong et al. 2025):\n"
        "     Obtain via ohlab/BioMapAI & Nature Medicine 2025 Supplementary Data S1.\n"
        "  3. NIH Intramural PI-ME/CFS demographics and PBMC Seahorse OCR:\n"
        "     Apply via mapMECFS (NIH Intramural Study, protocol 16-N-0058).\n"
        "  4. Targeted HPLC CSF catecholamines (Aregawi/Goldstein/Walitt):\n"
        "     Obtain Supplementary File 1 from the corresponding NIH 16-N-0058 release.\n"
        "\nRe-run with: python reproduce.py --mapmecfs-dir <authorized_dir> --check <name>\n"
    )


def resolve_files(dirs: Sequence[Path], keys: Sequence[str]) -> Optional[Dict[str, Path]]:
    found: Dict[str, Path] = {}
    missing: List[str] = []
    for k in keys:
        p = find_authorized_file(dirs, REQUIRED_FILES[k])
        if p is None:
            missing.append(k)
        else:
            found[k] = p
    if missing:
        print_access_instructions(missing)
        return None
    return found


# ---------------------------------------------------------------------------
# Statistical helpers (zero participant IDs returned or logged)
# ---------------------------------------------------------------------------

def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return q
    pv = p[ok]
    m = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty_like(pv)
    out[order] = adj
    q[ok] = out
    return q


def zscore(series_like) -> np.ndarray:
    v = pd.to_numeric(series_like, errors="coerce").to_numpy(dtype=float)
    sd = np.nanstd(v, ddof=1)
    if not np.isfinite(sd) or sd <= 1e-12:
        return np.full_like(v, np.nan)
    return (v - np.nanmean(v)) / sd


def ols_t_p(y: np.ndarray, x: np.ndarray, Z: Optional[np.ndarray] = None) -> Tuple[float, float, float, float, int]:
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n = len(y)
    if Z is None or Z.size == 0:
        X = np.column_stack([np.ones(n), x])
    else:
        Z = np.asarray(Z, dtype=float)
        if Z.ndim == 1:
            Z = Z[:, None]
        keep = [j for j in range(Z.shape[1]) if np.nanstd(Z[:, j]) > 1e-12]
        X = np.column_stack([np.ones(n), x, Z[:, keep]]) if keep else np.column_stack([np.ones(n), x])
    df = n - X.shape[1]
    if df <= 2:
        return np.nan, np.nan, np.nan, np.nan, df
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    xtx_inv = np.linalg.pinv(X.T @ X) if rank < X.shape[1] else np.linalg.inv(X.T @ X)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / df)
    se = float(math.sqrt(max(s2 * xtx_inv[1, 1], 1e-30)))
    tval = float(beta[1] / se)
    pval = float(2.0 * stats.t.sf(abs(tval), df))
    return float(beta[1]), se, tval, pval, int(df)


def freedman_lane_perm(
    y: np.ndarray,
    x: np.ndarray,
    Z: Optional[np.ndarray],
    n_perm: int = 10000,
    seed: int = 20261216,
) -> float:
    rng = np.random.default_rng(seed)
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    n = len(y)
    _, _, t_obs, _, df = ols_t_p(y, x, Z)
    if not np.isfinite(t_obs):
        return np.nan
    if Z is None or Z.size == 0:
        Z_mat = np.ones((n, 1))
    else:
        Z = np.asarray(Z, dtype=float)
        if Z.ndim == 1:
            Z = Z[:, None]
        keep = [j for j in range(Z.shape[1]) if np.nanstd(Z[:, j]) > 1e-12]
        Z_mat = np.column_stack([np.ones(n), Z[:, keep]]) if keep else np.ones((n, 1))
    Q, _ = np.linalg.qr(Z_mat)
    e0 = y - Q @ (Q.T @ y)
    xr = x - Q @ (Q.T @ x)
    xn2 = float(np.dot(xr, xr))
    if xn2 <= 1e-18:
        return np.nan
    e0_n2 = float(np.dot(e0, e0))
    exceed = 0
    abs_t = abs(t_obs)
    batch = 2000
    for start in range(0, n_perm, batch):
        b = min(batch, n_perm - start)
        idx = np.argsort(rng.random((b, n)), axis=1)
        Ep = e0[idx]
        num = Ep @ xr
        proj = Ep @ Q
        yr_n2 = np.maximum(e0_n2 - np.sum(proj ** 2, axis=1), 1e-30)
        r2 = np.clip((num ** 2) / (xn2 * yr_n2), 0.0, 1.0 - 1e-15)
        tp = np.sqrt(df * r2 / (1.0 - r2))
        exceed += int(np.sum(tp >= abs_t - 1e-12))
    return float((exceed + 1) / (n_perm + 1))


def greedy_wc_drop(y: np.ndarray, x: np.ndarray, Z: Optional[np.ndarray], k_drop: int = 3) -> Tuple[float, float]:
    """Worst-case greedy leave-k-out (returns t, p only — zero participant IDs)."""
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    Z = None if (Z is None or Z.size == 0) else np.asarray(Z, dtype=float)
    _, _, t0, p0, _ = ols_t_p(y, x, Z)
    if not np.isfinite(t0):
        return np.nan, np.nan
    sign0 = 1.0 if t0 >= 0 else -1.0
    idx = np.arange(len(y))
    cur_t, cur_p = t0, p0
    for _ in range(k_drop):
        best_pos = None
        best_score = np.inf
        best_tp = (cur_t, cur_p)
        for pos in range(len(idx)):
            sub = np.delete(idx, pos)
            if np.sum(x[sub] == 1) < 3 or np.sum(x[sub] == 0) < 3:
                continue
            Zs = Z[sub] if Z is not None else None
            _, _, ti, pi, _ = ols_t_p(y[sub], x[sub], Zs)
            if not np.isfinite(ti):
                continue
            if sign0 * ti < best_score:
                best_score = sign0 * ti
                best_pos = pos
                best_tp = (ti, pi)
        if best_pos is None:
            break
        idx = np.delete(idx, best_pos)
        cur_t, cur_p = best_tp
    return float(cur_t), float(cur_p)


def build_cornell_demo_matrix(demo: pd.DataFrame, ids: Sequence[str], include_sex: bool = True, include_site: bool = True) -> pd.DataFrame:
    d = demo.reindex(ids).copy()
    out = pd.DataFrame(index=ids)
    out["case"] = (d["Phenotype"].astype(str).str.upper() == "ME/CFS").astype(float)
    if include_sex:
        out["male"] = (d["sex"].astype(str).str.upper().str.startswith("M")).astype(float)
    for src, dst in [("age_binned", "age"), ("bmi_binned", "bmi")]:
        if src in d.columns:
            num = pd.to_numeric(d[src], errors="coerce")
            if num.notna().sum() >= 0.8 * len(d):
                out[dst] = num.fillna(num.median())
            else:
                cats = pd.Categorical(d[src].astype(str))
                out[dst] = pd.Series(cats.codes, index=ids, dtype=float)
    if include_site and "site" in d.columns:
        sdum = pd.get_dummies(d["site"].astype(str), prefix="site", drop_first=True, dtype=float)
        out = pd.concat([out, sdum], axis=1)
    return out


def match_1to1_lactate(me_vals: np.ndarray, hc_vals: np.ndarray, caliper: float = 0.25) -> List[Tuple[int, int]]:
    pairs: List[Tuple[int, int]] = []
    used_hc: Set[int] = set()
    order = np.argsort(-me_vals)
    for mi in order:
        if not np.isfinite(me_vals[mi]):
            continue
        best_hj = None
        best_d = caliper
        for hj in range(len(hc_vals)):
            if hj in used_hc or not np.isfinite(hc_vals[hj]):
                continue
            dist = abs(float(me_vals[mi] - hc_vals[hj]))
            if dist < best_d:
                best_d = dist
                best_hj = hj
        if best_hj is not None:
            used_hc.add(best_hj)
            pairs.append((int(mi), int(best_hj)))
    return pairs


def load_cornell_metabolon_d15m(met_assay_p: Path, met_pheno_p: Path, exclude_ids: Set[str]) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    mp = pd.read_csv(met_pheno_p, sep="\t")
    mp = mp[~mp["cor_id"].isin(exclude_ids)].copy()
    ma = pd.read_csv(met_assay_p, sep="\t")
    sample_cols = [c for c in mp["ParticipantID"].tolist() if c in ma.columns]
    raw = ma[sample_cols].astype(float).to_numpy()
    log_mat = np.log2(np.where(raw > 0, raw, np.nan)).T
    X_met = pd.DataFrame(log_mat, index=sample_cols, columns=ma["Molecule"].astype(str).tolist())

    d1pre = mp[mp["timepoint"] == "D1-PRE"].set_index("cor_id")
    d1post = mp[mp["timepoint"] == "D1-POST"].set_index("cor_id")
    common = sorted(set(d1pre.index) & set(d1post.index))
    dose = pd.DataFrame(index=common)
    for col, nm in [("lactate", "d15m_lac"), ("succinate", "d15m_suc")]:
        if col in X_met.columns:
            s0 = [d1pre.loc[c, "ParticipantID"] for c in common]
            s1 = [d1post.loc[c, "ParticipantID"] for c in common]
            dose[nm] = X_met.loc[s1, col].to_numpy() - X_met.loc[s0, col].to_numpy()
    return X_met, mp, dose


# ---------------------------------------------------------------------------
# New Check A: Cornell Overnight ΔXanthine Caffeine-Independence & Caveat Audit
# ---------------------------------------------------------------------------

def check_xanthine_caffeine(dirs: Sequence[Path], exclude_ids: Set[str]) -> int:
    banner("CHECK A: CORNELL OVERNIGHT ΔXANTHINE — 15-METHYLXANTHINE AUDIT & CAVEAT CHECKS")
    if sm is None:
        print("ERROR: statsmodels is required for HC3 OLS regressions.")
        return 2
    files = resolve_files(dirs, ["met_assay", "met_pheno", "cornell_demo"])
    if files is None:
        return 2

    ma = pd.read_csv(files["met_assay"], sep="\t")
    mp = pd.read_csv(files["met_pheno"], sep="\t", index_col=0)
    dm = pd.read_csv(files["cornell_demo"], sep="\t", index_col=0)

    mp = mp[~mp["cor_id"].isin(exclude_ids)].copy()
    scols = [c for c in mp.index if c in ma.columns]
    mp = mp.loc[scols].copy()
    mp["case"] = (mp["Phenotype"].astype(str).str.upper() == "ME/CFS").astype(int)
    mp = mp.join(dm[["sex", "age_binned", "bmi_binned", "site", "pf", "bas_score"]], on="cor_id")
    mp["male"] = (mp["sex"].astype(str).str.upper().str.startswith("M")).astype(float)
    mp["age"] = pd.to_numeric(mp["age_binned"], errors="coerce")
    mp["bmi"] = pd.to_numeric(mp["bmi_binned"], errors="coerce")
    mp["site2"] = (mp["site"] == 2).astype(float)
    mp["site3"] = (mp["site"] == 3).astype(float)

    X_lin = ma.set_index("Compound ID")[scols].T.where(lambda z: z > 0)
    X_imp = np.log2(X_lin.fillna(X_lin.min(axis=0) / 2.0))
    ann = ma.set_index("Compound ID")[["Molecule", "Super pathway", "Sub pathway"]]

    xan_hits = ann[ann["Molecule"].astype(str).str.lower() == "xanthine"].index.tolist()
    if not xan_hits:
        print("ERROR: 'xanthine' not found in Metabolon assay file.")
        return 2
    cid_xan = xan_hits[0]

    d1 = mp[mp["timepoint"] == "D1-PRE"].drop_duplicates("cor_id").set_index("cor_id")
    d2 = mp[mp["timepoint"] == "D2-PRE"].drop_duplicates("cor_id").set_index("cor_id")
    ids = sorted(set(d1.index) & set(d2.index))
    cov = d1.loc[ids, ["case", "age", "male", "bmi", "site", "site2", "site3", "pf", "bas_score"]].dropna(
        subset=["case", "age", "male", "bmi", "site"]
    )
    ids = cov.index.tolist()

    # Extract sample column IDs directly from phenotype index
    mp_reset = mp.reset_index().rename(columns={mp.index.name or "index": "sample_id"})
    m1 = mp_reset[mp_reset["timepoint"] == "D1-PRE"].drop_duplicates("cor_id").set_index("cor_id").loc[ids, "sample_id"]
    m2 = mp_reset[mp_reset["timepoint"] == "D2-PRE"].drop_duplicates("cor_id").set_index("cor_id").loc[ids, "sample_id"]

    X1 = X_imp.loc[m1.values].set_axis(ids)
    X2 = X_imp.loc[m2.values].set_axis(ids)
    dX = X2 - X1
    dx_xan = dX[cid_xan]

    det1 = float(X_lin.loc[m1.values, cid_xan].notna().mean() * 100.0)
    det2 = float(X_lin.loc[m2.values, cid_xan].notna().mean() * 100.0)
    me_m = cov["case"] == 1
    hc_m = cov["case"] == 0

    print(f"Matched overnight cohort: N={len(ids)} (ME={int(me_m.sum())}, HC={int(hc_m.sum())})")
    print(f"Xanthine detection rate: D1-PRE={det1:.1f}%, D2-PRE={det2:.1f}%")

    # 1. Pre-specified caveat check: Case-Control Overnight Mean ΔXanthine (P = 0.169)
    Xm = sm.add_constant(cov[["case", "age", "male", "bmi", "site2", "site3"]].to_numpy(dtype=float))
    fit_cc = sm.OLS(dx_xan.to_numpy(dtype=float), Xm).fit(cov_type="HC3")
    print(
        f"\n1. Case-Control Overnight Mean ΔXanthine (Null Group-Mean Caveat):\n"
        f"   ME mean = {dx_xan[me_m].mean():+.4f} | HC mean = {dx_xan[hc_m].mean():+.4f}\n"
        f"   Age+Sex+BMI+Site HC3 OLS: beta = {fit_cc.params[1]:+.4f} (SE = {fit_cc.bse[1]:.4f}, p = {fit_cc.pvalues[1]:.4f})"
    )
    for st in sorted(cov["site"].unique()):
        sub_s = cov[cov["site"] == st]
        xm = dx_xan.loc[sub_s[sub_s["case"] == 1].index]
        xh = dx_xan.loc[sub_s[sub_s["case"] == 0].index]
        print(f"   Site {int(st)} (ME={len(xm)}/HC={len(xh)}): ME={xm.mean():+.4f}, HC={xh.mean():+.4f}, diff={xm.mean()-xh.mean():+.4f}")

    # 2. All 15 Methylxanthines Variance Decomposition in ME/CFS
    mx_cids = ann[ann["Sub pathway"].astype(str).str.lower() == "xanthine metabolism"].index.tolist()
    fit_mx = sm.OLS(dx_xan[me_m].to_numpy(dtype=float), sm.add_constant(dX.loc[me_m, mx_cids].to_numpy(dtype=float))).fit()
    caff_hits = ann[ann["Molecule"].astype(str).str.lower() == "caffeine"].index.tolist()
    r_caff, p_caff = stats.pearsonr(dx_xan[me_m], dX.loc[me_m, caff_hits[0]]) if caff_hits else (np.nan, np.nan)
    print(
        f"\n2. Caffeine / Methylxanthine Independence in ME/CFS (n={int(me_m.sum())}):\n"
        f"   All {len(mx_cids)} methylxanthine Δs OLS: R^2 = {fit_mx.rsquared:.4f}, Adj-R^2 = {fit_mx.rsquared_adj:+.4f} (F p = {fit_mx.f_pvalue:.4f})\n"
        f"   ΔXanthine vs ΔCaffeine: r = {r_caff:+.4f} (p = {p_caff:.4f})"
    )

    # 3. Endogenous Purine & Baseline Severity Correlates in ME/CFS
    print("\n3. Endogenous Purine & Baseline SF-36 PF Correlates of ΔXanthine in ME/CFS:")
    for mol_name in ["hypoxanthine", "inosine", "N2,N2-dimethylguanosine", "AMP"]:
        hits = ann[ann["Molecule"].astype(str).str.lower() == mol_name.lower()].index.tolist()
        if hits:
            r_p, p_p = stats.pearsonr(dx_xan[me_m], dX.loc[me_m, hits[0]])
            rho_p, _ = stats.spearmanr(dx_xan[me_m], dX.loc[me_m, hits[0]])
            print(f"   Δ{mol_name:24s}: r = {r_p:+.4f} (p = {p_p:.4f}), rho = {rho_p:+.4f}")
    ok_pf = cov["pf"][me_m].notna()
    r_pf, p_pf = stats.pearsonr(dx_xan[me_m][ok_pf], cov["pf"][me_m][ok_pf])
    print(f"   Baseline SF-36 PF (n={int(ok_pf.sum())}): r = {r_pf:+.4f} (p = {p_pf:.4f})")

    # 3b. Optional Day-1 acute SomaScan skeletal muscle protein correlates (CKM / MYBPC1 / MB)
    sa_p = find_authorized_file(dirs, REQUIRED_FILES["soma_assay"])
    sp_p = find_authorized_file(dirs, REQUIRED_FILES["soma_pheno"])
    cb_p = find_authorized_file(dirs, REQUIRED_FILES["soma_codebook"])
    if sa_p is not None and sp_p is not None and cb_p is not None:
        p_ph = pd.read_csv(sp_p, sep="\t", index_col=0)
        p_cb = pd.read_csv(cb_p, sep="\t")
        p_as = pd.read_csv(sa_p, sep="\t", index_col=0)
        p_scols = [c for c in p_ph.index if c in p_as.columns]
        p_ph = p_ph.loc[p_scols]
        X_sa = p_as[p_scols].astype(float)
        if np.nanmedian(X_sa.to_numpy()) >= 50.0:
            X_sa = np.log2(X_sa.where(X_sa > 0))
        sym_col = [c for c in p_cb.columns if "entrez" in c.lower() and "symbol" in c.lower()][0]
        cb_map = p_cb.set_index(p_cb.columns[0])[sym_col].astype(str)
        pid_col = [c for c in p_ph.columns if "cor_id" in c.lower()][0]
        tp_col = [c for c in p_ph.columns if "timepoint" in c.lower()][0]
        prot_feats = {}
        for gene in ["CKM", "MYBPC1", "MB"]:
            hits = cb_map[cb_map.str.upper().str.contains(rf"\b{gene}\b", regex=True, na=False)].index.intersection(X_sa.index)
            if len(hits) > 0:
                prot_feats[gene] = X_sa.loc[hits].mean(axis=0)
        if prot_feats:
            P = pd.DataFrame(prot_feats)
            P["person"] = p_ph[pid_col].values
            P["phase"] = p_ph[tp_col].values
            p_pre = P[P["phase"] == "D1-PRE"].drop_duplicates("person").set_index("person").drop(columns=["phase"])
            p_post = P[P["phase"] == "D1-POST"].drop_duplicates("person").set_index("person").drop(columns=["phase"])
            p_idx = p_pre.index.intersection(p_post.index)
            p_a1 = p_post.loc[p_idx] - p_pre.loc[p_idx]
            print("\n3b. Day-1 Acute SomaScan Muscle Release (D1-POST - D1-PRE) vs Overnight ΔXanthine:")
            for gene in ["CKM", "MYBPC1", "MB"]:
                if gene in p_a1.columns:
                    v_m = p_a1[gene].reindex(cov[me_m].index).dropna()
                    v_h = p_a1[gene].reindex(cov[hc_m].index).dropna()
                    rm, pm = stats.pearsonr(dx_xan.loc[v_m.index], v_m) if len(v_m) >= 10 else (np.nan, np.nan)
                    rh, ph = stats.pearsonr(dx_xan.loc[v_h.index], v_h) if len(v_h) >= 10 else (np.nan, np.nan)
                    print(f"   Day-1 Δ{gene:8s}: ME (n={len(v_m)}) r={rm:+.4f} (p={pm:.4f}) | HC (n={len(v_h)}) r={rh:+.4f} (p={ph:.4f})")

    # 4. Optional Outpatient Wrist Actigraphy Null Check
    act_p = find_authorized_file(dirs, REQUIRED_FILES["cornell_act"])
    if act_p is not None:
        act = pd.read_table(act_p)
        sums = act.assign(active=act["Light_Mod"] + act["MVPA"]).groupby(["Subject", "Day"])["active"]
        r_act = sums.sum().where(sums.size() == 24).unstack()
        pre_a = r_act[[-5, -4, -3]].mean(axis=1)
        d13_a = r_act[[1, 2, 3]].mean(axis=1) - pre_a
        # Demo-residualize ΔXanthine
        Z_d = sm.add_constant(cov[["age", "male", "bmi", "site2", "site3"]].to_numpy(dtype=float))
        x_res = pd.Series(dx_xan.to_numpy(dtype=float) - Z_d @ np.linalg.lstsq(Z_d, dx_xan.to_numpy(dtype=float), rcond=None)[0], index=ids)
        sh_a = cov[me_m].index.intersection(d13_a.dropna().index)
        rho_a, p_a = stats.spearmanr(x_res.loc[sh_a], d13_a.loc[sh_a])
        print(f"\n4. Outpatient Post-CPET Wrist Actigraphy Days 1-3 (Null-Activity Caveat): n={len(sh_a)}, rho={rho_a:+.4f} (p={p_a:.4f}) [NULL]")

    print(
        "\nNote: Aggregate S7 Day-2 VO2peak | Day-1 projections and held-out-site (LOSO) MSE\n"
        "reductions additionally require the published Cornell proteomics Table S7 workbook\n"
        "(see README.md for complete site-by-site, LOSO MSE, HC3, and caveat tables)."
    )
    return 0


# ---------------------------------------------------------------------------
# New Check B: Utah BioMapAI Severe Cliffs (PF <= 15) & Trimetazidine (TRI-ME) Stratification
# ---------------------------------------------------------------------------

def check_severe_cliffs(dirs: Sequence[Path]) -> int:
    banner("CHECK B: UTAH SEVERE (PF <= 15) METABOLIC CLIFFS & TRIMETAZIDINE (TRI-ME) STRATIFICATION")
    if sm is None or openpyxl is None:
        print("ERROR: statsmodels and openpyxl are required for severe-cliffs check.")
        return 2
    files = resolve_files(dirs, ["utah_met", "utah_meta", "utah_s1"])
    if files is None:
        return 2

    u_met = pd.read_csv(files["utah_met"]).set_index("COMP_ID")
    u_meta = pd.read_csv(files["utah_meta"], index_col=0)
    u_s1 = pd.read_excel(files["utah_s1"], "S1", header=2, index_col=0)

    scu = [c for c in u_met.columns if c.startswith("SAM")]
    X_u = np.log2(u_met[scu].T.where(lambda z: z > 0))
    u_meta = u_meta.loc[X_u.index].copy()
    u_s1 = u_s1.reindex(X_u.index)
    u_meta["pf"] = (1.0 - pd.to_numeric(u_s1["RAND36.Physical Functioning/Daily Activity"], errors="coerce")) * 100.0
    u_meta["case"] = (u_meta["study_ptorhc"] == "MECFS").astype(int)
    u_meta["female"] = (u_meta["gender"] == "Female").astype(int)
    u_meta["bmi_imp"] = pd.to_numeric(u_meta["bmi"], errors="coerce").fillna(25.0)
    tp1 = u_meta[u_meta["timepoints"] == "tp1"].dropna(subset=["age", "female"]).copy()
    Xu1 = X_u.loc[tp1.index]

    me_tp1 = tp1[(tp1["case"] == 1) & tp1["pf"].notna()].copy()
    sev_sub = me_tp1[(me_tp1["pf"] <= 15) | (me_tp1["pf"] >= 30)].copy()
    sev_sub["is_sev"] = (sev_sub["pf"] <= 15).astype(int)
    print(
        f"Utah TP1 cohort: N={len(tp1)} (ME={int((tp1['case']==1).sum())}, HC={int((tp1['case']==0).sum())}) | "
        f"ME with PF={len(me_tp1)} (Severe PF<=15: n={int((me_tp1['pf']<=15).sum())}, Mild/Mod PF>=30: n={int((me_tp1['pf']>=30).sum())})"
    )

    # 1. Individual Severe Cliff Analytes (Age + Sex + BMI HC3 OLS)
    key_analytes = [
        ("Pyruvate", r"^pyruvate$"),
        ("Lactate", r"^lactate$"),
        ("2-Aminobutyrate", r"^2-aminobutyrate$"),
        ("Methionine", r"^methionine$"),
        ("Glycine", r"^glycine$"),
        ("1-Methylnicotinamide", r"^1-methylnicotinamide$"),
        ("Spermidine", r"^spermidine$"),
    ]
    print(f"\n1. Severe (PF<=15) vs Mild/Mod (PF>=30) Shifts (Age+Sex+BMI HC3 OLS, SD units):")
    print(f"  {'Metabolite':24s} {'beta_SD':>9s} {'p_HC3':>10s} {'rho_PF':>9s} {'p_PF':>10s}")
    col_map = {}
    for lbl, pat in key_analytes:
        hits = u_met[u_met["CHEMICAL_NAME"].astype(str).str.lower().str.contains(pat, regex=True, na=False)].index.tolist()
        if not hits:
            continue
        cid = hits[0]
        col_map[lbl] = cid
        vz = pd.Series(zscore(Xu1[cid]), index=tp1.index)
        X_s = sm.add_constant(sev_sub[["is_sev", "age", "female", "bmi_imp"]].to_numpy(dtype=float))
        f_s = sm.OLS(vz.loc[sev_sub.index].to_numpy(dtype=float), X_s).fit(cov_type="HC3")
        rho, sp = stats.spearmanr(vz.loc[me_tp1.index], me_tp1["pf"])
        print(f"  {lbl:24s} {f_s.params[1]:+9.4f} {f_s.pvalues[1]:10.4g} {rho:+9.4f} {sp:10.4g}")

    # 2. Multi-Hit (>=2 Simultaneous Worst-Tertile Cliffs: PDH, One-Carbon, 1-MNA) Co-Occurrence
    drug_cids = u_met[
        u_met["SUB_PATHWAY"].astype(str).str.contains(
            "Drug|Analgesic|Neurological|Cardiovascular|Psychoactive|Topical|Antibiotic", case=False, na=False
        )
    ].index
    drug_z_all = X_u[drug_cids].apply(lambda s: pd.Series(zscore(s), index=X_u.index)).mean(axis=1)
    me_tp1["drug_z"] = drug_z_all.reindex(me_tp1.index)
    X_me1 = Xu1.loc[me_tp1.index]
    cmap_u = {str(u_met.at[c, "CHEMICAL_NAME"]).lower().strip(): c for c in X_me1.columns}
    cliff_spec = {
        "PDH_Glycolysis": ["pyruvate", "lactate", "glucose"],
        "OneCarbon_GSH": ["methionine", "glycine", "serine", "2-aminobutyrate", "methionine sulfoxide", "cysteine-glutathione disulfide"],
        "NAD_1MNA": ["1-methylnicotinamide"],
    }
    ax_u = pd.DataFrame(
        {
            k: X_me1[[cmap_u[m] for m in ms if m in cmap_u]].apply(lambda s: pd.Series(zscore(s), index=me_tp1.index)).mean(axis=1)
            for k, ms in cliff_spec.items()
        },
        index=me_tp1.index,
    )
    Z_cov_u = sm.add_constant(me_tp1[["age", "female", "bmi_imp", "drug_z"]].to_numpy(dtype=float))
    R_u = pd.DataFrame(index=me_tp1.index, columns=ax_u.columns, dtype=float)
    for col_ax in ax_u.columns:
        yv = ax_u[col_ax].to_numpy(dtype=float)
        R_u[col_ax] = yv - Z_cov_u @ np.linalg.lstsq(Z_cov_u, yv, rcond=None)[0]
    hi_pdh = R_u["PDH_Glycolysis"] > R_u["PDH_Glycolysis"].quantile(0.67)
    lo_1c = R_u["OneCarbon_GSH"] < R_u["OneCarbon_GSH"].quantile(0.33)
    lo_mna = R_u["NAD_1MNA"] < R_u["NAD_1MNA"].quantile(0.33)
    n_cliffs = hi_pdh.astype(int) + lo_1c.astype(int) + lo_mna.astype(int)
    sev_m = me_tp1["pf"] <= 15
    a_mh = int((sev_m & (n_cliffs >= 2)).sum())
    b_mh = int((sev_m & (n_cliffs < 2)).sum())
    c_mh = int((~sev_m & (n_cliffs >= 2)).sum())
    d_mh = int((~sev_m & (n_cliffs < 2)).sum())
    or_mh, p_mh = stats.fisher_exact([[a_mh, b_mh], [c_mh, d_mh]])
    print(
        f"\n2. Multi-Hit (>=2 Simultaneous Worst-Tertile Cliffs: PDH, One-Carbon, 1-MNA; Age+Sex+BMI+DrugZ adj):\n"
        f"   Severe (PF<=15): {a_mh}/{a_mh+b_mh} ({100.0*a_mh/(a_mh+b_mh):.1f}%) vs "
        f"Non-Severe (PF>15): {c_mh}/{c_mh+d_mh} ({100.0*c_mh/(c_mh+d_mh):.1f}%) | OR={or_mh:.2f}, Fisher p={p_mh:.5f}"
    )

    # 3. Trimetazidine (TRI-ME) Severe Congestion vs Randle Stratification
    lc_cids = u_met[u_met["SUB_PATHWAY"].astype(str).str.contains("Acyl Carnitine, Long Chain", case=False, na=False)].index.tolist()
    mc_cids = u_met[u_met["SUB_PATHWAY"].astype(str).str.contains("Acyl Carnitine, Medium Chain", case=False, na=False)].index.tolist()
    scores = pd.DataFrame(index=tp1.index)
    scores["LC_AC"] = pd.Series(zscore(Xu1[lc_cids].apply(lambda s: pd.Series(zscore(s), index=tp1.index)).mean(axis=1)), index=tp1.index)
    scores["MC_AC"] = pd.Series(zscore(Xu1[mc_cids].apply(lambda s: pd.Series(zscore(s), index=tp1.index)).mean(axis=1)), index=tp1.index)
    scores["Pyruvate"] = pd.Series(zscore(Xu1[col_map["Pyruvate"]]), index=tp1.index)
    scores["Lactate"] = pd.Series(zscore(Xu1[col_map["Lactate"]]), index=tp1.index)

    me_sc = scores.loc[me_tp1.index].copy()
    me_sc["pf"] = me_tp1["pf"]
    prof_a = (me_sc["LC_AC"] > 0.5) & (me_sc["Pyruvate"] < 0) & (me_sc["Lactate"] < 0)
    prof_b = (me_sc["Pyruvate"] > 0.5) | (me_sc["Lactate"] > 0.5)
    sev_only = me_sc[me_sc["pf"] <= 15]
    pa_sev = ((sev_only["LC_AC"] > 0.5) & (sev_only["Pyruvate"] < 0) & (sev_only["Lactate"] < 0)).sum()
    pb_sev = ((sev_only["Pyruvate"] > 0.5) | (sev_only["Lactate"] > 0.5)).sum()

    print(
        f"\n3. Trimetazidine (TRI-ME) Patient Stratification in Utah ME/CFS (N={len(me_sc)}):\n"
        f"   All ME/CFS — Profile A (Randle Excess LC-FAO >+0.5 SD & Low Pyr/Lac): {int(prof_a.sum())}/{len(me_sc)} ({100*prof_a.mean():.1f}%), median PF={me_sc.loc[prof_a,'pf'].median():.1f}\n"
        f"   All ME/CFS — Profile B (Pyruvate or Lactate >+0.5 SD Congestion):     {int(prof_b.sum())}/{len(me_sc)} ({100*prof_b.mean():.1f}%), median PF={me_sc.loc[prof_b,'pf'].median():.1f}\n"
        f"   SEVERE ME/CFS (PF<=15, n={len(sev_only)}) — Profile A (Randle): {int(pa_sev)}/{len(sev_only)} ({100*pa_sev/len(sev_only):.1f}%) vs "
        f"Profile B (Congestion): {int(pb_sev)}/{len(sev_only)} ({100*pb_sev/len(sev_only):.1f}%)"
    )
    return 0


# ---------------------------------------------------------------------------
# Check 1: 24h MYBPC1 (7648-9) post-CPET
# ---------------------------------------------------------------------------

def check_mybpc1(dirs: Sequence[Path], exclude_ids: Set[str]) -> int:
    banner("CHECK 1: MYBPC1 (SomaScan 7648-9) — 24h Post-CPET (D2-PRE | D1-PRE)")
    files = resolve_files(dirs, ["soma_assay", "soma_pheno", "soma_codebook", "cornell_demo", "met_assay", "met_pheno"])
    if files is None:
        return 2

    cb = pd.read_csv(files["soma_codebook"], sep="\t")
    hit = cb[cb["SeqId"].astype(str) == "7648-9"]
    if len(hit) == 1:
        print(f"Codebook check: 7648-9 -> {hit['EntrezGeneSymbol'].iloc[0]} (Dilution={hit['Dilution'].iloc[0]}, ColCheck={hit['ColCheck'].iloc[0]})")

    demo = pd.read_csv(files["cornell_demo"], sep="\t").drop_duplicates("ParticipantID")
    demo = demo[~demo["ParticipantID"].isin(exclude_ids)].set_index("ParticipantID")

    sp = pd.read_csv(files["soma_pheno"], sep="\t")
    sp = sp[~sp["cor_id"].isin(exclude_ids)].copy()
    sa = pd.read_csv(files["soma_assay"], sep="\t").set_index("Molecule")
    s_cols = [c for c in sp["ParticipantID"].tolist() if c in sa.columns]
    X_soma = sa[s_cols].astype(float).T

    _, _, dose = load_cornell_metabolon_d15m(files["met_assay"], files["met_pheno"], exclude_ids)

    p0 = sp[sp["timepoint"] == "D1-PRE"].set_index("cor_id")
    p1 = sp[sp["timepoint"] == "D2-PRE"].set_index("cor_id")
    ids = sorted(set(p0.index) & set(p1.index) & set(demo.index))
    s0 = [p0.loc[c, "ParticipantID"] for c in ids]
    s1 = [p1.loc[c, "ParticipantID"] for c in ids]

    df = build_cornell_demo_matrix(demo, ids)
    df["y0"] = X_soma.loc[s0, "7648-9"].to_numpy()
    df["y1"] = X_soma.loc[s1, "7648-9"].to_numpy()
    df["dy"] = df["y1"] - df["y0"]

    for i, sq in enumerate(TUBE_QC_SEQIDS):
        if sq in X_soma.columns:
            v0 = X_soma.loc[s0, sq].to_numpy()
            v1 = X_soma.loc[s1, sq].to_numpy()
            df[f"qc{i}_0"] = v0
            df[f"qc{i}_d"] = v1 - v0

    med0 = np.nanmedian(X_soma.loc[s0].to_numpy(), axis=1)
    med1 = np.nanmedian(X_soma.loc[s1].to_numpy(), axis=1)
    df["gmed_0"] = med0
    df["gmed_d"] = med1 - med0
    df = df.join(dose[["d15m_lac", "d15m_suc"]], how="left")

    print(f"Paired D1-PRE -> D2-PRE cohort: N={len(df)} (ME={int(df['case'].sum())}, HC={int((df['case']==0).sum())})")
    print(f"  Raw 24h mean delta: HC = {df.loc[df['case']==0, 'dy'].mean():+.4f} | ME = {df.loc[df['case']==1, 'dy'].mean():+.4f}")

    cov_demo = [c for c in ["male", "age", "bmi"] + [k for k in df.columns if k.startswith("site_")] if c in df.columns]
    cov_qc = [c for c in df.columns if c.startswith("qc")]
    models = [
        ("M1_Base_Demo", ["y0"] + cov_demo),
        ("M2_Plus_TubeQC", ["y0"] + cov_demo + cov_qc),
        ("M3_Plus_TubeQC_GlobalMed", ["y0"] + cov_demo + cov_qc + ["gmed_0", "gmed_d"]),
        ("M4_Plus_TubeQC_LacSuc", ["y0"] + cov_demo + cov_qc + ["d15m_lac", "d15m_suc"]),
    ]
    print(f"\n{'Model':26s} {'N':>4s} {'beta':>9s} {'SE':>8s} {'t':>7s} {'p':>10s} {'perm10k':>9s} {'WC3_p':>9s}")
    for mname, zcols in models:
        sub = df.dropna(subset=["y1", "case"] + zcols)
        y = sub["y1"].to_numpy()
        x = sub["case"].to_numpy()
        Z = sub[zcols].to_numpy()
        b, se, t, p, _ = ols_t_p(y, x, Z)
        pm = freedman_lane_perm(y, x, Z, n_perm=10000, seed=20261216)
        _, wcp = greedy_wc_drop(y, x, Z, k_drop=3)
        print(f"{mname:26s} {len(sub):4d} {b:+9.4f} {se:8.4f} {t:+7.2f} {p:10.3e} {pm:9.4f} {wcp:9.5f}")

    d_full = demo.reindex(ids)
    strata = []
    for sx in sorted(d_full["sex"].dropna().astype(str).unique()):
        m = (d_full["sex"].astype(str) == sx).to_numpy()
        strata.append((f"Sex={sx}", m, False, True))
    for st in sorted(d_full["site"].dropna().astype(str).unique()):
        m = (d_full["site"].astype(str) == st).to_numpy()
        strata.append((f"Site={st}", m, True, False))
    print("\nStratum consistency (+TubeQC + GlobalMed, aggregate only):")
    for lbl, mask, inc_sex, inc_site in strata:
        sub_ids = [ids[i] for i in range(len(ids)) if mask[i]]
        sdf = df.loc[sub_ids].copy()
        scols = ["y0"] + cov_qc + ["gmed_0", "gmed_d"]
        if inc_sex and "male" in sdf.columns:
            scols.append("male")
        if inc_site:
            scols += [k for k in sdf.columns if k.startswith("site_")]
        sdf = sdf.dropna(subset=["y1", "case"] + scols)
        if len(sdf) >= 12 and sdf["case"].nunique() == 2:
            b, _, t, p, _ = ols_t_p(sdf["y1"].to_numpy(), sdf["case"].to_numpy(), sdf[scols].to_numpy())
            print(f"  {lbl:10s}: N={len(sdf):3d} (ME={int(sdf['case'].sum()):2d}/HC={int((sdf['case']==0).sum()):2d}) | beta={b:+.4f}, t={t:+.2f}, p={p:.4f}")
    return 0


# ---------------------------------------------------------------------------
# Check 2: ~24.5h D2-POST repeat Fumarate (lactate-matched)
# ---------------------------------------------------------------------------

def check_fumarate(dirs: Sequence[Path], exclude_ids: Set[str]) -> int:
    banner("CHECK 2: FUMARATE — ~24.5h D2-POST Repeat (D2-POST | D1-POST) vs Cumulative")
    print("Timing note: Cornell D2-POST draws occurred ~24.5h post-Day-1 (15-20 min post-CPET2), NOT 48h rest.")
    files = resolve_files(dirs, ["met_assay", "met_pheno", "cornell_demo"])
    if files is None:
        return 2

    demo = pd.read_csv(files["cornell_demo"], sep="\t").drop_duplicates("ParticipantID")
    demo = demo[~demo["ParticipantID"].isin(exclude_ids)].set_index("ParticipantID")
    X_met, mp, dose = load_cornell_metabolon_d15m(files["met_assay"], files["met_pheno"], exclude_ids)

    if "fumarate" not in X_met.columns:
        print("ERROR: 'fumarate' row not found in Metabolon assay file.")
        return 2

    tp_map = {tp: mp[mp["timepoint"] == tp].set_index("cor_id") for tp in ["D1-PRE", "D1-POST", "D2-POST"]}

    for contrast, t0_name, t1_name in [
        ("Repeat_D2POST_vs_D1POST (~24.5h)", "D1-POST", "D2-POST"),
        ("Cumulative_D2POST_vs_D1PRE", "D1-PRE", "D2-POST"),
    ]:
        p0, p1 = tp_map[t0_name], tp_map[t1_name]
        ids = sorted(set(p0.index) & set(p1.index) & set(demo.index))
        s0 = [p0.loc[c, "ParticipantID"] for c in ids]
        s1 = [p1.loc[c, "ParticipantID"] for c in ids]

        df = build_cornell_demo_matrix(demo, ids)
        df["y0"] = X_met.loc[s0, "fumarate"].to_numpy()
        df["y1"] = X_met.loc[s1, "fumarate"].to_numpy()
        df["dy"] = df["y1"] - df["y0"]
        df = df.join(dose[["d15m_lac", "d15m_suc"]], how="left")

        dd = df.dropna(subset=["y0", "y1"])
        print(f"\nContrast: {contrast} | N={len(dd)} (ME={int(dd['case'].sum())}, HC={int((dd['case']==0).sum())})")
        print(f"  Raw log2 delta: HC = {dd.loc[dd['case']==0, 'dy'].mean():+.4f} | ME = {dd.loc[dd['case']==1, 'dy'].mean():+.4f}")

        cov_demo = [c for c in ["male", "age", "bmi"] + [k for k in df.columns if k.startswith("site_")] if c in df.columns]
        for mname, zcols in [
            ("Base_ANCOVA", ["y0"] + cov_demo),
            ("Plus_d15m_Lac_Suc", ["y0"] + cov_demo + ["d15m_lac", "d15m_suc"]),
        ]:
            sub = df.dropna(subset=["y1", "case"] + zcols)
            y, x, Z = sub["y1"].to_numpy(), sub["case"].to_numpy(), sub[zcols].to_numpy()
            b, se, t, p, _ = ols_t_p(y, x, Z)
            pm = freedman_lane_perm(y, x, Z, n_perm=10000, seed=20261216)
            _, wcp = greedy_wc_drop(y, x, Z, k_drop=3)
            print(f"  {mname:20s}: N={len(sub):3d}, beta={b:+.4f} (SE={se:.4f}), t={t:+.2f}, p={p:.3e}, perm10k={pm:.4f}, WC3_p={wcp:.5f}")

        sub_m = df.dropna(subset=["y0", "y1", "d15m_lac"] + cov_demo).copy()
        me_df = sub_m[sub_m["case"] == 1]
        hc_df = sub_m[sub_m["case"] == 0]
        pairs = match_1to1_lactate(me_df["d15m_lac"].to_numpy(), hc_df["d15m_lac"].to_numpy(), caliper=0.25)
        if len(pairs) >= 12:
            matched_df = pd.concat([me_df.iloc[[i for i, _ in pairs]], hc_df.iloc[[j for _, j in pairs]]], axis=0)
            lac_me = me_df["d15m_lac"].iloc[[i for i, _ in pairs]].to_numpy()
            lac_hc = hc_df["d15m_lac"].iloc[[j for _, j in pairs]].to_numpy()
            zm = matched_df[["y0"] + cov_demo].to_numpy()
            bm, sem, tm, pm, _ = ols_t_p(matched_df["y1"].to_numpy(), matched_df["case"].to_numpy(), zm)
            print(
                f"  1:1 Lac-matched     : {len(pairs)} pairs (n={len(matched_df)}), "
                f"mean d15m_Lac ME={lac_me.mean():+.3f} vs HC={lac_hc.mean():+.3f} | "
                f"ANCOVA beta={bm:+.4f} (SE={sem:.4f}), t={tm:+.2f}, p={pm:.4e}"
            )
    return 0


# ---------------------------------------------------------------------------
# Check 3: 72h NIH PBMC Seahorse post-CPET
# ---------------------------------------------------------------------------

def check_seahorse(dirs: Sequence[Path]) -> int:
    banner("CHECK 3: SEAHORSE — NIH Intramural Paired PBMC OCR (24h, 48h, 72h vs Baseline)")
    files = resolve_files(dirs, ["nih_seahorse", "nih_demo"])
    if files is None:
        return 2

    sh = pd.read_csv(files["nih_seahorse"])
    nd = pd.read_csv(files["nih_demo"]).set_index("ParticipantID")
    sh = sh.merge(nd[["Group"]], left_on="ParticipantID", right_index=True, how="left")
    case_val = 1 if (nd.loc[nd["Group"] == 1, "Fukuda Criteria"] == 1).sum() > 0 else 0
    sh["is_case"] = (sh["Group"] == case_val).astype(float)

    uniq = sh.drop_duplicates("ParticipantID")
    print(f"Unique donors: N={len(uniq)} (ME={int(uniq['is_case'].sum())}, HV={int((uniq['is_case']==0).sum())})")

    metrics = ["Basal", "Maximal Respiration", "Spare Respiratory Capacity", "ATP Production", "Proton Leak"]
    print(f"\n{'Time':6s} {'Metric':28s} {'ME/HV':>6s} {'dHV':>8s} {'dME':>8s} {'beta_z':>8s} {'t':>7s} {'p':>9s} {'perm10k':>8s} {'WC3_p':>8s}")
    for tp in ["24Hr", "48Hr", "72Hr"]:
        s0 = sh[sh["timepoint"] == "Baseline"].set_index("ParticipantID")
        s1 = sh[sh["timepoint"] == tp].set_index("ParticipantID")
        pids = sorted(set(s0.index) & set(s1.index))
        xc = s0.loc[pids, "is_case"].to_numpy(dtype=float)
        for col in metrics:
            if col not in s0.columns:
                continue
            y0 = pd.to_numeric(s0.loc[pids, col], errors="coerce").to_numpy(dtype=float)
            y1 = pd.to_numeric(s1.loc[pids, col], errors="coerce").to_numpy(dtype=float)
            ok = np.isfinite(y0) & np.isfinite(y1)
            y0o, y1o, xco = y0[ok], y1[ok], xc[ok]
            dy = y1o - y0o
            sd0 = float(np.std(y0o, ddof=1))
            y0z = (y0o - y0o.mean()) / sd0
            y1z = (y1o - y0o.mean()) / sd0
            b, _, t, p, _ = ols_t_p(y1z, xco, y0z[:, None])
            pm = freedman_lane_perm(y1z, xco, y0z[:, None], n_perm=10000, seed=20261216)
            _, wcp = greedy_wc_drop(y1z, xco, y0z[:, None], k_drop=3)
            print(
                f"{tp:6s} {col:28s} {int(xco.sum()):2d}/{int((xco==0).sum()):<3d} "
                f"{dy[xco==0].mean():+8.2f} {dy[xco==1].mean():+8.2f} {b:+8.3f} {t:+7.2f} {p:9.4f} {pm:8.4f} {wcp:8.4f}"
            )
    return 0


# ---------------------------------------------------------------------------
# Check 4: Drug-free targeted HPLC CSF catecholamines (MHPG / DHPG / NE)
# ---------------------------------------------------------------------------

def check_csf_catecholamines(dirs: Sequence[Path]) -> int:
    banner("CHECK 4: CSF-CATECHOLAMINES — Drug-Free Targeted HPLC (MHPG / DHPG / NE)")
    if openpyxl is None:
        print("ERROR: openpyxl is required to read Supplementary File 1 Indiv. Data.xlsx")
        return 2
    files = resolve_files(dirs, ["aregawi_csf"])
    if files is None:
        return 2

    df = pd.read_excel(files["aregawi_csf"], sheet_name="Data")
    cat_cols = ["CSF_MHPG", "CSF_DHPG", "CSF_NE", "CSF_DOPA", "CSF_DA", "CSF_DOPAC", "CSF_HVA"]
    for c in cat_cols + ["Age", "Sex", "BMI"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["on_drug"] = df["QueryDrugs"].notna().astype(int)
    df["ratio_DHPG_NE"] = np.log2(df["CSF_DHPG"] / df["CSF_NE"].replace(0, np.nan))
    df["ratio_DHPG_DOPA"] = np.log2(df["CSF_DHPG"] / df["CSF_DOPA"].replace(0, np.nan))

    print("Cohort counts (Total / Drug-free):")
    for coh, g in df.groupby("Cohort"):
        print(f"  {str(coh):12s}: total={len(g):2d}, on_catechol_drug={int(g['on_drug'].sum()):2d}, drug_free={int((g['on_drug']==0).sum()):2d}")

    analytes = ["CSF_MHPG", "CSF_DHPG", "CSF_NE", "CSF_DOPA", "CSF_DOPAC", "CSF_HVA", "ratio_DHPG_NE", "ratio_DHPG_DOPA"]
    comps = [
        ("PI-ME/CFS_vs_HV_ALL", ["PI-ME/CFS"], "HV", False),
        ("PI-ME/CFS_vs_HV_DRUGFREE", ["PI-ME/CFS"], "HV", True),
        ("PASC_vs_HV_DRUGFREE", ["PASC"], "HV", True),
        ("PostViral_vs_HV_DRUGFREE", ["PI-ME/CFS", "PASC"], "HV", True),
        ("PD_vs_HV_ALL", ["PD"], "HV", False),
        ("Drug_vs_Free_PostViral", "DRUG", "FREE", False),
    ]

    for label, g1, g0, dfree in comps:
        if label == "Drug_vs_Free_PostViral":
            sub = df[df["Cohort"].isin(["PI-ME/CFS", "PASC"])].copy()
            sub["grp"] = sub["on_drug"].astype(float)
        else:
            sub = df[df["Cohort"].isin(g1 + [g0])].copy()
            if dfree:
                sub = sub[sub["on_drug"] == 0].copy()
            sub["grp"] = sub["Cohort"].isin(g1).astype(float)

        rows = []
        for a in analytes:
            y_all = sub[a] if a.startswith("ratio_") else np.log2(sub[a].replace(0, np.nan))
            s2 = sub[["grp", "Age", "Sex"]].copy()
            s2["y"] = y_all
            s2 = s2.dropna()
            if len(s2) < 10 or s2["grp"].nunique() < 2:
                continue
            b, _, t, p, _ = ols_t_p(s2["y"].to_numpy(), s2["grp"].to_numpy(), s2[["Age", "Sex"]].to_numpy())
            s3 = sub[["grp", "Age", "Sex", "BMI"]].copy()
            s3["y"] = y_all
            s3 = s3.dropna()
            p_bmi = ols_t_p(s3["y"].to_numpy(), s3["grp"].to_numpy(), s3[["Age", "Sex", "BMI"]].to_numpy())[3] if len(s3) >= 12 else np.nan
            g1v = s2.loc[s2["grp"] == 1, "y"]
            g0v = s2.loc[s2["grp"] == 0, "y"]
            sp_sd = math.sqrt(((len(g1v) - 1) * g1v.var(ddof=1) + (len(g0v) - 1) * g0v.var(ddof=1)) / max(1, len(g1v) + len(g0v) - 2))
            d = float((g1v.mean() - g0v.mean()) / sp_sd) if sp_sd > 0 else np.nan
            m1 = float(sub.loc[sub["grp"] == 1, a].median())
            m0 = float(sub.loc[sub["grp"] == 0, a].median())
            pct = float((m1 - m0) / abs(m0) * 100.0) if (not a.startswith("ratio_") and np.isfinite(m0) and m0 != 0) else np.nan
            rows.append((a, len(g1v), len(g0v), pct, b, d, p, p_bmi))

        if rows:
            qs = bh_fdr(np.array([r[6] for r in rows]))
            print(f"\n--- {label} (OLS Age+Sex, log2 scale) ---")
            print(f"  {'Analyte':16s} {'n1/n0':>7s} {'%MedDiff':>9s} {'beta':>8s} {'d':>7s} {'p':>10s} {'FDR':>8s} {'p_+BMI':>10s}")
            for (a, n1, n0, pct, b, d, p, pb), q in zip(rows, qs):
                pstr = f"{pct:+8.1f}%" if np.isfinite(pct) else "      n/a"
                print(f"  {a:16s} {n1:3d}/{n0:<3d} {pstr} {b:+8.3f} {d:+7.2f} {p:10.3e} {q:8.4f} {pb:10.3e}")
    return 0


# ---------------------------------------------------------------------------
# Check 5: Cornell SomaScan dual-dilution artifact (149 probe pairs)
# ---------------------------------------------------------------------------

def _dual_pairs(cb: pd.DataFrame) -> List[Tuple[str, np.ndarray, np.ndarray]]:
    pairs = []
    for group, g in cb.groupby("SomaId"):
        if g["Dilution"].nunique() < 2:
            continue
        lo_idx = np.where((cb["SomaId"] == group) & (cb["Dilution"] == g["Dilution"].min()))[0]
        hi_idx = np.where((cb["SomaId"] == group) & (cb["Dilution"] == g["Dilution"].max()))[0]
        pairs.append((str(group), lo_idx, hi_idx))
    return pairs


def _calc_disagreement(Y: np.ndarray, cb: pd.DataFrame, idx: List[Tuple[str, np.ndarray, np.ndarray]], cent: str):
    W = Y.copy()
    if cent == "bins":
        for d0 in cb["Dilution"].unique():
            ii = cb["Dilution"].to_numpy() == d0
            W[:, ii] -= np.median(W[:, ii], axis=1, keepdims=True)
    lo = np.stack([W[..., L].mean(axis=-1) for _, L, _ in idx], axis=-1)
    hi = np.stack([W[..., H].mean(axis=-1) for _, _, H in idx], axis=-1)
    return np.median(hi - lo, axis=-1), W


def check_dual_dilution(dirs: Sequence[Path], exclude_ids: Set[str]) -> int:
    banner("CHECK 5: DUAL-DILUTION — Cornell SomaScan 149-Pair Disagreement Artifact")
    files = resolve_files(dirs, ["soma_assay", "soma_pheno", "soma_codebook", "cornell_demo"])
    if files is None:
        return 2

    sp = pd.read_csv(files["soma_pheno"], sep="\t")
    sp = sp[~sp["cor_id"].isin(exclude_ids)].copy()
    demo = pd.read_csv(files["cornell_demo"], sep="\t").drop_duplicates("ParticipantID").set_index("ParticipantID")
    cb = pd.read_csv(files["soma_codebook"], sep="\t").set_index("SeqId")
    prot = pd.read_csv(files["soma_assay"], sep="\t").set_index("Molecule")

    cb.index = prot.index
    keep = (cb["ColCheck"] == "PASS").to_numpy()
    cb = cb.loc[keep].copy()
    prot = prot.loc[keep].copy()

    times = ["D1-PRE", "D1-POST", "D2-PRE", "D2-POST"]
    complete_ids = sorted(
        sp[sp.groupby("cor_id")["timepoint"].transform("size") == 4]["cor_id"].unique().tolist()
    )
    complete_ids = [i for i in complete_ids if i in demo.index]
    cols = [f"{i}-{t}" for i in complete_ids for t in times]
    A = prot[cols].to_numpy(dtype=float).reshape(len(cb), len(complete_ids), 4).transpose(1, 2, 0)
    is_case = (demo.loc[complete_ids, "Phenotype"].astype(str).str.upper() == "ME/CFS").to_numpy()
    sites = demo.loc[complete_ids, "site"].to_numpy()

    idx = _dual_pairs(cb)
    dual_somas = {g for g, _, _ in idx}
    singles = ~cb["SomaId"].isin(dual_somas).to_numpy()
    uniprot_ok = cb["UniProt"].astype(str).str.fullmatch(
        r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
    ).to_numpy()
    strict = singles & uniprot_ok & (~cb["UniProt"].isin(cb["UniProt"][~singles])).to_numpy()
    r_idx = cb.index.get_loc("3396-54")
    e_idx = cb.index.get_loc("5813-58")
    assert cb.iloc[r_idx]["EntrezGeneSymbol"] == "REN"
    assert cb.iloc[e_idx]["EntrezGeneSymbol"] == "EPO"

    print(
        f"Complete 4-timepoint donors: N={len(complete_ids)} "
        f"(ME={int(is_case.sum())}, HC={int((~is_case).sum())}) | PASS probes={len(cb):,} | "
        f"dual-dilution pairs={len(idx)} | strict single-probe assays={int(strict.sum()):,}"
    )

    deltas = {
        "D1 (D1-POST - D1-PRE)": A[:, 1] - A[:, 0],
        "D2 (D2-POST - D2-PRE)": A[:, 3] - A[:, 2],
        "Morning (D2-PRE - D1-PRE)": A[:, 2] - A[:, 0],
    }

    rng = np.random.default_rng(20261212)
    p = ~is_case

    for cent in ["none", "bins"]:
        print(f"\n--- Centering mode: {cent} (slopes fit on HC Day-1 ONLY, evaluated on ME patients) ---")
        slope = None
        v_days = []
        print(f"  {'Interval':27s} {'REN_R2':>8s} {'EPO_R2':>8s} {'AllStrict_R2 (95% CI)':>26s} {'rho(R,E)_raw':>13s} {'rho(R,E)_adj':>13s}")
        for nm, Y_raw in deltas.items():
            d, Y = _calc_disagreement(Y_raw, cb, idx, cent)
            if slope is None:
                X_tr = np.column_stack([np.ones(p.sum()), d[p]])
                beta = np.linalg.lstsq(X_tr, Y[p], rcond=None)[0]
                slope = beta[1]
            pred = d[:, None] * slope
            yp = Y[is_case]
            pp = pred[is_case]
            res = yp - pp

            def var_r2(y_vec: np.ndarray, p_vec: np.ndarray) -> float:
                yc = y_vec - y_vec.mean()
                pc = p_vec - p_vec.mean()
                return float(1.0 - np.mean((yc - pc) ** 2) / np.mean(yc ** 2))

            r2_ren = var_r2(yp[:, r_idx], pp[:, r_idx])
            r2_epo = var_r2(yp[:, e_idx], pp[:, e_idx])

            ys = yp[:, strict]
            ps = pp[:, strict]
            ys_c = ys - ys.mean(axis=0)
            err = (ys_c - (ps - ps.mean(axis=0))) ** 2
            en = ys_c ** 2
            r2_all = float(1.0 - err.sum() / en.sum())
            n_pt = ys.shape[0]
            bi = rng.integers(n_pt, size=(1500, n_pt))
            bw = 1.0 - err.sum(axis=1)[bi].sum(axis=1) / en.sum(axis=1)[bi].sum(axis=1)
            lo_ci, hi_ci = np.quantile(bw, [0.025, 0.975])

            rho_raw = float(stats.spearmanr(yp[:, r_idx], yp[:, e_idx])[0])
            rho_adj = float(stats.spearmanr(res[:, r_idx], res[:, e_idx])[0])
            print(f"  {nm:27s} {100*r2_ren:7.2f}% {100*r2_epo:7.2f}% {100*r2_all:7.2f}% [{100*lo_ci:5.1f}%, {100*hi_ci:5.1f}%] {rho_raw:+13.3f} {rho_adj:+13.3f}")

            if cent == "none" and nm.startswith(("D1 ", "D2 ")):
                v_i = 1.0 - (res[:, strict] - res[:, strict].mean(axis=0)).var(axis=0) / ys.var(axis=0)
                v_days.append(v_i)

            if cent == "none" and nm.startswith("D1 "):
                sd_d_hc = float(d[p].std(ddof=1))
                sd_d_me = float(d[is_case].std(ddof=1))
                print(f"    Day-1 disagreement SD: HC={sd_d_hc:.3f}, ME={sd_d_me:.3f} log2")
                for s_val in sorted(pd.unique(sites[is_case])):
                    smask = (sites[is_case] == s_val)
                    if smask.sum() >= 5:
                        rr = float(stats.spearmanr(d[is_case][smask], yp[smask, r_idx])[0])
                        re_ = float(stats.spearmanr(d[is_case][smask], yp[smask, e_idx])[0])
                        print(f"    Site {s_val} (n={int(smask.sum())}): rho(D,REN)={rr:.3f}, rho(D,EPO)={re_:.3f}")

        if cent == "none" and len(v_days) == 2:
            mn = np.minimum(v_days[0], v_days[1])
            print(
                f"  Probes exceeding R^2 threshold on BOTH Day 1 & Day 2 (out of {int(strict.sum()):,} strict): "
                f">25%={int((mn>0.25).sum()):,} | >50%={int((mn>0.50).sum()):,} | "
                f">75%={int((mn>0.75).sum()):,} | >90%={int((mn>0.90).sum()):,}"
            )
    return 0


# ---------------------------------------------------------------------------
# Main CLI
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description="Dynamic CPET, severe metabolic cliff, and CSF replications (live public Appelman 2024 + optional controlled-access mapMECFS/NIH)."
    )
    ap.add_argument(
        "--public-only",
        action="store_true",
        help="Run ONLY the 100% public live-downloading Appelman 2024 post-PEM muscle/blood lockstep verification (zero controlled-access files needed).",
    )
    ap.add_argument(
        "--check",
        choices=[
            "appelman-postpem",
            "xanthine-caffeine",
            "severe-cliffs",
            "mybpc1",
            "fumarate",
            "seahorse",
            "csf-catecholamines",
            "dual-dilution",
            "all",
        ],
        default="all",
        help="Sub-check to run (default: all; or appelman-postpem when --public-only is set).",
    )
    ap.add_argument(
        "--mapmecfs-dir",
        "--data-dir",
        dest="data_dir",
        type=Path,
        action="append",
        default=[],
        help="Authorized local directory containing controlled-access files (repeatable; alias: --data-dir).",
    )
    ap.add_argument(
        "--exclude-id",
        action="append",
        default=[],
        help="Optional participant ID(s) to exclude (e.g. a documented shipping/pre-analytical outlier).",
    )
    ap.add_argument("--cache-dir", type=Path, default=Path("./cache"), help="Cache directory for public downloads.")
    ap.add_argument("--out-dir", type=Path, default=None, help="Optional output directory for public Appelman TSVs.")
    ap.add_argument("--local-appelman-xlsx", type=Path, default=None, help="Optional local path to Appelman 2024 MOESM4_ESM.xlsx.")
    args = ap.parse_args()

    excl = set(args.exclude_id or [])
    dirs = list(args.data_dir or [])

    if args.public_only:
        return run_appelman_postpem(args.cache_dir, args.out_dir, args.local_appelman_xlsx)

    if args.check == "appelman-postpem":
        return run_appelman_postpem(args.cache_dir, args.out_dir, args.local_appelman_xlsx)

    if not dirs:
        print(
            "No --mapmecfs-dir / --data-dir supplied for controlled-access checks.\n"
            "Tip: run `python reproduce.py --public-only` for immediate 100% public Appelman 2024 verification!"
        )
        return 2

    checks = {
        "appelman-postpem": lambda: run_appelman_postpem(args.cache_dir, args.out_dir, args.local_appelman_xlsx),
        "xanthine-caffeine": lambda: check_xanthine_caffeine(dirs, excl),
        "severe-cliffs": lambda: check_severe_cliffs(dirs),
        "mybpc1": lambda: check_mybpc1(dirs, excl),
        "fumarate": lambda: check_fumarate(dirs, excl),
        "seahorse": lambda: check_seahorse(dirs),
        "csf-catecholamines": lambda: check_csf_catecholamines(dirs),
        "dual-dilution": lambda: check_dual_dilution(dirs, excl),
    }

    to_run = list(checks.keys()) if args.check == "all" else [args.check]
    rc = 0
    for name in to_run:
        res = checks[name]()
        if res != 0:
            rc = res
    if rc == 0:
        print("\nCompleted cleanly (aggregate statistics only — zero participant IDs).")
    return rc


if __name__ == "__main__":
    sys.exit(main())
