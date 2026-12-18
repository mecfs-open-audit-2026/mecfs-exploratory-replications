#!/usr/bin/env python3
"""Standalone Tier-B reproduction script for dynamic post-CPET and CSF audits.

CONTROLLED-ACCESS DATA REQUIRED:
  This script bundles NO controlled-access files, NO participant identifiers, and
  NO hardcoded fallback result tables. Authorized researchers must supply local
  copies of the upstream datasets via --data-dir (repeatable).

Sub-checks (--check):
  mybpc1             24h post-CPET MYBPC1 (SomaScan 7648-9) ANCOVA with TubeQC,
                     Global_Median_Soma, and Day-1 15m lactate+succinate adjustment,
                     plus 10,000x Freedman-Lane permutation, greedy WC-Drop-3, and
                     sex/site stratum sign consistency (aggregate only).
  fumarate           ~24.5h D2-POST repeat Fumarate (D2-POST | D1-POST) vs cumulative
                     (D2-POST | D1-PRE) ANCOVA, +15m lactate+succinate adjustment, and
                     1:1 Day-1 15m-lactate-matched paired check.
                     NOTE: D2-POST draws occurred ~24.5h after Day 1 (15-20 min after
                     CPET2), NOT at 48h resting recovery.
  seahorse           NIH intramural paired PBMC Seahorse OCR kinetics (24h, 48h, 72h
                     vs Baseline) ANCOVA with 10,000x Freedman-Lane permutation and
                     greedy WC-Drop-3.
  csf-catecholamines Drug-free targeted HPLC CSF catecholamines (MHPG, DHPG, NE, DOPA,
                     DA, DOPAC, HVA, and ratios) adjusted for Age+Sex (+BMI sensitivity)
                     across PI-ME/CFS, PASC, PD, and HV, plus catechol-drug effect check.
  dual-dilution      Cornell SomaScan dual-dilution probe disagreement (149 pairs):
                     fits control Day-1 slopes only, evaluates out-of-sample R^2 on
                     patients across D1, D2, and D2-PRE - D1-PRE for Renin (3396-54),
                     EPO (5813-58), and all strict single-probe assays, plus site-level
                     correlations and bin-centered sensitivity.
  all                Run all five checks.

Aggregate statistics only — zero participant IDs are printed.
Research replication only — not clinical or medical advice.
"""

from __future__ import annotations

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


REQUIRED_FILES = {
    "soma_assay": "somalogic_fully_normalized_assay_data_export_for_rti.tsv",
    "soma_pheno": "somalogic_fully_normalized_phenotype_export_for_rti.tsv",
    "soma_codebook": "somalogic_fullynormalized_codebook.tsv",
    "met_assay": "metabolon_plasma_origscale_assay_data_with_supplemental_columns_export_for_rti.tsv",
    "met_pheno": "metabolon_plasma_origscale_phenotype_export_for_rti.tsv",
    "cornell_demo": "demographic_detail_export_for_rti_2024_04_12.tsv.txt",
    "nih_seahorse": "datafile-seahorse-mitochondrial-function_cpet.csv",
    "nih_demo": "datafile-demographics-dataset.csv",
    "aregawi_csf": "Supplementary File 1 Indiv. Data.xlsx",
}

TUBE_QC_SEQIDS = ["2697-7", "17165-1", "2609-59", "2580-83", "2836-68"]  # PF4, PPBP, CST3, MPO, LCN2


# ---------------------------------------------------------------------------
# File discovery & access instructions
# ---------------------------------------------------------------------------

def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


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
        "  1. Cornell 2-day CPET SomaScan, Metabolon HD4, and demographics:\n"
        "     Apply via mapMECFS (https://www.mapmecfs.org, NIH/NINDS U24NS105535).\n"
        "  2. NIH Intramural PI-ME/CFS demographics and PBMC Seahorse OCR:\n"
        "     Apply via mapMECFS (NIH Intramural Study, protocol 16-N-0058).\n"
        "  3. Targeted HPLC CSF catecholamines (Aregawi/Goldstein/Walitt):\n"
        "     Obtain Supplementary File 1 from the corresponding NIH 16-N-0058 release\n"
        "     (check upstream publication/repository terms before redistributing).\n"
        "\nRe-run with: python reproduce.py --data-dir <authorized_dir> [--data-dir <extra_dir>] --check <name>\n"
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
    # Ordinal numeric codes for binned age/BMI if non-numeric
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
    """Greedy 1:1 matching of ME to HC on Day-1 15m lactate delta (returns index pairs)."""
    pairs: List[Tuple[int, int]] = []
    used_hc: Set[int] = set()
    # Sort ME indices by descending lactate to match highest-exertion ME to HC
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

    # Global sample-median SomaScan shift across all probes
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

    # Sex and site stratum sign consistency (aggregate only)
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

        print(f"\nContrast: {contrast} | N={len(df.dropna(subset=['y0','y1']))} "
              f"(ME={int(df.dropna(subset=['y0','y1'])['case'].sum())}, HC={int((df.dropna(subset=['y0','y1'])['case']==0).sum())})")
        dd = df.dropna(subset=["y0", "y1"])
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

        # 1:1 Day-1 15m-lactate-matched pair check (caliper = 0.25 log2, baseline+demo ANCOVA)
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
    # Infer PI-ME/CFS group code cleanly from Fukuda Criteria column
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
            # BMI sensitivity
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


def _calc_disagreement(Y: np.ndarray, cb: pd.DataFrame, idx: List[Tuple[str, np.ndarray, np.ndarray]], cent: str) -> np.ndarray:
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
    assert cb.iloc[r_idx]["SomaId"] not in dual_somas and cb.iloc[e_idx]["SomaId"] not in dual_somas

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
                intercept, slope = beta[0], beta[1]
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
            # 1,500x patient bootstrap CI for combined strict energy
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
                site_str = []
                for s_val in sorted(pd.unique(sites[is_case])):
                    smask = (sites[is_case] == s_val)
                    if smask.sum() >= 5:
                        rr = float(stats.spearmanr(d[is_case][smask], yp[smask, r_idx])[0])
                        re_ = float(stats.spearmanr(d[is_case][smask], yp[smask, e_idx])[0])
                        site_str.append(f"Site {s_val} (n={int(smask.sum())}): rho(D,REN)={rr:.3f}, rho(D,EPO)={re_:.3f}")
                print(f"    Day-1 disagreement SD: HC={sd_d_hc:.3f}, ME={sd_d_me:.3f} log2")
                for ss in site_str:
                    print(f"    {ss}")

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
    ap = argparse.ArgumentParser(description="Tier-B controlled-access dynamic CPET and CSF replications (mapMECFS / NIH required).")
    ap.add_argument(
        "--check",
        choices=["mybpc1", "fumarate", "seahorse", "csf-catecholamines", "dual-dilution", "all"],
        default="all",
        help="Sub-check to run (default: all).",
    )
    ap.add_argument(
        "--data-dir",
        type=Path,
        action="append",
        required=True,
        help="Authorized local directory containing controlled-access files (repeatable).",
    )
    ap.add_argument(
        "--exclude-id",
        action="append",
        default=[],
        help="Optional participant ID(s) to exclude (e.g. a documented shipping/pre-analytical outlier).",
    )
    args = ap.parse_args()
    excl = set(args.exclude_id or [])

    checks = {
        "mybpc1": lambda: check_mybpc1(args.data_dir, excl),
        "fumarate": lambda: check_fumarate(args.data_dir, excl),
        "seahorse": lambda: check_seahorse(args.data_dir),
        "csf-catecholamines": lambda: check_csf_catecholamines(args.data_dir),
        "dual-dilution": lambda: check_dual_dilution(args.data_dir, excl),
    }

    to_run = list(checks.keys()) if args.check == "all" else [args.check]
    rc = 0
    for name in to_run:
        res = checks[name]()
        if res != 0:
            rc = res
    if rc == 0:
        print("\nCompleted cleanly (aggregate statistics only).")
    return rc


if __name__ == "__main__":
    sys.exit(main())
