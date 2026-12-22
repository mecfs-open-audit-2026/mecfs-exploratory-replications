#!/usr/bin/env python3
"""
Standalone Tier A (100% public data) reproduction:
Randomized Human Perturbations and Confound Audits Relevant to ME/CFS Hypotheses.

Sub-checks (--check):
  thalamus   : Randomized sleep-restriction / deprivation fMRI & eyes-open/closed
               thalamo-cortical coupling (Stockholm n=78, Wen D1 n=151, Beijing+IHB n=131).
  siltuximab : Randomized IL-6 blockade (iMCD siltuximab RCT, Zenodo 7010937) on the
               3 overlapping Bergen CycloME-nominated assays (HRG, CD27, MAP2K4),
               albumin/CRP/SAA1 controls, optional COVACTA overlap, and optional
               public Bergen 10-person pilot IgA vs IgM kinetics.
  rituxme    : RituxME 6-year follow-up (PLOS ONE 10.1371/journal.pone.0307484.s004,
               Trial 1, n=112): washout steps-PF covariance & counterfactual variance
               bound (r <= -0.76 for effect SD >= 1 unit).
  bc007      : Erlangen reCOVer trial (eClinicalMedicine 2025, mmc2.docx): saline-arm
               loss of GPCR-autoAb activity vs persistent FSS fatigue & Bell disability.
  imatinib   : CounterCOVID imatinib RCT (Nat Commun 2024, PMC10811341 MOESM6):
               public CD248/ANTXR2 acute-stress ratio treatment shift & day-9/day-28
               prognostic ORs (controlled-access 1,188-assay ME/CFS profile omitted).
  iron       : CKD HIF-PHI vs ESA active-comparator RCTs (ClinicalTrials.gov API v2)
               and EFFECT-KTx IV iron RCT (PMC13571158 mmc3.pdf).
  all        : Run every sub-check whose public input files are available.

Zero hardcoded headline results, zero controlled-access dependencies, zero participant IDs.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import pickle
import re
import subprocess
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import linalg, ndimage as ndi, stats
from scipy.optimize import linear_sum_assignment
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# Public download URLs (small/medium public files)
# ---------------------------------------------------------------------------
PUBLIC_URLS = {
    "rituxme": (
        "https://journals.plos.org/plosone/article/file"
        "?type=supplementary&id=10.1371/journal.pone.0307484.s004"
    ),
    "siltuximab": "https://zenodo.org/api/records/7010937/files/Source_Data_Zenodo.xlsx/content",
    "covacta": "https://pmc-oa-opendata.s3.amazonaws.com/PMC10470387.1/mmc2.csv",
    "imatinib": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC10811341.1/"
        "41467_2024_44986_MOESM6_ESM.xlsx"
    ),
    "effect_ktx_pdf": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13571158.1/mmc3.pdf",
    "ctgov_base": "https://clinicaltrials.gov/api/v2/studies/",
}

LARGE_ARCHIVE_NOTES = """
Large public archive instructions (not auto-downloaded by default):
  thalamus:
    - OSF Wen et al. (https://osf.io/ayj72/): download dataset1_connectivity.pkl (~166 MB)
      and dataset2/3/4_connectivity.pkl (~41-59 MB each).
    - Beijing & IHB eyes open/closed Brainnetome time series (Yandex public link from
      https://link.springer.com/article/10.1186/s40708-026-00305-1):
      BeijingEOEC.csv, coverage/*, timeseries_china/*, timeseries_ihb/*.
  bc007:
    - eClinicalMedicine 2025 supplement mmc2.docx (~1.4 MB) from
      https://doi.org/10.1016/j.eclinm.2025.103358 (publisher page may require browser download).
"""


def _download_file(url: str, dest: Path, timeout: int = 120) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    print(f"  [download] {url} -> {dest}")
    req = urllib.request.Request(url, headers={"User-Agent": "mecfs-exploratory-replications/1.0", "Accept": "*/*"})
    with urllib.request.urlopen(req, timeout=timeout) as resp, dest.open("wb") as fh:
        while True:
            chunk = resp.read(1 << 16)
            if not chunk:
                break
            fh.write(chunk)
    return dest


def _ols_hc3(X: np.ndarray, y: np.ndarray):
    """OLS with HC3 covariance for column 1 (treatment/exposure) or full matrix."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    single = y.ndim == 1
    if single:
        y = y[:, None]
    inv = np.linalg.inv(X.T @ X)
    proj = inv @ X.T
    beta = proj @ y
    resid = y - X @ beta
    h = np.clip((X * proj.T).sum(axis=1), 0.0, 1.0 - 1e-12)
    infl = resid * (proj[1] / (1.0 - h))[:, None]
    cov = infl.T @ infl
    df = X.shape[0] - X.shape[1]
    if single:
        return float(beta[1, 0]), float(np.sqrt(cov[0, 0])), df
    return beta[1], cov, df


# ---------------------------------------------------------------------------
# 1. THALAMUS (public fMRI connectivity & eyes-open/closed time series)
# ---------------------------------------------------------------------------
# Standard Brainnetome-246 parcel indices (0-based)
BNT_TH = np.arange(230, 246)
BNT_LEFT_TH = np.array([232, 234])
BNT_VIS = np.arange(188, 210)
BNT_MOT = np.r_[52:64, 154:162]
BNT_COMP = np.r_[14:16, 18:22]

# Standard Wen-442 (Schaefer-400 + Subcortex) parcel indices (0-based)
WEN_THA = np.array([404, 405, 406, 407, 420, 421, 422, 423])
WEN_VIS = np.array(list(range(0, 31)) + list(range(200, 230)))
WEN_SOMMOT = np.array(list(range(31, 68)) + list(range(230, 270)))
WEN_CONT = np.array(list(range(126, 148)) + list(range(331, 361)))


class _ReadArrays(pickle.Unpickler):
    """Restricted unpickler allowing only NumPy array reconstruction."""

    def find_class(self, module, name):
        import numpy._core.multiarray as multi

        allowed = {
            ("numpy.core.multiarray", "_reconstruct"): multi._reconstruct,
            ("numpy._core.multiarray", "_reconstruct"): multi._reconstruct,
            ("numpy", "ndarray"): np.ndarray,
            ("numpy", "dtype"): np.dtype,
        }
        if (module, name) in allowed:
            return allowed[(module, name)]
        raise pickle.UnpicklingError(f"Disallowed pickle global: {(module, name)}")


class _ReadStudy(_ReadArrays):
    """Restricted unpickler for OSF dataset1_connectivity.pkl (includes DataFrame)."""

    def find_class(self, module, name):
        from pandas._libs.internals import _unpickle_block
        from pandas.core.indexes.base import _new_Index
        from pandas.core.internals.managers import BlockManager

        allowed = {
            ("pandas.core.frame", "DataFrame"): pd.DataFrame,
            ("pandas.core.internals.managers", "BlockManager"): BlockManager,
            ("pandas._libs.internals", "_unpickle_block"): _unpickle_block,
            ("builtins", "slice"): slice,
            ("pandas.core.indexes.base", "_new_Index"): _new_Index,
            ("pandas.core.indexes.base", "Index"): pd.Index,
            ("pandas.core.indexes.range", "RangeIndex"): pd.RangeIndex,
        }
        if (module, name) in allowed:
            return allowed[(module, name)]
        return super().find_class(module, name)


def _summarize_groups(groups, weights):
    b = sum(w * g.mean() for w, g in zip(weights, groups))
    vs = [w**2 * g.var(ddof=1) / len(g) for w, g in zip(weights, groups)]
    se = np.sqrt(sum(vs))
    df = sum(vs) ** 2 / sum(v**2 / (len(g) - 1) for v, g in zip(vs, groups))
    hw95 = stats.t.ppf(0.975, df) * se
    hw975 = stats.t.ppf(0.9875, df) * se
    return b, se, df, b - hw95, b + hw95, b - hw975, b + hw975


def check_thalamus(data_dir: Path | None, thalamus_dir: Path | None) -> bool:
    print("\n=== CHECK: thalamus (randomized sleep loss & eye state fMRI) ===")
    base = thalamus_dir or (data_dir / "thalamus" if data_dir else None)
    if base is None or not base.exists():
        print("  SKIPPED: pass --thalamus-dir <dir> (or place files under <data-dir>/thalamus).")
        print(LARGE_ARCHIVE_NOTES.strip())
        return False

    def _scores(v, m, c):
        return pd.DataFrame({"visual": v, "motor": m, "joint": (v + m) / 2.0, "split": v - m, "comparison": c})

    # --- Part A: Eyes open minus eyes closed (Beijing n=47 + IHB n=84) ---
    bnt_ok = (
        (base / "BeijingEOEC.csv").exists()
        and (base / "timeseries_china" / "Brainnetome" / "china_open_Brainnetome_strategy-3_noGSR.npy").exists()
        and (base / "timeseries_ihb" / "Brainnetome" / "ihb_open_Brainnetome_strategy-3_noGSR.npy").exists()
    )
    if bnt_ok:
        china_dir = base / "timeseries_china" / "Brainnetome"
        ids = (china_dir / "subject_order_china.txt").read_text().splitlines()
        keep = np.array(["3258811" not in w for w in ids])
        ids = np.array(ids)[keep]
        meta = pd.read_csv(base / "BeijingEOEC.csv")
        meta.index = meta.SubjectID.astype(str).str.replace("sub-", "", regex=False).radd("sub-")
        meta = meta.loc[ids]
        order = np.where(meta.Session_2 == "open", 1, -1)
        sys_idx = np.concatenate([BNT_VIS, BNT_MOT, BNT_COMP])

        def _eye_run(site, eye, proc, seed):
            arr = np.load(
                base / f"timeseries_{site}" / "Brainnetome" / f"{site}_{eye}_Brainnetome_strategy-3_{proc}.npy",
                allow_pickle=False,
            )
            if site == "china":
                if eye == "close":
                    arr = arr[:, :, :, 1]
                arr = arr[keep]
            cov = np.load(base / "coverage" / f"{site}_Brainnetome_parcel_coverage.npy")
            assert (cov[np.r_[BNT_TH, sys_idx]] >= 0.10).all()

            def _whiten(ix):
                y = arr[:, :, ix].astype(np.float64)
                y -= y.mean(axis=1, keepdims=True)
                return y / np.linalg.norm(y, axis=1, keepdims=True)

            fc = np.arctanh(_whiten(seed).transpose(0, 2, 1) @ _whiten(sys_idx))
            parts = np.split(fc, [len(BNT_VIS), len(BNT_VIS) + len(BNT_MOT)], axis=2)
            return _scores(*[p.mean(axis=(1, 2)) for p in parts])

        print("  Eyes open minus closed (noGSR, bilateral thalamus, n=131):")
        for label, seed in [("bilateral", BNT_TH), ("left", BNT_LEFT_TH)]:
            diff_ch = _eye_run("china", "open", "noGSR", seed) - _eye_run("china", "close", "noGSR", seed)
            diff_ih = _eye_run("ihb", "open", "noGSR", seed) - _eye_run("ihb", "close", "noGSR", seed)
            groups = [diff_ch[order < 0], diff_ch[order > 0], diff_ih]
            for col in ("motor", "visual", "joint"):
                col_groups = [g[col] for g in groups]
                b, se, df, lo95, hi95, lo975, hi975 = _summarize_groups(col_groups, [0.25, 0.25, 0.5])
                ci = f"[{lo975:+.4f}, {hi975:+.4f}] (97.5%)" if col == "joint" else f"[{lo95:+.4f}, {hi95:+.4f}] (95%)"
                print(f"    {label:9s} {col:7s}: {b:+.4f} {ci}, df={df:.1f}")
    else:
        print("  NOTE: Beijing/IHB eyes-state files not found; skipping Part A.")

    # --- Part B: Wen et al. crossover sleep deprivation datasets (D4 Stockholm, D2, D3) ---
    ix, jx = np.tril_indices(442, -1)
    edges = []
    for net in (WEN_VIS, WEN_SOMMOT, WEN_CONT):
        mask = (np.isin(ix, WEN_THA) & np.isin(jx, net)) | (np.isin(jx, WEN_THA) & np.isin(ix, net))
        edges.append(mask)

    print("  Paired sleep loss minus usual sleep (Wen-442 bilateral thalamus):")
    for ds_num, label in [(4, "Stockholm randomized"), (2, "Chai TSD (fixed-order caveat)"), (3, "PDC TSD (caveat)")]:
        fp = base / f"dataset{ds_num}_connectivity.pkl"
        if not fp.exists():
            print(f"    {label}: missing {fp.name}")
            continue
        with fp.open("rb") as fh:
            data = _ReadArrays(fh).load()
        ids_list = [np.array(w) for w in data["all_session_subjects"]]
        x_list = [np.array(w) for w in data["all_session_conn_vec"]]
        diffs = []
        for i in range(0, len(ids_list), 2):
            assert np.array_equal(ids_list[i], ids_list[i + 1])
            s0 = _scores(*[np.arctanh(x_list[i][:, e].astype(float)).mean(axis=1) for e in edges])
            s1 = _scores(*[np.arctanh(x_list[i + 1][:, e].astype(float)).mean(axis=1) for e in edges])
            diffs.append(s1 - s0)
        g = pd.concat(diffs, ignore_index=True)
        for col in ("motor", "visual", "joint"):
            b, se, df, lo95, hi95, lo975, hi975 = _summarize_groups([g[col]], [1.0])
            ci = f"[{lo975:+.4f}, {hi975:+.4f}] (97.5%)" if col == "joint" else f"[{lo95:+.4f}, {hi95:+.4f}] (95%)"
            print(f"    {label:30s} n={len(g):2d} {col:7s}: {b:+.4f} {ci}")

    # --- Part C: Wen et al. Dataset 1 randomized sleep loss + recovery night (n=151) ---
    d1 = base / "dataset1_connectivity.pkl"
    if d1.exists():
        with d1.open("rb") as fh:
            data = _ReadStudy(fh).load()
        info = data["info_DF"]
        df = info.set_index("Subjects").deprive_labels.to_frame().astype(int)
        take = np.isin(ix, WEN_THA) & np.isin(jx, WEN_SOMMOT)
        for col_name, a, v in zip(
            ["morning", "evening", "next"],
            [np.array(w) for w in data["all_session_subjects"]],
            [np.array(w) for w in data["all_session_conn_vec"]],
        ):
            df[col_name] = pd.Series(np.arctanh(v[:, take].astype(float)).mean(axis=1), index=a)
        df["change"] = df["next"] - df["morning"]
        df["matched_mix"] = df["next"] - df["evening"]
        print(f"  Wen D1 randomized sleep deprivation + recovery (n={len(df)}, equal weight on SR+TSD vs normal):")
        for col in ("morning", "change", "next", "evening", "matched_mix"):
            grp = df.groupby("deprive_labels")[col]
            m = grp.mean()
            n_g = grp.count()
            w = np.array([-1.0, 0.5, 0.5])
            est = float(w @ m)
            vs = w**2 * grp.var(ddof=1) / n_g
            dof = float(vs.sum() ** 2 / ((vs**2 / (n_g - 1)).sum()))
            hw = stats.t.ppf(0.975, dof) * np.sqrt(vs.sum())
            print(
                f"    {col:12s}: diff={est:+.4f} [{est - hw:+.4f}, {est + hw:+.4f}] "
                f"(normal={m[0]:+.4f} n={n_g[0]}, SR={m[1]:+.4f} n={n_g[1]}, TSD={m[2]:+.4f} n={n_g[2]})"
            )
    else:
        print(f"  NOTE: {d1.name} not found; skipping Part C.")
    return True


# ---------------------------------------------------------------------------
# 2. SILTUXIMAB (+ optional COVACTA overlap & Bergen 10-person IgA>IgM pilot)
# ---------------------------------------------------------------------------
COVACTA_DOWN_28 = [
    "CALCA", "GPR37", "FCRL5", "TNC", "CCL23", "CCL20", "MMP8", "CD79B", "OLR1",
    "VSIG4", "OSM", "EFNA1", "SPP1", "AZU1", "MZB1", "CALB1", "IGFBP4", "IPCEF1",
    "MNDA", "PFKFB2", "RASSF2", "NCF2", "PLA2G2A", "LBP", "IGSF3", "IL5RA",
    "SPINK1", "CHI3L1",
]


def _siltuximab_frame(book_path: Path):
    wb = openpyxl.load_workbook(book_path, read_only=True, data_only=True)

    def _sheet(name):
        it = wb[name].values
        return pd.DataFrame(it, columns=next(it))

    ix = _sheet("Target_Information")
    ix.index = ix.SeqId.str.split("_").str[0]
    keys = ["4996-66", "5412-53", "5242-37"]
    assert ix.loc[keys].UniProt.tolist() == ["P04196", "P26842", "P45985"]
    labs = ix.loc[keys].SomaId.tolist()
    saa_col = ix.loc["4336-2", "SomaId"]
    alb_col = ix.loc[ix.UniProt == "P02768", "SomaId"].tolist()

    arms = {"Siltuximab + BSC": 1, "Placebo + BSC": 0}
    visits = {"Cycle1_Day1": 1, "Cycle1_Day8": 8, "Cycle4_Day1": 64}
    id_col = "patient_id_new"
    visit_col = "Siltuximab_Cycle_Derived"

    z = _sheet("Normalized Proteomics (Primary)")
    a = z.loc[z.Study_Arm.isin(arms) & z.experiment.eq("JRD-16")].copy()
    a["day"] = a[visit_col].map(visits)
    a["z"] = a.Study_Arm.map(arms)
    a = a.sort_values("aliquot").reset_index(drop=True)

    cur = a[labs].to_numpy(float)
    out = pd.DataFrame(cur, index=a.index, columns=keys)
    out["eq_mean_3"] = cur.mean(axis=1)
    out["SAA1"] = a[saa_col].astype(float)
    if alb_col:
        alb_mat = a[alb_col].to_numpy(float).mean(axis=1)
        out["ALB_soma"] = alb_mat
        out["eq_mean_3_minus_alb"] = out["eq_mean_3"] - alb_mat
    panel = out.groupby([a[id_col], a["day"]]).mean().unstack()
    arm_ser = a.groupby(id_col)["z"].first()

    # Clinical labs (including Cycle 1 & Cycle 4 IgA, IgM, IgG, and baseline steroid use)
    clin_raw = _sheet("Clinical (Primary)")
    clin_sub = clin_raw[clin_raw.CNTO_Study_Arm.isin(arms)].copy()
    clin = clin_sub.set_index(id_col)
    for k, cols in [
        ("CRP", ["CRP_Cycle_1_Day_1_Derived", "CRP_Cycle_1_Day_8", "CRP_Cycle_4_Day_1"]),
        ("albumin_clin", ["Albumin_Cycle_1_Day_1", None, "Albumin_Cycle_4_Day_1"]),
    ]:
        for d, c in zip([1, 8, 64], cols):
            if c is None or c not in clin.columns:
                continue
            u = pd.to_numeric(clin[c].where(clin[c] != "NA"), errors="coerce")
            panel[(k, d)] = u.groupby(level=0).mean().reindex(arm_ser.index)

    # One clinical record per participant for Cycle-4 clinical IgA/IgM/IgG ANCOVA
    ig_col_map = {
        "Immunoglobulin_A_Cycle_1_Day_1": "IgA0",
        "Immunoglobulin_A_Cycle_4_Day_1": "IgA1",
        "Immunoglobulin_M_Cycle_1_Day_1": "IgM0",
        "Immunoglobulin_M_Cycle_4_Day_1": "IgM1",
        "Immunoglobulin_G_Cycle_1_Day1": "IgG0",
        "Immunoglobulin_G_Cycle_4_Day1": "IgG1",
    }
    clin_dedup = clin_sub.drop_duplicates(id_col).set_index(id_col)
    clin_ig = pd.DataFrame(index=clin_dedup.index)
    clin_ig["z"] = clin_dedup["CNTO_Study_Arm"].map(arms).astype(float)
    if "Corticosteroids_Baseline" in clin_dedup.columns:
        clin_ig["steroid"] = pd.to_numeric(
            clin_dedup["Corticosteroids_Baseline"].where(clin_dedup["Corticosteroids_Baseline"] != "NA"),
            errors="coerce",
        ).fillna(-1).astype(int)
    else:
        clin_ig["steroid"] = 0
    for src_c, dst_c in ig_col_map.items():
        if src_c in clin_dedup.columns:
            clin_ig[dst_c] = pd.to_numeric(clin_dedup[src_c].where(clin_dedup[src_c] != "NA"), errors="coerce")
    wb.close()
    return panel, arm_ser, keys, ix, a, id_col, clin_ig


def check_siltuximab(
    data_dir: Path | None,
    siltuximab_file: Path | None,
    covacta_file: Path | None,
    iga_igm_file: Path | None,
    download: bool,
) -> bool:
    print("\n=== CHECK: siltuximab (iMCD randomized IL-6 blockade & IgA/IgM kinetics) ===")
    sp = siltuximab_file or (data_dir / "siltuximab" / "source.xlsx" if data_dir else None)
    if (sp is None or not sp.exists()) and download and data_dir is not None:
        sp = _download_file(PUBLIC_URLS["siltuximab"], data_dir / "siltuximab" / "source.xlsx")
    if sp is None or not sp.exists():
        print("  SKIPPED: pass --siltuximab-file <source.xlsx> or --data-dir <dir> --download (Zenodo 7010937).")
        return False

    panel, g, keys, ix, raw_a, id_col, clin_ig = _siltuximab_frame(sp)
    labels = {"4996-66": "HRG (4996-66)", "5412-53": "CD27 (5412-53)", "5242-37": "MAP2K4 (5242-37)"}
    print(f"  Participants with JRD-16 assignment: drug={int((g == 1).sum())}, placebo={int((g == 0).sum())}")
    print("  Baseline-adjusted ANCOVA (log2, HC3 SE; siltuximab minus placebo):")
    for day in (8, 64):
        common = panel["eq_mean_3"][[1, day]].notna().all(axis=1)
        nd = int((g[common] == 1).sum())
        np_ = int((g[common] == 0).sum())
        print(f"  Day {day} (paired n={nd} drug vs {np_} placebo):")
        for k in [*keys, "eq_mean_3", "ALB_soma", "eq_mean_3_minus_alb", "SAA1", "CRP"]:
            if (k, day) not in panel.columns or (k, 1) not in panel.columns:
                continue
            m = common & panel[(k, 1)].notna() & panel[(k, day)].notna()
            X = np.column_stack([np.ones(m.sum()), g[m].to_numpy(float), panel[(k, 1)][m].to_numpy(float)])
            y = panel[(k, day)][m].to_numpy(float)
            b, se, df = _ols_hc3(X, y)
            hw = stats.t.ppf(0.975, df) * se
            pval = 2.0 * stats.t.sf(abs(b / se), df)
            name = labels.get(k, k)
            print(f"    {name:22s}: {b:+.4f} [{b - hw:+.4f}, {b + hw:+.4f}], p={pval:.3g}")
        # Joint equality test across the 3 assays (equal log2 shift across HRG, CD27, MAP2K4)
        arm = g[common].to_numpy(float)
        init = panel.xs(1, axis=1, level=1).loc[common, keys].to_numpy(float)
        post = panel.xs(day, axis=1, level=1).loc[common, keys].to_numpy(float)
        b_vec, v_mat, df_j = _ols_hc3(np.c_[np.ones(len(arm)), arm, init], post)
        L = linalg.null_space(np.ones((1, 3))).T
        u = L @ b_vec
        f_stat = float(u @ np.linalg.solve(L @ v_mat @ L.T, u) / 2.0)
        f_p = float(stats.f.sf(f_stat, 2, df_j))
        print(f"    Joint equal-shift F(2,{df_j})={f_stat:.3f}, p={f_p:.4g}")

    print(
        "  Note: Projecting these 3 assays onto the historical Bergen CycloME 35-person "
        "responder-vs-nonresponder contrast requires those private/Tier-B clinical weights; "
        "only public unweighted siltuximab contrasts are computed here."
    )

    # Cycle-4 Clinical IgA/IgM Ratio ANCOVA (baseline ratio + baseline steroid adjusted, HC3 SE, t df)
    if {"IgA0", "IgA1", "IgM0", "IgM1"}.issubset(clin_ig.columns):
        ig_p = clin_ig[clin_ig[["IgA0", "IgA1", "IgM0", "IgM1"]].gt(0).all(axis=1)].copy()
        ig_p["ratio0"] = ig_p["IgA0"] / ig_p["IgM0"]
        ig_p["ratio1"] = ig_p["IgA1"] / ig_p["IgM1"]
        ig_p["both0"] = np.sqrt(ig_p["IgA0"] * ig_p["IgM0"])
        ig_p["both1"] = np.sqrt(ig_p["IgA1"] * ig_p["IgM1"])
        print("  Cycle-4 clinical immunoglobulin ANCOVA (log scale, baseline + steroid adjusted, HC3 SE):")
        for lbl, c0, c1, frame in [
            ("IgA/IgM ratio", "ratio0", "ratio1", ig_p),
            ("IgA", "IgA0", "IgA1", ig_p),
            ("IgM", "IgM0", "IgM1", ig_p),
            ("GeomMean(IgA,IgM)", "both0", "both1", ig_p),
            ("IgG", "IgG0", "IgG1", clin_ig),
        ]:
            if c0 not in frame.columns or c1 not in frame.columns:
                continue
            sub_ig = frame[frame[[c0, c1]].gt(0).all(axis=1)].copy()
            Z_ig = np.column_stack([
                np.ones(len(sub_ig)),
                sub_ig["z"].to_numpy(float),
                np.log(sub_ig[c0].to_numpy(float)),
                (sub_ig["steroid"] == 1).to_numpy(float),
            ])
            if (sub_ig["steroid"] < 0).any():
                Z_ig = np.column_stack([Z_ig, (sub_ig["steroid"] < 0).to_numpy(float)])
            mdl_ig = sm.OLS(np.log(sub_ig[c1].to_numpy(float)), Z_ig).fit(cov_type="HC3", use_t=True)
            ratio = float(np.exp(mdl_ig.params[1]))
            ci_lo, ci_hi = float(np.exp(mdl_ig.conf_int()[1, 0])), float(np.exp(mdl_ig.conf_int()[1, 1]))
            pct_red = (1.0 - ratio) * 100.0
            pct_lo, pct_hi = (1.0 - ci_hi) * 100.0, (1.0 - ci_lo) * 100.0
            n1_ig = int((sub_ig["z"] == 1).sum())
            n0_ig = int((sub_ig["z"] == 0).sum())
            print(
                f"    {lbl:18s} (n={len(sub_ig):2d}: {n1_ig} drug vs {n0_ig} plc): "
                f"ratio={ratio:.3f} [{ci_lo:.3f}, {ci_hi:.3f}] "
                f"({-pct_red:+.1f}% [{pct_lo:.1f}% to {pct_hi:.1f}% lower]), p={mdl_ig.pvalues[1]:.4g}"
            )

    # Optional COVACTA tocilizumab overlap (100% public)
    cp = covacta_file or (data_dir / "siltuximab" / "mmc2.csv" if data_dir else None)
    if (cp is None or not cp.exists()) and download and data_dir is not None:
        cp = _download_file(PUBLIC_URLS["covacta"], data_dir / "siltuximab" / "mmc2.csv")
    if cp is not None and cp.exists():
        cov = pd.read_csv(cp)
        cov = cov.dropna(subset=["From"]).drop_duplicates(subset=["From"])
        up_set = set(cov.loc[cov["Description"].isin(COVACTA_DOWN_28), "From"].astype(str))
        shared = ix[ix["UniProt"].astype(str).isin(up_set)]["SomaId"].tolist()
        if shared:
            mat = raw_a.groupby([id_col, "day"])[shared].mean().mean(axis=1).unstack()
            for day in (8, 64):
                m = mat[[1, day]].notna().all(axis=1)
                X = np.column_stack([np.ones(m.sum()), g[m].to_numpy(float), mat[1][m].to_numpy(float)])
                y = mat[day][m].to_numpy(float)
                b, se, df = _ols_hc3(X, y)
                pct = (2.0**b - 1.0) * 100.0
                hw = stats.t.ppf(0.975, df) * se
                lo_p, hi_p = (2.0 ** (b - hw) - 1.0) * 100.0, (2.0 ** (b + hw) - 1.0) * 100.0
                print(
                    f"  COVACTA-down unweighted overlap (k={len(shared)} assays, day {day}, n={int(m.sum())}): "
                    f"{b:+.4f} log2 ({pct:+.1f}% [{lo_p:+.1f}%, {hi_p:+.1f}%])"
                )
    else:
        print("  NOTE: COVACTA mmc2.csv not provided; skipping cross-trial IL-6 overlap.")

    # Optional public Bergen 10-person pilot (Table_1.xlsx, Frontiers in Medicine 2025)
    ip = iga_igm_file or (data_dir / "siltuximab" / "Table_1.xlsx" if data_dir else None)
    if ip is not None and ip.exists():
        wb = openpyxl.load_workbook(ip, data_only=True)

        def _load_pilot_sheet(name):
            rows = list(wb[name].iter_rows(values_only=True))
            hdr = []
            cur_w = None
            for col in rows[0][1:]:
                if col is not None:
                    cur_w = str(col).replace("\xa0", " ").strip()
                    hdr.append(cur_w)
                else:
                    hdr.append(f"{cur_w}_b" if cur_w is not None else f"col_{len(hdr)}")
            data_rows = []
            for r in rows[1:]:
                if r[0] is None:
                    continue
                data_rows.append([pd.to_numeric(v, errors="coerce") for v in r[1 : 1 + len(hdr)]])
            return pd.DataFrame(data_rows, columns=hdr)

        iga = _load_pilot_sheet("serum IgA")
        igm = _load_pilot_sheet("IgM")
        dsq = _load_pilot_sheet("DSQ-SF total score")
        wb.close()
        post_cols = [c for c in ("2 weeks", "4 weeks", "2 months", "5 months", "9 months") if c in iga.columns and c in igm.columns]
        iga_rel = iga[post_cols].div(iga["Baseline"], axis=0) - 1.0
        igm_rel = igm[post_cols].div(igm["Baseline"], axis=0) - 1.0
        valid = iga_rel.notna() & igm_rel.notna()
        n_gt = int((iga_rel[valid] < igm_rel[valid]).sum().sum())
        n_tot = int(valid.sum().sum())
        print("  Bergen 10-person pilot IgA vs IgM proportional loss (public Table_1.xlsx):")
        print(f"    IgA fell proportionally more than IgM: {n_gt}/{n_tot} paired post-baseline visits")
        if "4 weeks" in iga_rel.columns and "32" in dsq.columns and "0" in dsq.columns:
            loss_a = -iga_rel["4 weeks"]
            loss_m = -igm_rel["4 weeks"]
            comb_loss = 0.5 * (loss_a + loss_m)
            # Pre-treatment baseline mean (weeks -12..0) minus late post-treatment mean (weeks 32..66) if available
            dsq_imp = dsq["0"] - dsq["32"]
            ok = loss_a.notna() & loss_m.notna() & dsq_imp.notna()
            if ok.sum() >= 5:
                ra = stats.spearmanr(loss_a[ok], dsq_imp[ok]).statistic
                rm = stats.spearmanr(loss_m[ok], dsq_imp[ok]).statistic
                rc = stats.spearmanr(comb_loss[ok], dsq_imp[ok]).statistic
                rd = stats.spearmanr((loss_a - loss_m)[ok], dsq_imp[ok]).statistic
                print(
                    f"    Week-4 loss Spearman r vs wk0->wk32 DSQ-SF improvement (n={int(ok.sum())}): "
                    f"IgA={ra:+.2f}, IgM={rm:+.2f}, combined={rc:+.2f}, IgA-IgM={rd:+.2f}"
                )
    else:
        print("  NOTE: Bergen pilot Table_1.xlsx not provided; skipping IgA>IgM check.")
    return True


# ---------------------------------------------------------------------------
# 3. RITUXME (PLOS ONE 10.1371/journal.pone.0307484.s004)
# ---------------------------------------------------------------------------
def _rituxme_bounds(d_var: float, sd_x: float, c_min: float = 1.0) -> float:
    s = max(c_min, np.sqrt(max(0.0, -d_var)))
    return float((d_var / s - s) / (2.0 * sd_x))


def check_rituxme(data_dir: Path | None, rituxme_file: Path | None, download: bool) -> bool:
    print("\n=== CHECK: rituxme (washout138 covariance & clinical138 variance bound) ===")
    rp = rituxme_file or (data_dir / "rituxme" / "longterm.xlsx" if data_dir else None)
    if (rp is None or not rp.exists()) and download and data_dir is not None:
        rp = _download_file(PUBLIC_URLS["rituxme"], data_dir / "rituxme" / "longterm.xlsx")
    if rp is None or not rp.exists():
        print("  SKIPPED: pass --rituxme-file <longterm.xlsx> or --data-dir <dir> --download (PLOS ONE s004).")
        return False

    df = pd.read_excel(rp, na_values=["!"]).loc[lambda q: q.Trial.eq(1)].copy()
    cols = ["SF36PF_18", "Stepsmean_18m", "SF36_PF_6y", "SF36PF_0", "Stepsmean_0m"]
    z = df[cols].to_numpy(dtype=float)
    assert np.isfinite(z).all()
    arm = df["treatment_group"].to_numpy(dtype=int)
    hosp_col = [c for c in df.columns if "center" in c.lower() or "hosp" in c.lower() or "site" in c.lower()]
    n_act, n_plc = int((arm == 1).sum()), int((arm == 0).sum())
    print(f"  Trial 1 6-year follow-up cohort: n={len(df)} (rituximab={n_act}, placebo={n_plc})")

    # --- washout138 ---
    pf_loss = z[:, 0] - z[:, 2]  # SF36PF_18 - SF36_PF_6y
    steps_gain_k = (z[:, 1] - z[:, 4]) / 1000.0
    var_pf1 = float(np.var(pf_loss[arm == 1], ddof=1))
    var_pf0 = float(np.var(pf_loss[arm == 0], ddof=1))
    cov1 = float(np.cov(steps_gain_k[arm == 1], pf_loss[arm == 1], ddof=1)[0, 1])
    cov0 = float(np.cov(steps_gain_k[arm == 0], pf_loss[arm == 0], ddof=1)[0, 1])
    rng = np.random.default_rng(20261214)
    b_n = 10000
    d_var_boot = np.empty(b_n)
    d_cov_boot = np.empty(b_n)
    idx1 = np.where(arm == 1)[0]
    idx0 = np.where(arm == 0)[0]
    for b in range(b_n):
        i1 = rng.choice(idx1, size=len(idx1), replace=True)
        i0 = rng.choice(idx0, size=len(idx0), replace=True)
        d_var_boot[b] = np.var(pf_loss[i1], ddof=1) - np.var(pf_loss[i0], ddof=1)
        d_cov_boot[b] = (
            np.cov(steps_gain_k[i1], pf_loss[i1], ddof=1)[0, 1]
            - np.cov(steps_gain_k[i0], pf_loss[i0], ddof=1)[0, 1]
        )
    v_lo, v_hi = np.quantile(d_var_boot, [0.025, 0.975])
    c_lo, c_hi = np.quantile(d_cov_boot, [0.025, 0.975])
    print("  [washout] Month-18 to year-6 functional loss & early steps covariance:")
    print(
        f"    PF loss SD: rituximab={np.sqrt(var_pf1):.2f}, placebo={np.sqrt(var_pf0):.2f}; "
        f"var diff={var_pf1 - var_pf0:+.1f} [{v_lo:+.1f}, {v_hi:+.1f}] (predicted +400)"
    )
    print(
        f"    Cov(steps_k, PF_loss): rituximab={cov1:+.3f}, placebo={cov0:+.3f}; "
        f"diff={cov1 - cov0:+.3f} [{c_lo:+.3f}, {c_hi:+.3f}] (predicted +24)"
    )

    # --- clinical138 ---
    m_score = 0.5 * ((z[:, 0] - z[:, 3]) / 20.0 + (z[:, 1] - z[:, 4]) / 1200.0)
    m1, m0 = m_score[arm == 1], m_score[arm == 0]
    sd1, sd0 = float(np.std(m1, ddof=1)), float(np.std(m0, ddof=1))
    d_var = float(np.var(m1, ddof=1) - np.var(m0, ddof=1))
    pred_sd = float(np.sqrt(np.var(m0, ddof=1) + 1.0))
    r_max = _rituxme_bounds(d_var, sd0, c_min=1.0)
    mean_b, sd_b, r_b = np.empty(b_n), np.empty(b_n), np.empty(b_n)
    d_b = np.empty(b_n)
    for b in range(b_n):
        s1 = rng.choice(m1, size=len(m1), replace=True)
        s0 = rng.choice(m0, size=len(m0), replace=True)
        mean_b[b] = s1.mean() - s0.mean()
        v1b, v0b = np.var(s1, ddof=1), np.var(s0, ddof=1)
        d_b[b] = v1b - v0b
        sd_b[b] = np.sqrt(v1b) - np.sqrt(v0b + 1.0)
        r_b[b] = _rituxme_bounds(v1b - v0b, np.sqrt(v0b), c_min=1.0)
    print("  [clinical] Composite score M = (dPF/20 + dSteps/1200)/2 at month 18:")
    print(
        f"    Mean: rituximab={m1.mean():+.3f}, placebo={m0.mean():+.3f}, "
        f"diff={m1.mean() - m0.mean():+.3f} [{np.quantile(mean_b, 0.025):+.3f}, {np.quantile(mean_b, 0.975):+.3f}]"
    )
    print(
        f"    SD: rituximab={sd1:.3f}, placebo={sd0:.3f}, independent-effect pred={pred_sd:.3f}, "
        f"gap={sd1 - pred_sd:+.3f} [{np.quantile(sd_b, 0.025):+.3f}, {np.quantile(sd_b, 0.975):+.3f}]"
    )
    print(
        f"    Var diff: {d_var:+.3f} [{np.quantile(d_b, 0.025):+.3f}, {np.quantile(d_b, 0.975):+.3f}]"
    )
    print(
        f"    Upper r(R, placebo) bound (SD(R)>=1): {r_max:+.3f} "
        f"[{np.quantile(r_b, 0.025):+.3f}, {np.quantile(r_b, 0.975):+.3f}]"
    )
    # Missingness bound for 17 missing active out of 75 eligible
    a_obs = 58.0 / 75.0
    v_obs = float(np.var(m1, ddof=1))
    req_var = float(np.var(m0, ddof=1) + 1.0)
    k_miss = np.sqrt((req_var - a_obs * v_obs) / ((1.0 - a_obs) * v_obs))
    h_miss = np.sqrt((req_var - v_obs) / (a_obs * (1.0 - a_obs)))
    print(
        f"    Missingness sensitivity (58/75 active obs to reach D=+1): "
        f"SD ratio k={k_miss:.2f} (at h=0) or |h|={h_miss:.2f} (at k=1)"
    )
    if hosp_col:
        hc = hosp_col[0]
        worst = None
        for site in sorted(df[hc].dropna().unique()):
            sub = df[df[hc] != site]
            ms = m_score[df[hc].to_numpy() != site]
            am = arm[df[hc].to_numpy() != site]
            dv = float(np.var(ms[am == 1], ddof=1) - np.var(ms[am == 0], ddof=1))
            if worst is None or dv > worst[1]:
                worst = (site, dv, len(sub), _rituxme_bounds(dv, float(np.std(ms[am == 0], ddof=1)), 1.0))
        if worst:
            print(
                f"    Most influential site omitted ({hc}={worst[0]}, n={worst[2]}): "
                f"var diff={worst[1]:+.3f}, r_max={worst[3]:+.3f}"
            )
    return True


# ---------------------------------------------------------------------------
# 4. BC007 / Erlangen reCOVer trial (eClinicalMedicine 2025, mmc2.docx)
# ---------------------------------------------------------------------------
BC007_EXPECTED_SHA256 = "37127136f656f12edd8e45e4b3eb0094914bfe0b78af726c6dc14a3a8c90361f"


def _worst_case_improvers(a: np.ndarray, b: np.ndarray, delta: float) -> int:
    """Maximum number of individuals with b_i - a_i <= -delta across all pairings."""
    cost = np.where((b[None, :] - a[:, None]) <= -delta + 1e-9, -1, 0)
    ri, ci = linear_sum_assignment(cost)
    return int((-cost[ri, ci]).sum())


def check_bc007(data_dir: Path | None, bc007_file: Path | None) -> bool:
    print("\n=== CHECK: bc007 (Erlangen reCOVer GPCR-autoAb loss vs persistent fatigue) ===")
    bp = bc007_file or (data_dir / "bc007" / "mmc2.docx" if data_dir else None)
    if bp is None or not bp.exists():
        print("  SKIPPED: pass --bc007-file <mmc2.docx> (eClinicalMedicine 2025, DOI 10.1016/j.eclinm.2025.103358).")
        return False

    from PIL import Image

    sha = hashlib.sha256(bp.read_bytes()).hexdigest()
    if sha != BC007_EXPECTED_SHA256:
        print(f"  WARNING: SHA-256 mismatch ({sha[:12]}... vs expected {BC007_EXPECTED_SHA256[:12]}...).")

    with zipfile.ZipFile(bp) as zf:
        im = np.asarray(Image.open(io.BytesIO(zf.read("word/media/image4.tiff"))).convert("RGB"))
        doc = ET.fromstring(zf.read("word/document.xml"))

    def _cells(row):
        return ["".join(x.text or "" for x in c.findall(".//{*}t")).strip() for c in row.findall("{*}tc")]

    def _table(n):
        return [_cells(row) for row in doc.findall(".//{*}tbl")[n - 1].findall("./{*}tr")[2:]]

    # AutoAb transition counts (no participant IDs stored or printed)
    chron = defaultdict(dict)
    pid = None
    for name, v, a_val, _, b_val, _ in _table(29):
        if name:
            pid = name
        chron[pid][v] = a_val[0] + b_val[0]
    n_total = len(chron)
    n_v5_nn = sum(1 for d in chron.values() if d.get("V5") == "NN")
    n_pers_v7 = sum(1 for d in chron.values() if d.get("V5") == "NN" and d.get("V7") == "NN")
    print(f"  Total participants in fAAb table: {n_total}")
    print(f"  Lost both GPCR-autoAb signals by V5 (day 7): {n_v5_nn}/{n_total}; remained negative at V7 (day 28): {n_pers_v7}/{n_v5_nn}")

    days = {2: 0, 4: 2, 5: 7, 6: 14, 7: 28, 8: 42, 10: 44, 11: 49, 12: 56, 13: 70, 14: 91}
    spec = {
        "Bell": (140, 425, 145, 420, 10, 10, 11),
        "FSS": (1080, 1370, 1089.5, 1364.6, 72, 1 / 9, 12),
    }
    groups = {"lost": (66, 0, 54), "present": (52, 90, 137)}
    extracted = {}
    for scale, (y0, y1, top, bottom, k, step, table_n) in spec.items():
        by_grp = {}
        for status, rgb in groups.items():
            lbl, n_lbl = ndi.label((im[y0:y1] == rgb).all(axis=2), np.ones((3, 3)))
            scores = {v: [] for v in days}
            for j, reg in enumerate(ndi.find_objects(lbl)):
                yy, xx = np.nonzero(lbl[reg] == j + 1)
                x_c = np.mean(xx) + reg[1].start
                y_c = np.mean(yy) + reg[0].start + y0
                if x_c > 877 or x_c < 157:
                    continue
                idx = round((x_c - 184) / 65.5)
                v = list(days)[idx]
                t_val = (bottom - y_c) * k / (bottom - top)
                scores[v].append(round(t_val))
            by_grp[status] = scores
        pub = {int(r[0][1:]): [float(x.replace("\u00b7", ".")) for x in r[-3:]] for r in _table(table_n)}
        for v in (2, 7):
            neg, pos = by_grp["lost"][v], by_grp["present"][v]
            n_exp, mu, sd = pub[v]
            if len(neg) < 9 and scale == "Bell":
                fills = [
                    cand
                    for cand in combinations_with_replacement(range(11), 9 - len(neg))
                    if abs(np.mean(neg + pos + list(cand)) * step - mu) < 0.00501
                    and abs(np.std(neg + pos + list(cand), ddof=1) * step - sd) < 0.00501
                ]
                assert fills == [(4,) * (9 - len(neg))]
                neg.extend(fills[0])
            raw = np.array(neg + pos) * step
            assert abs(raw.mean() - mu) < 0.00501 and abs(raw.std(ddof=1) - sd) < 0.00501
        extracted[scale] = {g: {days[v]: np.array(s) * step for v, s in vals.items()} for g, vals in by_grp.items()}

    fss_lost_0 = extracted["FSS"]["lost"][0]
    fss_lost_28 = extracted["FSS"]["lost"][28]
    fss_pres_0 = extracted["FSS"]["present"][0]
    fss_pres_28 = extracted["FSS"]["present"][28]
    bell_lost_28 = extracted["Bell"]["lost"][28]

    n_ge_567 = int((fss_lost_28 >= 5.66).sum())
    n_bell_le40 = int((bell_lost_28 <= 40.0 + 1e-6).sum())
    ci_lo, ci_hi = stats.beta.ppf([0.025, 0.975], n_bell_le40, len(bell_lost_28) - n_bell_le40 + 1)
    if n_bell_le40 < len(bell_lost_28):
        ci_hi = stats.beta.ppf(0.975, n_bell_le40 + 1, len(bell_lost_28) - n_bell_le40)
    max_imp_05 = _worst_case_improvers(fss_lost_0, fss_lost_28, 0.5)
    print(
        f"  Saline-first lost fAAb (n={len(fss_lost_28)}): FSS day 0->28 = "
        f"{fss_lost_0.mean():.2f} -> {fss_lost_28.mean():.2f} "
        f"(rank-worse={int((np.sort(fss_lost_28) > np.sort(fss_lost_0)).sum())}, "
        f"tied={int((np.sort(fss_lost_28) == np.sort(fss_lost_0)).sum())})"
    )
    print(
        f"  Saline-first retained fAAb (n={len(fss_pres_28)}): FSS day 0->28 = "
        f"{fss_pres_0.mean():.2f} -> {fss_pres_28.mean():.2f}"
    )
    print(f"  Lost fAAb day-28 FSS >= 5.67/7: {n_ge_567}/{len(fss_lost_28)} (min={fss_lost_28.min():.2f})")
    print(f"  Lost fAAb max individuals improved >=0.5 pt under any pairing: {max_imp_05}/{len(fss_lost_28)}")
    print(
        f"  Lost fAAb day-28 Bell <= 40/100: {n_bell_le40}/{len(bell_lost_28)} "
        f"(exact 95% CI {100 * ci_lo:.1f}%-{100 * ci_hi:.1f}%)"
    )
    return True


# ---------------------------------------------------------------------------
# 5. IMATINIB / CounterCOVID (PMC10811341 MOESM6_ESM.xlsx — 100% public subset)
# ---------------------------------------------------------------------------
def _loo_brier(X: np.ndarray, y: np.ndarray) -> float:
    from scipy.special import expit

    preds = np.empty(len(y))
    for i in range(len(y)):
        m = np.ones(len(y), dtype=bool)
        m[i] = False
        res = sm.Logit(y[m], X[m]).fit(disp=False, maxiter=200)
        preds[i] = float(expit(X[i] @ res.params))
    return float(np.mean((y - preds) ** 2))


def check_imatinib(data_dir: Path | None, imatinib_file: Path | None, download: bool) -> bool:
    print("\n=== CHECK: imatinib (CounterCOVID public workbook, PMC10811341) ===")
    ip = imatinib_file or (data_dir / "imatinib" / "MOESM6_ESM.xlsx" if data_dir else None)
    if (ip is None or not ip.exists()) and download and data_dir is not None:
        ip = _download_file(PUBLIC_URLS["imatinib"], data_dir / "imatinib" / "MOESM6_ESM.xlsx")
    if ip is None or not ip.exists():
        print("  SKIPPED: pass --imatinib-file <MOESM6_ESM.xlsx> or --data-dir <dir> --download.")
        return False

    wb = openpyxl.load_workbook(ip, read_only=True, data_only=True)
    schema = list(wb.worksheets[1].values)
    seq_of = lambda s: s[4:].replace(".", "-")
    gene_map = {seq_of(r[0]): r[-1] for r in schema if isinstance(r[0], str) and r[0].startswith("seq.")}
    targets = {k for k, g in gene_map.items() if g in ("CD248", "ANTXR2")}
    cd_seqs = [k for k in targets if gene_map[k] == "CD248"]
    ant_seqs = [k for k in targets if gene_map[k] == "ANTXR2"]

    src = wb.worksheets[0].values
    hd = list(next(src))
    pre = hd.index("seq.10000.28")
    keep = {i: seq_of(k) for i, k in enumerate(hd) if isinstance(k, str) and k.startswith("seq.") and seq_of(k) in targets}
    meta_rows, prot_rows = [], []
    for row in src:
        meta_rows.append(row[:pre])
        prot_rows.append([row[k] for k in keep])
    wb.close()

    d = pd.DataFrame(meta_rows, columns=hd[:pre])
    x = pd.DataFrame(prot_rows, columns=list(keep.values()), dtype=float)
    cd_col = cd_seqs[0]
    ant_col = ant_seqs[0]
    d["ratio"] = np.log2(x[cd_col].to_numpy() / x[ant_col].to_numpy())

    # QC-passing samples (Column Check / RowCheck == 'PASS' if present)
    qc_col = [c for c in d.columns if "rowcheck" in c.lower() or "check" in c.lower()]
    if qc_col:
        dp = d[d[qc_col[0]].astype(str).str.upper() == "PASS"].copy()
    else:
        dp = d.copy()
    day_col = "day" if "day" in dp.columns else [c for c in dp.columns if c.lower() in ("timepoint", "day", "sampling_day")][0]
    id_col = "record_id" if "record_id" in dp.columns else [c for c in dp.columns if "id" in c.lower() and "sample" not in c.lower()][0]
    arm_col = "randomized_group_blind" if "randomized_group_blind" in dp.columns else [c for c in dp.columns if "random" in c.lower() or "treat" in c.lower() or "arm" in c.lower()][0]
    dp["day_num"] = pd.to_numeric(dp[day_col].astype(str).str.extract(r"(\d+)")[0], errors="coerce")
    dp["is_imatinib"] = dp[arm_col].astype(str).str.lower().str.contains("imat").astype(int)
    adm = dp[dp["day_num"].isin([0, 1])].copy()
    fol = dp[dp["day_num"].isin([2, 3])].copy()
    paired = pd.merge(adm[[id_col, "ratio", "is_imatinib"]], fol, on=[id_col, "is_imatinib"], suffixes=("_adm", "_fol"))
    print(
        f"  Passing samples={len(dp)}, unique participants={dp[id_col].nunique()}, "
        f"admission={len(adm)}, follow-up(d2-3)={len(fol)}, paired={len(paired)}"
    )
    print(f"  Assays used: CD248={cd_col}, ANTXR2={ant_col}")

    # Follow-up treatment assignment contrast
    r_plc = fol.loc[fol["is_imatinib"] == 0, "ratio"].to_numpy()
    r_trt = fol.loc[fol["is_imatinib"] == 1, "ratio"].to_numpy()
    tt = stats.ttest_ind(r_trt, r_plc, equal_var=True)
    ci = tt.confidence_interval()
    print(
        f"  log2(CD248/ANTXR2) d2-3 imatinib vs placebo: diff={r_trt.mean() - r_plc.mean():+.4f} "
        f"[{ci.low:+.4f}, {ci.high:+.4f}], p={tt.pvalue:.4g} (n={len(fol)})"
    )
    # Paired baseline-adjusted
    if len(paired) >= 10:
        Xp = np.column_stack([np.ones(len(paired)), paired["is_imatinib"].to_numpy(float), paired["ratio_adm"].to_numpy(float)])
        bp, sep, dfp = _ols_hc3(Xp, paired["ratio_fol"].to_numpy(float))
        hwp = stats.t.ppf(0.975, dfp) * sep
        print(
            f"  Paired baseline-adjusted d2-3 shift (n={len(paired)}): "
            f"{bp:+.4f} [{bp - hwp:+.4f}, {bp + hwp:+.4f}], p={2 * stats.t.sf(abs(bp / sep), dfp):.4g}"
        )

    # Prognostic ORs at day 9 and day 28
    adm_sd = float(adm["ratio"].std(ddof=1))
    age_col = "Age" if "Age" in fol.columns else [c for c in fol.columns if "age" in c.lower()][0]
    sex_col = "Sex" if "Sex" in fol.columns else [c for c in fol.columns if "sex" in c.lower() or "gender" in c.lower()][0]
    for label, col_name in [("day9_adverse", "outcome_status_day9"), ("day28_adverse", "outcome_status_day28")]:
        if col_name not in fol.columns:
            continue
        sub = fol[[col_name, "ratio", "is_imatinib", age_col, sex_col, "day_num"]].dropna().copy()
        good_str = "discharged"
        sub["y"] = (~sub[col_name].astype(str).str.lower().str.contains("without oxygen suppletion")).astype(int)
        if sub["y"].nunique() != 2:
            continue
        sub["r_z"] = (sub["ratio"] - adm["ratio"].mean()) / adm_sd
        try:
            m_full = smf.logit(f"y ~ r_z + is_imatinib + C({age_col}) + C({sex_col}) + C(day_num)", data=sub).fit(disp=False)
            b = float(m_full.params["r_z"])
            se = float(m_full.bse["r_z"])
            or_val = float(np.exp(b))
            print(
                f"  {label} (n={len(sub)}, events={int(sub['y'].sum())}): "
                f"OR={or_val:.2f} [{np.exp(b - 1.96 * se):.2f}, {np.exp(b + 1.96 * se):.2f}], "
                f"p={float(m_full.pvalues['r_z']):.3g}"
            )
            _ = good_str
        except Exception as exc:
            print(f"  {label}: logistic model skipped ({exc})")

    print(
        "  Note: The frozen 1,188-assay ME/CFS profile weights require controlled-access "
        "Cornell/Columbia matrices (Tier B) and are omitted from this Tier A module."
    )
    return True


# ---------------------------------------------------------------------------
# 6. IRON / HIF-PHI RCTs + EFFECT-KTx (ClinicalTrials.gov API v2 + PMC13571158)
# ---------------------------------------------------------------------------
HIF_TRIALS = [
    ("NCT02876835", "dap", "ESA", "ND", 1, 34, 35),
    ("NCT02879305", "dap", "ESA", "D", 1, 31, 32),
    ("NCT03029208", "dap", "ESA", "incident", 0, 14, 15),
    ("NCT02021318", "rox", "ESA", "ND", 10, 5, 4),
    ("NCT02278341", "rox", "ESA", "D", 1, 6, 5),
    ("NCT02273726", "rox", "ESA", "D", 0, 10, 10),
]

# US-norm SDs (SF-36 v2 norm-based: 10 pts -> ~20.4 / ~21.7 on 0-100 scale)
NORM_TO_0_100 = {"VT": 2.09, "PF": 2.13}


def _ctgov_measure(u: dict, j: int, active: int = 0):
    z = u["classes"][j]
    idx = [active, 1 - active]
    den = z.get("denoms", u["denoms"])[0]["counts"]
    r = z["categories"][0]["measurements"]
    n = np.array([int(a["value"]) for a in den])[idx]
    m = np.array([float(a["value"]) for a in r])[idx]
    raw = float(m[0] - m[1])
    rawse = np.nan
    if u.get("dispersionType") == "Standard Deviation":
        sd = np.array([float(a["spread"]) for a in r])[idx]
        rawse = float(np.sqrt(np.sum(sd * sd / n)))
    if u.get("analyses"):
        an = u["analyses"][j if len(u["analyses"]) > 1 else 0]
        b = float(an["paramValue"])
        lo = float(an["ciLowerLimit"])
        hi = float(an["ciUpperLimit"])
        se = (hi - lo) / 3.92
    else:
        b = raw
        se = rawse
        lo, hi = b - 1.96 * se, b + 1.96 * se
    return {"n1": int(n[0]), "n0": int(n[1]), "est": b, "se": se, "lo": lo, "hi": hi}


def _ivw_pool(ests, ses):
    w = 1.0 / (np.asarray(ses, float) ** 2)
    b = float(np.sum(w * np.asarray(ests, float)) / np.sum(w))
    se = float(np.sqrt(1.0 / np.sum(w)))
    return b, se, b - 1.96 * se, b + 1.96 * se


def check_iron(data_dir: Path | None, iron_dir: Path | None, download: bool) -> bool:
    print("\n=== CHECK: iron (CKD HIF-PHI vs ESA RCTs & EFFECT-KTx IV iron RCT) ===")
    base = iron_dir or (data_dir / "iron" if data_dir else None)
    if base is None:
        print("  SKIPPED: pass --iron-dir <dir> or --data-dir <dir> --download.")
        return False

    # --- Part A: 6 active-comparator HIF-PHI vs ESA trials from ClinicalTrials.gov v2 JSON ---
    rows = []
    enrolled = 0
    for nct, drug, comp, dial, hb_i, vt_i, pf_i in HIF_TRIALS:
        jf = base / f"{nct}.json"
        df_meta = base / f"docs{nct}.json"
        if not jf.exists() and download:
            _download_file(f"{PUBLIC_URLS['ctgov_base']}{nct}?fields=NCTId,BriefTitle,OutcomeMeasuresModule", jf)
        if not jf.exists():
            continue
        payload = json.loads(jf.read_text())
        oms = payload["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
        if df_meta.exists():
            dm = json.loads(df_meta.read_text())["protocolSection"]["designModule"]
            enrolled += int(dm["enrollmentInfo"]["count"])
        # Hb
        u_hb = oms[hb_i]
        m_hb = _ctgov_measure(u_hb, len(u_hb["classes"]) - 1, active=0)
        rows.append({"id": nct, "drug": drug, "dial": dial, "target": "Hb", **m_hb})
        # VT & PF
        for idx, tgt in [(vt_i, "VT"), (pf_i, "PF")]:
            u = oms[idx]
            if vt_i == pf_i:
                j = 1 if tgt == "PF" else 3
                m = _ctgov_measure(u, j, active=0)
            else:
                j = 0
                for ci, cl in enumerate(u["classes"]):
                    if "change" in cl.get("title", "").lower():
                        j = ci
                        break
                m = _ctgov_measure(u, j, active=0)
            # Daprodustat reports 0-100 scale directly in NCT02876835/2879305/3029208; roxadustat uses US norm or 0-100
            scale_factor = 1.0 if drug == "dap" else NORM_TO_0_100[tgt]
            if abs(m["est"]) > 10.0 or ("0-100" in u.get("unitOfMeasure", "")):
                scale_factor = 1.0
            rows.append(
                {
                    "id": nct,
                    "drug": drug,
                    "dial": dial,
                    "target": tgt,
                    "n1": m["n1"],
                    "n0": m["n0"],
                    "est": m["est"] * scale_factor,
                    "se": m["se"] * scale_factor,
                    "lo": m["lo"] * scale_factor,
                    "hi": m["hi"] * scale_factor,
                }
            )
    if rows:
        rdf = pd.DataFrame(rows)
        n_trials = rdf["id"].nunique()
        vt_n = int((rdf.loc[rdf["target"] == "VT", "n1"] + rdf.loc[rdf["target"] == "VT", "n0"]).sum())
        hdr = f"  Active-comparator HIF-PHI vs ESA trials (k={n_trials}"
        if enrolled:
            hdr += f", enrolled={enrolled}"
        hdr += f", VT denom={vt_n}):"
        print(hdr)
        for tgt, unit in [("Hb", "g/dL"), ("VT", "approx 0-100"), ("PF", "approx 0-100")]:
            sub = rdf[rdf["target"] == tgt].dropna(subset=["est", "se"])
            b, se, lo, hi = _ivw_pool(sub["est"], sub["se"])
            print(f"    {tgt:3s} ({unit:12s}): {b:+.2f} [{lo:+.2f}, {hi:+.2f}] (k={len(sub)})")
    else:
        print("  NOTE: ClinicalTrials.gov JSONs not found; skipping HIF-PHI pool.")

    # --- Part B: EFFECT-KTx IV iron vs placebo (mmc3.pdf via pdftotext) ---
    pdf_path = base / "mmc3.pdf"
    if not pdf_path.exists() and download:
        _download_file(PUBLIC_URLS["effect_ktx_pdf"], pdf_path)
    if pdf_path.exists():
        txt = subprocess.run(
            ["pdftotext", "-layout", "-f", "1", "-l", "40", str(pdf_path), "-"],
            capture_output=True,
            check=True,
        ).stdout.decode("utf-8", errors="replace")
        pages = [" ".join(p.replace("\u00b7", ".").replace("\u2212", "-").split()) for p in txt.split("\f")]
        print("  EFFECT-KTx IV iron vs placebo (week 24, PMC13571158 mmc3.pdf):")
        for page, label, tag, sgn in [
            (18, "Six-minute Walk Test, m", "6MWT (m)", 1),
            (39, "Checklist of Individual", "CIS fatigue (fav)", -1),
            (39, "Vitality", "SF-36 VT", 1),
            (39, "Physical Functioning", "SF-36 PF", 1),
        ]:
            if page - 1 >= len(pages) or label not in pages[page - 1]:
                continue
            seg = pages[page - 1].split(label)[1]
            m = re.match(
                r" (\d+) (\S+) \(([^)]+)\) (\S+) \(([^)]+)\) (\d+) (\S+) \(([^)]+)\) (\S+) \(([^)]+)\) (\S+) \((\S+) to (\S+)\)\*",
                seg,
            )
            if not m:
                continue
            n1, m1, s1, d1, _, n0, m0, s0, d0, _, b, lo, hi = m.groups()
            n1, n0 = int(n1), int(n0)
            sigma = np.sqrt(((n1 - 1) * float(s1) ** 2 + (n0 - 1) * float(s0) ** 2) / (n1 + n0 - 2)) if " - " not in s1 else np.nan
            est = sgn * float(b)
            el, eh = sorted([sgn * float(lo), sgn * float(hi)])
            sd_str = f", {est / sigma:+.2f} [{el / sigma:+.2f}, {eh / sigma:+.2f}] SD" if np.isfinite(sigma) else ""
            print(f"    {tag:18s} (n={n1}+{n0}): {est:+.2f} [{el:+.2f}, {eh:+.2f}]{sd_str}")
        # Blood markers at week 24
        blk = " ".join(pages[18:21])
        for label, tag, unit in [
            ("Plasma ferritin", "Ferritin", "ratio"),
            ("Transferrin saturation", "TSAT", "pp"),
            ("Plasma haemoglobin", "Hb", "g/dL"),
        ]:
            if label not in blk:
                continue
            seg = blk.split(label)[1].split("- Week 24 ")[1]
            seg = re.sub(r" to [<]?0\.\d+ ([+-]\d[0-9.]*)\)\*", r" to \1)*", seg)
            m = re.match(r"(\d+) (\S+) \([^)]+\) (\d+) (\S+) \([^)]+\) (\S+) \((\S+) to (\S+)\)\*", seg)
            if m:
                print(f"    {tag:18s} ({unit:5s}): {m.group(5)} [{m.group(6)}, {m.group(7)}]")
    else:
        print("  NOTE: EFFECT-KTx mmc3.pdf not found; skipping IV iron check.")
    return True


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Tier A randomized human perturbation checks.")
    parser.add_argument(
        "--check",
        choices=["thalamus", "siltuximab", "rituxme", "bc007", "imatinib", "iron", "all"],
        default="all",
    )
    parser.add_argument("--data-dir", type=Path, default=None, help="Base folder for cached/downloaded public files.")
    parser.add_argument("--thalamus-dir", type=Path, default=None)
    parser.add_argument("--siltuximab-file", type=Path, default=None)
    parser.add_argument("--covacta-file", type=Path, default=None)
    parser.add_argument("--iga-igm-file", type=Path, default=None)
    parser.add_argument("--rituxme-file", type=Path, default=None)
    parser.add_argument("--bc007-file", type=Path, default=None)
    parser.add_argument("--imatinib-file", type=Path, default=None)
    parser.add_argument("--iron-dir", type=Path, default=None)
    parser.add_argument("--download", action="store_true", help="Download small/medium public files into --data-dir.")
    args = parser.parse_args()

    checks = ["thalamus", "siltuximab", "rituxme", "bc007", "imatinib", "iron"] if args.check == "all" else [args.check]
    ran = []
    for c in checks:
        if c == "thalamus":
            ok = check_thalamus(args.data_dir, args.thalamus_dir)
        elif c == "siltuximab":
            ok = check_siltuximab(args.data_dir, args.siltuximab_file, args.covacta_file, args.iga_igm_file, args.download)
        elif c == "rituxme":
            ok = check_rituxme(args.data_dir, args.rituxme_file, args.download)
        elif c == "bc007":
            ok = check_bc007(args.data_dir, args.bc007_file)
        elif c == "imatinib":
            ok = check_imatinib(args.data_dir, args.imatinib_file, args.download)
        elif c == "iron":
            ok = check_iron(args.data_dir, args.iron_dir, args.download)
        else:
            ok = False
        ran.append((c, ok))

    print("\n=== SUMMARY ===")
    for name, ok in ran:
        print(f"  {name:12s}: {'OK' if ok else 'SKIPPED'}")
    if not any(ok for _, ok in ran):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
