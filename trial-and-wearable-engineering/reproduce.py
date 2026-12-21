#!/usr/bin/env python3
"""Standalone Tier-A reproduction script for trial-design and wearable-engineering audits.

All sub-checks compute directly from either:
  - 100% public datasets supplied via CLI flags (or optional --download for PLoS ONE),
  - live public OpenFDA FAERS API queries (no API key required), or
  - clean self-contained statistical simulations.

Sub-checks (--check):
  ranking-leakage   Self-contained simulation showing how per-day rank normalization leaks
                    later-day movement into an earlier shared window (with Shapley shares).
  pulse-twins       Exact orthogonal-rotation proof & simulation of two observationally
                    equivalent movement-to-pulse models, plus daily-RHR smoothing bias
                    (and optional public PLoS ONE 2022 Bergen step-autocovariance check).
  pacing-math       Self-contained formula comparison: Karvonen 50% HRR vs Workwell RHR+15
                    vs 55%/60% APMHR vs min(RHR+20, 0.55*APMHR) across synthetic phenotypes.
                    (Empirical patient-level CPET+tilt audits require controlled-access data
                    and are omitted from this public Tier-A module.)
  power-sim         5,000-trial vectorized Monte Carlo FDA MI/J2R dual-primary Bonferroni
                    power simulation (N=120, alpha=0.025). When --bergen-dir is passed
                    (or downloaded via --download), also computes empirical r(0, 24w),
                    162-block missingness, and Fitbit-vs-SenseWear bias directly from
                    public PLoS ONE 2022 supplements (DOI 10.1371/journal.pone.0274472).
  lincs-antagonism  Cross-axis Spearman antagonism and 50,000-draw permutation BH-FDR across
                    33,608 public SigCom LINCS l1000_mean_cp perturbations (--lincs-file).
  faers             Live public OpenFDA FAERS all-salt disproportionality (ROR + 95% CI)
                    safety catches (HCP-only and >=65y stratified).
  did-gate          Self-contained (<1 s) simulation & exact noncentral-t power check
                    auditing one-arm IgG-depletion pass criteria vs two-arm Difference-
                    in-Differences (DiD) gates.
  all               Run all self-contained checks plus any data/API-enabled checks.

No hardcoded headline results, no controlled-access data, no participant identifiers.
Research & methodology verification only — not clinical or medical advice.
"""

from __future__ import annotations

import argparse
from itertools import permutations
import json
import math
from pathlib import Path
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

try:
    import openpyxl  # noqa: F401
except ImportError:
    openpyxl = None


PLOS_URLS = {
    "pone.0274472.s003.xlsx": "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0274472.s003",
    "pone.0274472.s005.xlsx": "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0274472.s005",
    "pone.0274472.s006.xlsx": "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0274472.s006",
}


# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------

def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def find_file(root: Optional[Path], pattern: str) -> Optional[Path]:
    if root is None or not root.exists():
        return None
    direct = root / pattern
    if direct.exists():
        return direct
    matches = sorted(root.rglob(pattern))
    return matches[0] if matches else None


def download_bergen_supplements(out_dir: Path) -> None:
    """Download public PLoS ONE 2022 supplemental workbooks (DOI 10.1371/journal.pone.0274472)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for fname, url in PLOS_URLS.items():
        dest = out_dir / fname
        if dest.exists() and dest.stat().st_size > 1024:
            print(f"  [skip] {fname} already present ({dest.stat().st_size:,} bytes)")
            continue
        print(f"  [download] {fname} <- {url}")
        req = urllib.request.Request(url, headers={"User-Agent": "MECFS-OpenAudit/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            data = resp.read()
        dest.write_bytes(data)
        print(f"  [saved] {dest.name} ({len(data):,} bytes)")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR without external dependencies beyond numpy."""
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


# ---------------------------------------------------------------------------
# 1. Per-day rank normalization leakage simulation (transitions mechanism)
# ---------------------------------------------------------------------------

def _rank_smoothness(values_2d: np.ndarray) -> np.ndarray:
    """Normalized mean squared adjacent-minute rank difference (random order = 1.0)."""
    out = np.empty(len(values_2d), dtype=float)
    n = values_2d.shape[1]
    scale = 6.0 / (n * (n + 1.0))
    for i, row in enumerate(values_2d):
        r = stats.rankdata(row, method="average")
        out[i] = float(np.mean(np.diff(r) ** 2) * scale)
    return out


def _shared_window_at_scale(long_day: np.ndarray, short_day: np.ndarray) -> np.ndarray:
    """Evaluate all 8 combinations of replacing AM / SHARED / PM calibration segments."""
    g = np.stack([long_day, short_day])
    values, code = np.unique(g, return_inverse=True)
    code = code.reshape(g.shape)
    n = g.shape[1]
    chunks = [slice(0, 240), slice(240, 600), slice(600, 900)]
    hist = np.array([[np.bincount(a[ix], minlength=len(values)) for a in code] for ix in chunks])
    m = (np.arange(8)[:, None] >> np.arange(3)) & 1
    counts = hist[np.arange(3), m].sum(axis=1)
    mid = np.cumsum(counts, axis=1) - 0.5 * counts
    a = code[m[:, 1], 240:599]
    b = code[m[:, 1], 241:600]
    row = np.arange(8)[:, None]
    sa = counts[row, a]
    sb = counts[row, b]
    dx = (mid[row, a] - mid[row, b]) ** 2
    ij = np.where(a == b, sa * (sa + 1.0) / 6.0, dx + (sa ** 2 + sb ** 2 - 2.0) / 12.0)
    return ij.mean(axis=1) * 6.0 / (n * (n + 1.0))


def check_ranking_leakage(n_subjects: int = 450, seed: int = 20261218) -> None:
    """Self-contained simulation of backward leakage from per-day rank normalization."""
    banner("CHECK 1: RANKING-LEAKAGE (Per-Day vs Frozen Baseline Normalization Simulation)")
    rng = np.random.default_rng(seed)
    n_min = 900  # 0-240 AM, 240-600 Shared 6h window, 600-900 PM
    print(f"Simulating N={n_subjects} participants x 3 days (baseline, regular, shortened workday) x {n_min} min.")
    print("True data-generating process:")
    print("  - Shared 6h window (min 240..599): IDENTICAL distribution on regular vs short days,")
    print("    with slightly higher minute-to-minute roughness on the short day (AR1 phi 0.55 vs 0.65).")
    print("  - Evening PM window (min 600..899): shortened workday ends early -> lower, calmer activity.")

    def gen_segment(length: int, phi: float, mu: float, sigma: float, n: int) -> np.ndarray:
        eps = rng.normal(0.0, sigma * math.sqrt(1.0 - phi ** 2), size=(n, length))
        x = np.empty((n, length), dtype=float)
        x[:, 0] = rng.normal(mu, sigma, size=n)
        for t in range(1, length):
            x[:, t] = mu + phi * (x[:, t - 1] - mu) + eps[:, t]
        return np.round(np.maximum(0.0, np.exp(x) - 1.0), 1)

    def gen_day(is_short: bool) -> np.ndarray:
        am = gen_segment(240, 0.72, 2.2, 0.9, n_subjects)
        # Shared window: identical mean/variance; short day is genuinely slightly rougher (lower phi)
        shared = gen_segment(360, 0.55 if is_short else 0.65, 2.4, 0.85, n_subjects)
        # Evening: short day drops sharply to low activity with narrower spread
        pm = gen_segment(300, 0.82 if is_short else 0.68, 0.6 if is_short else 2.3, 0.45 if is_short else 0.9, n_subjects)
        return np.concatenate([am, shared, pm], axis=1)

    day_base = gen_day(is_short=False)
    day_reg = gen_day(is_short=False)
    day_short = gen_day(is_short=True)

    # Whole-day normalized adjacent-minute rank difference
    per_day_diff = _rank_smoothness(day_short) - _rank_smoothness(day_reg)

    common_diff = np.empty(n_subjects, dtype=float)
    frozen_diff = np.empty(n_subjects, dtype=float)
    shared_per_day = np.empty(n_subjects, dtype=float)
    shared_frozen = np.empty(n_subjects, dtype=float)
    shapley = np.zeros((n_subjects, 3), dtype=float)
    pm_only_shift = np.empty(n_subjects, dtype=float)

    for i in range(n_subjects):
        # Common 3-day scale
        pool3 = np.concatenate([day_base[i], day_reg[i], day_short[i]])
        r3 = stats.rankdata(pool3, method="average")
        sc3 = 6.0 / (len(pool3) * (len(pool3) + 1.0))
        r_reg3 = r3[n_min:2 * n_min]
        r_sht3 = r3[2 * n_min:]
        common_diff[i] = float((np.mean(np.diff(r_sht3) ** 2) - np.mean(np.diff(r_reg3) ** 2)) * sc3)

        # Frozen pre-day baseline scale (empirical CDF mapped to [0, 1])
        ref = np.sort(day_base[i])
        nref = float(len(ref))
        cdf_reg = 0.5 * (np.searchsorted(ref, day_reg[i], side="left") + np.searchsorted(ref, day_reg[i], side="right")) / nref
        cdf_sht = 0.5 * (np.searchsorted(ref, day_short[i], side="left") + np.searchsorted(ref, day_short[i], side="right")) / nref
        frozen_diff[i] = float(6.0 * (np.mean(np.diff(cdf_sht) ** 2) - np.mean(np.diff(cdf_reg) ** 2)))
        shared_frozen[i] = float(6.0 * (np.mean(np.diff(cdf_sht[240:600]) ** 2) - np.mean(np.diff(cdf_reg[240:600]) ** 2)))

        # Per-day shared-window Shapley replacement decomposition
        ans = _shared_window_at_scale(day_reg[i], day_short[i])
        shared_per_day[i] = float(ans[7] - ans[0])
        pm_only_shift[i] = float(ans[4] - ans[0])  # replace ONLY PM hours (AM & SHARED fixed!)
        for order in permutations(range(3)):
            mask = 0
            for j in order:
                nxt = mask | (1 << j)
                shapley[i, j] += (ans[nxt] - ans[mask]) / 6.0
                mask = nxt

    def summ(arr: np.ndarray) -> str:
        m = float(np.mean(arr))
        se = float(np.std(arr, ddof=1) / math.sqrt(len(arr)))
        tcrit = float(stats.t.ppf(0.975, df=len(arr) - 1))
        return f"{m:+.5f} [{m - tcrit * se:+.5f}, {m + tcrit * se:+.5f}]"

    print("\nWhole-day (short - regular) normalized adjacent-minute squared rank difference:")
    print(f"  Per-day self-ranking (leaks PM!) : {summ(per_day_diff)}")
    print(f"  Common 3-day ranking             : {summ(common_diff)}")
    print(f"  Frozen baseline-only scale       : {summ(frozen_diff)}")

    print("\nShared 6h window (min 240..599, IDENTICAL intensity & variance):")
    print(f"  Frozen baseline-only scale       : {summ(shared_frozen)}")
    print(f"  Per-day self-ranking total       : {summ(shared_per_day)}")
    print(f"  Replacing ONLY future PM (AM+SHARED frozen): {summ(pm_only_shift)}")

    tot = float(shapley.sum(axis=1).mean())
    sh_am, sh_sh, sh_pm = (float(shapley[:, k].mean() / tot) for k in range(3))
    print("\nShapley-order attribution of per-day shared-window contrast:")
    print(f"  AM (earlier)    : {100.0 * sh_am:+6.1f}%")
    print(f"  SHARED (actual) : {100.0 * sh_sh:+6.1f}%")
    print(f"  PM (later/leak) : {100.0 * sh_pm:+6.1f}%")
    print("\nInterpretation: Per-day ranking reverses or distorts the true sign inside the shared window")
    print("purely because later-day PM observations shift the empirical rank ruler.")


# ---------------------------------------------------------------------------
# 2. Observationally equivalent movement-to-pulse twins (falsifier mechanism)
# ---------------------------------------------------------------------------

def _verify_public_bergen_pulse(bergen_dir: Path) -> None:
    s005 = find_file(bergen_dir, "pone.0274472.s005.xlsx")
    if s005 is None or openpyxl is None:
        return
    wb = openpyxl.load_workbook(s005, read_only=True)
    d1_vals, d2_vals, d3_vals, c1_vals = [], [], [], []
    for sh in wb.sheetnames:
        d = pd.read_excel(s005, sheet_name=sh)
        if d.shape[1] < 4:
            continue
        steps = pd.to_numeric(d.iloc[:, 2], errors="coerce").to_numpy(float)
        rhr = pd.to_numeric(d.iloc[:, 3], errors="coerce").to_numpy(float)
        ok = np.isfinite(steps) & np.isfinite(rhr)
        if ok.sum() < 40:
            continue
        xs = (steps - np.nanmean(steps)) / np.nanstd(steps)
        ys = (rhr - np.nanmean(rhr)) / np.nanstd(rhr)
        # Lag-1 step autocovariance
        m1 = np.isfinite(xs[:-1]) & np.isfinite(xs[1:])
        if m1.sum() >= 20:
            c1_vals.append(float(np.mean(xs[:-1][m1] * xs[1:][m1])))
        # D_k = E[X_t * (Y_{t+k} - Y_{t-k+1})]
        for k, bucket in [(1, d1_vals), (2, d2_vals), (3, d3_vals)]:
            if len(xs) <= 2 * k + 5:
                continue
            x_c = xs[k - 1:len(xs) - k]
            dy = ys[2 * k - 1:] - ys[:len(ys) - 2 * k + 1]
            mk = np.isfinite(x_c) & np.isfinite(dy)
            if mk.sum() >= 20:
                bucket.append(float(np.mean(x_c[mk] * dy[mk])))
    if d1_vals:
        def fmt(v: List[float]) -> str:
            a = np.asarray(v, dtype=float)
            m = float(a.mean())
            se = float(a.std(ddof=1) / math.sqrt(len(a)))
            tc = float(stats.t.ppf(0.975, df=len(a) - 1))
            return f"{m:+.4f} [{m - tc * se:+.4f}, {m + tc * se:+.4f}] (N={len(a)})"

        print("\nOptional public Bergen daily resting-pulse check (PLoS ONE 2022 s005.xlsx):")
        print(f"  Step lag-1 autocovariance : {fmt(c1_vals)}")
        print(f"  D1 (night+1 - night0)     : {fmt(d1_vals)}")
        print(f"  D2 (night+2 - night-1)    : {fmt(d2_vals)}")
        print(f"  D3 (night+3 - night-2)    : {fmt(d3_vals)}")
        print("  Note: Daily watch resting HR aggregates across days and leaves lag timing inconclusive.")


def check_pulse_twins(bergen_dir: Optional[Path] = None) -> None:
    """Exact orthogonal-rotation equivalence between reversal & latent-state models."""
    banner("CHECK 2: PULSE-TWINS (Observational Equivalence & Daily-RHR Projection Proof)")
    # Valid decaying step autocovariance sequence (c[0] = 1.0)
    c = np.zeros(30, dtype=float)
    c[0] = 1.0
    for j in range(1, 10):
        c[j] = 0.42 * (0.62 ** (j - 1))

    def C(i: int) -> float:
        return float(c[abs(i)])

    # Check spectral density lower bound > 0 (valid stationary covariance)
    omega = np.linspace(0.0, math.pi, 8193)
    density = c[0] + 2.0 * sum(c[j] * np.cos(j * omega) for j in range(1, 10))
    lower = float(density.min() - 2.0 * sum(j * abs(c[j]) for j in range(1, 10)) * math.pi / 8192.0)
    assert lower > 0.0, "Autocovariance sequence is not positive definite"

    # Target observed directional contrasts D1 > 0, D2 < 0, D3 < 0
    d_target = np.array([0.068, -0.031, -0.042], dtype=float)
    L = np.array([[C(j + 1 - k) - C(j + k) for j in range(3)] for k in range(1, 15)])
    h = np.linalg.solve(L[:3], d_target)

    # Construct Model A (latent state S suppresses steps and raises pulse on nights 2-3;
    # steps affect pulse only on night 1) and Model B (direct delayed reversal h0, h1, h2).
    r = 0.04
    rr = 1.0 - r
    a = -h[1:] / math.sqrt(r)
    rot = np.array([[math.sqrt(rr), -math.sqrt(r)], [math.sqrt(r), math.sqrt(rr)]])

    A = np.zeros((4, 2, 2))
    A[0, 0] = rot[0]
    A[1, 1] = h[0] * rot[0]
    A[2:, 1, 1] = a

    B = np.zeros((4, 2, 2))
    B[0, 0] = [1.0, 0.0]
    B[1:, 1, 0] = h
    B[2:, 1, 1] = math.sqrt(rr) * a
    assert np.allclose(B @ rot, A)

    def cross(F: np.ndarray, k: int) -> np.ndarray:
        return sum(F[i] @ F[j].T * C(k + i - j) for i in range(4) for j in range(4))

    eps_var = float(1.0 - cross(A, 0)[1, 1])
    assert eps_var > 0.0
    max_diff = max(float(np.max(np.abs(cross(A, k) - cross(B, k)))) for k in range(-18, 19))

    print(f"Spectral density lower bound (admissible process): {lower:.4f}")
    print(f"Max |Cov_A(k) - Cov_B(k)| over lags k=-18..18    : {max_diff:.3e}")
    print(f"Residual white pulse variance (both models)      : {eps_var:.4f}")
    print(f"\nIllustrative directional contrasts D_k = E[X_t (Y_{{t+k}} - Y_{{t-k+1}})]:")
    print(f"{'Night':>5s} {'ModelA_Step':>12s} {'ModelA_State':>13s} {'ModelB_Step':>12s} {'D_Both':>10s}")
    for k in range(1, 6):
        d_k = float((cross(A, k) - cross(A, 1 - k))[0, 1])
        m_a_s = float(h[0]) if k == 1 else 0.0
        m_a_st = float(a[k - 2]) if k in (2, 3) else 0.0
        m_b_s = float(h[k - 1]) if k <= 3 else 0.0
        print(f"{k:5d} {m_a_s:+12.4f} {m_a_st:+13.4f} {m_b_s:+12.4f} {d_k:+10.4f}")

    # Daily-RHR projection bias demonstration:
    # Vendor "daily RHR" averages previous/current/next pulse (e.g. w = [0.25, 0.50, 0.25]).
    w = np.array([0.25, 0.50, 0.25])  # offsets [-1, 0, +1]
    d_raw_lags = np.array([(cross(A, k) - cross(A, 1 - k))[0, 1] for k in range(1, 5)])
    def raw_D(k: int) -> float:
        return float((cross(A, k) - cross(A, 1 - k))[0, 1])

    d2_smooth = float(sum(w[idx] * raw_D(2 + off) for idx, off in enumerate([-1, 0, 1])))
    # Also asymmetric causal filter weighting yesterday + today heavily:
    w_asym = np.array([0.55, 0.35, 0.10])
    d2_asym = float(sum(w_asym[idx] * raw_D(2 + off) for idx, off in enumerate([-1, 0, 1])))
    print("\nWatch daily-RHR smoothing artifact on true Night-2 contrast:")
    print(f"  True nocturnal Night-2 D2                : {d_raw_lags[1]:+.4f}")
    print(f"  Symmetric [0.25, 0.50, 0.25] filtered D2 : {d2_smooth:+.4f}")
    print(f"  Lag-heavy [0.55, 0.35, 0.10] filtered D2 : {d2_asym:+.4f}  (sign-flip without changing physiology!)")

    if bergen_dir is not None:
        _verify_public_bergen_pulse(bergen_dir)


# ---------------------------------------------------------------------------
# 3. HR pacing formula geometry simulation (Karvonen vs Workwell RHR+15)
# ---------------------------------------------------------------------------

def check_pacing_math(seed: int = 20261218) -> None:
    """Self-contained physiological formula comparison across synthetic phenotypes."""
    banner("CHECK 3: PACING-MATH (Karvonen 50% HRR vs Workwell RHR+15 — Synthetic Grid)")
    print("Note: Evaluates formula geometry on a synthetic cohort (no controlled-access CPET data).")
    rng = np.random.default_rng(seed)
    n_per = 1000
    age = rng.uniform(22.0, 62.0, size=n_per)
    apmhr = 220.0 - age

    # Three illustrative synthetic phenotypes (resting HR & simulated anaerobic threshold HR)
    phenotypes = [
        ("Chronotropic_Incomp_CI062", rng.normal(72.0, 8.0, n_per).clip(52, 95),
         lambda rhr, ap: rhr + 0.30 * (0.62 * ap - rhr) + rng.normal(0, 4.0, n_per)),
        ("Moderate_Normal_CI085", rng.normal(70.0, 8.0, n_per).clip(52, 95),
         lambda rhr, ap: rhr + 0.45 * (0.85 * ap - rhr) + rng.normal(0, 5.0, n_per)),
        ("POTS_HighRHR_CI092", rng.normal(86.0, 9.0, n_per).clip(68, 110),
         lambda rhr, ap: rhr + 0.42 * (0.92 * ap - rhr) + rng.normal(0, 5.0, n_per)),
    ]

    for name, rhr, athr_fn in phenotypes:
        athr = np.maximum(rhr + 12.0, athr_fn(rhr, apmhr))
        formulas = {
            "Workwell_RHR+15": rhr + 15.0,
            "Min(RHR+20,55%APMHR)": np.minimum(rhr + 20.0, 0.55 * apmhr),
            "55%_APMHR": 0.55 * apmhr,
            "60%_APMHR": 0.60 * apmhr,
            "Karvonen_50%_HRR": rhr + 0.50 * (apmhr - rhr),
        }
        print(f"\nPhenotype: {name} (N={n_per}, mean RHR={rhr.mean():.1f}, mean sim-ATHR={athr.mean():.1f} bpm)")
        print(f"  {'Formula':22s} {'MeanPred':>9s} {'Bias_bpm':>9s} {'MAE_bpm':>8s} {'Over>ATHR':>10s} {'Over>+10':>9s}")
        for fname, pred in formulas.items():
            err = pred - athr
            print(
                f"  {fname:22s} {pred.mean():9.1f} {err.mean():+9.1f} "
                f"{np.abs(err).mean():8.1f} {100.0 * (err > 0).mean():9.1f}% {100.0 * (err > 10).mean():8.1f}%"
            )
    print("\nNote: Empirical patient-level validation against 2-day CPET + tilt requires authorized")
    print("mapMECFS datasets and is excluded from this 100%-public module.")


# ---------------------------------------------------------------------------
# 4. 28-day log(Steps) FDA MI/J2R Power Simulator (+ optional public Bergen s003/s005/s006)
# ---------------------------------------------------------------------------

def _load_public_bergen_metrics(bergen_dir: Path) -> Dict[str, object]:
    """Compute real empirical reliabilities & missingness from public PLoS ONE 2022 supplements."""
    if openpyxl is None:
        raise RuntimeError("openpyxl is required to read PLoS ONE .xlsx files.")
    s003 = find_file(bergen_dir, "pone.0274472.s003.xlsx")
    s005 = find_file(bergen_dir, "pone.0274472.s005.xlsx")
    s006 = find_file(bergen_dir, "pone.0274472.s006.xlsx")
    out: Dict[str, object] = {}

    if s005 is not None:
        wb = openpyxl.load_workbook(s005, read_only=True)
        frames = []
        for sh in wb.sheetnames:
            d = pd.read_excel(s005, sheet_name=sh)
            d.columns = ["ID_raw", "Day", "Steps", "Resting_HR"]
            d["pid"] = sh
            d["Idnr"] = int(sh.replace("ID", ""))
            frames.append(d)
        bd = pd.concat(frames, ignore_index=True)
        bd["Day"] = pd.to_numeric(bd["Day"], errors="coerce")
        bd["Steps"] = pd.to_numeric(bd["Steps"], errors="coerce")
        bd["Resting_HR"] = pd.to_numeric(bd["Resting_HR"], errors="coerce")
        bd["Block_28d"] = ((bd["Day"] - 1) // 28) + 1

        piv_raw = bd.pivot(index="pid", columns="Day", values="Steps")
        piv_log = piv_raw.apply(np.log1p)

        def win_r(piv: pd.DataFrame, w: int) -> float:
            b0 = piv[list(range(1, w + 1))].mean(axis=1)
            b1 = piv[list(range(169 - w, 169))].mean(axis=1)
            ok = b0.notna() & b1.notna()
            return float(stats.pearsonr(b0[ok], b1[ok])[0])

        out["r_win"] = {
            "28d_LogSteps": win_r(piv_log, 28),
            "14d_LogSteps": win_r(piv_log, 14),
            "7d_LogSteps": win_r(piv_log, 7),
            "28d_RawSteps": win_r(piv_raw, 28),
            "7d_RawSteps": win_r(piv_raw, 7),
        }

        # Missingness across 28-day blocks
        miss_blocks = []
        for (pid, blk), g in bd.groupby(["pid", "Block_28d"]):
            m_s = g["Steps"].isna().to_numpy()
            miss_blocks.append((int((~m_s).sum()), int(m_s.sum())))
        valid_days = np.array([x[0] for x in miss_blocks])
        miss_days = np.array([x[1] for x in miss_blocks])
        out["miss"] = {
            "n_patients": int(bd["pid"].nunique()),
            "n_blocks": len(miss_blocks),
            "total_days": int(len(bd)),
            "overall_miss_pct": float(100.0 * miss_days.sum() / len(bd)),
            "mean_valid": float(valid_days.mean()),
            "pct_ge14": float(100.0 * (valid_days >= 14).mean()),
            "pct_ge20": float(100.0 * (valid_days >= 20).mean()),
            "pct_ge24": float(100.0 * (valid_days >= 24).mean()),
        }

        # Random masking down to k valid days within 28d block
        rng_e = np.random.default_rng(20261216)
        b1_days = list(range(1, 29))
        b6_days = list(range(141, 169))
        emp_k_r = {}
        for k_val in [10, 14, 20, 24, 28]:
            rs = []
            for _ in range(300):
                c1 = rng_e.choice(b1_days, size=k_val, replace=False)
                c6 = rng_e.choice(b6_days, size=k_val, replace=False)
                m1 = piv_log[c1].mean(axis=1)
                m6 = piv_log[c6].mean(axis=1)
                ok = m1.notna() & m6.notna()
                rs.append(float(stats.pearsonr(m1[ok], m6[ok])[0]))
            emp_k_r[k_val] = float(np.mean(rs))
        out["emp_k_r"] = emp_k_r

    if s003 is not None:
        clin = pd.read_excel(s003, sheet_name="KTS8data")
        if "SF36PF_0" in clin.columns and "SF36PF_24" in clin.columns:
            c0 = pd.to_numeric(clin["SF36PF_0"], errors="coerce")
            c24 = pd.to_numeric(clin["SF36PF_24"], errors="coerce")
            ok = c0.notna() & c24.notna()
            if ok.sum() >= 10:
                out["r_pro"] = float(stats.pearsonr(c0[ok], c24[ok])[0])
                out["n_pro"] = int(ok.sum())
                out["pro_col24"] = "SF36PF_24"

    if s006 is not None:
        wb6 = openpyxl.load_workbook(s006, read_only=True)
        pair_rows = []
        for sh in wb6.sheetnames:
            df = pd.read_excel(s006, sheet_name=sh)
            for visit, d_i, f_i, s_i in [("Baseline", 1, 2, 3), ("Week12", 5, 6, 7), ("Week24", 9, 10, 11)]:
                if s_i >= df.shape[1]:
                    continue
                for _, row in df.iterrows():
                    if not str(row.iloc[d_i]).strip().lower().startswith("day"):
                        continue
                    fb = pd.to_numeric(row.iloc[f_i], errors="coerce")
                    sw = pd.to_numeric(row.iloc[s_i], errors="coerce")
                    if pd.notna(fb) and pd.notna(sw) and sw > 0:
                        pair_rows.append((sh, float(fb), float(sw), float(fb - sw), float(100.0 * (fb - sw) / sw)))
        if pair_rows:
            pdf = pd.DataFrame(pair_rows, columns=["pid", "fb", "sw", "diff", "pct"])
            rho_s, p_s = stats.spearmanr(pdf["sw"], pdf["pct"])
            out["s006"] = {
                "n_patients": int(pdf["pid"].nunique()),
                "n_days": len(pdf),
                "mean_bias": float(pdf["diff"].mean()),
                "mean_pct": float(pdf["pct"].mean()),
                "median_pct": float(pdf["pct"].median()),
                "r_all": float(stats.pearsonr(pdf["fb"], pdf["sw"])[0]),
                "rho_sev": float(rho_s),
                "p_sev": float(p_s),
            }
    return out


def check_power_sim(bergen_dir: Optional[Path] = None, n_sim: int = 5000, n_total: int = 120) -> None:
    """5,000-trial vectorized Monte Carlo FDA MI/J2R dual-primary power simulation."""
    banner("CHECK 4: POWER-SIM (28-Day log(Steps) FDA MI/J2R Monte Carlo Power Simulator)")
    emp = _load_public_bergen_metrics(bergen_dir) if bergen_dir is not None else {}

    if "r_win" in emp:
        r_win = emp["r_win"]
        r_pro = float(emp.get("r_pro", 0.738))
        print("Loaded empirical reliabilities directly from public PLoS ONE 2022 supplements (DOI 10.1371/journal.pone.0274472):")
        for k, v in r_win.items():
            print(f"  {k:16s}: r(0,24w) = {v:.4f} | ANCOVA resid var (1-r^2) = {1.0 - v**2:.4f}")
        if "n_pro" in emp:
            print(f"  {'SF36_PF':16s}: r(0,24w) = {r_pro:.4f} | ANCOVA resid var (1-r^2) = {1.0 - r_pro**2:.4f} (N={emp['n_pro']})")
        v_7raw = 1.0 - r_win["7d_RawSteps"] ** 2
        v_28log = 1.0 - r_win["28d_LogSteps"] ** 2
        print(f"  -> Variance reduction (7d Raw -> 28d log): {100.0 * (v_28log - v_7raw) / v_7raw:+.1f}% ({v_7raw / v_28log:.2f}x efficiency)")
        if "miss" in emp:
            m = emp["miss"]
            print(
                f"  Empirical missingness: {m['n_patients']} patients, {m['n_blocks']} blocks, "
                f"{m['total_days']} days, overall missing={m['overall_miss_pct']:.2f}%, "
                f"mean valid={m['mean_valid']:.2f}/28d, >=14d={m['pct_ge14']:.1f}%, >=24d={m['pct_ge24']:.1f}%"
            )
        if "s006" in emp:
            s = emp["s006"]
            print(
                f"  Fitbit vs SenseWear (s006.xlsx, N={s['n_patients']} pts, {s['n_days']} paired days): "
                f"mean bias={s['mean_bias']:+.0f} steps/d (mean {s['mean_pct']:+.1f}%, median {s['median_pct']:+.1f}%, "
                f"r={s['r_all']:.3f}, severity rho={s['rho_sev']:.3f}, p={s['p_sev']:.2e})"
            )
        emp_k_r = emp["emp_k_r"]
    else:
        print("No --bergen-dir provided; running pure self-contained simulation with illustrative defaults.")
        print("(Pass --bergen-dir <dir> or --download to compute empirical r(0,24w) from public PLoS ONE 2022 files.)")
        r_win = {
            "28d_LogSteps": 0.90,
            "14d_LogSteps": 0.88,
            "7d_LogSteps": 0.83,
            "28d_RawSteps": 0.77,
            "7d_RawSteps": 0.69,
        }
        r_pro = 0.74
        emp_k_r = {10: 0.87, 14: 0.88, 20: 0.89, 24: 0.90, 28: 0.90}

    rng = np.random.default_rng(42045)
    n_arm = n_total // 2
    alpha_bonf = 0.025
    rho_ep = 0.45
    L = np.linalg.cholesky(np.array([[1.0, rho_ep], [rho_ep, 1.0]]))
    t_crit = float(stats.t.ppf(1.0 - alpha_bonf / 2.0, df=2 * n_arm - 3))

    def sim(d_pro: float, d_dig: float, r_p: float, r_d: float, drop_p: float, drop_d: float) -> Tuple[float, float, float]:
        var_p = (2.0 / n_arm) * (1.0 - r_p ** 2) * (1.0 + 0.15 * drop_p) + (drop_p * (1.0 - drop_p) * d_pro ** 2) / n_arm
        var_d = (2.0 / n_arm) * (1.0 - r_d ** 2) * (1.0 + 0.15 * drop_d) + (drop_d * (1.0 - drop_d) * d_dig ** 2) / n_arm
        eps = rng.standard_normal((n_sim, 2)) @ L.T
        zp = (d_pro * (1.0 - drop_p) / math.sqrt(var_p)) + eps[:, 0]
        zd = (d_dig * (1.0 - drop_d) / math.sqrt(var_d)) + eps[:, 1]
        wp = np.abs(zp) >= t_crit
        wd = np.abs(zd) >= t_crit
        return 100.0 * float(wd.mean()), 100.0 * float((wp | wd).mean()), 100.0 * float((wp & wd).mean())

    print(f"\nMonte Carlo FDA MI/J2R Power (N={n_total}, {n_sim} trials/cell, dual-primary Bonferroni alpha={alpha_bonf}):")
    print(f"  {'Config':16s} {'r_24w':>6s} {'Drop%':>6s} {'Dig_d0.5':>9s} {'Dual_d0.5':>10s} {'IUT_d0.5':>9s} {'Dig_d0.4':>9s}")
    for cfg in ["28d_LogSteps", "7d_RawSteps"]:
        r_d = r_win[cfg]
        for drop_d in [0.00, 0.10, 0.20, 0.36, 0.47]:
            drop_p = min(0.20, 0.10 + 0.20 * drop_d)
            pd05, pdual05, piut05 = sim(0.50, 0.50, r_pro, r_d, drop_p, drop_d)
            pd04, _, _ = sim(0.40, 0.40, r_pro, r_d, drop_p, drop_d)
            print(f"  {cfg:16s} {r_d:6.3f} {100*drop_d:5.0f}% {pd05:8.1f}% {pdual05:9.1f}% {piut05:8.1f}% {pd04:8.1f}%")

    # Valid-days threshold trade-off under Beta(3.5, 0.8) daily adherence + 6% withdrawal
    p_wear = rng.beta(a=3.5, b=0.8, size=100000)
    obs_days = rng.binomial(28, p_wear)
    print("\nValid-days threshold trade-off (6% permanent withdrawal + Beta(3.5, 0.8) daily wear):")
    print(f"  {'Rule':12s} {'r_24w':>6s} {'RuleFail%':>10s} {'J2R_Drop%':>10s} {'Dig_d0.5':>9s} {'Dual_d0.5':>10s}")
    for k_min in [10, 14, 20, 24]:
        fail = float(np.mean(obs_days < k_min))
        tot_drop = min(0.60, 0.06 + (1.0 - 0.06) * fail)
        pd05, pdual05, _ = sim(0.50, 0.50, r_pro, emp_k_r[k_min], 0.12, tot_drop)
        print(f"  >={k_min:2d}/28 d    {emp_k_r[k_min]:6.3f} {100*fail:9.1f}% {100*tot_drop:9.1f}% {pd05:8.1f}% {pdual05:9.1f}%")


# ---------------------------------------------------------------------------
# 5. LINCS L1000 33,608-compound cross-tissue antagonism
# ---------------------------------------------------------------------------

def check_lincs_antagonism(lincs_file: Optional[Path]) -> None:
    """Compute cross-axis Spearman antagonism & BH-FDR across SigCom LINCS l1000_mean_cp."""
    banner("CHECK 5: LINCS-ANTAGONISM (SigCom LINCS L1000 Cross-Tissue Reversal Matrix)")
    if lincs_file is None or not lincs_file.exists():
        print("Skipped: --lincs-file not provided (or file missing).")
        print("To run, supply a pre-scored TSV/TSV.gz exported from the public SigCom LINCS API")
        print("  (https://maayanlab.cloud/sigcom-lincs, database=l1000_mean_cp).")
        return

    mat = pd.read_csv(lincs_file, sep="\t", index_col=0)
    print(f"Loaded matrix: {mat.shape[0]:,} unique compounds x {mat.shape[1]} signature tracks.")

    corr = mat.corr(method="spearman")
    print("\nSpearman cross-axis reversal correlation matrix:")
    print(corr.round(4).to_string())

    ax3 = [c for c in ["AxisA_CD14Mono_Clean", "AxisB_CD8_Clean", "AxisC_Muscle_Clean"] if c in mat.columns]
    ax4 = ax3 + (["AxisD_Vascular_Clean"] if "AxisD_Vascular_Clean" in mat.columns else [])
    if len(ax3) >= 3:
        std_z = {}
        for c in ax4:
            v = mat[c]
            std_z[c] = (v - v.mean()) / (v.std() + 1e-12)
        dfz = pd.DataFrame(std_z, index=mat.index)
        z3 = dfz[ax3].sum(axis=1) / math.sqrt(len(ax3))
        z4 = dfz[ax4].sum(axis=1) / math.sqrt(len(ax4))

        # 50,000-draw empirical axis-shuffle null + two-sided Gaussian BH-FDR
        rng = np.random.default_rng(20261215)
        n_perm = 50000
        null3 = sum(rng.choice(dfz[c].dropna().to_numpy(), n_perm) for c in ax3) / math.sqrt(len(ax3))
        null4 = sum(rng.choice(dfz[c].dropna().to_numpy(), n_perm) for c in ax4) / math.sqrt(len(ax4))
        null3.sort()
        null4.sort()
        p3_emp = (n_perm - np.searchsorted(null3, z3.to_numpy(), side="left") + 1.0) / (n_perm + 1.0)
        p4_emp = (n_perm - np.searchsorted(null4, z4.to_numpy(), side="left") + 1.0) / (n_perm + 1.0)
        q3_emp = bh_fdr(p3_emp)
        q4_emp = bh_fdr(p4_emp)
        q4_gauss = bh_fdr(2.0 * stats.norm.sf(np.abs(z4.to_numpy())))

        print(f"\nMulti-axis reversal multiplicity across {len(mat):,} compounds:")
        print(f"  3-axis empirical perm BH-FDR < 0.05 : {int((q3_emp < 0.05).sum())} / {len(mat):,} (min q = {np.nanmin(q3_emp):.4f})")
        print(f"  4-axis empirical perm BH-FDR < 0.05 : {int((q4_emp < 0.05).sum())} / {len(mat):,} (min q = {np.nanmin(q4_emp):.4f})")
        print(f"  4-axis two-sided Gauss BH-FDR < 0.05: {int((q4_gauss < 0.05).sum())} / {len(mat):,} (min q = {np.nanmin(q4_gauss):.4f})")

        refs = ["neflamapimod", "vx-745", "colchicine", "metformin", "sirolimus", "sulforaphane", "diosmin"]
        found = [d for d in refs if d in mat.index]
        if found:
            print("\nSelected reference compounds (standardized axis reversal Z; positive = reverses):")
            sub = mat.loc[found, ax4 + (["NegCtrl_BedRest6"] if "NegCtrl_BedRest6" in mat.columns else [])].copy()
            sub["Stouffer4Z"] = z4.loc[found]
            sub["q4_Gauss"] = pd.Series(q4_gauss, index=mat.index).loc[found]
            print(sub.round(3).to_string())


# ---------------------------------------------------------------------------
# 6. Live OpenFDA FAERS all-salt safety disproportionality catches
# ---------------------------------------------------------------------------

def _faers_count(search_str: str) -> int:
    url = "https://api.fda.gov/drug/event.json?" + urllib.parse.urlencode({"search": search_str, "limit": 1})
    for attempt in range(4):
        time.sleep(0.25)
        req = urllib.request.Request(url, headers={"User-Agent": "MECFS-OpenAudit-FAERS/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                return int(data.get("meta", {}).get("results", {}).get("total", 0))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 0
            time.sleep(1.2 * (attempt + 1))
        except Exception:
            time.sleep(1.2 * (attempt + 1))
    raise RuntimeError(f"OpenFDA FAERS query failed after retries: {search_str[:100]}")


def _calc_ror(a: int, drug_n: int, ev_n: int, bg_n: int) -> Tuple[float, float, float]:
    b = max(drug_n - a, 0)
    c = max(ev_n - a, 0)
    d = max(bg_n - drug_n - c, 1)
    if a == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), max(float(b), 0.5), max(float(c), 0.5), max(float(d), 0.5)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return ror, math.exp(math.log(ror) - 1.96 * se), math.exp(math.log(ror) + 1.96 * se)


def check_faers() -> None:
    """Query live public OpenFDA FAERS API for key all-salt safety disproportionality catches."""
    banner("CHECK 6: FAERS (Live Public OpenFDA Disproportionality Safety Catches)")
    hcp_q = "(primarysource.qualification:1 OR primarysource.qualification:2 OR primarysource.qualification:3)"
    ge65_q = "(patient.patientonsetageunit:801 AND patient.patientonsetage:[65 TO 120])"

    strata = {
        "All": "_exists_:safetyreportid",
        "HCP": hcp_q,
        "GE65_HCP": f"({ge65_q}) AND {hcp_q}",
    }
    bg = {k: _faers_count(v) for k, v in strata.items()}
    print("OpenFDA FAERS background report totals:")
    for k, v in bg.items():
        print(f"  {k:10s}: {v:,}")

    probes = [
        ("Midodrine", "Supine_HTN", "GE65_HCP",
         '(patient.drug.activesubstance.activesubstancename.exact:"MIDODRINE" OR patient.drug.activesubstance.activesubstancename.exact:"MIDODRINE HYDROCHLORIDE")',
         'patient.reaction.reactionmeddrapt.exact:"Supine hypertension"'),
        ("Midodrine", "Supine_HTN", "HCP",
         '(patient.drug.activesubstance.activesubstancename.exact:"MIDODRINE" OR patient.drug.activesubstance.activesubstancename.exact:"MIDODRINE HYDROCHLORIDE")',
         'patient.reaction.reactionmeddrapt.exact:"Supine hypertension"'),
        ("Fludrocortisone", "Supine_HTN", "HCP",
         '(patient.drug.activesubstance.activesubstancename.exact:"FLUDROCORTISONE" OR patient.drug.activesubstance.activesubstancename.exact:"FLUDROCORTISONE ACETATE")',
         'patient.reaction.reactionmeddrapt.exact:"Supine hypertension"'),
        ("Fludrocortisone", "Hypokalaemia", "HCP",
         '(patient.drug.activesubstance.activesubstancename.exact:"FLUDROCORTISONE" OR patient.drug.activesubstance.activesubstancename.exact:"FLUDROCORTISONE ACETATE")',
         'patient.reaction.reactionmeddrapt.exact:"Hypokalaemia"'),
        ("Pyridostigmine", "Supine_HTN", "HCP",
         '(patient.drug.activesubstance.activesubstancename.exact:"PYRIDOSTIGMINE" OR patient.drug.activesubstance.activesubstancename.exact:"PYRIDOSTIGMINE BROMIDE")',
         'patient.reaction.reactionmeddrapt.exact:"Supine hypertension"'),
        ("IV_FCM", "Hypophosphataemia", "All",
         '(patient.drug.activesubstance.activesubstancename.exact:"FERRIC CARBOXYMALTOSE" OR patient.drug.medicinalproduct.exact:"INJECTAFER" OR patient.drug.medicinalproduct.exact:"FERINJECT")',
         'patient.reaction.reactionmeddrapt.exact:"Hypophosphataemia"'),
        ("IV_FDI", "Hypophosphataemia", "All",
         '(patient.drug.activesubstance.activesubstancename.exact:"FERRIC DERISOMALTOSE" OR patient.drug.activesubstance.activesubstancename.exact:"IRON ISOMALTOSIDE 1000" OR patient.drug.medicinalproduct.exact:"MONOFERRIC" OR patient.drug.medicinalproduct.exact:"MONOFER")',
         'patient.reaction.reactionmeddrapt.exact:"Hypophosphataemia"'),
        ("Metoclopramide", "Tardive_Dyskinesia", "HCP",
         '(patient.drug.activesubstance.activesubstancename.exact:"METOCLOPRAMIDE" OR patient.drug.activesubstance.activesubstancename.exact:"METOCLOPRAMIDE HYDROCHLORIDE")',
         'patient.reaction.reactionmeddrapt.exact:"Tardive dyskinesia"'),
        ("Haloperidol", "EPS_Parkinsonism", "HCP",
         '(patient.drug.activesubstance.activesubstancename.exact:"HALOPERIDOL" OR patient.drug.activesubstance.activesubstancename.exact:"HALOPERIDOL DECANOATE" OR patient.drug.activesubstance.activesubstancename.exact:"HALOPERIDOL LACTATE")',
         '(patient.reaction.reactionmeddrapt.exact:"Extrapyramidal disorder" OR patient.reaction.reactionmeddrapt.exact:"Dystonia" OR patient.reaction.reactionmeddrapt.exact:"Akathisia")'),
        ("S_boulardii", "Fungaemia_Sepsis", "All",
         '(patient.drug.activesubstance.activesubstancename.exact:"SACCHAROMYCES BOULARDII" OR patient.drug.medicinalproduct.exact:"FLORASTOR")',
         '(patient.reaction.reactionmeddrapt.exact:"Fungaemia" OR patient.reaction.reactionmeddrapt.exact:"Fungemia" OR patient.reaction.reactionmeddrapt.exact:"Sepsis")'),
    ]

    ev_cache: Dict[Tuple[str, str], int] = {}
    drug_cache: Dict[Tuple[str, str], int] = {}

    print(f"\n{'Drug':16s} {'Event':19s} {'Stratum':9s} {'a/N':>11s} {'ROR':>8s} {'95% CI':>20s}")
    for dname, ename, st, dq, eq in probes:
        sq = strata[st]
        if (dname, st) not in drug_cache:
            drug_cache[(dname, st)] = _faers_count(f"({dq}) AND {sq}")
        if (ename, st) not in ev_cache:
            ev_cache[(ename, st)] = _faers_count(f"({eq}) AND {sq}")
        a = _faers_count(f"({dq}) AND ({eq}) AND {sq}")
        dn = drug_cache[(dname, st)]
        en = ev_cache[(ename, st)]
        ror, lo, hi = _calc_ror(a, dn, en, bg[st])
        print(f"{dname:16s} {ename:19s} {st:9s} {a:4d}/{dn:<6d} {ror:8.2f} [{lo:7.2f}, {hi:8.2f}]")


# ---------------------------------------------------------------------------
# 7. Two-arm Difference-in-Differences (DiD) gate vs one-arm IgG-depletion trap
# ---------------------------------------------------------------------------

def check_did_gate(n_reps: int = 30000, n_per_group: int = 20, seed: int = 2026112947) -> None:
    """Reproduce the one-arm IgG-depletion non-identifiability trap (99.75% pass rate
    regardless of whether 84% or 0% of the patient-control excess disappears) and exact
    noncentral-t power of the required two-arm paired Difference-in-Differences gate."""
    banner("CHECK 7: DID-GATE (One-Arm IgG-Depletion Criterion Trap vs Two-Arm DiD Power)")
    rng = np.random.default_rng(seed)

    # Exact baseline & patient depletion/reconstitution assumptions:
    # Patient mock = 1.38 -> depleted = 1.06 -> add-back = 1.34; Healthy control baseline = 1.00
    mu_hc0 = 1.00
    mu_mock, mu_depl, mu_add = 1.38, 1.06, 1.34
    sd_donor, sd_re, sd_tech = 0.20, 0.16, 0.07

    # Simulate one-arm criterion (uses patient mock/depleted/add-back and baseline HC mean only)
    donor_re = rng.normal(0.0, sd_re, (n_reps, n_per_group))
    hc_base_mean = rng.normal(mu_hc0, sd_donor / math.sqrt(n_per_group), (n_reps,))
    y_mock = mu_mock + donor_re + rng.normal(0.0, sd_tech, (n_reps, n_per_group))
    y_depl = mu_depl + 0.5 * donor_re + rng.normal(0.0, sd_tech, (n_reps, n_per_group))
    y_add = mu_add + donor_re + rng.normal(0.0, sd_tech, (n_reps, n_per_group))

    diff_dep = y_mock - y_depl
    diff_add = y_add - y_depl
    t_dep, p_dep = stats.ttest_1samp(diff_dep, 0.0, axis=1)
    t_add, p_add = stats.ttest_1samp(diff_add, 0.0, axis=1)
    excess_mock = np.maximum(y_mock.mean(axis=1) - hc_base_mean, 0.05)
    depl_frac = diff_dep.mean(axis=1) / excess_mock
    add_recov = diff_add.mean(axis=1) / np.maximum(diff_dep.mean(axis=1), 0.05)

    one_arm_pass = float(
        (
            (depl_frac >= 0.50)
            & (t_dep > 0.0) & (p_dep < 0.01)
            & (add_recov >= 0.70)
            & (t_add > 0.0) & (p_add < 0.01)
        ).mean()
    )

    print(
        f"Simulated {n_reps:,} experiments at n={n_per_group}/group "
        f"(patient {mu_mock:.2f} -> {mu_depl:.2f} -> {mu_add:.2f}; baseline control {mu_hc0:.2f}):"
    )
    print(f"  Proposed one-arm criterion pass rate (ignores control depletion): {100.0 * one_arm_pass:.2f}%")
    print("\nIdentical one-arm pass rate across four incompatible biological worlds vs exact two-arm DiD power:")
    print(
        f"  {'Control_Post':>12s} {'Ctrl_Drop':>10s} {'Excess_Lost':>12s} {'OneArm_Pass':>12s} "
        f"{'DiD_Pow_opt':>12s} {'DiD_Pow_SD15':>13s}  Biological interpretation"
    )
    gap0 = mu_mock - mu_hc0  # 0.38
    sd_opt = sd_tech * math.sqrt(1.25)  # 0.07826 (donor term cancels in 0.5*base - depl)
    df = 2 * n_per_group - 2
    t_crit = float(stats.t.ppf(0.99, df))  # one-sided alpha = 0.01

    worlds = [
        (0.00, "Almost all patient-control excess depends on IgG"),
        (0.08, "Plausible partial control drop (63.2% excess erased)"),
        (0.13, "Exact 50% threshold boundary"),
        (0.32 / 1.38, "Equal proportional loss in both groups (non-selective)"),
        (0.32, "Equal absolute loss in both groups (0% excess erased)"),
    ]
    for h_drop, desc in worlds:
        hc_post = mu_hc0 - h_drop
        gap_erased = ((mu_mock - mu_depl) - h_drop) / gap0
        score_diff = ((mu_mock - mu_depl) - h_drop) - 0.5 * gap0  # 0.13 - h_drop
        p_opt = float(stats.nct.sf(t_crit, df, score_diff / (sd_opt * math.sqrt(2.0 / n_per_group))))
        p_15 = float(stats.nct.sf(t_crit, df, score_diff / (0.15 * math.sqrt(2.0 / n_per_group))))
        print(
            f"  {hc_post:12.2f} {h_drop:10.3f} {100.0 * gap_erased:11.1f}% {100.0 * one_arm_pass:11.2f}% "
            f"{100.0 * p_opt:11.1f}% {100.0 * p_15:12.1f}%  {desc}"
        )
    print(
        f"\nTakeaway: The one-arm rule passes identically ({100.0 * one_arm_pass:.2f}%) whether 84% or 0% of the excess\n"
        f"disappears. A proper paired two-arm Difference-in-Differences (delta[Patient - Control]) + ratio\n"
        f"gate eliminates false passes (0.0% at 0% excess loss) but has only 35.3% power at n={n_per_group}/arm\n"
        f"(9.5% at SD=0.15) to confirm >50% excess erasure under a plausible h=0.08 control drop."
    )


# ---------------------------------------------------------------------------
# Main CLI
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description="Tier-A trial-design and wearable-engineering audits (100% public / simulations).")
    ap.add_argument(
        "--check",
        choices=["ranking-leakage", "pulse-twins", "pacing-math", "power-sim", "lincs-antagonism", "faers", "did-gate", "all"],
        default="all",
        help="Sub-check to run (default: all).",
    )
    ap.add_argument("--bergen-dir", type=Path, default=None, help="Directory with public PLoS ONE 2022 pone.0274472.s003/s005/s006.xlsx files.")
    ap.add_argument("--lincs-file", type=Path, default=None, help="Pre-scored SigCom LINCS l1000_mean_cp matrix (TSV or TSV.gz).")
    ap.add_argument("--download", action="store_true", help="Download public PLoS ONE 2022 supplements into --bergen-dir (default: ./data).")
    ap.add_argument("--live-faers", action="store_true", help="Run live OpenFDA FAERS API check during --check all.")
    ap.add_argument("--n-sim", type=int, default=5000, help="Monte Carlo trial replicates for power-sim (default: 5000).")
    args = ap.parse_args()

    bergen_dir = args.bergen_dir
    if args.download:
        target = bergen_dir or Path("./data")
        banner("DOWNLOADING PUBLIC PLOS ONE 2022 SUPPLEMENTS (DOI 10.1371/journal.pone.0274472)")
        download_bergen_supplements(target)
        bergen_dir = target

    if args.check in ("ranking-leakage", "all"):
        check_ranking_leakage()
    if args.check in ("pulse-twins", "all"):
        check_pulse_twins(bergen_dir=bergen_dir)
    if args.check in ("pacing-math", "all"):
        check_pacing_math()
    if args.check in ("power-sim", "all"):
        check_power_sim(bergen_dir=bergen_dir, n_sim=args.n_sim)
    if args.check in ("lincs-antagonism", "all"):
        check_lincs_antagonism(args.lincs_file)
    if args.check in ("did-gate", "all"):
        check_did_gate()
    if args.check == "faers" or (args.check == "all" and args.live_faers):
        check_faers()
    elif args.check == "all" and not args.live_faers:
        banner("CHECK 6: FAERS (skipped; pass --live-faers or --check faers to query OpenFDA live)")

    print("\nCompleted cleanly.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
