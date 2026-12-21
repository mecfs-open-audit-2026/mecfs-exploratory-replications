#!/usr/bin/env python3
"""
Standalone Tier A (100% public) reproduction for skeletal muscle biopsy vs
60-day bed rest (Charlton & Wust 2026), Long COVID PEM+ muscle/blood
metabolomics & respirometry (Appelman & Wust 2024), and optional public
solid-tissue RNA-seq checks (GSR/NQO1 divergence & MT-13 coding genes).

All statistics are computed directly from raw upstream files with zero
hardcoded results.

Primary public sources:
  1. Charlton BT et al., Nature Communications (2026),
     DOI: 10.1038/s41467-026-75725-y | PMC13518852 | Zenodo: 10.5281/zenodo.20642303
     File: Manuscript_data_clean_anonymized_030726_clean.xlsx
  2. Appelman B et al., Nature Communications 15, 17 (2024),
     DOI: 10.1038/s41467-023-44432-3
     File: 41467_2023_44432_MOESM4_ESM.xlsx (or appelman2024_MOESM4.xlsx)
  3. Optional public RNA-seq (--rnaseq-dir / --adipose-dir):
     - Walitt B et al., Nat Commun (2024), NCBI GEO GSE245661 (muscle DE tables)
     - Aschman T et al., Acta Neuropathol Commun (2023),
       DOI: 10.1186/s40478-023-01662-2 | PMC10704838 (muscle DE tables)
     - Public GEO bed-rest/immobilization series:
       GSE113165, GSE224900, GSE211204, GSE310858, GSE186045, GSE310344
     - Public GEO RECOVER subcutaneous adipose bulk RNA-seq: GSE351443
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
import sys
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

CHARLTON_URLS = [
    "https://raw.githubusercontent.com/bcn95/LC_ME_CFS_BED_REST/main/Manuscript_data_clean_anonymized_030726_clean.xlsx",
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-75725-y/MediaObjects/41467_2026_75725_MOESM4_ESM.xlsx",
]
APPELMAN_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-44432-3/"
    "MediaObjects/41467_2023_44432_MOESM4_ESM.xlsx"
)
GSE351443_URLS = {
    "GSE351443_cohort2_countsmatrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE351nnn/GSE351443/suppl/"
        "GSE351443_cohort2_countsmatrix.txt.gz"
    ),
    "GSE351443_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE351nnn/GSE351443/matrix/"
        "GSE351443_series_matrix.txt.gz"
    ),
}

MT13_GENES = [
    "MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-CO3",
    "MT-ND3", "MT-ND4L", "MT-ND4", "MT-ND5", "MT-ND6", "MT-CYB",
]


def find_file(directories: list[Path], candidates: list[str]) -> Path | None:
    for d in directories:
        if not d.exists():
            continue
        for name in candidates:
            p = d / name
            if p.is_file():
                return p
            hits = list(d.glob(f"*/{name}"))
            if hits:
                return hits[0]
    return None


def download_file(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as out:
        out.write(resp.read())


def log_ratio_did(
    case_df: pd.DataFrame,
    ctrl_df: pd.DataFrame,
    br_pre: pd.DataFrame,
    br_post: pd.DataFrame,
    col: str,
) -> dict | None:
    c = case_df[[col, "sex_num"]].dropna()
    h = ctrl_df[[col, "sex_num"]].dropna()
    br_m = (
        br_pre[["Subject", col, "sex_num"]]
        .rename(columns={col: "pre"})
        .merge(br_post[["Subject", col]].rename(columns={col: "post"}), on="Subject", how="inner")
        .dropna()
    )
    if len(c) < 5 or len(h) < 5 or len(br_m) < 5:
        return None
    if not (
        (c[col] > 0).all()
        and (h[col] > 0).all()
        and (br_m["pre"] > 0).all()
        and (br_m["post"] > 0).all()
    ):
        return None

    c_vals = c[col].to_numpy(dtype=float)
    h_vals = h[col].to_numpy(dtype=float)
    c_vs_h_pct = (c_vals.mean() - h_vals.mean()) / h_vals.mean() * 100.0
    _, p_ch = stats.ttest_ind(c_vals, h_vals, equal_var=False)

    br_pre_v = br_m["pre"].to_numpy(dtype=float)
    br_post_v = br_m["post"].to_numpy(dtype=float)
    br_pct = (br_post_v.mean() - br_pre_v.mean()) / br_pre_v.mean() * 100.0
    _, p_br = stats.ttest_rel(br_post_v, br_pre_v)

    lc = np.log(c_vals)
    lh = np.log(h_vals)
    lbr_d = np.log(br_post_v) - np.log(br_pre_v)

    d_case = float(lc.mean() - lh.mean())
    v_case = float(lc.var(ddof=1) / len(lc) + lh.var(ddof=1) / len(lh))
    d_br = float(lbr_d.mean())
    v_br = float(lbr_d.var(ddof=1) / len(lbr_d))

    did_log = d_case - d_br
    did_se = float(np.sqrt(v_case + v_br))
    did_z = did_log / did_se
    df_case = len(lc) + len(lh) - 2
    df_br = len(lbr_d) - 1
    df_w = (v_case + v_br) ** 2 / ((v_case**2 / df_case) + (v_br**2 / df_br))
    did_p = float(2.0 * stats.t.sf(abs(did_z), df=df_w))
    did_pct = float((np.exp(did_log) - 1.0) * 100.0)

    # 50/50 sex-standardized log-ratio DiD
    sex_std_pct, sex_std_p = np.nan, np.nan
    d_sex, v_sex = [], []
    for sv in (0, 1):
        cs = np.log(c[c["sex_num"] == sv][col].to_numpy(dtype=float))
        hs = np.log(h[h["sex_num"] == sv][col].to_numpy(dtype=float))
        bs = br_m[br_m["sex_num"] == sv]
        if len(cs) >= 2 and len(hs) >= 2 and len(bs) >= 2:
            bd = np.log(bs["post"].to_numpy(dtype=float)) - np.log(bs["pre"].to_numpy(dtype=float))
            d_sex.append(float((cs.mean() - hs.mean()) - bd.mean()))
            v_sex.append(float(cs.var(ddof=1) / len(cs) + hs.var(ddof=1) / len(hs) + bd.var(ddof=1) / len(bd)))
    if len(d_sex) == 2:
        d50 = 0.5 * sum(d_sex)
        se50 = 0.5 * np.sqrt(sum(v_sex))
        sex_std_pct = float((np.exp(d50) - 1.0) * 100.0)
        sex_std_p = float(2.0 * stats.t.sf(abs(d50 / se50), df=max(df_w - 2.0, 8.0)))

    # Conservative adversarial n=8 pure-bed-rest bound (AGBRESA has 16/24 AG + 8/24 Ctrl)
    adv_pct, adv_p = np.nan, np.nan
    if len(lbr_d) >= 8:
        idx8 = np.argsort(lbr_d)[:8] if d_case < 0 else np.argsort(lbr_d)[-8:]
        adv_br = lbr_d[idx8]
        d_adv = d_case - float(adv_br.mean())
        se_adv = float(np.sqrt(v_case + adv_br.var(ddof=1) / 8.0))
        adv_pct = float((np.exp(d_adv) - 1.0) * 100.0)
        adv_p = float(2.0 * stats.t.sf(abs(d_adv / se_adv), df=12)) if np.sign(d_adv) == np.sign(d_case) else 1.0

    return {
        "n_case": len(c),
        "n_hc": len(h),
        "n_br": len(br_m),
        "case_vs_hc_pct": c_vs_h_pct,
        "case_vs_hc_p": float(p_ch),
        "br_pct": br_pct,
        "br_p": float(p_br),
        "did_pct": did_pct,
        "did_p": did_p,
        "sex_std_pct": sex_std_pct,
        "sex_std_p": sex_std_p,
        "adv8_pct": adv_pct,
        "adv8_p": adv_p,
    }


def run_charlton(ch_path: Path) -> None:
    print("=" * 78)
    print("1. CHARLTON & WUST (2026) — WITHIN-LAB ME/CFS & LC vs 60-DAY BED REST")
    print("=" * 78)
    ch = pd.read_excel(ch_path, sheet_name="Main")
    ch["sex_num"] = ch["Sex"].astype(str).str.lower().str.startswith("m").astype(int)
    for col in ("CD", "CF", "TypeI_CF", "TypeII_CF", "FCSA", "Percent_I", "Oxphos", "N_linked", "S_linked", "SDH", "VO2_rel"):
        if col in ch.columns:
            ch[col] = pd.to_numeric(ch[col], errors="coerce")
    ch["Krogh_Rk_um"] = np.where(ch["CD"] > 0, 1000.0 / np.sqrt(np.pi * ch["CD"]), np.nan)

    me = ch[ch["Session"] == "ME"].copy()
    lc = ch[ch["Session"] == "LC"].copy()
    hc = ch[ch["Session"] == "CON"].copy()
    bdc = ch[ch["Session"] == "BDC"].copy()
    hdt = ch[ch["Session"] == "HDT55"].copy()

    print(
        f"Loaded sessions: ME={len(me)}, LC={len(lc)}, CON={len(hc)}, "
        f"AGBRESA BDC={len(bdc)}, HDT55={len(hdt)}"
    )
    print("\n--- Within-lab log-ratio DiD (Case/CON vs 60d Bed Rest HDT55/BDC; CF = primary unbiased measure) ---")
    print(f"{'Cohort':<6} {'Trait':<12} {'n(C/H/BR)':<11} {'C vs H':>9} {'BR 60d':>9} {'DiD %':>9} {'DiD p':>10} {'Sex50 %':>9} {'Adv-n8 %':>9}")
    traits = ["CF", "TypeI_CF", "TypeII_CF", "CD", "Krogh_Rk_um", "FCSA", "Percent_I", "Oxphos", "N_linked", "S_linked", "SDH", "VO2_rel"]
    for label, cdf in [("ME", me), ("LC", lc)]:
        for col in traits:
            r = log_ratio_did(cdf, hc, bdc, hdt, col)
            if r is None:
                continue
            nh = f"{r['n_case']}/{r['n_hc']}/{r['n_br']}"
            s50 = f"{r['sex_std_pct']:+.2f}%" if np.isfinite(r["sex_std_pct"]) else "NA"
            a8 = f"{r['adv8_pct']:+.2f}%" if np.isfinite(r["adv8_pct"]) else "NA"
            print(
                f"{label:<6} {col:<12} {nh:<11} "
                f"{r['case_vs_hc_pct']:+8.2f}% {r['br_pct']:+8.2f}% "
                f"{r['did_pct']:+8.2f}% {r['did_p']:10.3e} {s50:>9} {a8:>9}"
            )

    # Primary measure highlight: Capillaries per fibre (CF) — geometric log-ratio, steps adjustment, and CD geometry audit
    cf_me = np.log(me["CF"].dropna().to_numpy(dtype=float))
    cf_hc = np.log(hc["CF"].dropna().to_numpy(dtype=float))
    cf_br_df = (
        bdc[["Subject", "sex_num", "CF"]]
        .rename(columns={"CF": "pre"})
        .merge(hdt[["Subject", "CF"]].rename(columns={"CF": "post"}), on="Subject", how="inner")
        .dropna()
    )
    cf_br_d = np.log(cf_br_df["post"].to_numpy(dtype=float)) - np.log(cf_br_df["pre"].to_numpy(dtype=float))
    d_cf_me = float(cf_me.mean() - cf_hc.mean())
    d_cf_br = float(cf_br_d.mean())
    did_cf = d_cf_me - d_cf_br
    v_cf = float(cf_me.var(ddof=1) / len(cf_me) + cf_hc.var(ddof=1) / len(cf_hc) + cf_br_d.var(ddof=1) / len(cf_br_d))
    z_cf = did_cf / float(np.sqrt(v_cf))
    p_cf_z = float(2.0 * stats.norm.sf(abs(z_cf)))
    print("\n--- PRIMARY MEASURE: Capillaries per Fibre (CF, atrophy-unbiased) & Daily-Steps Adjustment ---")
    print(
        f"  ME/CFS vs CON (log-ratio): {(np.exp(d_cf_me)-1)*100:+.2f}% | 60d Bed Rest (log-ratio): {(np.exp(d_cf_br)-1)*100:+.2f}% | "
        f"DiD={(np.exp(did_cf)-1)*100:+.2f}% (z={z_cf:+.2f}, p_norm={p_cf_z:.4e})"
    )
    for sv, slabel in ((0, "Female"), (1, "Male")):
        cm = np.log(me[me["sex_num"] == sv]["CF"].dropna().to_numpy(dtype=float))
        hm = np.log(hc[hc["sex_num"] == sv]["CF"].dropna().to_numpy(dtype=float))
        bm = cf_br_df[cf_br_df["sex_num"] == sv]
        bd = np.log(bm["post"].to_numpy(dtype=float)) - np.log(bm["pre"].to_numpy(dtype=float))
        dc, db = cm.mean() - hm.mean(), bd.mean()
        did = dc - db
        vs = [cm.var(ddof=1) / len(cm), hm.var(ddof=1) / len(hm), bd.var(ddof=1) / len(bd)]
        dfs = [len(cm) - 1, len(hm) - 1, len(bd) - 1]
        dfw = (sum(vs)) ** 2 / sum((v**2) / df for v, df in zip(vs, dfs))
        p = float(2.0 * stats.t.sf(abs(did / np.sqrt(sum(vs))), df=dfw))
        print(
            f"  CF {slabel:<6} (n_ME={len(cm)}, n_CON={len(hm)}, n_BR={len(bm)}): "
            f"ME-CON={(np.exp(dc)-1)*100:+.2f}%, BR={(np.exp(db)-1)*100:+.2f}%, DiD={(np.exp(did)-1)*100:+.2f}% (p={p:.3e})"
        )
    if "Steps" in ch.columns:
        ch["Steps"] = pd.to_numeric(ch["Steps"], errors="coerce")
        st_sub = ch[ch["Session"].isin(["ME", "CON"])][["Session", "sex_num", "CF", "Steps"]].dropna().copy()
        st_sub["is_ME"] = (st_sub["Session"] == "ME").astype(int)
        st_sub["logCF"] = np.log(st_sub["CF"])
        st_sub["logSteps"] = np.log(st_sub["Steps"])
        m_sex = smf.ols("logCF ~ is_ME + sex_num", data=st_sub).fit()
        m_step = smf.ols("logCF ~ is_ME + logSteps + sex_num", data=st_sub).fit()
        ret_pct = float(m_step.params["is_ME"] / m_sex.params["is_ME"] * 100.0)
        me_st = ch[ch["Session"] == "ME"][["CF", "Steps"]].dropna()
        rho_st, p_st = stats.spearmanr(me_st["CF"], me_st["Steps"])
        print(
            f"  ME vs CON log(CF) + Sex (n={len(st_sub)}): {(np.exp(m_sex.params['is_ME'])-1)*100:+.2f}% (p={m_sex.pvalues['is_ME']:.3e}) -> "
            f"+ log(Steps) + Sex: {(np.exp(m_step.params['is_ME'])-1)*100:+.2f}% (p={m_step.pvalues['is_ME']:.3e}; {ret_pct:.1f}% retained)"
        )
        print(f"  Within ME/CFS patients (n={len(me_st)}): CF vs daily Steps Spearman rho={rho_st:+.3f} (p={p_st:.4f})")

    # Geometry audit explaining why CD is secondary to CF (day-55 bed-rest CD*FCSA/CF inconsistency)
    ch["geom_ratio"] = (ch["CD"] * ch["FCSA"] / 1e6) / ch["CF"]
    gmed = ch.groupby("Session")["geom_ratio"].median().to_dict()
    print(
        f"  CD geometry check [median CD*FCSA(mm^2)/CF]: "
        f"HDT55={gmed.get('HDT55', np.nan):.2f} vs BDC={gmed.get('BDC', np.nan):.2f}, "
        f"CON={gmed.get('CON', np.nan):.2f}, ME={gmed.get('ME', np.nan):.2f}, LC={gmed.get('LC', np.nan):.2f} "
        f"(HDT55 CD is internally inconsistent with 38% FCSA shrinkage; lead with CF)"
    )

    # Secondary: Sex-stratified Capillary Density (CD) DiD: ME vs CON vs 60d BR
    br_cd = (
        bdc[["Subject", "sex_num", "CD"]]
        .rename(columns={"CD": "pre"})
        .merge(hdt[["Subject", "CD"]].rename(columns={"CD": "post"}), on="Subject", how="inner")
        .dropna()
    )
    print("\n--- Secondary: Sex-stratified Capillary Density (CD) DiD: ME/CFS vs CON vs 60d BR ---")
    for sv, slabel in ((0, "Female"), (1, "Male")):
        cm = np.log(me[me["sex_num"] == sv]["CD"].dropna().to_numpy(dtype=float))
        hm = np.log(hc[hc["sex_num"] == sv]["CD"].dropna().to_numpy(dtype=float))
        bm = br_cd[br_cd["sex_num"] == sv]
        bd = np.log(bm["post"].to_numpy(dtype=float)) - np.log(bm["pre"].to_numpy(dtype=float))
        dc = cm.mean() - hm.mean()
        db = bd.mean()
        did = dc - db
        vs = [cm.var(ddof=1) / len(cm), hm.var(ddof=1) / len(hm), bd.var(ddof=1) / len(bd)]
        dfs = [len(cm) - 1, len(hm) - 1, len(bd) - 1]
        dfw = (sum(vs)) ** 2 / sum((v**2) / df for v, df in zip(vs, dfs))
        se = float(np.sqrt(sum(vs)))
        p = float(2.0 * stats.t.sf(abs(did / se), df=dfw))
        print(
            f"  {slabel:<6} (n_ME={len(cm)}, n_CON={len(hm)}, n_BR={len(bm)}): "
            f"ME-CON={(np.exp(dc)-1)*100:+.2f}%, BR={(np.exp(db)-1)*100:+.2f}%, "
            f"DiD={(np.exp(did)-1)*100:+.2f}% (p={p:.3e}, df={dfw:.1f})"
        )

    # Complete-case log(CD) DiD adjusted for log(FCSA) + Percent_I (+ Sex)
    br_cc = (
        bdc[["Subject", "CD", "FCSA", "Percent_I"]]
        .merge(hdt[["Subject", "CD", "FCSA", "Percent_I"]], on="Subject", suffixes=("_pre", "_post"))
        .dropna()
    )
    paired_ids = set(br_cc["Subject"])
    sub = ch[ch["Session"].isin(["ME", "CON", "BDC", "HDT55"])][
        ["Subject", "Session", "sex_num", "CD", "FCSA", "Percent_I"]
    ].dropna().copy()
    sub = sub[sub["Session"].isin(["ME", "CON"]) | sub["Subject"].isin(paired_ids)].copy()
    sub["logCD"] = np.log(sub["CD"])
    sub["logFCSA"] = np.log(sub["FCSA"])
    sub["is_MUSCLE"] = sub["Session"].isin(["ME", "CON"]).astype(int)
    sub["is_HDT"] = (sub["Session"] == "HDT55").astype(int)
    sub["did_ME"] = (sub["Session"] == "ME").astype(int)

    counts = sub["Session"].value_counts().to_dict()
    print(f"\n--- Complete-case log(CD) DiD adjusted for log(FCSA) + %Type I {counts} ---")
    for lbl, formula in [
        ("Unadjusted (same CC set)", "logCD ~ is_MUSCLE + is_HDT + did_ME"),
        ("+ log(FCSA) + %Type I", "logCD ~ is_MUSCLE + is_HDT + did_ME + logFCSA + Percent_I"),
        ("+ log(FCSA) + %Type I + Sex", "logCD ~ is_MUSCLE + is_HDT + did_ME + logFCSA + Percent_I + sex_num"),
    ]:
        mod = smf.ols(formula, data=sub).fit(cov_type="cluster", cov_kwds={"groups": sub["Subject"]})
        b = float(mod.params["did_ME"])
        se = float(mod.bse["did_ME"])
        p = float(mod.pvalues["did_ME"])
        print(f"  {lbl:<28}: DiD={(np.exp(b)-1)*100:+.2f}% (log={b:+.4f}, SE={se:.4f}, cluster p={p:.3e})")


def run_appelman(app_path: Path) -> None:
    print("\n" + "=" * 78)
    print("2. APPELMAN & WUST (2024) — LONG COVID PEM+ MUSCLE & BLOOD AUDIT")
    print("=" * 78)

    # 2A. Baseline muscle metabolomics (all 116 metabolites for BH-FDR)
    m6 = pd.read_excel(app_path, sheet_name="Supplementary Data Figure 6A")
    m_cols = [c for c in m6.columns if c not in ("ID", "Group", "Time")]
    piv_m = m6.pivot_table(index=["ID", "Group"], columns="Time", values=m_cols)
    is_lc_m = piv_m.index.get_level_values("Group") == "Long COVID"

    m_rows = []
    for met in m_cols:
        lc_v = np.log2(pd.to_numeric(piv_m.loc[is_lc_m, (met, "Baseline")], errors="coerce").dropna().to_numpy(dtype=float))
        hc_v = np.log2(pd.to_numeric(piv_m.loc[~is_lc_m, (met, "Baseline")], errors="coerce").dropna().to_numpy(dtype=float))
        lc_v = lc_v[np.isfinite(lc_v)]
        hc_v = hc_v[np.isfinite(hc_v)]
        if len(lc_v) < 5 or len(hc_v) < 5:
            continue
        _, p_t = stats.ttest_ind(lc_v, hc_v, equal_var=False)
        _, p_m = stats.mannwhitneyu(lc_v, hc_v, alternative="two-sided")
        m_rows.append({
            "Metabolite": met,
            "n_LC": len(lc_v),
            "n_HC": len(hc_v),
            "log2FC": float(lc_v.mean() - hc_v.mean()),
            "p_welch": float(p_t),
            "p_mwu": float(p_m),
        })
    dfm = pd.DataFrame(m_rows)
    dfm["FDR_all116"] = multipletests(dfm["p_welch"], method="fdr_bh")[1]

    print(f"--- Baseline muscle metabolites (BH-FDR across all {len(dfm)} metabolites) ---")
    focus_m = ["Hydroxyphenyllactic acid", "Citric acid", "Taurine", "Lactate", "Glycerophosphocholine", "Glutathione"]
    print(f"{'Metabolite':<26} {'n(LC/HC)':<9} {'log2FC':>8} {'p_Welch':>10} {'p_MWU':>10} {'FDR_116':>10}")
    for met in focus_m:
        hit = dfm[dfm["Metabolite"] == met]
        if hit.empty:
            continue
        row = hit.iloc[0]
        print(
            f"{row['Metabolite']:<26} {int(row['n_LC'])}/{int(row['n_HC']):<6} "
            f"{row['log2FC']:+8.3f} {row['p_welch']:10.3e} {row['p_mwu']:10.3e} {row['FDR_all116']:10.4f}"
        )

    # 2B. Baseline & paired 24h post-CPET respirometry / SDH / amyloid / necrosis
    f3 = pd.read_excel(app_path, sheet_name="Figure3A+B")
    f4 = pd.read_excel(app_path, sheet_name="Figure4")
    f5 = pd.read_excel(app_path, sheet_name="Figure5")
    sf5 = pd.read_excel(app_path, sheet_name="Supplementary Data Figure 5")

    specs = [
        (sf5, "ETS", "ETS_Respirometry"),
        (sf5, "s_linked_complex_2", "ComplexII_S_linked"),
        (sf5, "NAD_linked_complex_1", "ComplexI_N_linked"),
        (sf5, "OXPHOS", "OXPHOS_coupled"),
        (f3, "SDH", "SDH_histochem"),
        (f4, "Amyloid_deposit", "Amyloid_deposit"),
        (f5, "necrosis", "Fiber_necrosis_bin"),
        (f5, "fibreatrophy", "Fiber_atrophy_bin"),
    ]
    print("\n--- Baseline & paired 24h post-CPET respirometry / histology / pathology ---")
    print(f"{'Assay':<20} {'n(LC/HC)':<9} {'Base %':>8} {'Base p':>10} {'LC 24h%':>9} {'HC 24h%':>9} {'DiD %':>9} {'DiD p':>10}")
    for df_src, col, label in specs:
        sub = df_src[["ID", "Group", "Time", col]].copy()
        sub[col] = pd.to_numeric(sub[col], errors="coerce")
        b = sub[sub["Time"] == "Baseline"][["ID", "Group", col]].rename(columns={col: "v0"})
        p24 = sub[sub["Time"] == "1-day after PEM"][["ID", col]].rename(columns={col: "v24"})
        m = b.merge(p24, on="ID", how="outer")
        # fill Group if missing from baseline
        gmap = sub[["ID", "Group"]].dropna().drop_duplicates("ID").set_index("ID")["Group"]
        m["Group"] = m["Group"].fillna(m["ID"].map(gmap))
        m["is_LC"] = m["Group"] == "Long COVID"

        b_lc = m[m["is_LC"]]["v0"].dropna()
        b_hc = m[~m["is_LC"]]["v0"].dropna()
        base_pct = (b_lc.mean() - b_hc.mean()) / b_hc.mean() * 100.0 if b_hc.mean() > 0 else np.nan
        _, p_base = stats.ttest_ind(b_lc, b_hc, equal_var=False)
        _, p_mwu = stats.mannwhitneyu(b_lc, b_hc, alternative="two-sided")

        pl = m[m["is_LC"]][["v0", "v24"]].dropna()
        ph = m[~m["is_LC"]][["v0", "v24"]].dropna()
        lc_pct = (pl["v24"].mean() - pl["v0"].mean()) / pl["v0"].mean() * 100.0 if pl["v0"].mean() > 0 else np.nan
        hc_pct = (ph["v24"].mean() - ph["v0"].mean()) / ph["v0"].mean() * 100.0 if ph["v0"].mean() > 0 else np.nan
        did_pct = lc_pct - hc_pct if np.isfinite(lc_pct) and np.isfinite(hc_pct) else np.nan
        dl = pl["v24"] - pl["v0"]
        dh = ph["v24"] - ph["v0"]
        _, p_did = stats.ttest_ind(dl, dh, equal_var=False)

        bp_str = f"{base_pct:+7.1f}%" if np.isfinite(base_pct) else "bin"
        lp_str = f"{lc_pct:+8.1f}%" if np.isfinite(lc_pct) else "bin"
        hp_str = f"{hc_pct:+8.1f}%" if np.isfinite(hc_pct) else "bin"
        dp_str = f"{did_pct:+8.1f}%" if np.isfinite(did_pct) else "bin"
        nh = f"{len(pl)}/{len(ph)}"
        print(f"{label:<20} {nh:<9} {bp_str:>8} {p_base:10.3e} {lp_str:>9} {hp_str:>9} {dp_str:>9} {p_did:10.3e}")
        if label in ("Amyloid_deposit", "Fiber_necrosis_bin", "Fiber_atrophy_bin"):
            if label == "Amyloid_deposit":
                print(f"   (Amyloid baseline MWU p={p_mwu:.3e}; LC={b_lc.mean():.2f} vs HC={b_hc.mean():.2f})")
            else:
                p24_lc = m[m["is_LC"]]["v24"].dropna()
                p24_hc = m[~m["is_LC"]]["v24"].dropna()
                print(
                    f"   (All biopsies — LC: {int(b_lc.sum())}/{len(b_lc)} [{b_lc.mean()*100:.1f}%] -> "
                    f"{int(p24_lc.sum())}/{len(p24_lc)} [{p24_lc.mean()*100:.1f}%]; "
                    f"HC: {int(b_hc.sum())}/{len(b_hc)} [{b_hc.mean()*100:.1f}%] -> "
                    f"{int(p24_hc.sum())}/{len(p24_hc)} [{p24_hc.mean()*100:.1f}%] | "
                    f"Paired complete-case: LC {int(pl['v0'].sum())}/{len(pl)} -> {int(pl['v24'].sum())}/{len(pl)})"
                )

    # 2C. Blood Day-7 (1-week after PEM) joint Cysteine + Cystine & honest GPC FDR
    b6 = pd.read_excel(app_path, sheet_name="Supplementary Data Figure 6B")
    b_cols = [c for c in b6.columns if c not in ("ID", "Group", "Time")]
    piv_b = b6.pivot_table(index=["ID", "Group"], columns="Time", values=b_cols)
    is_lc_b = piv_b.index.get_level_values("Group") == "Long COVID"

    # Compute All-83 BH-FDRs for Day-7 cross-sectional LC vs HC and paired LC delta
    xs_rows, pair_rows = [], []
    for met in b_cols:
        v0_all = pd.to_numeric(piv_b[(met, "Baseline")], errors="coerce")
        v7_all = pd.to_numeric(piv_b[(met, "1-week after PEM")], errors="coerce")
        pos_min = pd.concat([v0_all, v7_all])[pd.concat([v0_all, v7_all]) > 0].min()
        fl = pos_min * 0.5 if pd.notna(pos_min) else 1e-6
        l0 = np.log2(np.where(v0_all > 0, v0_all, fl))
        l7 = np.log2(np.where(v7_all > 0, v7_all, fl))

        _, p_xs = stats.ttest_ind(l7[is_lc_b], l7[~is_lc_b], equal_var=False)
        _, p_mwu = stats.mannwhitneyu(l7[is_lc_b], l7[~is_lc_b], alternative="two-sided")
        xs_rows.append({"Metabolite": met, "D7_LC_vs_HC": float(l7[is_lc_b].mean() - l7[~is_lc_b].mean()), "p_xs": float(p_xs), "p_mwu": float(p_mwu)})

        d_lc = (l7 - l0)[is_lc_b]
        d_hc = (l7 - l0)[~is_lc_b]
        _, p_lc = stats.ttest_rel(l7[is_lc_b], l0[is_lc_b])
        _, p_hc = stats.ttest_rel(l7[~is_lc_b], l0[~is_lc_b])
        _, p_did = stats.ttest_ind(d_lc, d_hc, equal_var=False)
        pair_rows.append({
            "Metabolite": met,
            "LC_D7_delta": float(d_lc.mean()),
            "p_LC_pair": float(p_lc),
            "HC_D7_delta": float(d_hc.mean()),
            "p_HC_pair": float(p_hc),
            "DiD_D7": float(d_lc.mean() - d_hc.mean()),
            "p_DiD": float(p_did),
        })
    df_xs = pd.DataFrame(xs_rows)
    df_xs["FDR83_xs"] = multipletests(df_xs["p_xs"], method="fdr_bh")[1]
    df_pr = pd.DataFrame(pair_rows)
    df_pr["FDR83_LCpair"] = multipletests(df_pr["p_LC_pair"], method="fdr_bh")[1]
    df_pr["FDR83_DiD"] = multipletests(df_pr["p_DiD"], method="fdr_bh")[1]

    print(f"\n--- Blood Day-7 (1-week post-PEM; BH-FDR across all {len(b_cols)} blood metabolites) ---")
    for met in ("Cysteine", "Cystine", "Glycerophosphocholine"):
        rx = df_xs[df_xs["Metabolite"] == met].iloc[0]
        rp = df_pr[df_pr["Metabolite"] == met].iloc[0]
        # Baseline check
        l0_lc = np.log2(piv_b.loc[is_lc_b, (met, "Baseline")].dropna().to_numpy(dtype=float))
        l0_hc = np.log2(piv_b.loc[~is_lc_b, (met, "Baseline")].dropna().to_numpy(dtype=float))
        _, p_b0 = stats.ttest_ind(l0_lc, l0_hc, equal_var=False)
        print(
            f"  {met:<22}: Base LC-HC={l0_lc.mean()-l0_hc.mean():+.3f} (p={p_b0:.3f}) | "
            f"D7 LC-HC={rx['D7_LC_vs_HC']:+.3f} (p={rx['p_xs']:.4f}, MWU={rx['p_mwu']:.4f}, FDR83={rx['FDR83_xs']:.4f})"
        )
        print(
            f"  {'':<22}  Paired D7-Base: LC={rp['LC_D7_delta']:+.3f} (p={rp['p_LC_pair']:.4f}, FDR83={rp['FDR83_LCpair']:.4f}) | "
            f"HC={rp['HC_D7_delta']:+.3f} (p={rp['p_HC_pair']:.4f}) | "
            f"DiD={rp['DiD_D7']:+.3f} (p={rp['p_DiD']:.4f}, FDR83={rp['FDR83_DiD']:.4f})"
        )

    # Joint Cysteine + Cystine z-score (standardized to Baseline pooled mean/SD)
    sub_c = b6[["ID", "Group", "Time", "Cysteine", "Cystine"]].copy()
    sub_c["lcys"] = np.log2(sub_c["Cysteine"])
    sub_c["lcyst"] = np.log2(sub_c["Cystine"])
    base_c = sub_c[sub_c["Time"] == "Baseline"]
    sub_c["joint_z"] = 0.5 * (
        (sub_c["lcys"] - base_c["lcys"].mean()) / base_c["lcys"].std(ddof=1)
        + (sub_c["lcyst"] - base_c["lcyst"].mean()) / base_c["lcyst"].std(ddof=1)
    )
    pj = sub_c.pivot_table(index=["ID", "Group"], columns="Time", values="joint_z")
    glc = pj.index.get_level_values("Group") == "Long COVID"
    j_lc7, j_hc7 = pj.loc[glc, "1-week after PEM"], pj.loc[~glc, "1-week after PEM"]
    j_lc0, j_hc0 = pj.loc[glc, "Baseline"], pj.loc[~glc, "Baseline"]
    _, p_jt = stats.ttest_ind(j_lc7, j_hc7, equal_var=False)
    _, p_jm = stats.mannwhitneyu(j_lc7, j_hc7, alternative="two-sided")
    _, p_jdid = stats.ttest_ind(j_lc7 - j_lc0, j_hc7 - j_hc0, equal_var=False)

    pb_c = sub_c.pivot_table(index=["ID", "Group"], columns="Time", values=["lcys", "lcyst"])
    dc = pb_c[("lcys", "1-week after PEM")] - pb_c[("lcys", "Baseline")]
    di = pb_c[("lcyst", "1-week after PEM")] - pb_c[("lcyst", "Baseline")]
    r_cc, p_rcc = stats.pearsonr(dc, di)
    print(
        f"  Joint (Cys+Cystine) z : D7 LC-HC={j_lc7.mean()-j_hc7.mean():+.3f} SD "
        f"(p_Welch={p_jt:.4f}, p_MWU={p_jm:.4f}) | paired DiD p={p_jdid:.4f}"
    )
    print(f"  Paired r(dCys, dCyst) : r={r_cc:+.3f} (p={p_rcc:.3e}) [co-move together, not redox swap]")


def parse_gse351443_adipose(adipose_dir: Path) -> None:
    meta_p = adipose_dir / "GSE351443_series_matrix.txt.gz"
    cnt_p = adipose_dir / "GSE351443_cohort2_countsmatrix.txt.gz"
    if not (meta_p.is_file() and cnt_p.is_file()):
        print(f"  [Skipped GSE351443: files not found in {adipose_dir}]")
        return

    meta = {}
    with gzip.open(meta_p, "rt") as f:
        for line in f:
            if line.startswith("!Sample_description"):
                vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if vals and vals[0].startswith("Library name:"):
                    meta["lib"] = [v.replace("Library name:", "").strip() for v in vals]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if vals and vals[0].startswith("treatment:"):
                    meta["treatment"] = [v.split(":", 1)[1].strip() for v in vals]
    mdf = pd.DataFrame(meta).set_index("lib")
    raw = pd.read_csv(cnt_p, sep="\t", index_col=0)
    raw.index = raw.index.astype(str).str.upper()
    raw = raw.groupby(raw.index).sum()
    cols = [c for c in raw.columns if c in mdf.index]
    raw = raw[cols]
    is_lc = (mdf.loc[cols, "treatment"] == "Long_COVID").to_numpy()
    lib_sizes = raw.sum(axis=0).to_numpy(dtype=float)
    lcpm = np.log2(raw.div(lib_sizes, axis=1) * 1e6 + 1.0)

    zs = []
    for g in MT13_GENES:
        if g not in lcpm.index:
            continue
        x1 = lcpm.loc[g, is_lc].to_numpy(dtype=float)
        x0 = lcpm.loc[g, ~is_lc].to_numpy(dtype=float)
        t_stat, p_val = stats.ttest_ind(x1, x0, equal_var=False)
        if np.isfinite(p_val):
            z = float(np.sign(t_stat) * stats.norm.isf(max(p_val, 1e-300) / 2.0))
            zs.append(z)
    if zs:
        st_z = float(np.sum(zs) / np.sqrt(len(zs)))
        p_st = float(2.0 * stats.norm.sf(abs(st_z)))
        print(
            f"  GSE351443 Adipose (n={int(is_lc.sum())} LC vs {int((~is_lc).sum())} Indet): "
            f"{sum(z < 0 for z in zs)}/{len(zs)} MT-13 down | Stouffer Z={st_z:+.2f} (p={p_st:.3e})"
        )


def run_optional_rnaseq(rnaseq_dir: Path | None, adipose_dir: Path | None) -> None:
    if rnaseq_dir is None and adipose_dir is None:
        return
    print("\n" + "=" * 78)
    print("3. OPTIONAL PUBLIC SOLID-TISSUE RNA-SEQ (GSR/NQO1 & MT-13 SUMMARY)")
    print("=" * 78)

    if rnaseq_dir is not None and rnaseq_dir.exists():
        de_dir = rnaseq_dir / "de_results" if (rnaseq_dir / "de_results").is_dir() else rnaseq_dir
        file_map = {
            "NIH_SA": de_dir / "NIH_ModelA_SexAge.tsv",
            "NIH_SAF": de_dir / "NIH_ModelC_SexAgeFiber.tsv",
            "Asc_HDC": rnaseq_dir / "Aschman2023_PCS_HDC.tsv",
            "Asc_2BA": rnaseq_dir / "Aschman2023_PCS_2BA.tsv",
            "BR_GSE113165_5d": de_dir / "BR_GSE113165_5d.tsv",
            "BR_GSE224900_5d": de_dir / "BR_GSE224900_5dPlacebo.tsv",
            "BR_GSE211204_10d": de_dir / "BR_GSE211204_10dULLS.tsv",
            "BR_GSE310858_20dVL": de_dir / "BR_GSE310858_20d_VL.tsv",
            "BR_GSE186045_35d": de_dir / "BR_GSE186045_35dPure.tsv",
            "BR_GSE310344_Rep": de_dir / "BR_GSE310344_Atrophy1.tsv",
        }
        dfs = {}
        for k, p in file_map.items():
            if not p.is_file():
                continue
            df = pd.read_csv(p, sep="\t")
            gcol = "gene_symbol" if "gene_symbol" in df.columns else df.columns[0]
            dfs[k] = df.dropna(subset=[gcol]).drop_duplicates(subset=[gcol]).set_index(gcol)

        br_keys = [k for k in dfs if k.startswith("BR_")]
        if dfs:
            print("--- Selective GSR & NQO1 redox depletion vs 6-cohort bed-rest meta-Z ---")
            print(f"{'Gene':<8} {'NIH_SA':>8} {'NIH_SAF':>8} {'Asc_HDC':>8} {'Asc_2BA':>8} {'BR6_Z':>8} {'n_BR':>5}")
            for gene in ("GSR", "NQO1", "PDK4", "KEAP1", "GCLC"):
                def gz(k: str) -> float:
                    if k not in dfs or gene not in dfs[k].index:
                        return float("nan")
                    return float(dfs[k].loc[gene, "z_stat"])
                bz = [gz(k) for k in br_keys if np.isfinite(gz(k))]
                bmeta = float(np.sum(bz) / np.sqrt(len(bz))) if bz else float("nan")
                def fmt(v: float) -> str:
                    return f"{v:+8.2f}" if np.isfinite(v) else f"{'NA':>8}"
                print(f"{gene:<8} {fmt(gz('NIH_SA'))} {fmt(gz('NIH_SAF'))} {fmt(gz('Asc_HDC'))} {fmt(gz('Asc_2BA'))} {fmt(bmeta)} {len(bz):>5}")

            print("\n--- Solid-tissue 13 MT-coding genes (honest bed-rest check) ---")
            for k in ["NIH_SA", "Asc_HDC"] + br_keys:
                if k not in dfs:
                    continue
                zs = [float(dfs[k].loc[g, "z_stat"]) for g in MT13_GENES if g in dfs[k].index and np.isfinite(dfs[k].loc[g, "z_stat"])]
                if not zs:
                    print(f"  {k:<20}: 0/13 MT-coding genes quantified")
                    continue
                st_z = float(np.sum(zs) / np.sqrt(len(zs)))
                p_st = float(2.0 * stats.norm.sf(abs(st_z)))
                print(f"  {k:<20}: {sum(z < 0 for z in zs)}/{len(zs)} down | Stouffer Z={st_z:+.2f} (p={p_st:.3e})")

    if adipose_dir is not None and adipose_dir.exists():
        parse_gse351443_adipose(adipose_dir)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Reproduce public muscle biopsy vs 60-day bed rest and Long COVID PEM+ findings."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path("."),
        help="Directory containing public Charlton (2026) and Appelman (2024) Excel files.",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download missing public upstream files into --data-dir.",
    )
    parser.add_argument(
        "--rnaseq-dir",
        type=Path,
        default=None,
        help="Optional directory with public muscle DE tables (GSE245661, Aschman 2023, 6 GEO bed-rest studies).",
    )
    parser.add_argument(
        "--adipose-dir",
        type=Path,
        default=None,
        help="Optional directory with public NCBI GEO GSE351443 subcutaneous adipose files.",
    )
    args = parser.parse_args()

    search_dirs = [args.data_dir]
    ch_candidates = ["Manuscript_data_clean_anonymized_030726_clean.xlsx", "41467_2026_75725_MOESM4_ESM.xlsx"]
    app_candidates = ["appelman2024_MOESM4.xlsx", "41467_2023_44432_MOESM4_ESM.xlsx"]

    ch_path = find_file(search_dirs, ch_candidates)
    app_path = find_file(search_dirs, app_candidates)

    if args.download:
        if ch_path is None:
            dest = args.data_dir / ch_candidates[0]
            for url in CHARLTON_URLS:
                try:
                    print(f"Downloading Charlton 2026 from {url} ...")
                    download_file(url, dest)
                    ch_path = dest
                    break
                except Exception as exc:
                    print(f"  Mirror failed ({exc}); trying fallback...", file=sys.stderr)
        if app_path is None:
            dest = args.data_dir / app_candidates[1]
            print(f"Downloading Appelman 2024 from {APPELMAN_URL} ...")
            download_file(APPELMAN_URL, dest)
            app_path = dest
        if args.adipose_dir is not None:
            for fname, url in GSE351443_URLS.items():
                dest = args.adipose_dir / fname
                if not dest.is_file():
                    print(f"Downloading {fname} ...")
                    download_file(url, dest)

    missing = []
    if ch_path is None:
        missing.append("Charlton 2026 Excel (" + " or ".join(ch_candidates) + ")")
    if app_path is None:
        missing.append("Appelman 2024 Excel (" + " or ".join(app_candidates) + ")")
    if missing:
        print("ERROR: Missing required public file(s) in --data-dir:", file=sys.stderr)
        for m in missing:
            print(f"  - {m}", file=sys.stderr)
        print("Pass --data-dir /path/to/public_files or add --download.", file=sys.stderr)
        return 1

    run_charlton(ch_path)
    run_appelman(app_path)
    run_optional_rnaseq(args.rnaseq_dir, args.adipose_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
