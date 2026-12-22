#!/usr/bin/env python3
"""
Standalone Tier A (100% public data) reproduction:
Immune Complexes, HLA Bifurcation, UKB WES Gene Burden, Sleep Variability,
and KMO Blood-vs-CSF Dissociation.

Sub-checks (--check):
  cic      : PRIDE PXD065439 (Charite IgG-CIC MaxQuant LFQ): batch x group forensics
             (quarantining batch 1380 & batch 1493 MS-Control), batch-adjusted HC3 OLS
             and IgG-normalized DE with BH FDR for FCN3, IGLV2-11, and top hits.
  hla      : All of Us HLA PheWAS (complete_additive_summary_statistics.csv) head-to-head
             MS (NS_326.1) vs ME/CFS (SS_807.1) across META3/EUR/AFR/AMR (plus SLE
             positive control MS_700.11), and FinnGen R13 G6_POSTVIRFAT lookup/case count
             (314 cases / 460,581 controls).
  wes      : Genebass UKB 394,841 WES gene-burden lookup (CFS 20002_1482 and ICD-10 G93)
             for AFG3L2, ETFDH, HPDL, PDK1, RFK across missense|LC, pLoF|missense|LC,
             pLoF, and synonymous calibration masks.
  sleep-sd : 200-block jackknife LDSC contrast of DecodeME vs Fibromyalgia (GCST90838615)
             against UK Biobank wrist-measured average sleep duration & nightly SD
             (Jones et al. 2019), calibrated by shift work.
  kmo-csf  : KMO-region CSF vs plasma dissociation (Wang et al. 2024 CSF kynurenine/
             quinolinate, Reus et al. 2025 CSF kynurenine, CLSA plasma, GTEx v10,
             DecodeME lookup) + one-signal Bayesian colocalization posterior (H0..H4).
  all      : Run every sub-check whose public input files are available.

Zero hardcoded headline results, zero controlled-access dependencies, zero participant IDs.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import warnings
import zipfile
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import logsumexp, softmax
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# 1. CIC — PRIDE PXD065439 (MaxQuant summary.txt + proteinGroups.txt)
# ---------------------------------------------------------------------------
def _parse_pxd_exp(exp: str):
    parts = str(exp).split("_")
    batch = parts[0]
    if "Healthy-Control" in exp:
        grp = "HC"
    elif "PCSCFS" in exp:
        grp = "PCSCFS"
    elif "MECFS" in exp:
        grp = "MECFS"
    elif "MS-Control" in exp:
        grp = "MS"
    else:
        grp = "OTHER"
    return batch, grp


def _classify_pxd_protein(gene: str, fasta: str, is_cont: bool, maj_id: str) -> str:
    g = str(gene).upper()
    f = str(fasta).upper()
    if is_cont or g.startswith("KRT") or "KERATIN" in f or "CON__KRT" in str(maj_id).upper():
        if g.startswith("KRT") or "KERATIN" in f or "CON__KRT" in str(maj_id).upper():
            return "Keratin"
        if is_cont:
            return "Other_Contaminant"
    if re.match(r"^IG[HKL][VDJCAGM]|^JCHAIN$|^PIGR$|^IGLL", g) or "IMMUNOGLOBULIN" in f:
        return "Immunoglobulin"
    if re.match(
        r"^C1Q[ABC]$|^C1[RS]$|^C[2-9]$|^C4[AB]$|^C4BP|^CF[BDHIP]|^MASP[12]$|^MBL2$|^FCN[123]$|^SERPING1$|^VTN$|^CLU$|^PROS1$|^CR1$|^CD55$|^CD59$",
        g,
    ):
        return "Complement"
    return "Human_NonIg_NonComp"


def _batch_ols(y_vec: np.ndarray, df_meta: pd.DataFrame, case_groups: list[str], ctrl_group: str = "HC"):
    mask = df_meta["group"].isin(case_groups + [ctrl_group]).to_numpy() & np.isfinite(y_vec)
    sub = df_meta.loc[mask].copy()
    sub["is_case"] = sub["group"].isin(case_groups).astype(float)
    b_counts = sub.groupby("batch")["is_case"].agg(["sum", "count"])
    valid_batches = b_counts[(b_counts["sum"] >= 1) & (b_counts["count"] - b_counts["sum"] >= 1)].index.tolist()
    sub = sub[sub["batch"].isin(valid_batches)]
    y = y_vec[sub.index.to_numpy()]
    n_case = int(sub["is_case"].sum())
    n_ctrl = int((1.0 - sub["is_case"]).sum())
    if n_case < 5 or n_ctrl < 5 or not valid_batches:
        return np.nan, np.nan, np.nan, n_case, n_ctrl
    if len(valid_batches) > 1:
        X = pd.get_dummies(sub[["is_case", "batch"]], columns=["batch"], drop_first=True, dtype=float)
    else:
        X = sub[["is_case"]].astype(float)
    X = sm.add_constant(X)
    fit = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    return float(fit.params["is_case"]), float(fit.bse["is_case"]), float(fit.pvalues["is_case"]), n_case, n_ctrl


def check_cic(data_dir: Path | None, cic_dir: Path | None) -> bool:
    print("\n=== CHECK: cic (PRIDE PXD065439 Charite IgG-CIC MaxQuant LFQ) ===")
    base = cic_dir or (data_dir / "pxd065439" if data_dir else None)
    if base is None or not (base / "proteinGroups.txt").exists() or not (base / "summary.txt").exists():
        print(
            "  SKIPPED: pass --cic-dir <dir> containing summary.txt and proteinGroups.txt "
            "(public PRIDE accession PXD065439)."
        )
        return False

    summ = pd.read_csv(base / "summary.txt", sep="\t", low_memory=False)
    raw_rows = summ[summ["Experiment"].notna() & (summ["Raw file"] != "Total")].copy().reset_index(drop=True)
    parsed = [_parse_pxd_exp(e) for e in raw_rows["Experiment"]]
    meta = pd.DataFrame(
        {
            "Experiment": raw_rows["Experiment"],
            "batch": [p[0] for p in parsed],
            "group": [p[1] for p in parsed],
        }
    )
    ct = pd.crosstab(meta["batch"], meta["group"], margins=True)
    print("  Batch x group contingency (note: 1380=ME-only, 1493=MS-only quarantined):")
    for line in ct.to_string().splitlines():
        print("    " + line)

    pg = pd.read_csv(base / "proteinGroups.txt", sep="\t", low_memory=False)
    is_rev = pg["Reverse"].fillna("") == "+"
    is_site = pg["Only identified by site"].fillna("") == "+"
    is_cont = pg["Potential contaminant"].fillna("") == "+"

    genes = []
    pcls = []
    for _, r in pg.iterrows():
        gn = str(r.get("Gene names", "")).strip()
        if not gn or gn == "nan":
            fh = str(r.get("Fasta headers", ""))
            m = re.search(r"GN=([^\s;]+)", fh)
            gn = m.group(1) if m else str(r["Majority protein IDs"]).split(";")[0]
        else:
            gn = gn.split(";")[0].strip()
        genes.append(gn)
        pcls.append(_classify_pxd_protein(gn, r.get("Fasta headers", ""), r["Potential contaminant"] == "+", r["Majority protein IDs"]))
    pg["gene"] = genes
    pg["prot_class"] = pcls

    clean_mask = (~is_rev) & (~is_site) & (~is_cont) & (pg["prot_class"] != "Keratin")
    pg_clean = pg[clean_mask].copy().reset_index(drop=True)
    print(f"  Raw proteinGroups={len(pg)}, clean (non-rev/site/contam/keratin)={len(pg_clean)}")

    shared_idx = meta.index[meta["batch"].isin(["1336", "1367", "1480", "1481"])].to_numpy()
    meta_s = meta.loc[shared_idx].copy().reset_index(drop=True)
    lfq_cols = [f"LFQ intensity {e}" for e in meta_s["Experiment"]]
    lfq_s = pg_clean[lfq_cols].to_numpy(float)
    with np.errstate(divide="ignore"):
        log2_s = np.where(lfq_s > 0, np.log2(lfq_s), np.nan)
    igg_mask = pg_clean["gene"].isin(["IGHG1", "IGHG2", "IGHG3", "IGHG4"]).to_numpy()
    igg_sum = lfq_s[igg_mask].sum(axis=0)
    with np.errstate(divide="ignore"):
        log2_igg = np.where(igg_sum > 0, np.log2(igg_sum), np.nan)
    igg_norm_s = log2_s - log2_igg[None, :] + np.nanmean(log2_igg)

    rows = []
    for i in range(len(pg_clean)):
        b_me, _, p_me, n_me, n_hc_me = _batch_ols(log2_s[i], meta_s, ["MECFS"])
        b_me_i, _, p_me_i, _, _ = _batch_ols(igg_norm_s[i], meta_s, ["MECFS"])
        b_pc, _, p_pc, n_pc, n_hc_pc = _batch_ols(log2_s[i], meta_s, ["PCSCFS"])
        b_all, _, p_all, n_all, n_hc_all = _batch_ols(log2_s[i], meta_s, ["MECFS", "PCSCFS"])
        b_all_i, _, p_all_i, _, _ = _batch_ols(igg_norm_s[i], meta_s, ["MECFS", "PCSCFS"])
        rows.append(
            {
                "protein_id": str(pg_clean.at[i, "Majority protein IDs"]).split(";")[0],
                "gene": pg_clean.at[i, "gene"],
                "prot_class": pg_clean.at[i, "prot_class"],
                "n_me": n_me,
                "n_hc_me": n_hc_me,
                "lfc_me": b_me,
                "p_me": p_me,
                "lfc_me_igg": b_me_i,
                "p_me_igg": p_me_i,
                "n_pc": n_pc,
                "n_hc_pc": n_hc_pc,
                "lfc_pc": b_pc,
                "p_pc": p_pc,
                "n_all": n_all,
                "n_hc_all": n_hc_all,
                "lfc_all": b_all,
                "p_all": p_all,
                "lfc_all_igg": b_all_i,
                "p_all_igg": p_all_i,
            }
        )
    res = pd.DataFrame(rows)
    for pcol, fcol in [
        ("p_me", "fdr_me"),
        ("p_me_igg", "fdr_me_igg"),
        ("p_pc", "fdr_pc"),
        ("p_all", "fdr_all"),
        ("p_all_igg", "fdr_all_igg"),
    ]:
        ok = res[pcol].notna()
        res[fcol] = np.nan
        if ok.sum() > 0:
            res.loc[ok, fcol] = multipletests(res.loc[ok, pcol], method="fdr_bh")[1]

    print(
        f"  Tested proteins: ME vs HC={int(res['p_me'].notna().sum())}, "
        f"PCSCFS vs HC (b1481)={int(res['p_pc'].notna().sum())}, "
        f"Pooled vs HC={int(res['p_all'].notna().sum())}"
    )
    print(
        f"  FDR < 0.05 counts: ME={int((res['fdr_me'] < 0.05).sum())}, "
        f"ME(IgG-norm)={int((res['fdr_me_igg'] < 0.05).sum())}, "
        f"PCSCFS={int((res['fdr_pc'] < 0.05).sum())}, "
        f"Pooled={int((res['fdr_all'] < 0.05).sum())}, "
        f"Pooled(IgG-norm)={int((res['fdr_all_igg'] < 0.05).sum())}"
    )
    print("  Focal proteins (FCN3, IGLV2-11):")
    foc = res[res["gene"].isin(["FCN3", "IGLV2-11"])]
    for r in foc.itertuples():
        print(
            f"    {r.gene:9s} ({r.protein_id:9s}): "
            f"ME lfc={r.lfc_me:+.3f} p={r.p_me:.3g} fdr={r.fdr_me:.3g} "
            f"(IgG-norm lfc={r.lfc_me_igg:+.3f} fdr={r.fdr_me_igg:.3g}) | "
            f"PCSCFS lfc={r.lfc_pc:+.3f} p={r.p_pc:.3g} fdr={r.fdr_pc:.3g} | "
            f"ALL lfc={r.lfc_all:+.3f} p={r.p_all:.3g} fdr={r.fdr_all:.3g}"
        )
    print("  Top 5 Pooled vs HC (IgG-norm FDR):")
    for r in res.sort_values("fdr_all_igg").head(5).itertuples():
        print(
            f"    {r.gene:10s} ({r.prot_class:19s}): lfc_all={r.lfc_all:+.3f} (fdr={r.fdr_all:.3g}), "
            f"lfc_all_igg={r.lfc_all_igg:+.3f} (fdr={r.fdr_all_igg:.3g})"
        )
    return True


# ---------------------------------------------------------------------------
# 2. HLA — All of Us HLA PheWAS + FinnGen R13 G6_POSTVIRFAT manifest check
# ---------------------------------------------------------------------------
def check_hla(
    data_dir: Path | None,
    aou_hla_zip: Path | None,
    finngen_manifest: Path | None,
    finngen_pvfs: Path | None,
) -> bool:
    print("\n=== CHECK: hla (All of Us HLA PheWAS MS vs ME/CFS bifurcation & FinnGen R13) ===")
    zp = aou_hla_zip or (data_dir / "hla" / "mecfs-aou-hla-additive.zip" if data_dir else None)
    if zp is None or not zp.exists():
        print("  SKIPPED: pass --aou-hla-zip <mecfs-aou-hla-additive.zip> (public All of Us HLA PheWAS).")
        return False

    targets = {"NS_326.1", "SS_807.1", "MS_700.11"}
    chunks = []
    with zipfile.ZipFile(zp) as zf:
        member = [n for n in zf.namelist() if n.endswith(".csv")][0]
        with zf.open(member) as fh:
            for ch in pd.read_csv(fh, chunksize=300000):
                sub = ch[ch["phecode"].isin(targets)]
                if len(sub):
                    chunks.append(sub)
    aou = pd.concat(chunks, ignore_index=True)
    for c in ["beta", "se_beta", "odds_ratio", "p_value", "cases", "controls"]:
        aou[c] = pd.to_numeric(aou[c], errors="coerce")
    aou["Z"] = aou["beta"] / aou["se_beta"]

    for anc in ("META3", "EUR", "AFR", "AMR"):
        ms = aou[(aou["Ancestry"] == anc) & (aou["phecode"] == "NS_326.1")].set_index("variant")
        me = aou[(aou["Ancestry"] == anc) & (aou["phecode"] == "SS_807.1")].set_index("variant")
        if ms.empty or me.empty:
            continue
        common = ms.index.intersection(me.index)
        ms_c = ms.loc[common]
        me_c = me.loc[common]
        # Remove duplicates if any
        ms_c = ms_c[~ms_c.index.duplicated(keep="first")]
        me_c = me_c[~me_c.index.duplicated(keep="first")]
        common = ms_c.index.intersection(me_c.index)
        ms_c, me_c = ms_c.loc[common], me_c.loc[common]
        me_min_idx = me_c["p_value"].idxmin()
        n_bonf_me = int((me_c["p_value"] < 0.05 / len(common)).sum())
        n_bonf_ms = int((ms_c["p_value"] < 0.05 / len(common)).sum())
        print(
            f"  {anc:5s} (n_alleles={len(common):3d}, MS {int(ms_c['cases'].iloc[0])}/{int(ms_c['controls'].iloc[0])}, "
            f"CFS {int(me_c['cases'].iloc[0])}/{int(me_c['controls'].iloc[0])}): "
            f"Bonf-sig MS={n_bonf_ms}, CFS={n_bonf_me} | "
            f"top CFS={me_min_idx} OR={me_c.loc[me_min_idx, 'odds_ratio']:.2f} p={me_c.loc[me_min_idx, 'p_value']:.3g}"
        )
        for pat in ("DRB1.15.01", "B.07.02", "A.02.01", "DRB1.03.01"):
            hits = [v for v in common if pat in v]
            if not hits:
                continue
            v = hits[0]
            rm, rc = ms_c.loc[v], me_c.loc[v]
            se_diff = np.sqrt(rm["se_beta"] ** 2 + rc["se_beta"] ** 2)
            z_diff = (rm["beta"] - rc["beta"]) / se_diff
            p_diff = 2.0 * stats.norm.sf(abs(z_diff))
            print(
                f"    {v:20s}: MS OR={rm['odds_ratio']:.2f} p={rm['p_value']:.3g} | "
                f"CFS OR={rc['odds_ratio']:.2f} p={rc['p_value']:.3g} | "
                f"diff Z={z_diff:+.2f} p={p_diff:.3g}"
            )

    if finngen_manifest is not None and finngen_manifest.exists():
        mf = pd.read_csv(finngen_manifest, sep="\t")
        row = mf[mf.iloc[:, 0].astype(str) == "G6_POSTVIRFAT"]
        if len(row):
            vals = row.iloc[0]
            print(f"  FinnGen R13 manifest G6_POSTVIRFAT: cases={vals.iloc[3]}, controls={vals.iloc[4]}")
    if finngen_pvfs is not None and finngen_pvfs.exists():
        target_rs = "rs9462027"
        found = None
        with gzip.open(finngen_pvfs, "rt") as fh:
            hdr = fh.readline().strip().lstrip("#").split("\t")
            r_idx = hdr.index("rsids")
            for line in fh:
                if target_rs in line:
                    cols = line.strip().split("\t")
                    if target_rs in cols[r_idx].split(","):
                        found = dict(zip(hdr, cols))
                        break
        if found:
            print(
                f"  FinnGen R13 G6_POSTVIRFAT {target_rs} ({found['ref']}->{found['alt']}): "
                f"beta={float(found['beta']):+.4f}, se={float(found['sebeta']):.4f}, p={float(found['pval']):.3g}"
            )
    return True


# ---------------------------------------------------------------------------
# 3. WES — Genebass UKB 394,841 WES gene-burden lookup
# ---------------------------------------------------------------------------
def check_wes(data_dir: Path | None, wes_dir: Path | None) -> bool:
    print("\n=== CHECK: wes (Genebass UKB 394,841 WES gene burden) ===")
    base = wes_dir or (data_dir / "wes" if data_dir else None)
    if base is None or not base.exists():
        print(
            "  SKIPPED: pass --wes-dir <dir> with public Genebass parquets "
            "(genebass_CFS_20002_1482_*.parquet, genebass_G93_Brain_PVFS_*.parquet)."
        )
        return False

    genes = ["AFG3L2", "ETFDH", "HPDL", "PDK1", "RFK"]
    files = [
        ("CFS_20002_1482", "missense|LC", "genebass_CFS_20002_1482_missense_LC.parquet"),
        ("CFS_20002_1482", "pLoF|missense|LC", "genebass_CFS_20002_1482_pLoF_missense_LC.parquet"),
        ("CFS_20002_1482", "pLoF", "genebass_CFS_20002_1482_pLoF.parquet"),
        ("CFS_20002_1482", "synonymous", "genebass_CFS_20002_1482_synonymous.parquet"),
        ("G93_Brain_PVFS", "missense|LC", "genebass_G93_Brain_PVFS_missense_LC.parquet"),
        ("G93_Brain_PVFS", "pLoF|missense|LC", "genebass_G93_Brain_PVFS_pLoF_missense_LC.parquet"),
    ]
    found_any = False
    for trait, mask, fn in files:
        fp = base / fn
        if not fp.exists():
            continue
        found_any = True
        d = pd.read_parquet(fp)
        n_genes = len(d)
        bonf = 0.05 / n_genes
        lam = float(np.median(stats.chi2.isf(np.clip(d["Pvalue"].dropna().to_numpy(float), 1e-300, 1.0), 1)) / stats.chi2.ppf(0.5, 1))
        print(f"  {trait:15s} {mask:17s} (n_genes={n_genes:,}, Bonf={bonf:.2e}, lambda_GC={lam:.3f}):")
        sub = d[d["gene_symbol"].isin(genes)].sort_values("Pvalue")
        for r in sub.itertuples():
            sig_tag = " [EXOME-SIG]" if r.Pvalue < bonf else ""
            print(
                f"    {r.gene_symbol:8s}: SKAT-O p={r.Pvalue:.3e}, Burden p={r.Pvalue_Burden:.3e}, "
                f"SKAT p={r.Pvalue_SKAT:.3e}, beta_burden={r.BETA_Burden:+.4f}{sig_tag}"
            )
    if not found_any:
        print("  SKIPPED: no expected Genebass parquet files found in --wes-dir.")
        return False
    return True


# ---------------------------------------------------------------------------
# 4. SLEEP-SD — 200-block jackknife LDSC (DecodeME vs FM vs UKB wrist sleep)
# ---------------------------------------------------------------------------
def check_sleep_sd(data_dir: Path | None, sleep_dir: Path | None, central_cache: Path | None, ld_ref_dir: Path | None) -> bool:
    print("\n=== CHECK: sleep-sd (LDSC genetic link to mean sleep duration vs nightly SD) ===")
    sd_dir = sleep_dir or (data_dir / "variance50" if data_dir else None)
    cc_dir = central_cache or (data_dir / "central_cache" if data_dir else None)
    ref_dir = ld_ref_dir or (data_dir / "ld_ref" if data_dir else None)
    if (
        sd_dir is None
        or cc_dir is None
        or ref_dir is None
        or not (sd_dir / "nights.npz").exists()
        or not (sd_dir / "shift.npz").exists()
        or not (cc_dir / "ZO.npy").exists()
        or not (ref_dir / "1.l2.M_5_50").exists()
    ):
        print(
            "  SKIPPED: pass --sleep-sd-dir (nights.npz, shift.npz), --central-cache (aligned public "
            "HapMap3 Z/N/L2/CHR .npy arrays), and --ld-ref-dir (1..22.l2.M_5_50)."
        )
        return False

    M = sum(float((ref_dir / f"{i}.l2.M_5_50").read_text()) for i in range(1, 23))
    rawld = np.load(cc_dir / "L2.npy", mmap_mode="r")
    chrs_all = np.load(cc_dir / "CHR.npy", mmap_mode="r")
    J = np.load(sd_dir / "nights.npz")
    K = np.load(sd_dir / "shift.npz")
    n_map = {"m": 85449.0, "d": 84441.0, "K": float(K["n"])}
    labels = ["O", "F", "K", "m", "d"]

    def _item(t):
        if t == "K":
            return K["z"], n_map["K"]
        if t == "m":
            return J["average_z"], n_map["m"]
        if t == "d":
            return J["spread_z"], n_map["d"]
        return np.load(cc_dir / f"Z{t}.npy", mmap_mode="r"), np.load(cc_dir / f"N{t}.npy", mmap_mode="r")

    ok = np.isfinite(rawld)
    for t in labels:
        z, n = _item(t)
        ok &= np.isfinite(z) & (z * z < 80.0) & np.isfinite(n)
    L = np.asarray(rawld[ok], float)
    X = np.maximum(L, 1.0)
    W = np.sqrt(2.0 * np.maximum(L, 1.0))

    v, w, N_m, scale = {}, {}, {}, {}
    for t in labels:
        f, n = _item(t)
        z = np.asarray(f[ok], float)
        ns = np.asarray(n[ok], float) if np.ndim(n) > 0 else float(n)
        N_m[t] = float(np.mean(ns))
        h = np.clip(M * (np.mean(z**2) - 1.0) / np.mean(L * ns), 0.0, 1.0)
        w[t] = 1.0 / (W * (1.0 + X * ns * h / M))
        scale[t] = 1.0
        if t in ("m", "d"):
            key = "average" if t == "m" else "spread"
            scale[t] = float(np.median(J[key + "_sd"][ok]))
            v[t] = np.asarray(J[key + "_q"][ok], float) * np.sqrt(N_m[t]) / scale[t]
        else:
            v[t] = z

    b_blocks = 200
    edges = np.floor(np.linspace(1, len(L), b_blocks + 1)).astype(int)[:-1] - 1
    chrs = np.asarray(chrs_all[ok])
    chrom_idx = np.flatnonzero(np.r_[True, np.diff(chrs) != 0])
    cov = np.zeros((1 + b_blocks + len(chrom_idx), len(labels), len(labels)))

    def _blk(arr):
        tot = np.sum(arr)
        return np.r_[tot, tot - np.add.reduceat(arr, edges), tot - np.add.reduceat(arr, chrom_idx)]

    for i, j in combinations_with_replacement(range(len(labels)), 2):
        ti, tj = labels[i], labels[j]
        ww = (w[ti] + w[tj]) ** 2
        y = v[ti] * v[tj]
        cnt = _blk(ww)
        sy = _blk(ww * y)
        sx = _blk(ww * L)
        slope = (_blk(ww * L * y) - sx * sy / cnt) / (_blk(ww * L * L) - sx * sx / cnt)
        cov[:, i, j] = cov[:, j, i] = slope * M * scale[ti] * scale[tj] / np.sqrt(N_m[ti] * N_m[tj])

    def _jk(vec):
        val = float(vec[0])
        z = vec[1 : b_blocks + 1]
        se = float(z.std(ddof=1) * (b_blocks - 1) / np.sqrt(b_blocks))
        p = float(2.0 * stats.norm.sf(abs(val / se))) if se > 0 else np.nan
        return val, se, val - 1.96 * se, val + 1.96 * se, p

    print(f"  Aligned SNPs={int(ok.sum()):,}, M_5_50={M:,.0f}, jackknife blocks={b_blocks}")
    idx = {t: k for k, t in enumerate(labels)}
    # r_g between DecodeME (O) and Fibromyalgia (F)
    rg_of = cov[:, idx["O"], idx["F"]] / np.sqrt(cov[:, idx["O"], idx["O"]] * cov[:, idx["F"], idx["F"]])
    val, se, lo, hi, p = _jk(rg_of)
    print(f"  r_g(DecodeME, Fibromyalgia): {val:+.3f} [{lo:+.3f}, {hi:+.3f}], p={p:.3g}")

    saved = {}
    for code, name in [("O", "DecodeME (ME/CFS)"), ("F", "Fibromyalgia"), ("K", "Shift work (calib)")]:
        mm = 60.0 * cov[:, idx[code], idx["m"]] / np.sqrt(cov[:, idx[code], idx[code]])
        dd = 60.0 * cov[:, idx[code], idx["d"]] / np.sqrt(cov[:, idx[code], idx[code]])
        rm = cov[:, idx[code], idx["m"]] / np.sqrt(cov[:, idx[code], idx[code]] * cov[:, idx["m"], idx["m"]])
        rd = cov[:, idx[code], idx["d"]] / np.sqrt(cov[:, idx[code], idx[code]] * cov[:, idx["d"], idx["d"]])
        saved[code] = (mm, dd)
        vm, _, lm, hm, pm = _jk(mm)
        vd, _, ld, hd, pd_ = _jk(dd)
        print(
            f"  {name:20s}: mean={vm:+.2f} min [{lm:+.2f}, {hm:+.2f}] (r_g={rm[0]:+.3f}, p={pm:.3g}) | "
            f"SD={vd:+.2f} min [{ld:+.2f}, {hd:+.2f}] (r_g={rd[0]:+.3f}, p={pd_:.3g})"
        )
    diff_sd = saved["F"][1] - saved["O"][1]
    vd, _, ld, hd, pd_ = _jk(diff_sd)
    print(f"  Excess nightly SD (FM - DecodeME): {vd:+.2f} min [{ld:+.2f}, {hd:+.2f}], p={pd_:.3g}")
    return True


# ---------------------------------------------------------------------------
# 5. KMO-CSF — Wang/Reus/CLSA/GTEx v10 + DecodeME + Bayesian coloc (H0..H4)
# ---------------------------------------------------------------------------
def _load_region(fp: Path, n_default: float | None = None) -> pd.DataFrame:
    a = pd.read_table(fp)
    a = a[a["chromosome"].eq(1)].copy()
    if "n" not in a.columns and n_default is not None:
        a["n"] = n_default
    a = a[a["effect_allele"].isin(list("ACGT")) & a["other_allele"].isin(list("ACGT"))].copy()
    a = a[a["rsid"].str.startswith("rs", na=False) & ~a.duplicated("rsid", keep=False)].copy()
    a["pair"] = a.apply(lambda r: "".join(sorted((r["effect_allele"], r["other_allele"]))), axis=1)
    a["f"] = np.where(a["effect_allele"] == a["pair"].str[1], a["effect_allele_frequency"], 1.0 - a["effect_allele_frequency"])
    a["z"] = np.where(a["effect_allele"] == a["pair"].str[1], 1.0, -1.0) * np.sign(a["beta"]) * stats.norm.isf(a["p_value"] / 2.0)
    a["var"] = 1.0 / (2.0 * a["n"] * a["f"] * (1.0 - a["f"]))
    return a[["rsid", "base_pair_location", "pair", "z", "n", "f", "var", "p_value"]].replace([np.inf, -np.inf], np.nan).dropna()


def _coloc_pair(df1: pd.DataFrame, df2: pd.DataFrame, radius: int = 500000, maf: float = 0.03, center_bp: int = 241552122):
    d = df1.merge(df2, on=["rsid", "base_pair_location", "pair"], suffixes=("_x", "_y"))
    d = d[
        (d["base_pair_location"] >= center_bp - radius)
        & (d["base_pair_location"] <= center_bp + radius)
        & (np.minimum(d["f_x"], 1.0 - d["f_x"]) >= maf)
        & (np.minimum(d["f_y"], 1.0 - d["f_y"]) >= maf)
    ].copy()
    out = []
    for scale in (0.05, 0.15):
        def _abf(sfx):
            r = scale**2 / (scale**2 + d["var" + sfx].to_numpy(float))
            z = d["z" + sfx].to_numpy(float)
            return 0.5 * (np.log1p(-r) + r * z * z)

        u = _abf("_x")
        v = _abf("_y")
        sx, sy, sz = logsumexp(u), logsumexp(v), logsumexp(u + v)
        distinct = float(np.sum(softmax(u) * (1.0 - softmax(v))))
        p_post = softmax(u + v)
        opp_mass = float(p_post[(d["z_x"] * d["z_y"]).to_numpy() < 0].sum())
        for prior12 in (1e-6, 1e-5):
            p1 = p2 = 1e-4
            log_h = np.array([
                0.0,
                np.log(p1) + sx,
                np.log(p2) + sy,
                np.log(p1 * p2) + sx + sy + np.log(distinct),
                np.log(prior12) + sz,
            ])
            h = softmax(log_h)
            out.append(
                {
                    "n_snp": len(d),
                    "scale": scale,
                    "p12": prior12,
                    "H3": float(h[3]),
                    "H4": float(h[4]),
                    "opp_mass": opp_mass,
                }
            )
    return out


def check_kmo_csf(data_dir: Path | None, kmo_dir: Path | None) -> bool:
    print("\n=== CHECK: kmo-csf (KMO CSF vs plasma dissociation & colocalization) ===")
    base = kmo_dir or (data_dir / "coincident54" if data_dir else None)
    if base is None or not (base / "region").exists() or not (base / "kmo").exists():
        print(
            "  SKIPPED: pass --kmo-dir <dir> containing kmo/*.tsv, region/*.tsv.gz, "
            "catalog.tsv, gtex_rs12079041.json, and projection.csv (all public GWAS/GTEx)."
        )
        return False

    cat = pd.read_table(base / "catalog.tsv")
    n_lookup = {f"{r.study}_{r.trait}": float(r.N) for r in cat.itertuples()}

    # 1. Single-variant cross-compartment summary (aligned to A for rs12079041, T for rs61825638)
    print("  Sentinel allele effects across CSF vs plasma (Wang 2024, Reus 2025, CLSA 2023):")
    for tag, rsid, ref_a in [
        ("CSF_KYN", "rs12079041", "A"),
        ("CSF_QA", "rs12079041", "A"),
        ("CSF_KYNA", "rs12079041", "A"),
        ("AmDem_KYN", "rs12079041", "A"),
        ("CLSA_KYN", "rs12079041", "A"),
        ("CLSA_QA", "rs12079041", "A"),
        ("CLSA_KYNA", "rs61825638", "T"),
    ]:
        fp = base / "kmo" / f"{tag}.tsv"
        if not fp.exists():
            continue
        df = pd.read_table(fp)
        row = df[df["rsid"] == rsid]
        if row.empty:
            continue
        r = row.iloc[0]
        sgn = 1.0 if r["effect_allele"] == ref_a else -1.0
        b = sgn * float(r["beta"])
        se = float(r["standard_error"])
        p = float(r["p_value"])
        n_val = int(r["n"]) if "n" in r.index and pd.notna(r["n"]) else int(n_lookup.get(tag, 0))
        print(f"    {tag:10s} {rsid}-{ref_a}: beta={b:+.3f} (SE={se:.3f}, p={p:.3g}, n={n_val})")

    # 2. One-signal Bayesian colocalization from raw regional sumstats
    print("  One-signal Bayesian coloc (500 kb around rs12079041, MAF>=0.03):")
    for tag_x, tag_y, label in [
        ("CSF_QA", "AmDem_KYN", "CSF quinolinate vs Reus CSF kynurenine"),
        ("CSF_QA", "CLSA_QA", "CSF quinolinate vs CLSA plasma quinolinate"),
    ]:
        fx = base / "region" / f"{tag_x}.tsv.gz"
        fy = base / "region" / f"{tag_y}.tsv.gz"
        if not fx.exists() or not fy.exists():
            continue
        dx = _load_region(fx, n_lookup.get(tag_x))
        dy = _load_region(fy, n_lookup.get(tag_y))
        rows = _coloc_pair(dx, dy)
        print(f"    {label} (overlap={rows[0]['n_snp']}):")
        for rr in rows:
            print(
                f"      scale={rr['scale']:.2f}, p12={rr['p12']:.0e}: "
                f"H3={rr['H3']:.3f}, H4={rr['H4']:.3f}, opposing_mass={rr['opp_mass']:.4f}"
            )

    # 3. GTEx v10 eQTL lookup
    for rsid in ("rs12079041", "rs61825638"):
        gp = base / f"gtex_{rsid}.json"
        if gp.exists():
            items = [x for x in json.loads(gp.read_text()).get("data", []) if x.get("geneSymbol") == "KMO"]
            items.sort(key=lambda x: x["pValue"])
            if items:
                top = ", ".join(f"{x['tissueSiteDetailId']} (NES={x['nes']:+.2f}, p={x['pValue']:.2g})" for x in items[:3])
                print(f"  GTEx v10 KMO eQTL {rsid}: {top}")

    # 4. DecodeME direct lookup
    pp = base / "projection.csv"
    if pp.exists():
        pr = pd.read_csv(pp)
        dm = pr[(pr["trait"] == "DecodeME1") & (pr["rsid"].isin(["rs12079041", "rs61825638"]))]
        for r in dm.itertuples():
            print(
                f"  DecodeME1 {r.rsid}-{r.allele}: OR={r.est:.4f} [{r.lo:.4f}, {r.hi:.4f}], p={r.p:.3g} (n={int(r.n):,})"
            )
    return True


def main():
    parser = argparse.ArgumentParser(description="Tier A immune complexes and genetics checks.")
    parser.add_argument("--check", choices=["cic", "hla", "wes", "sleep-sd", "kmo-csf", "all"], default="all")
    parser.add_argument("--data-dir", type=Path, default=None)
    parser.add_argument("--cic-dir", type=Path, default=None)
    parser.add_argument("--aou-hla-zip", type=Path, default=None)
    parser.add_argument("--finngen-manifest", type=Path, default=None)
    parser.add_argument("--finngen-pvfs", type=Path, default=None)
    parser.add_argument("--wes-dir", type=Path, default=None)
    parser.add_argument("--sleep-sd-dir", type=Path, default=None)
    parser.add_argument("--central-cache", type=Path, default=None)
    parser.add_argument("--ld-ref-dir", type=Path, default=None)
    parser.add_argument("--kmo-dir", type=Path, default=None)
    parser.add_argument(
        "--download",
        action="store_true",
        help="Note: large public genetics/proteomics archives are documented in README.md and must be fetched directly.",
    )
    args = parser.parse_args()

    if args.download:
        print(
            "Note: PXD065439, All of Us HLA PheWAS, Genebass UKB WES parquets, FinnGen R13, "
            "and GWAS summary statistics are multi-100-MB public archives; see README.md for "
            "direct download URLs and pass their paths via --cic-dir / --aou-hla-zip / --wes-dir / etc."
        )

    checks = ["cic", "hla", "wes", "sleep-sd", "kmo-csf"] if args.check == "all" else [args.check]
    ran = []
    for c in checks:
        if c == "cic":
            ok = check_cic(args.data_dir, args.cic_dir)
        elif c == "hla":
            ok = check_hla(args.data_dir, args.aou_hla_zip, args.finngen_manifest, args.finngen_pvfs)
        elif c == "wes":
            ok = check_wes(args.data_dir, args.wes_dir)
        elif c == "sleep-sd":
            ok = check_sleep_sd(args.data_dir, args.sleep_sd_dir, args.central_cache, args.ld_ref_dir)
        elif c == "kmo-csf":
            ok = check_kmo_csf(args.data_dir, args.kmo_dir)
        else:
            ok = False
        ran.append((c, ok))

    print("\n=== SUMMARY ===")
    for name, ok in ran:
        print(f"  {name:10s}: {'OK' if ok else 'SKIPPED'}")
    if not any(ok for _, ok in ran):
        raise SystemExit(2)


if __name__ == "__main__":
    main()
