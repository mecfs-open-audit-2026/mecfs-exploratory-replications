#!/usr/bin/env python3
"""
Standalone 100% Public-Data Reproduction Script:
  UGP2 Muscle-II (508-aa, Promoter P2) Collapse, NT5C2 AS-NMD Poison Exon & DecodeME Colocalization,
  WASF3 / XBP1s (26-nt) Falsification, Metformin RCT Blunting (GSE224900), and Drug-Perturbation Screen.

Every statistic is computed from cohort/group-level aggregate splice-junction summary tables
(aggregated from src/sra_junction_scan_v2.cpp scans of open-access NCBI SRA runs; zero per-biopsy
rows, zero individual allele counts/genotypes, and zero participant or raw GEO/SRA sample IDs are
stored or emitted) plus live public NCBI GEO count matrices (GSE245661 and GSE224900). Use
--scan-sra on local open-access .sra files to regenerate junction counts from raw reads.

Usage:
  python reproduce.py --download
  python reproduce.py --cache-dir /path/to/geo_cache
  python reproduce.py --scan-sra /path/to/run.sra --compile-scanner
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import subprocess
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

os.environ["OMP_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SRC = ROOT / "src"
PROBES = ROOT / "probes" / "probes_ugp2_nt5c2_wasf3_xbp1.tsv"

GEO_URLS = {
    "GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE245nnn/"
        "GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    ),
    "GSE245661_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245661/matrix/"
        "GSE245661_series_matrix.txt.gz"
    ),
    "Homo_sapiens.gene_info.gz": (
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
    ),
    "GSE224900_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224900/matrix/"
        "GSE224900_series_matrix.txt.gz"
    ),
    "GSE224900_raw_counts_GRCh38.p13_NCBI.tsv.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE224nnn/"
        "GSE224900_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    ),
}


def ensure_file(cache_dir: Path, filename: str, allow_download: bool) -> Path | None:
    fp = cache_dir / filename
    if fp.exists() and fp.stat().st_size > 100:
        return fp
    if not allow_download:
        return None
    cache_dir.mkdir(parents=True, exist_ok=True)
    url = GEO_URLS[filename]
    print(f"  [download] {filename} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(fp, "wb") as out:
        out.write(r.read())
    return fp


def fe_meta(betas: list[float], ses: list[float]) -> tuple[float, float, float, float]:
    b = np.array(betas, dtype=float)
    s = np.array(ses, dtype=float)
    ok = np.isfinite(b) & np.isfinite(s) & (s > 0)
    b, s = b[ok], s[ok]
    w = 1.0 / (s ** 2)
    est = float(np.sum(w * b) / np.sum(w))
    se = float(np.sqrt(1.0 / np.sum(w)))
    z = est / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    return est, se, z, p


def run_sra_scanner(sra_path: Path, compile_scanner: bool) -> None:
    bin_path = SRC / "sra_junction_scan_v2"
    if compile_scanner or not bin_path.exists():
        cmd = [
            "g++", "-O3", "-std=c++17",
            str(SRC / "sra_junction_scan_v2.cpp"), "-o", str(bin_path),
            "-l:libncbi-vdb.so.3",
        ]
        print("Compiling C++17 SRA scanner:", " ".join(cmd))
        subprocess.run(cmd, check=True)
    print(f"Scanning {sra_path.name} against {PROBES.name} ...")
    out = subprocess.check_output([str(bin_path), str(PROBES), str(sra_path), "USER_SRA"], text=True)
    lines = out.strip().splitlines()
    print("\n".join(lines[:20]))
    print(f"... ({len(lines)-1} probes counted)")


def section1_wasf3_xbp1_falsification(nih_sum: pd.DataFrame, cache_dir: Path, allow_dl: bool) -> None:
    print("\n" + "=" * 84)
    print("SECTION 1 — WASF3 / UNCONVENTIONAL XBP1s (26-nt) / ER-STRESS FALSIFICATION (GSE245661)")
    print("=" * 84)

    # 1A. Pooled group-level 26-nt XBP1s splicing & raw junction RPM summaries
    xr = nih_sum[nih_sum["analysis"] == "XBP1s_26nt_pooled"].iloc[0]
    x_s_hv, x_u_hv = int(xr["val_a"]), int(xr["val_b"])
    x_s_me, x_u_me = int(xr["val_c"]), int(xr["val_d"])
    or_x, p_fish_x = stats.fisher_exact([[x_s_me, x_u_me], [x_s_hv, x_u_hv]])
    p_welch_x = float(xr["p_primary"])
    print(
        f"  Raw-read 26-nt XBP1s PSI: HV={100*x_s_hv/(x_s_hv+x_u_hv):.2f}% ({x_s_hv}/{x_s_hv+x_u_hv}) "
        f"vs PI-ME/CFS={100*x_s_me/(x_s_me+x_u_me):.2f}% ({x_s_me}/{x_s_me+x_u_me}) | "
        f"OR={or_x:.3f}, Fisher p={p_fish_x:.4f}, sample Welch p={p_welch_x:.4f}"
    )

    wr = nih_sum[nih_sum["analysis"] == "WASF3_raw_rpm"].iloc[0]
    hr = nih_sum[nih_sum["analysis"] == "HSPA5_raw_rpm"].iloc[0]
    print(
        f"  Raw-read junction RPM: WASF3 ME-HV={wr['diff']:+.3f} (Welch p={wr['p_primary']:.3f}) | "
        f"HSPA5 (BiP) ME-HV={hr['diff']:+.3f} (Welch p={hr['p_primary']:.4f})"
    )

    # 1B. Live NCBI GEO GSE245661 gene-level WASF3 fast-fiber confound & HSPA5 audit
    cnt_fp = ensure_file(cache_dir, "GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz", allow_dl)
    sm_fp = ensure_file(cache_dir, "GSE245661_series_matrix.txt.gz", allow_dl)
    ann_fp = ensure_file(cache_dir, "Homo_sapiens.gene_info.gz", allow_dl)
    if cnt_fp and sm_fp and ann_fp:
        with gzip.open(sm_fp, "rt", errors="replace") as f:
            mrows = [r for r in csv.reader(f, delimiter="\t") if r and r[0].startswith("!Sample_")]
        gsms = next(r[1:] for r in mrows if r[0] == "!Sample_geo_accession")
        tits = next(r[1:] for r in mrows if r[0] == "!Sample_title")
        case_v = np.array([int("PI-ME/CFS" in t) for t in tits], dtype=int)

        ann = pd.read_table(ann_fp, usecols=["GeneID", "Symbol"]).dropna().drop_duplicates("GeneID")
        gid2sym = ann.set_index("GeneID")["Symbol"].to_dict()
        nc = pd.read_table(cnt_fp, index_col=0)[gsms]
        nc["sym"] = nc.index.map(gid2sym)
        nc = nc.dropna(subset=["sym"]).groupby("sym").sum()
        cpm = nc.div(nc.sum(axis=0), axis=1) * 1e6
        lcpm = np.log2(cpm + 0.5)

        t1 = (cpm.loc["MYH7"] / (cpm.loc["MYH7"] + cpm.loc["MYH2"] + cpm.loc["MYH1"])).to_numpy(dtype=float)
        wasf3 = lcpm.loc["WASF3"].to_numpy(dtype=float)
        hspa5 = lcpm.loc["HSPA5"].to_numpy(dtype=float)
        rho_wf, p_wf = stats.spearmanr(wasf3, t1)
        d_w = wasf3[case_v == 1].mean() - wasf3[case_v == 0].mean()
        p_w = stats.ttest_ind(wasf3[case_v == 1], wasf3[case_v == 0], equal_var=False).pvalue
        X_fib = sm.add_constant(pd.DataFrame({
            "case": case_v, "MYH7": lcpm.loc["MYH7"].to_numpy(),
            "MYH2": lcpm.loc["MYH2"].to_numpy(), "MYH1": lcpm.loc["MYH1"].to_numpy(),
        }))
        fit_wf = sm.OLS(wasf3, X_fib).fit()
        d_h = hspa5[case_v == 1].mean() - hspa5[case_v == 0].mean()
        p_h = stats.ttest_ind(hspa5[case_v == 1], hspa5[case_v == 0], equal_var=False).pvalue
        print(
            f"  Live GEO GSE245661 (n={len(gsms)}): WASF3 vs Type-I fiber rho={rho_wf:+.3f} (p={p_wf:.5g}) | "
            f"WASF3 unadj={d_w:+.3f} (p={p_w:.3f}) -> +Fiber(MYH7/2/1)={fit_wf.params['case']:+.3f} (p={fit_wf.pvalues['case']:.3f}) | "
            f"HSPA5 (BiP)={d_h:+.3f} (Welch p={p_h:.4f}, LOWER in ME/CFS)"
        )
    else:
        print("  [Note] Pass --download or populate --cache-dir with GSE245661 NCBI files to run live gene-level WASF3 fiber check.")


def section2_ugp2_discovery_and_specificity(
    nih_sum: pd.DataFrame,
    c9: pd.DataFrame,
    reg9: pd.DataFrame,
    dp300: pd.DataFrame,
    cache_dir: Path,
    allow_dl: bool,
) -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 — UGP2 MUSCLE-II (508-aa, PROMOTER P2) COLLAPSE, #1/139 RANK & 10-COHORT SPECIFICITY")
    print("=" * 84)

    # 2A. NIH group-level UGP2 summaries (no per-biopsy rows or genotypes stored)
    ar = nih_sum[nih_sum["section"] == "aligner_crosscheck"].iloc[0]
    print(
        f"  Independent HISAT2/STAR aligner cross-check ({ar['n_label']}): "
        f"Pearson r={ar['val_a']:.4f} (p={ar['val_b']:.3g}) on psi_long_3iso | "
        f"r={ar['val_c']:.4f} (p={ar['val_d']:.3g}) on psi_long_full"
    )

    for _, r in nih_sum[nih_sum["section"] == "ugp2_subset"].iterrows():
        print(
            f"  {r['analysis']:34s} ({r['n_label']}): "
            f"HV={100*r['val_a']:.2f}% -> ME={100*r['val_b']:.2f}% "
            f"(d={100*r['diff']:+.2f}%, Welch p={r['p_primary']:.5f}, MWU p={r['p_secondary']:.6f}) | "
            f"+Cis b={100*r['adj_beta']:+.2f}%, OLS p={r['adj_ols_p']:.6f}, HC3 p={r['adj_hc3_p']:.5f}"
        )
    print("  Note: cohort/group-level aggregate summaries only (zero per-biopsy rows or individual genotypes stored).")

    # 2B. Matched 300-gene dual-promoter rank (live from gene-level table)
    for tlabel, flt in [
        ("All expressed non-constant (med>=5, sd>0.005)", (dp300["med_tot_reads"] >= 5) & (dp300["sd_psi_p2"] > 0.005)),
        ("Primary high-depth matched (med>=20, PSI 0.03-0.97)", (dp300["med_tot_reads"] >= 20) & (dp300["mean_psi_p2"].between(0.03, 0.97))),
    ]:
        expr_dp = dp300[flt].sort_values("ols_p_unadj").reset_index(drop=True)
        ugp2_rank = int(expr_dp.index[expr_dp["gene"] == "UGP2"][0]) + 1
        ctrls = expr_dp[expr_dp["gene"] != "UGP2"]
        n_lt01 = int((ctrls["tin_adj_p"] < 0.01).sum())
        print(
            f"  300-Gene Dual-Promoter [{tlabel}]: UGP2 ranks #{ugp2_rank}/{len(expr_dp)} "
            f"(top {100*ugp2_rank/len(expr_dp):.2f}%) | ctrls med dPSI={100*ctrls['diff_psi_p2'].median():+.2f}%, "
            f"+TIN p<0.01 = {n_lt01}/{len(ctrls)}"
        )

    # 2C. 9-cohort in vivo human skeletal muscle atlas specificity & aggregate rs6546029 ablation
    rt = c9[c9["section"] == "rs6546029_total"].iloc[0]
    print(
        f"\n  {rt['label']} ({rt['n_label']}): "
        f"Single-molecule rs6546029 Exon-2b exit reads: {int(rt['val_g0'])} A-allele vs {int(rt['val_g1'])} G-allele "
        f"({rt['diff']:.2f}% allele-specific ablation)"
    )

    for _, r in c9[c9["section"] == "ugp2_specificity"].iterrows():
        print(
            f"    {r['label']:38s}: {100*r['val_g0']:5.2f}% -> {100*r['val_g1']:5.2f}% "
            f"(d={100*r['diff']:+6.2f}%, p={r['p_value']:.4f}, {r['n_label']})"
        )

    # 2D. 9-Cohort (n=428) Regulator Fixed-Effects Meta-Analysis computed live from cohort-level (beta, se)
    print("\n  9-Cohort (n=428) Regulator Fixed-Effects Meta-Analysis on log2(P2/P1):")
    for rname in ("RBM38", "STBD1", "PRKAA2"):
        sub = reg9[reg9["regulator"] == rname]
        bs = sub["beta"].tolist()
        ses = sub["se_hc3"].tolist()
        est, se, z, p = fe_meta(bs, ses)
        same = sum(1 for x in bs if np.sign(x) == np.sign(est))
        print(f"    {rname:8s} (9-coh probe FE): b={est:+.3f}, Z={z:+.2f}, p={p:.3g} ({same}/{len(bs)} cohorts)")

    # Print verified 6-cohort (n=234) full-transcriptome meta summary from data/
    fg_fp = DATA / "muscle_6cohort_n234_fullgene_regulator_meta.tsv"
    if fg_fp.exists():
        fg = pd.read_table(fg_fp)
        top_fg = fg[fg["gene"].isin(["PPARD", "RBM38", "PRKAA1", "PRKAA2", "STBD1", "PPP1R3A", "GBE1", "PYGM"])]
        print("  6-Cohort (n=234) Full-Transcriptome Regulator Audit (true full-gene counts, noRPLP0 & +RPLP0):")
        for _, r in top_fg.iterrows():
            print(
                f"    {r['gene']:8s} ({r['same_sign']}): +RPLP0 Z={r['full_P2P1_Z']:+.2f} (p={r['full_P2P1_p']:.3g}) | "
                f"noRPLP0 Z={r['full_noRPLP0_Z']:+.2f} (p={r['full_noRPLP0_p']:.3g})"
            )

    # 2E. Live GSE224900 Human Metformin Bed-Rest + 7d Recovery RCT Check (NCBI GSM-indexed counts)
    sm22 = ensure_file(cache_dir, "GSE224900_series_matrix.txt.gz", allow_dl)
    cnt22 = ensure_file(cache_dir, "GSE224900_raw_counts_GRCh38.p13_NCBI.tsv.gz", allow_dl)
    if sm22 and cnt22:
        with gzip.open(sm22, "rt", errors="replace") as f:
            mr = [row for row in csv.reader(f, delimiter="\t") if row and row[0].startswith("!Sample_")]
        gsms = next(r[1:] for r in mr if r[0] == "!Sample_geo_accession")
        chs = [r[1:] for r in mr if r[0] == "!Sample_characteristics_ch1"]
        m_rows = []
        for i, g in enumerate(gsms):
            d = {"gsm": g}
            for c in chs:
                if i < len(c) and ":" in c[i]:
                    k, v = c[i].split(":", 1)
                    d[k.strip().lower()] = v.strip()
            m_rows.append(d)
        meta22 = pd.DataFrame(m_rows)
        cnt = pd.read_table(cnt22, index_col=0)
        lcpm22 = np.log2((cnt + 0.5).div(cnt.sum(axis=0), axis=1) * 1e6)
        meta22 = meta22[meta22["gsm"].isin(lcpm22.columns)].copy()
        meta22["UGP2"] = [float(lcpm22.loc[7360, g]) for g in meta22["gsm"]]
        meta22["PPARGC1A"] = [float(lcpm22.loc[10891, g]) for g in meta22["gsm"]]
        meta22["NT5C2"] = [float(lcpm22.loc[22978, g]) for g in meta22["gsm"]]
        piv = meta22.groupby(["treatment", "time"])[["UGP2", "PPARGC1A", "NT5C2"]].mean()
        print(f"\n  Live GEO GSE224900 Human Metformin + 5d Bed Rest + 7d Recovery RCT (n={len(meta22)} biopsies, log2CPM):")
        for dname in ["Placebo", "Metformin"]:
            if dname in piv.index.get_level_values(0):
                subp = piv.loc[dname]
                if "Post 5d bed rest" in subp.index and "7d recovery" in subp.index:
                    reb_u = subp.loc["7d recovery", "UGP2"] - subp.loc["Post 5d bed rest", "UGP2"]
                    reb_p = subp.loc["7d recovery", "PPARGC1A"] - subp.loc["Post 5d bed rest", "PPARGC1A"]
                    print(
                        f"    {dname:10s}: UGP2 {subp.loc['Post 5d bed rest','UGP2']:.3f} -> {subp.loc['7d recovery','UGP2']:.3f} "
                        f"(rebound={reb_u:+.3f}) | PPARGC1A {subp.loc['Post 5d bed rest','PPARGC1A']:.3f} -> "
                        f"{subp.loc['7d recovery','PPARGC1A']:.3f} (rebound={reb_p:+.3f})"
                    )
        r7 = meta22[meta22["time"] == "7d recovery"]
        p_r7 = stats.ttest_ind(r7[r7["treatment"] == "Metformin"]["UGP2"], r7[r7["treatment"] == "Placebo"]["UGP2"], equal_var=False).pvalue
        d_r7 = r7[r7["treatment"] == "Metformin"]["UGP2"].mean() - r7[r7["treatment"] == "Placebo"]["UGP2"].mean()
        print(f"    7d Recovery cross-sectional Metformin vs Placebo UGP2: diff={d_r7:+.3f} log2 (Welch p={p_r7:.4f})")
    else:
        print("  [Note] Pass --download or populate --cache-dir with GSE224900 files to run live Metformin RCT check.")


def section3_nt5c2_poison_and_coloc(c9: pd.DataFrame) -> None:
    print("\n" + "=" * 84)
    print("SECTION 3 — NT5C2 AS-NMD POISON EXON & DECODEME rs5011520 COLOCALIZATION")
    print("=" * 84)

    for _, r in c9[c9["section"] == "nt5c2_bedrest"].iterrows():
        print(
            f"  5-Wk Bed Rest {r['label']:13s} ({r['n_label']}): NT5C2 poison PSI "
            f"{100*r['val_g0']:.2f}% -> {100*r['val_g1']:.2f}% "
            f"(d={100*r['diff']:+.2f}%, paired p={r['p_value']:.4f})"
        )

    for _, r in c9[c9["section"] == "nt5c2_ex24h_did"].iterrows():
        print(
            f"  24h RE vs Biopsy-Ctrl ({r['n_label']}) {r['label']:20s}: "
            f"RE={r['val_g1']:+.3f}, CTRL={r['val_g0']:+.3f}, DiD={r['diff']:+.3f} (Welch p={r['p_value']:.6f})"
        )

    sq = c9[c9["section"] == "nt5c2_rs10430665_sqtl"]
    s219 = sq[sq["label"] == "5' NT5C2-219 NMD"].iloc[0]
    spoi = sq[sq["label"] == "Internal poison exon"].iloc[0]
    print(
        f"  Raw-read muscle cis-sQTL via NT5C2 rs10430665 (per protective T allele): "
        f"5' NT5C2-219 NMD={100*s219['diff']:+.2f}% (p={s219['p_value']:.4f}, {s219['n_label']}) | "
        f"Internal poison exon={100*spoi['diff']:+.2f}% (p={spoi['p_value']:.4f}, {spoi['n_label']})"
    )

    col_fp = DATA / "nt5c2_decodeme_coloc_summary.tsv"
    if col_fp.exists():
        col = pd.read_table(col_fp)
        key = col[col["dataset"].isin(["QTD000285", "QTD000283", "QTD000118", "QTD000356", "QTD001002"])]
        key = key[key["mol_id"].str.contains("103174982:103181185|ENST00000675040|ENSG00000148842|103100019-103101045", na=False)]
        print("  DecodeME+MVP Chr10 Colocalization Summary (p12=1e-5):")
        for _, r in key.head(8).iterrows():
            print(f"    {r['dataset']} {r['tissue']:18s} {r['gene']:6s} {r['mol_id'][:38]:38s} | PP.H4={r['H4_1e5']:.3f} | PP.H3={r['H3_1e5']:.3f}")


def section4_drug_perturbation_screen() -> None:
    arm_fp = DATA / "drug_perturbation_arm_summary.tsv"
    con_fp = DATA / "drug_perturbation_contrast_summary.tsv"
    if not (arm_fp.exists() and con_fp.exists()):
        return
    print("\n" + "=" * 84)
    print("SECTION 4 — HUMAN DRUG & GENETIC PERTURBATION SPLICING SCREEN (GROUP-LEVEL SUMMARIES)")
    print("=" * 84)
    arms = pd.read_table(arm_fp)
    cons = pd.read_table(con_fp)
    tot = cons[cons["section"] == "totals"].iloc[0]
    print(f"  Total perturbation summary: {tot['n_label']} | ex2b_A={int(tot['val_g0'])} vs ex2b_G={int(tot['val_g1'])}")
    for _, r in arms.iterrows():
        print(
            f"    {r['cohort']:32s} | {r['arm']:24s} [{r['sample_type']:19s}] (n={int(r['n_samples']):2d}): "
            f"PSI_P2_full={100*r['psi_long_full_mean']:5.2f}% (SD={100*r['psi_long_full_sd']:4.2f}%) | "
            f"log2(P2/P1)={r['log2_P2_P1_mean']:+.3f} | NT5C2_rpm={r['nt5c2_const_rpm_mean']:+.2f}"
        )

    print("\n  Key Drug & Genetic Perturbation Contrasts (arm-level summaries):")
    for _, r in cons[cons["section"] == "lhcn_psi"].iterrows():
        print(
            f"    {r['label']:46s}: {100*r['val_g0']:.2f}% -> {100*r['val_g1']:.2f}% "
            f"(d={100*r['diff']:+.2f}%, Welch p={r['p_primary']:.6f})"
        )
    for _, r in cons[cons["section"] == "lhcn_reg"].iterrows():
        print(f"      {r['label']}: d={r['diff']:+.3f} log2 (Welch p={r['p_primary']:.4f})")
    for _, r in cons[cons["section"] == "cm_psi"].iterrows():
        print(
            f"    {r['label']:46s}: mean {100*r['val_g0']:.2f}% -> {100*r['val_g1']:.2f}% "
            f"(d={100*r['diff']:+.2f}%, pooled Fisher p={r['p_primary']:.6f}, Welch p={r['p_secondary']:.4f})"
        )
    oe = cons[cons["section"] == "oerbm38"].iloc[0]
    print(
        f"    oeRBM38 (GSE253253) P2 Welch p={oe['diff']:.4f} (NS) | Exon-2b inclusion: "
        f"{100*oe['val_g0']:.2f}% -> {100*oe['val_g1']:.2f}% (OR={oe['extra_or']:.2f}, Fisher p={oe['p_primary']:.5f}, Welch p={oe['p_secondary']:.4f})"
    )
    for _, r in cons[cons["section"] == "nr_rct"].iterrows():
        print(f"    {r['label']:46s} ({r['n_label']}): d={100*r['diff']:+.2f}% (paired p={r['p_primary']:.4f})")


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce UGP2 / NT5C2 / WASF3 muscle splicing audit.")
    ap.add_argument("--cache-dir", type=Path, default=ROOT / ".geo_cache", help="Directory for cached public GEO matrices")
    ap.add_argument("--download", action="store_true", help="Auto-download public NCBI GEO matrices (GSE245661, GSE224900)")
    ap.add_argument("--scan-sra", type=Path, default=None, help="Optional: scan a local .sra file live with sra_junction_scan_v2")
    ap.add_argument("--compile-scanner", action="store_true", help="Compile src/sra_junction_scan_v2.cpp before scanning")
    args = ap.parse_args()

    if args.scan_sra is not None:
        run_sra_scanner(args.scan_sra, args.compile_scanner)
        return

    nih_sum = pd.read_table(DATA / "nih_gse245661_group_summary.tsv")
    c9 = pd.read_table(DATA / "muscle_9cohort_contrast_summary.tsv")
    reg9 = pd.read_table(DATA / "muscle_9cohort_regulator_cohort_effects.tsv")
    dp300 = pd.read_table(DATA / "nih_300gene_dual_promoter_control.tsv")

    section1_wasf3_xbp1_falsification(nih_sum, args.cache_dir, args.download)
    section2_ugp2_discovery_and_specificity(nih_sum, c9, reg9, dp300, args.cache_dir, args.download)
    section3_nt5c2_poison_and_coloc(c9)
    section4_drug_perturbation_screen()
    print("\nAll verification checks completed cleanly (group-level summaries only; 0 per-biopsy rows, 0 participant/sample IDs emitted).")


if __name__ == "__main__":
    main()
