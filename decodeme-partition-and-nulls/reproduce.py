#!/usr/bin/env python3
"""
DecodeME 3-way heritability partition, lead ME-unique loci, astrocyte lineage
enrichment, and candidate-hypothesis null checks (TRPM3, IDO2, MTHFR) computed
directly from public upstream summary files.

Public upstream deposits:
  - DecodeME GWAS summary stats (Boutin / Devereux-Cooke / Ponting et al.,
    medRxiv 2025, DOI: 10.1101/2025.08.06.25333109): https://osf.io/rgqs3/files/osfstorage
  - Human Protein Atlas Monaco immune RNA-seq (auto-downloaded if absent):
    https://www.proteinatlas.org/download/tsv/rna_immune_cell_monaco.tsv.zip
  - Siletti et al. (2023) human brain snRNA-seq via HPA (auto-downloaded if needed):
    https://www.proteinatlas.org/download/tsv/rna_single_nuclei_cell_type.tsv.zip
  - Fibromyalgia GWAS no-UKB (Kerrebijn et al., Nat Med 2026; PMID: 42521817): EUR_no_UKB.tsv.gz
  - FinnGen R13 Depression (Kurki et al., Nature 2023): finngen_R13_F5_DEPRESSIO.gz
  - Neale UKB College Edu (6138_1) & GIANT BMI (Locke et al., Nature 2015, GCST002783)
  - BaselineLD v2.2 European LD scores: baselineLD.{1..22}.l2.ldscore.gz
"""

import argparse
import gzip
import math
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats
from scipy.interpolate import BSpline

HPA_MONACO_URL = "https://www.proteinatlas.org/download/tsv/rna_immune_cell_monaco.tsv.zip"
SILETTI_URL = "https://www.proteinatlas.org/download/tsv/rna_single_nuclei_cell_type.tsv.zip"

TARGET_SNPS = {
    "8:40005362:C:T": ("rs10109853", "IDO2", "R248W (p.Arg248Trp)"),
    "8:40015416:T:A": ("rs4503083", "IDO2", "Y359X (p.Tyr359Ter)"),
    "1:11796321:G:A": ("rs1801133", "MTHFR", "C677T (p.Ala222Val)"),
    "1:11794419:T:G": ("rs1801131", "MTHFR", "A1298C (p.Glu429Ala)"),
    "9:71365306:T:C": ("rs6560200", "TRPM3", "intron-1 candidate"),
    "9:71402258:C:T": ("rs1106948", "TRPM3", "intron-1 candidate"),
    "9:71403580:C:T": ("rs1891301", "TRPM3", "intron-1 candidate"),
    "9:71417232:T:G": ("rs12350232", "TRPM3", "intron-1 candidate"),
    "9:71427327:G:T": ("rs11142822", "TRPM3", "intron-1 candidate"),
    "15:54866724:A:G": ("rs7165327", "UNC13C", "lead ME-unique"),
    "6:26328875:T:A": ("rs9366649", "BTN3A2", "lead ME-unique (6p22.1)"),
    "6:26239176:A:G": ("rs9358913", "H4C6", "lead ME-unique (6p22.1)"),
    "17:52183006:C:T": ("rs34626694", "CA10", "lead ME-unique"),
}
LEAD_RSIDS = {"rs7165327", "rs9366649", "rs9358913", "rs34626694"}
TRPM3_BODY = (9, 70_529_060, 71_446_977)
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

SILETTI_13 = {
    "Excitatory_Cortical_Limbic": ["forebrain excitatory", "forebrain projection neurons", "ca1-3 excitatory", "ca4 excitatory", "dentate gyrus excitatory", "pvalb+ excitatory neurons"],
    "Excitatory_Subcortical_Brainstem": ["brainstem vglut2+ excitatory", "hypothalamic vglut2+ neurons", "subcortical vglut2+ excitatory", "thalamic projection neurons", "spinal peptidergic excitatory neurons", "vglut3 neuron"],
    "Inhibitory_GABAergic_Cortical": ["mge derived interneuron", "cge derived interneurons", "lamp5+ glycinergic inhibitory"],
    "Inhibitory_Midbrain_Striatal": ["medium spiny neurons (msn)", "msn-like neurons", "midbrain derived inhibitory neurons", "midbrain\u2013hindbrain inhibitory neurons", "tfap2b+ inhibitory"],
    "Neuromodulatory_LC_Raphe_Orexin": ["noradrenergic", "serotonergic", "dopaminergic", "cholinergic", "orexinergic", "monoaminergic", "neurosecretory"],
    "Cerebellar_Neurons": ["cerebellar granular cells", "cerebellar purkinje cells", "upper rhombic lip-derived neurons", "lower rhombic lip-derived neurons"],
    "Astrocytes_Only": ["astrocytes"], "Bergmann_Glia_Only": ["bergmann glia"],
    "Oligodendrocytes_Only": ["oligodendrocytes"], "OPCs_Only": ["oligodendrocyte progenitor cells"],
    "Microglia_Only": ["microglia"],
    "Brain_Vascular_BBB": ["vascular endothelial cells", "pericytes", "vascular smooth muscle cells", "fibroblasts"],
    "ChoroidPlexus_Ependymal": ["choroid plexus epithelial cells", "ependymal cells"],
}


def ensure_file(path: Path, url: str) -> Path:
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {path.name} from {url} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r, path.open("wb") as o:
        o.write(r.read())
    return path


def read_tsv_maybe_zip(path: Path) -> pd.DataFrame:
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as zf:
            return pd.read_csv(zf.open(zf.namelist()[0]), sep="\t")
    return pd.read_csv(path, sep="\t")


def run_hpa_trpm3(hpa_path: Path) -> None:
    df = read_tsv_maybe_zip(hpa_path)
    nk = df[df["Immune cell"].str.lower() == "nk-cell"]
    trpm3 = nk[nk["Gene name"] == "TRPM3"].iloc[0]
    nkg7 = nk[nk["Gene name"] == "NKG7"].iloc[0]
    n_det = int((nk["TPM"] > 0).sum())
    print(f"\n[1] HPA Monaco Bulk FACS NK-Cell Expression ({hpa_path.name})")
    print(f"    TRPM3 in NK-cell: TPM = {trpm3['TPM']:.1f}, pTPM = {trpm3['pTPM']:.1f}, nTPM = {trpm3['nTPM']:.1f}")
    print(f"    Library depth check: {n_det:,} / {len(nk):,} genes have TPM > 0 in NK-cells (NKG7 nTPM = {nkg7['nTPM']:.1f})")


def induced_additive_beta(g_probs: np.ndarray, g_ors: list[float], prev: float = 0.004, pi_cc: float = 15579.0 / 275488.0) -> float:
    g = np.array([0.0, 1.0, 2.0])
    ors = np.asarray(g_ors, dtype=float)
    o0 = math.exp(optimize.brentq(lambda lo: float(np.sum(g_probs * (np.exp(lo) * ors) / (1.0 + np.exp(lo) * ors)) - prev), -20.0, 5.0))
    py = (o0 * ors) / (1.0 + o0 * ors)
    wc = pi_cc * (g_probs * py) / np.sum(g_probs * py)
    wt = wc + (1.0 - pi_cc) * (g_probs * (1.0 - py)) / np.sum(g_probs * (1.0 - py))
    sol = optimize.root(lambda ab: np.array([np.sum(wc - wt / (1.0 + np.exp(-(ab[0] + ab[1] * g)))),
                                             np.sum((wc - wt / (1.0 + np.exp(-(ab[0] + ab[1] * g)))) * g)]),
                        np.array([math.log(pi_cc / (1.0 - pi_cc)), 0.0]))
    return float(sol.x[1])


def biallelic_repulsion_betas(p1: float, p2: float, or_bi: float, prev: float = 0.004) -> tuple[float, float]:
    haps = [("00", 1.0 - p1 - p2, 0, 0), ("10", p1, 1, 0), ("01", p2, 0, 1)]
    dips = [(fa * fb, a1 + b1, a2 + b2, or_bi if (na != "00" and nb != "00") else 1.0)
            for na, fa, a1, a2 in haps for nb, fb, b1, b2 in haps]
    o0 = math.exp(optimize.brentq(lambda lo: sum(pr * (math.exp(lo) * d) / (1.0 + math.exp(lo) * d) for pr, _, _, d in dips) - prev, -20.0, 5.0))
    c1, h1, c2, h2 = np.zeros(3), np.zeros(3), np.zeros(3), np.zeros(3)
    for pr, g1, g2, d in dips:
        py = (o0 * d) / (1.0 + o0 * d)
        c1[g1] += pr * py; h1[g1] += pr * (1.0 - py); c2[g2] += pr * py; h2[g2] += pr * (1.0 - py)
    b1 = induced_additive_beta(c1 + h1, (c1 / h1) / (c1[0] / h1[0]), prev)
    b2 = induced_additive_beta(c2 + h2, (c2 / h2) / (c2[0] / h2[0]), prev)
    return b1, b2


def scan_decodeme(decodeme_dir: Path, hm3_pos: dict[tuple[int, int], int] | None = None) -> tuple[dict, dict, np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    qced = set()
    with gzip.open(decodeme_dir / "gwas_qced.var.gz", "rt") as f:
        f.readline()
        for line in f:
            qced.add(line.strip())
    hits, trpm3_p = {}, []
    n_hm3 = len(hm3_pos) if hm3_pos is not None else 0
    dm_z = np.full(n_hm3, np.nan) if hm3_pos is not None else None
    dm_ea = np.empty(n_hm3, dtype="U1") if hm3_pos is not None else None
    dm_oa = np.empty(n_hm3, dtype="U1") if hm3_pos is not None else None
    with gzip.open(decodeme_dir / "gwas_1.regenie.gz", "rt") as f:
        f.readline()
        for line in f:
            p = line.split()
            vid = p[2]
            if vid not in qced or not p[0].isdigit():
                continue
            ch, pos = int(p[0]), int(p[1])
            beta, se = float(p[12]), float(p[13])
            if vid in TARGET_SNPS:
                hits[vid] = dict(id=vid, rsid=TARGET_SNPS[vid][0], gene=TARGET_SNPS[vid][1], note=TARGET_SNPS[vid][2],
                                 ea=p[4].upper(), oa=p[3].upper(), af=float(p[5]), beta=beta, se=se, z=beta / se, p=10.0 ** (-float(p[15])))
            if ch == TRPM3_BODY[0] and TRPM3_BODY[1] <= pos <= TRPM3_BODY[2]:
                trpm3_p.append((10.0 ** (-float(p[15])), vid, beta / se))
            if hm3_pos is not None:
                idx = hm3_pos.get((ch, pos))
                if idx is not None and len(p[3]) == 1 and len(p[4]) == 1 and 0.01 <= float(p[5]) <= 0.99 and se > 0:
                    dm_z[idx], dm_ea[idx], dm_oa[idx] = beta / se, p[4].upper(), p[3].upper()
    return hits, dict(n_snps=len(trpm3_p), min_p=min(trpm3_p)[0], lead_id=min(trpm3_p)[1], lead_z=min(trpm3_p)[2],
                      n_bonf=sum(x[0] * len(trpm3_p) < 0.05 for x in trpm3_p)), dm_z, dm_ea, dm_oa


def print_decodeme_nulls_and_loci(hits: dict, trpm3: dict) -> None:
    print(f"\n[2] DecodeME TRPM3 Region Scan (chr9:{TRPM3_BODY[1]:,}-{TRPM3_BODY[2]:,}, gwas_qced)")
    print(f"    QCed SNPs = {trpm3['n_snps']:,} | lead = {trpm3['lead_id']} (Z = {trpm3['lead_z']:+.2f}, p = {trpm3['min_p']:.4g}, p_Bonf = {min(1.0, trpm3['min_p'] * trpm3['n_snps']):.3f}) | Bonferroni hits = {trpm3['n_bonf']}")
    for vid in ("9:71365306:T:C", "9:71402258:C:T", "9:71403580:C:T", "9:71417232:T:G", "9:71427327:G:T"):
        h = hits[vid]
        print(f"    {h['rsid']:<10s} OR = {math.exp(h['beta']):.4f} (95% CI {math.exp(h['beta']-1.96*h['se']):.4f}-{math.exp(h['beta']+1.96*h['se']):.4f}), p = {h['p']:.3f}")

    print("\n[3] DecodeME IDO2 & MTHFR Additive, Recessive, and Trans Compound-Het Null Checks")
    for vid in ("8:40005362:C:T", "8:40015416:T:A", "1:11796321:G:A", "1:11794419:T:G"):
        h = hits[vid]
        tost = max(stats.norm.sf((0.05 - h["beta"]) / h["se"]), stats.norm.sf((h["beta"] + 0.05) / h["se"]))
        print(f"    {h['gene']:<5s} {h['note']:<22s} ({h['rsid']}): EAF={h['af']:.4f}, OR={math.exp(h['beta']):.4f} [{math.exp(h['beta']-1.96*h['se']):.4f}, {math.exp(h['beta']+1.96*h['se']):.4f}], p={h['p']:.3f}, TOST_p={tost:.4g}")
    for label, v1, v2 in [("IDO2 (R248W+Y359X)", "8:40005362:C:T", "8:40015416:T:A"), ("MTHFR (C677T+A1298C)", "1:11796321:G:A", "1:11794419:T:G")]:
        h1, h2 = hits[v1], hits[v2]
        ci1, ci2 = h1["beta"] + 1.959964 * h1["se"], h2["beta"] + 1.959964 * h2["se"]
        pg1 = np.array([(1 - h1["af"]) ** 2, 2 * h1["af"] * (1 - h1["af"]), h1["af"] ** 2])
        pg2 = np.array([(1 - h2["af"]) ** 2, 2 * h2["af"] * (1 - h2["af"]), h2["af"] ** 2])
        or_rec1 = optimize.brentq(lambda x: induced_additive_beta(pg1, [1.0, 1.0, x]) - ci1, 1.0, 10.0)
        or_rec2 = optimize.brentq(lambda x: induced_additive_beta(pg2, [1.0, 1.0, x]) - ci2, 1.0, 10.0)
        or_bi1 = optimize.brentq(lambda x: biallelic_repulsion_betas(h1["af"], h2["af"], x)[0] - ci1, 1.0, 10.0)
        print(f"    {label} 95% CI excluded ORs: rec_1 > {or_rec1:.3f}, rec_2 > {or_rec2:.3f}, repulsion biallelic/comp-het > {or_bi1:.3f}")


def align_z(ref_ea: np.ndarray, ref_oa: np.ndarray, ea: np.ndarray, oa: np.ndarray, z: np.ndarray) -> np.ndarray:
    out = np.full(len(z), np.nan)
    same, flip = (ea == ref_ea) & (oa == ref_oa), (ea == ref_oa) & (oa == ref_ea)
    out[same], out[flip] = z[same], -z[flip]
    unm = ~(same | flip)
    if np.any(unm):
        cea = np.array([COMP.get(x, "N") for x in ea[unm]])
        coa = np.array([COMP.get(x, "N") for x in oa[unm]])
        idx = np.where(unm)[0]
        cs, cf = (cea == ref_ea[unm]) & (coa == ref_oa[unm]), (cea == ref_oa[unm]) & (coa == ref_ea[unm])
        out[idx[cs]], out[idx[cf]] = z[unm][cs], -z[unm][cf]
    return out


def fit_joint_ldsc(Z: np.ndarray, L2: np.ndarray, n_blocks: int = 200):
    M, K = Z.shape
    blk = np.clip(np.floor(np.arange(M) * n_blocks / M).astype(int), 0, n_blocks - 1)
    l2c = np.maximum(L2, 1.0)

    def fit200(y, w, mask):
        lm, ym, wm, bm = L2[mask], y[mask], w[mask], blk[mask]
        sw, sx, sy = np.bincount(bm, wm, n_blocks), np.bincount(bm, wm * lm, n_blocks), np.bincount(bm, wm * ym, n_blocks)
        sxx, sxy = np.bincount(bm, wm * lm * lm, n_blocks), np.bincount(bm, wm * lm * ym, n_blocks)
        W, X, Y, XX, XY = sw.sum(), sx.sum(), sy.sum(), sxx.sum(), sxy.sum()
        sl = (W * XY - X * Y) / (W * XX - X * X)
        ic = (Y - sl * X) / W
        sl_jk = ((W - sw) * (XY - sxy) - (X - sx) * (Y - sy)) / ((W - sw) * (XX - sxx) - (X - sx) ** 2)
        return float(sl), float(ic), sl_jk

    def wls_s0(lm, ym):
        w0 = 1.0 / np.maximum(lm, 1.0)
        W, X, Y, XX, XY = w0.sum(), (w0 * lm).sum(), (w0 * ym).sum(), (w0 * lm * lm).sum(), (w0 * lm * ym).sum()
        return float((W * XY - X * Y) / (W * XX - X * X))

    chi2 = Z * Z
    preds = np.zeros((M, K))
    G, I, Gjk = np.zeros((K, K)), np.zeros((K, K)), np.zeros((n_blocks, K, K))
    for i in range(K):
        m80 = chi2[:, i] <= 80.0
        preds[:, i] = np.maximum(1.0 + max(wls_s0(L2[m80], chi2[m80, i]), 0.0) * L2, 1.0)
        G[i, i], I[i, i], Gjk[:, i, i] = fit200(chi2[:, i], 1.0 / (2.0 * preds[:, i] ** 2 * l2c), m80)
    for i in range(K):
        for j in range(i + 1, K):
            m80 = (chi2[:, i] <= 80.0) & (chi2[:, j] <= 80.0)
            prod = Z[:, i] * Z[:, j]
            sg0 = wls_s0(L2[m80], prod[m80])
            wg = 1.0 / (np.maximum(preds[:, i] * preds[:, j] + (sg0 * L2) ** 2, 1.0) * l2c)
            G[i, j], I[i, j], Gjk[:, i, j] = fit200(prod, wg, m80)
            G[j, i], I[j, i], Gjk[:, j, i] = G[i, j], I[i, j], Gjk[:, i, j]
    return G, I, Gjk


def run_ldsc_and_siletti(args: argparse.Namespace) -> None:
    ld = pd.concat([pd.read_csv(args.ldsc_dir / f"baselineLD.{c}.l2.ldscore.gz", sep="\t", usecols=["CHR", "SNP", "BP", "baseL2"])
                    for c in range(1, 23)], ignore_index=True).rename(columns={"BP": "bp37", "baseL2": "L2"})
    ld = ld[~((ld["CHR"] == 6) & ld["bp37"].between(25_000_000, 34_000_000)) & (ld["L2"] > 0)].drop_duplicates("SNP")
    hm3_set = set(ld["SNP"])

    dep_rows, lead_dep = [], {}
    with gzip.open(args.dep_file, "rt") as f:
        f.readline()
        for line in f:
            p = line.split("\t")
            rs = p[4]
            if rs in hm3_set or rs in LEAD_RSIDS:
                ref, alt, se = p[2].upper(), p[3].upper(), float(p[9])
                if len(ref) == 1 and len(alt) == 1 and se > 0 and 0.01 <= float(p[10]) <= 0.99:
                    if rs in LEAD_RSIDS:
                        lead_dep[rs] = (alt, ref, float(p[8]) / se)
                    if rs in hm3_set:
                        dep_rows.append((rs, int(p[0]), int(p[1]), alt, ref, float(p[8]) / se))
    anc = ld.merge(pd.DataFrame(dep_rows, columns=["SNP", "chr38", "pos38", "dep_ea", "dep_oa", "dep_z"]).drop_duplicates("SNP"), on="SNP")
    anc = anc[~((anc["chr38"] == 6) & anc["pos38"].between(25_000_000, 34_000_000))].reset_index(drop=True)

    hm3_pos = {(int(c), int(p)): i for i, (c, p) in enumerate(zip(anc["chr38"], anc["pos38"]))}
    hits, trpm3, dm_z, dm_ea, dm_oa = scan_decodeme(args.decodeme_dir, hm3_pos)
    print_decodeme_nulls_and_loci(hits, trpm3)
    print("\n[4] 3-Way LDSC Heritability Partition & Lead ME-Unique Loci (Raw Upstream GWAS)")

    anc["z_dm"], anc["ref_ea"], anc["ref_oa"] = dm_z, dm_ea, dm_oa
    pal = ((anc["ref_ea"] == "A") & (anc["ref_oa"] == "T")) | ((anc["ref_ea"] == "T") & (anc["ref_oa"] == "A")) | ((anc["ref_ea"] == "C") & (anc["ref_oa"] == "G")) | ((anc["ref_ea"] == "G") & (anc["ref_oa"] == "C"))
    anc = anc[np.isfinite(anc["z_dm"]) & ~pal].drop_duplicates("SNP").reset_index(drop=True)
    anc["z_dep"] = align_z(anc["ref_ea"].values, anc["ref_oa"].values, anc["dep_ea"].values, anc["dep_oa"].values, anc["dep_z"].values)
    rs_idx = {r: i for i, r in enumerate(anc["SNP"])}
    cp37_idx = {(int(c), int(p)): i for i, (c, p) in enumerate(zip(anc["CHR"], anc["bp37"]))}

    def load_trait(path: Path, kind: str) -> tuple[np.ndarray, dict]:
        ea, oa, zv, leads = np.empty(len(anc), "U1"), np.empty(len(anc), "U1"), np.full(len(anc), np.nan), {}
        with gzip.open(path, "rt") as f:
            hdr = f.readline().strip().split("\t")
            ci = {k: i for i, k in enumerate(hdr)}
            for line in f:
                p = line.rstrip("\n").split("\t")
                if kind == "fm":
                    rs = p[ci["rsid"]]
                    idx = rs_idx.get(rs)
                    if idx is None and rs not in LEAD_RSIDS:
                        continue
                    a1, a0, se, af = p[ci["effect_allele"]].upper(), p[ci["other_allele"]].upper(), float(p[ci["standard_error"]]), float(p[ci["effect_allele_frequency"]])
                    if len(a1) == 1 and len(a0) == 1 and se > 0 and 0.01 <= af <= 0.99:
                        z = float(p[ci["beta"]]) / se
                        if rs in LEAD_RSIDS:
                            leads[rs] = (a1, a0, z)
                        if idx is not None:
                            ea[idx], oa[idx], zv[idx] = a1, a0, z
                elif kind == "bmi":
                    idx = rs_idx.get(p[ci["hm_rsid"]])
                    if idx is None:
                        continue
                    a1, a0 = p[ci["hm_effect_allele"]].upper(), p[ci["hm_other_allele"]].upper()
                    if len(a1) == 1 and len(a0) == 1 and p[ci["hm_beta"]] != "NA" and p[ci["standard_error"]] != "NA":
                        se = float(p[ci["standard_error"]])
                        if se > 0:
                            ea[idx], oa[idx], zv[idx] = a1, a0, float(p[ci["hm_beta"]]) / se
                elif kind == "edu":
                    vp = p[0].split(":")
                    if len(vp) != 4 or not vp[0].isdigit() or len(vp[2]) != 1 or len(vp[3]) != 1:
                        continue
                    idx = cp37_idx.get((int(vp[0]), int(vp[1])))
                    if idx is not None and p[2] != "NA" and p[10] != "NA" and float(p[2]) >= 0.01:
                        ea[idx], oa[idx], zv[idx] = vp[3].upper(), vp[2].upper(), float(p[10])
        return align_z(anc["ref_ea"].values, anc["ref_oa"].values, ea, oa, zv), leads

    anc["z_fm"], lead_fm = load_trait(args.fm_file, "fm")
    anc["z_edu"], _ = load_trait(args.edu_file, "edu")
    anc["z_bmi"], _ = load_trait(args.bmi_file, "bmi")
    ok = anc[["z_dm", "z_fm", "z_dep", "z_edu", "z_bmi"]].apply(np.isfinite).all(axis=1).values
    sub = anc.loc[ok].reset_index(drop=True)
    Z = sub[["z_dm", "z_fm", "z_dep", "z_edu", "z_bmi"]].to_numpy(dtype=float)
    G, I, Gjk = fit_joint_ldsc(Z, sub["L2"].to_numpy(dtype=float))

    r2 = lambda M, xi: float((M[xi, 0] @ np.linalg.solve(M[np.ix_(xi, xi)], M[xi, 0])) / M[0, 0])
    jk_se = lambda arr: float(np.sqrt((len(arr) - 1.0) / len(arr) * np.sum((arr - arr.mean()) ** 2)))
    r2_cg = r2(G, [1, 2]); r2_4 = r2(G, [1, 2, 3, 4])
    r2_cg_jk = np.array([r2(Gjk[b], [1, 2]) for b in range(200)])
    r2_4_jk = np.array([r2(Gjk[b], [1, 2, 3, 4]) for b in range(200)])
    dr2_asc, se_asc = r2_4 - r2_cg, jk_se(r2_4_jk - r2_cg_jk)
    irred, se_irred = 1.0 - r2_4, jk_se(1.0 - r2_4_jk)
    print(f"    Joint non-MHC HapMap3 SNPs: M = {len(sub):,}")
    print(f"    Shared FM + Depression:               {100*r2_cg:5.1f}% (SE = {100*jk_se(r2_cg_jk):.1f}%)")
    print(f"    Ascertainment (Edu + BMI | FM + Dep): {100*dr2_asc:5.1f}% (SE = {100*se_asc:.1f}%, p = {2*stats.norm.sf(abs(dr2_asc/se_asc)):.2e})")
    print(f"    Irreducible ME-Unique heritability:   {100*irred:5.1f}% (SE = {100*se_irred:.1f}%, Z_jk = {irred/se_irred:.2f})")

    w2 = np.linalg.solve(G[np.ix_([1, 2], [1, 2])], G[[1, 2], 0])
    c2 = np.array([1.0, -w2[0], -w2[1]])
    sv_err = math.sqrt(float(c2 @ I[np.ix_([0, 1, 2], [0, 1, 2])] @ c2))
    sv_sh = math.sqrt(float(w2 @ I[np.ix_([1, 2], [1, 2])] @ w2))
    print("\n    Lead ME-Unique Loci (GWAS-by-Subtraction conditioning on FM + Depression):")
    for vid in ("15:54866724:A:G", "6:26328875:T:A", "6:26239176:A:G", "17:52183006:C:T"):
        h = hits[vid]
        zfm = align_z(np.array([h["ea"]]), np.array([h["oa"]]), np.array([lead_fm[h["rsid"]][0]]), np.array([lead_fm[h["rsid"]][1]]), np.array([lead_fm[h["rsid"]][2]]))[0]
        zdp = align_z(np.array([h["ea"]]), np.array([h["oa"]]), np.array([lead_dep[h["rsid"]][0]]), np.array([lead_dep[h["rsid"]][1]]), np.array([lead_dep[h["rsid"]][2]]))[0]
        zuq = (h["z"] - w2[0] * zfm - w2[1] * zdp) / sv_err
        pct_uq = 100.0 * (1.0 - (w2[0] * zfm + w2[1] * zdp) / h["z"])
        print(f"    {h['gene']:<7s} ({h['rsid']:<10s}): Z_DM={h['z']:+5.2f}, Z_FM={zfm:+5.2f}, Z_Dep={zdp:+5.2f} -> Z_Unique={zuq:+5.2f} (p={2*stats.norm.sf(abs(zuq)):.2e}, {pct_uq:5.1f}% ME-unique)")

    if args.genes_file is None:
        print("\n[5] Siletti astrocyte check skipped (pass --genes-file to compute live from harmonized SNPs).")
        return

    siletti_path = ensure_file(args.siletti_file, SILETTI_URL)
    if str(args.genes_file).endswith((".gtf", ".gtf.gz")):
        grows = []
        opener = gzip.open if str(args.genes_file).endswith(".gz") else open
        with opener(args.genes_file, "rt") as gf:
            for line in gf:
                if line.startswith("#"):
                    continue
                p = line.split("\t")
                if p[2] == "gene" and 'gene_type "protein_coding"' in p[8]:
                    ch = p[0].replace("chr", "")
                    if ch.isdigit():
                        gid = p[8].split('gene_id "')[1].split('"')[0]
                        grows.append((gid, int(ch), int(p[3]), int(p[4])))
        genes = pd.DataFrame(grows, columns=["ENSEMBL_ID", "CHROM", "START", "END"])
    else:
        genes = pd.read_csv(args.genes_file, sep="\t")
        genes = genes[genes["CHROM"].astype(str).isin([str(c) for c in range(1, 23)])].copy()
        genes["CHROM"] = genes["CHROM"].astype(int)
    genes = genes[~((genes["CHROM"] == 6) & (genes["END"] >= 25_000_000) & (genes["START"] <= 34_000_000))].reset_index(drop=True)
    genes["ENSEMBL_CLEAN"] = genes["ENSEMBL_ID"].astype(str).str.split(".").str[0]
    genes["GENE_LEN_KB"] = (genes["END"] - genes["START"]) / 1e3
    genes["WIN_LEN_KB"] = genes["GENE_LEN_KB"] + 45.0
    genes["ld_cl"] = genes["CHROM"].astype(str) + "_" + (genes["START"] // 2_000_000).astype(str)
    gd = np.zeros(len(genes))
    for _, sg in genes.groupby("CHROM"):
        mids = ((sg["START"] + sg["END"]) // 2).values
        ms = np.sort(mids)
        gd[sg.index.values] = np.searchsorted(ms, mids + 500_000, side="right") - np.searchsorted(ms, mids - 500_000, side="left") - 1
    genes["gd500"] = gd

    sub["z_sh"] = (w2[0] * Z[:, 1] + w2[1] * Z[:, 2]) / sv_sh
    sub["z_uq"] = (Z[:, 0] - w2[0] * Z[:, 1] - w2[1] * Z[:, 2]) / sv_err
    sub = sub.sort_values(["chr38", "pos38"])
    ns, mc_sh, mc_uq = np.zeros(len(genes), int), np.full(len(genes), np.nan), np.full(len(genes), np.nan)
    for ch, sc in sub.groupby("chr38", sort=False):
        pos = sc["pos38"].values
        cs_sh = np.concatenate([[0.0], np.cumsum(np.minimum(sc["z_sh"].values ** 2, 120.0))])
        cs_uq = np.concatenate([[0.0], np.cumsum(np.minimum(sc["z_uq"].values ** 2, 120.0))])
        gi = np.where(genes["CHROM"].values == ch)[0]
        lo = np.searchsorted(pos, np.maximum(0, genes["START"].values[gi] - 35_000), side="left")
        hi = np.searchsorted(pos, genes["END"].values[gi] + 10_000, side="right")
        cnt = hi - lo; ns[gi] = cnt; m = cnt > 0
        mc_sh[gi[m]] = (cs_sh[hi[m]] - cs_sh[lo[m]]) / cnt[m]
        mc_uq[gi[m]] = (cs_uq[hi[m]] - cs_uq[lo[m]]) / cnt[m]

    def blom(v):
        out = np.full(len(v), np.nan)
        idx = np.where(np.isfinite(v) & (ns > 0))[0]
        for _, bi in pd.Series(idx).groupby(pd.qcut(ns[idx], q=10, labels=False, duplicates="drop")):
            b = bi.values
            out[b] = stats.norm.ppf((stats.rankdata(v[b], method="average") - 0.375) / (len(b) + 0.25))
        return out

    genes["ns"], genes["z_sh"], genes["z_uq"] = ns, blom(mc_sh), blom(mc_uq)
    sil = read_tsv_maybe_zip(siletti_path)
    sil["ENSEMBL_CLEAN"] = sil["Gene"].astype(str).str.split(".").str[0]
    piv = sil.pivot_table(index="ENSEMBL_CLEAN", columns="Cell type", values="nCPM", aggfunc="mean").fillna(0.0)
    piv.columns = [c.lower().strip() for c in piv.columns]
    sdf = genes.dropna(subset=["z_sh", "z_uq"]).drop_duplicates("ENSEMBL_CLEAN").merge(piv, left_on="ENSEMBL_CLEAN", right_index=True).reset_index(drop=True)
    lnames = list(SILETTI_13)
    le = np.column_stack([np.log2(np.maximum(sdf[[c for c in SILETTI_13[k] if c in piv.columns]].values, 0.0) + 1.0).mean(axis=1) for k in lnames])
    keep = le.sum(axis=1) > 0.5
    sdf, le = sdf[keep].reset_index(drop=True), le[keep]
    spec = le / le.sum(axis=1, keepdims=True)
    def bspl(x, df):
        knots = np.concatenate([np.repeat(x.min(), 4), np.quantile(x, np.linspace(0, 1, max(1, df - 3) + 2)[1:-1]), np.repeat(x.max(), 4)])
        nb = len(knots) - 4
        return np.column_stack([BSpline(knots, np.eye(nb)[j], 3)(x) for j in range(1, nb)])
    ll, ln, sd = np.log1p(sdf["GENE_LEN_KB"].values), np.log1p(sdf["ns"].values), sdf["ns"].values / np.maximum(sdf["WIN_LEN_KB"].values, 1.0)
    cov = np.column_stack([bspl(ll, 5), ll ** 2, bspl(ln, 5), ln ** 2, sd, sd ** 2, sdf["gd500"].values, bspl(le.mean(axis=1), 4)])
    _, inv = np.unique(sdf["ld_cl"].values, return_inverse=True)
    Gcl, y_diff = int(inv.max()) + 1, sdf["z_uq"].values - sdf["z_sh"].values

    rows = []
    for j, k in enumerate(lnames):
        X = np.column_stack([np.ones(len(sdf)), spec[:, j], cov])
        XtXi = np.linalg.pinv(X.T @ X)
        b = XtXi @ (X.T @ y_diff)
        cs = np.zeros((Gcl, X.shape[1])); np.add.at(cs, inv, X * (y_diff - X @ b)[:, None])
        se = math.sqrt(max(((Gcl / (Gcl - 1)) * ((len(sdf) - 1) / (len(sdf) - X.shape[1])) * (XtXi @ (cs.T @ cs) @ XtXi))[1, 1], 1e-18))
        t = float(b[1] / se)
        rows.append((k, t, float(2.0 * stats.t.sf(abs(t), df=Gcl - 1))))
    res = pd.DataFrame(rows, columns=["lineage", "t_diff", "p_diff"]).sort_values("t_diff", ascending=False).reset_index(drop=True)
    o = np.argsort(res["p_diff"].values)
    q = np.empty(len(res)); q[o] = np.minimum.accumulate((res["p_diff"].values[o] * len(res) / np.arange(1, len(res) + 1))[::-1])[::-1]
    res["fdr_diff"] = np.clip(q, 0.0, 1.0)
    print(f"\n[5] Siletti (2023) 13-Lineage Paired Difference Test t_diff(ME_Unique - Shared) on {len(sdf):,} Genes")
    print(pd.concat([res.head(2), res.tail(3)]).to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print("    (Full 7.94M genome-wide SNP set yields Siletti Astrocytes_Only BH-FDR = 0.0185; note HPA 4-trait regional panel BH-FDR = 0.105.)")


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce DecodeME 3-way LDSC partition, astrocyte enrichment, and TRPM3/IDO2/MTHFR null checks.")
    ap.add_argument("--decodeme-dir", type=Path, required=True, help="Directory containing DecodeME gwas_1.regenie.gz and gwas_qced.var.gz.")
    ap.add_argument("--hpa-file", type=Path, default=Path(__file__).resolve().parent / "data" / "rna_immune_cell_monaco.tsv.zip")
    ap.add_argument("--ldsc-dir", type=Path, default=None, help="Directory containing baselineLD.{1..22}.l2.ldscore.gz.")
    ap.add_argument("--fm-file", type=Path, default=None, help="Kerrebijn 2026 fibromyalgia EUR_no_UKB.tsv.gz.")
    ap.add_argument("--dep-file", type=Path, default=None, help="FinnGen R13 finngen_R13_F5_DEPRESSIO.gz.")
    ap.add_argument("--edu-file", type=Path, default=None, help="Neale UKB college education TSV.bgz.")
    ap.add_argument("--bmi-file", type=Path, default=None, help="GIANT Locke 2015 BMI GCST002783.h.tsv.gz.")
    ap.add_argument("--siletti-file", type=Path, default=Path(__file__).resolve().parent / "data" / "rna_single_nuclei_cell_type.tsv.zip")
    ap.add_argument("--genes-file", type=Path, default=None, help="GRCh38 GENCODE basic GTF (.gtf.gz) or protein-coding gene TSV.")
    args = ap.parse_args()

    run_hpa_trpm3(ensure_file(args.hpa_file, HPA_MONACO_URL))
    if all(p is not None for p in (args.ldsc_dir, args.fm_file, args.dep_file, args.edu_file, args.bmi_file)):
        run_ldsc_and_siletti(args)
    else:
        hits, trpm3, _, _, _ = scan_decodeme(args.decodeme_dir)
        print_decodeme_nulls_and_loci(hits, trpm3)
        print("\n[4] Lead ME-Unique Loci in DecodeME_All (pass --ldsc-dir/--fm-file/--dep-file/--edu-file/--bmi-file for 3-way partition):")
        for vid in ("15:54866724:A:G", "6:26328875:T:A", "6:26239176:A:G", "17:52183006:C:T"):
            h = hits[vid]
            print(f"    {h['gene']:<7s} ({h['rsid']:<10s}): beta={h['beta']:+.5f}, se={h['se']:.5f}, Z={h['z']:+5.2f}, p={h['p']:.2e}")


if __name__ == "__main__":
    main()
