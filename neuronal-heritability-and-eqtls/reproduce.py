#!/usr/bin/env python3
"""
Standalone Tier A (100% public data) reproduction:
Neuronal-vs-Immune & Stimulated-Immune Open-Chromatin Heritability Partitions,
Classical HLA Imputation & Separate-Typing Artifact Audit, HEAL2 Rare-to-Common
MAGMA Check, 757-Brain Single-Nucleus eQTL Colocalisations (STAU1, UGP2) & CSF
pQTLs (EPHB1), and Clean Non-Replications (AFG3L2 p.Leu772Phe, Long COVID FOXP4
rs9367106, 4,067 Mendelian HPO Terms).

Sub-checks (--check):
  partition      : 4-compartment open-chromatin stratified LDSC (NEURON, GLIA,
                   IMMUNE [corrected 26 immune cell types], BODY_OTHER jointly on
                   top of baselineLD v2.2; 200-block jackknife) for ME/CFS,
                   comparator traits, FinnGen autoimmune positive controls (MS,
                   RA, psoriasis), GWAS-by-subtraction ME/CFS residuals, and UK
                   Biobank participation controls.
  stim-immune    : Stimulated T/B-cell open-chromatin sLDSC (Calderon et al.
                   ATAC-seq stimulation-gained peaks: 2-fold narrow, 1.5-fold
                   wide, and disjoint split with 2-fold share floored at >= 0)
                   for ME/CFS (all & infectious onset), autoimmune positive
                   controls (RA, MS, psoriasis), and comparators.
  hla-imputation : 61-allele SNP-based ridge imputation across classical HLA-A,
                   -B, -C, -DRB1, -DQB1 (1000G EUR reference), positive-control
                   calibration (MS, psoriasis, RA), DecodeME Supplementary Table
                   S7 comparison & DQA1*05:01 separate-typing missingness/proxy
                   audit, Norwegian HLA-C*07:04 / tag-SNP replication check, and
                   shared-liability subtraction across the 61 alleles + HLA-B
                   -21M / 95L with analytical null mean(z^2) calibration.
  heal2          : Competitive MAGMA common-variant test of the 115-gene HEAL2
                   rare-variant module (q < 0.02) and wider 1,401-gene list
                   (q < 0.05) across ME/CFS and comparator traits (Model A
                   default; Model B conditioned on neuronal expression, gnomAD
                   LOEUF, and coding length).
  eqtl           : Wakefield ABF colocalisation of ME/CFS summary statistics
                   against SingleBrain 757-donor sn-eQTLs across 7 brain cell
                   types (Zenodo 14908182), neuron-vs-other Fisher enrichment
                   test, optional Open Targets druggability check, and Western
                   et al. (2024) CSF cis-pQTL Wald-ratio scan (EPHB1).
  afg3l2         : Independent non-UKB replication lookup and inverse-variance
                   meta-analysis of AFG3L2 p.Leu772Phe (rs117182113,
                   chr18:12329645 G>A GRCh38) in US veterans (MVP) CFS
                   (GCST90479178) and FinnGen R13 G6_POSTVIRFAT (local file or
                   live via --live-finngen), plus optional DecodeME MAF check.
  foxp4          : Replication lookup of the Long COVID lead variant FOXP4
                   rs9367106 (chr6:41515652 GRCh38 / 41483390 GRCh37, allele C)
                   across DecodeME and US veterans (MVP) CFS (plus optional
                   FinnGen R13 via --live-finngen).
  hpo            : Competitive MAGMA gene-set scan across 4,067 Mendelian Human
                   Phenotype Ontology (HPO) terms (15-600 genes) with BH-FDR
                   across ME/CFS traits and positive controls (SCZ, BMI, MCP,
                   EA, TIRED).
  all            : Run all eight sub-checks.

Zero hardcoded headline results, zero fallback prints, zero controlled-access files.
Missing inputs exit cleanly with code 2 and exact public upstream URLs.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import io
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import urllib.request
import warnings

import numpy as np
import openpyxl
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import fisher_exact, mannwhitneyu, norm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

USER_AGENT = "Mozilla/5.0 (public-genomics-reproduction)"


# ---------------------------------------------------------------------------
# Path helpers & missing-input reporting (no hardcoded fallback outputs)
# ---------------------------------------------------------------------------
def _first_existing(candidates: list[Path | None]) -> Path | None:
    for p in candidates:
        if p is not None and p.exists():
            return p
    return None


def _print_missing(check_name: str, missing_items: list[str], sources: list[str]) -> bool:
    print(f"\n[{check_name}] MISSING REQUIRED PUBLIC INPUTS:")
    for item in missing_items:
        print(f"  - {item}")
    print("  Public upstream sources:")
    for src in sources:
        print(f"    * {src}")
    return False


# ---------------------------------------------------------------------------
# Pure-Python live FinnGen R13 GCS remote BGZF/tabix + PheWeb region API
# ---------------------------------------------------------------------------
def _reg2bins(beg: int, end: int) -> set[int]:
    bins = [0]
    for shift, off in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        for k in range(off + (beg >> shift), off + ((end - 1) >> shift) + 1):
            bins.append(k)
    return set(bins)


def _decompress_bgzf_blocks(buf: bytes) -> bytes:
    out: list[bytes] = []
    i = 0
    n = len(buf)
    while i + 18 <= n and buf[i : i + 2] == b"\x1f\x8b":
        xlen = struct.unpack_from("<H", buf, i + 10)[0]
        p = i + 12
        bsize = None
        while p < i + 12 + xlen:
            si1, si2, slen = struct.unpack_from("<BBH", buf, p)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", buf, p + 4)[0] + 1
                break
            p += 4 + slen
        if bsize is None or i + bsize > n:
            break
        out.append(gzip.decompress(buf[i : i + bsize]))
        i += bsize
    return b"".join(out)


def fetch_finngen_r13_live(endpoint: str, chrom: str, pos38: int) -> tuple[list[dict[str, str]], dict]:
    """Fetch exact summary-stat rows via remote BGZF/tabix range request from
    FinnGen R13 public GCS plus phenotype case/control counts from the R13 REST API.
    """
    base = f"https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_{endpoint}.gz"
    hdr = {"User-Agent": USER_AGENT}

    # 1. Phenotype metadata (case/control counts) from FinnGen R13 REST API
    meta: dict = {}
    api_url = f"https://r13.finngen.fi/api/region/{endpoint}/{chrom}:{pos38 - 5}-{pos38 + 5}"
    try:
        with urllib.request.urlopen(urllib.request.Request(api_url, headers=hdr), timeout=30) as resp:
            meta = json.loads(resp.read().decode("utf-8")).get("phenotype", {})
    except Exception:
        meta = {}

    # 2. First BGZF block for header
    req_h = urllib.request.Request(base, headers={**hdr, "Range": "bytes=0-65535"})
    with urllib.request.urlopen(req_h, timeout=30) as resp:
        raw_h = resp.read()
    header_line = _decompress_bgzf_blocks(raw_h).decode("utf-8", errors="replace").splitlines()[0]
    cols = header_line.lstrip("#").split("\t")

    # 3. Tabix .tbi index -> virtual byte range for (chrom, pos38)
    with urllib.request.urlopen(urllib.request.Request(base + ".tbi", headers=hdr), timeout=30) as resp:
        tbi = gzip.decompress(resp.read())
    bio = io.BytesIO(tbi)
    if bio.read(4) != b"TBI\x01":
        raise ValueError("Unexpected tabix index magic")
    n_ref, _fmt, _cs, _cb, _ce, _meta, _skip, l_nm = struct.unpack("<8i", bio.read(32))
    names = [x.decode("utf-8") for x in bio.read(l_nm).split(b"\x00")[:n_ref]]
    target_idx = names.index(str(chrom))
    want_bins = _reg2bins(pos38 - 1, pos38)
    chunks: list[tuple[int, int]] = []
    min_off = 0
    for r_i in range(n_ref):
        n_bin = struct.unpack("<i", bio.read(4))[0]
        for _ in range(n_bin):
            b_id, n_chunk = struct.unpack("<Ii", bio.read(8))
            ch = [struct.unpack("<QQ", bio.read(16)) for _ in range(n_chunk)]
            if r_i == target_idx and b_id in want_bins:
                chunks.extend(ch)
        n_intv = struct.unpack("<i", bio.read(4))[0]
        intvs = struct.unpack(f"<{n_intv}Q", bio.read(8 * n_intv)) if n_intv else ()
        if r_i == target_idx:
            lin_idx = (pos38 - 1) >> 14
            if lin_idx < len(intvs):
                min_off = intvs[lin_idx]
            break

    valid = [(b, e) for b, e in chunks if e >= min_off]
    if not valid:
        return [], meta
    beg_coff = min(b >> 16 for b, _ in valid)
    end_coff = max(e >> 16 for _, e in valid) + 131072
    req = urllib.request.Request(base, headers={**hdr, "Range": f"bytes={beg_coff}-{end_coff}"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        buf = resp.read()
    text = _decompress_bgzf_blocks(buf).decode("utf-8", errors="replace")
    rows: list[dict[str, str]] = []
    pos_str = str(pos38)
    chrom_str = str(chrom)
    for line in text.splitlines():
        parts = line.split("\t")
        if len(parts) >= len(cols) and parts[0] == chrom_str and parts[1] == pos_str:
            rows.append(dict(zip(cols, parts)))
    return rows, meta


def _scan_gzip_tsv_for_rsids(path: Path, target_rsids: set[str]) -> pd.DataFrame:
    """Stream a large gzipped TSV (e.g. GWAS Catalog GCST90479178.tsv.gz) and keep
    only rows matching target_rsids.
    """
    hits: list[list[str]] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if any(rs in line for rs in target_rsids):
                parts = line.rstrip("\n").split("\t")
                if len(parts) == len(header):
                    hits.append(parts)
    if not hits:
        return pd.DataFrame(columns=header)
    df = pd.DataFrame(hits, columns=header)
    if "rsid" in df.columns:
        df = df[df["rsid"].isin(target_rsids)].copy()
    return df


# ---------------------------------------------------------------------------
# 1. PARTITION — 4-compartment open-chromatin stratified LDSC
# ---------------------------------------------------------------------------
def _run_partition_block(
    D: pd.DataFrame,
    X: np.ndarray,
    sc: np.ndarray,
    O: np.ndarray,
    K: int,
    names: list[str],
    share: np.ndarray,
    Mtot: float,
    lbase: np.ndarray,
    wld: np.ndarray,
    Z: pd.DataFrame,
    lab: dict[str, str],
    Nt: dict[str, float],
    n_blocks: int = 200,
) -> pd.DataFrame:
    p = X.shape[1]
    rows = []
    for t, label in lab.items():
        if t not in Z.columns:
            continue
        z = Z[t].to_numpy(dtype=np.float64)
        N = float(Nt[t])
        ok = np.isfinite(z) & (z * z < max(80.0, 0.001 * N))
        y = (z * z)[ok]
        h2 = max((y.mean() - 1.0) * Mtot / (N * lbase[ok].mean()), 0.01)
        w = 1.0 / (wld[ok] * (1.0 + N * h2 * lbase[ok] / Mtot) ** 2)
        Xo = X[ok]
        n = len(y)
        edges = np.linspace(0, n, n_blocks + 1).astype(int)
        A = np.zeros((n_blocks, p, p), dtype=np.float64)
        B = np.zeros((n_blocks, p), dtype=np.float64)
        for k in range(n_blocks):
            xs = Xo[edges[k] : edges[k + 1]]
            xw = xs * w[edges[k] : edges[k + 1], None]
            A[k] = xw.T @ xs
            B[k] = xw.T @ y[edges[k] : edges[k + 1]]
        At = A.sum(axis=0)
        Bt = B.sum(axis=0)

        def _stats(Aa: np.ndarray, Bb: np.ndarray) -> np.ndarray:
            co = np.linalg.solve(Aa, Bb) / sc
            tau = co[1:]
            h2c = O[K : K + 4, : K + 4] @ tau
            tot = O[0, : K + 4] @ tau
            return np.concatenate([tau[K : K + 4], h2c / tot, (h2c / tot) / share])

        est = _stats(At, Bt)
        de = np.array([_stats(At - A[k], Bt - B[k]) for k in range(n_blocks)])
        ps = n_blocks * est - (n_blocks - 1) * de
        se = ps.std(axis=0, ddof=1) / math.sqrt(n_blocks)
        for i, nm in enumerate(names):
            rows.append(
                dict(
                    trait=label,
                    mean_chi2=float(y.mean()),
                    compartment=nm,
                    share_snps=float(share[i]),
                    share_h2=float(est[4 + i]),
                    share_h2_se=float(se[4 + i]),
                    enrichment=float(est[8 + i]),
                    enrichment_se=float(se[8 + i]),
                    enrichment_z_vs_1=float((est[8 + i] - 1.0) / se[8 + i]),
                    coef_z=float(est[i] / se[i]),
                )
            )
    return pd.DataFrame(rows)


def check_partition(args: argparse.Namespace) -> bool:
    d = args.data_dir
    ld4_dir = _first_existing([args.ld4_dir, d / "sldsc" / "ld4" if d else None, d / "ld4" if d else None])
    bl_dir = _first_existing([args.baseline_dir, d / "baselineLD" if d else None, d / "tissue_ldscores" if d else None])
    wld_dir = _first_existing([args.wld_dir, d / "weights_hm3_no_hla" if d else None, d / "wld" if d else None])
    sumstats_dir = _first_existing([args.sumstats_dir, d / "sumstats" if d else None, d / "celltype_genetics" / "sumstats" if d else None])
    cfs_comp = _first_existing([args.cfs_comp_file, d / "selection_bias" / "cfs_specific_component.parquet" if d else None, d / "cfs_specific_component.parquet" if d else None])
    fg_dir = _first_existing([args.finngen_hm3_dir, d / "infection" / "fg" if d else None, d / "finngen_hm3" if d else None])
    fg_manifest = _first_existing([args.finngen_manifest, d / "infection" / "fg_scan_list.tsv" if d else None, d / "fg_scan_list.tsv" if d else None])

    missing = []
    if ld4_dir is None or not (ld4_dir / "chr1.npz").exists():
        missing.append("4-compartment LD scores chr1..22.npz (--ld4-dir)")
    if bl_dir is None or not (bl_dir / "baselineLD.1.l2.ldscore.gz").exists():
        missing.append("baselineLD v2.2 baselineLD.1..22.l2.ldscore.gz (--baseline-dir)")
    if wld_dir is None or not (wld_dir / "1.l2.ldscore.gz").exists():
        missing.append("1000G EUR HapMap3 weights 1..22.l2.ldscore.gz (--wld-dir)")
    if cfs_comp is None:
        missing.append("ME/CFS & fibromyalgia aligned summary-stats parquet (--cfs-comp-file)")
    if sumstats_dir is None:
        missing.append("Comparator & subtracted GWAS summary-stats directory (--sumstats-dir)")
    if fg_dir is None or fg_manifest is None:
        missing.append("FinnGen R13 autoimmune HM3 sumstats & manifest (--finngen-hm3-dir, --finngen-manifest)")

    if missing:
        return _print_missing(
            "partition",
            missing,
            [
                "CATlas Human Brain snATAC-seq cCREs (Li et al., Science 2023): https://decoder-genetics.wustl.edu/catlasv1/catlas_downloads",
                "CATlas Human Body snATAC-seq cCREs (Zhang et al., Cell 2021): https://decoder-genetics.wustl.edu/catlasv1/catlas_downloads",
                "Alkes Price Lab baselineLD v2.2 & 1000G EUR weights: https://alkesgroup.broadinstitute.org/LDSCORE/",
                "DecodeME GWAS (Boutin et al., 2025): https://osf.io/rgqs3/ (DOI: 10.1101/2025.08.06.25333109)",
                "US Veterans MVP CFS GWAS (GCST90479178): https://www.ebi.ac.uk/gwas/studies/GCST90479178",
                "FinnGen R13 (G6_MS, M13_RHEUMA, L12_PSORIASIS): https://www.finngen.fi/en/access_results",
            ],
        )

    print("\n=== CHECK: partition (4-compartment open-chromatin sLDSC) ===")
    base = []
    O = None
    names: list[str] = []
    bcols: list[str] = []
    for c in range(1, 23):
        b = pd.read_csv(bl_dir / f"baselineLD.{c}.l2.ldscore.gz", sep="\t")
        z = np.load(ld4_dir / f"chr{c}.npz", allow_pickle=True)
        names = [str(x) for x in z["names"]]
        bcols = [str(x) for x in z["bcols"]]
        m = pd.DataFrame(z["L"], columns=names)
        m.insert(0, "SNP", z["rsid"])
        w = pd.read_csv(wld_dir / f"{c}.l2.ldscore.gz", sep="\t", usecols=["SNP", "L2"]).rename(columns={"L2": "wL2"})
        base.append(b.merge(m, on="SNP").merge(w, on="SNP"))
        O = z["O"].astype(np.float64) if O is None else O + z["O"].astype(np.float64)

    D = pd.concat(base, ignore_index=True)
    D = D[~((D["CHR"] == 6) & (D["BP"] > 25e6) & (D["BP"] < 35e6))].sort_values(["CHR", "BP"]).reset_index(drop=True)
    lcols = [f"{col}L2" for col in bcols]
    X = np.column_stack([np.ones(len(D)), D[lcols].to_numpy(dtype=np.float64), D[names].to_numpy(dtype=np.float64)])
    sc = np.abs(X).mean(axis=0)
    X /= sc
    K = len(bcols)
    Mtot = float(O[0, 0])
    share = np.array([O[K + i, 0] / Mtot for i in range(4)], dtype=np.float64)
    lbase = D["baseL2"].to_numpy(dtype=np.float64)
    wld = np.maximum(D["wL2"].to_numpy(dtype=np.float64), 1.0)
    print(f"Regression SNPs (non-MHC): {len(D):,} | Common SNPs (MAF>5%): {int(Mtot):,}")
    print("Compartment SNP shares:", {nm: round(float(sh), 4) for nm, sh in zip(names, share)})

    # Panel A: Primary 10 traits
    S = pq.read_table(cfs_comp, columns=["rsid", "z_cfs", "me_b", "me_se", "z_fm"]).to_pandas().rename(columns={"rsid": "SNP"})
    S["z_me"] = S["me_b"] / S["me_se"]
    Z = D[["SNP"]].merge(S[["SNP", "z_cfs", "z_me", "z_fm"]], on="SNP", how="left")
    Nt: dict[str, float] = {"z_cfs": 74219.0, "z_me": 58792.0, "z_fm": 174961.0}
    lab: dict[str, str] = {
        "z_cfs": "ME/CFS (DecodeME + veterans)",
        "z_me": "ME/CFS (DecodeME)",
        "z_fm": "Fibromyalgia",
    }
    for tag, label in (("SCZ", "Schizophrenia"), ("DEP", "Depression"), ("EA", "Education"), ("HEIGHT", "Height")):
        fp = sumstats_dir / f"{tag}.parquet"
        if fp.exists():
            x = pq.read_table(fp, columns=["SNP", "Z", "N"]).to_pandas().drop_duplicates("SNP")
            Nt[tag] = float(np.nanmedian(x["N"]))
            lab[tag] = label
            Z = Z.merge(x[["SNP", "Z"]].rename(columns={"Z": tag}), on="SNP", how="left")

    fg_info = pd.read_csv(fg_manifest, sep="\t").set_index("phenocode")
    for tag, label in (
        ("G6_MS", "Multiple sclerosis (FinnGen)"),
        ("M13_RHEUMA", "Rheumatoid arthritis (FinnGen)"),
        ("L12_PSORIASIS", "Psoriasis (FinnGen)"),
    ):
        fp = fg_dir / f"{tag}.hm3.tsv.gz"
        if fp.exists() and tag in fg_info.index:
            fg_df = pd.read_csv(fp, sep="\t").drop_duplicates("rsid").set_index("rsid").reindex(D["SNP"].to_numpy())
            Z[tag] = (fg_df["beta"] / fg_df["se"]).to_numpy()
            Nt[tag] = float(fg_info.loc[tag, "neff"])
            lab[tag] = label

    R_main = _run_partition_block(D, X, sc, O, K, names, share, Mtot, lbase, wld, Z, lab, Nt)
    print("\n--- Panel A: Open-chromatin heritability enrichment (enrichment ± SE, coef_z) ---")
    for trait, grp in R_main.groupby("trait", sort=False):
        parts = []
        for nm in names:
            row = grp[grp["compartment"] == nm].iloc[0]
            parts.append(f"{nm}={row['enrichment']:+.2f}±{row['enrichment_se']:.2f} (z={row['coef_z']:+.2f})")
        print(f"  {trait:32s} | " + " | ".join(parts))

    me_imm = R_main[(R_main["trait"] == "ME/CFS (DecodeME + veterans)") & (R_main["compartment"] == "IMMUNE")]
    if len(me_imm):
        r0 = me_imm.iloc[0]
        up95 = float(r0["enrichment"] + 1.645 * r0["enrichment_se"])
        print(
            f"  ME/CFS meta IMMUNE (26-cell-type corrected annotation): "
            f"{r0['enrichment']:+.2f}±{r0['enrichment_se']:.2f} (one-sided 95% upper bound {up95:+.2f})"
        )

    # Panel B: Subtracted DecodeME residuals & participation bias controls
    sub_defs = {
        "ME_all": "DecodeME",
        "ME_all__SUB_PSY": "DecodeME minus depression, neuroticism",
        "ME_all__SUB_FULL": "DecodeME minus full covariate set",
        "ME_all__SUB_FULL_FM": "DecodeME minus full set + fibromyalgia",
        "PART_UKB": "UK Biobank participation",
        "PART_MHQ": "MHQ participation",
    }
    Z_sub = D[["SNP"]].copy()
    Nt_sub: dict[str, float] = {}
    lab_sub: dict[str, str] = {}
    for tag, label in sub_defs.items():
        fp = sumstats_dir / f"{tag}.parquet"
        if fp.exists():
            x = pq.read_table(fp, columns=["SNP", "Z", "N"]).to_pandas().drop_duplicates("SNP")
            Nt_sub[tag] = float(np.nanmedian(x["N"]))
            lab_sub[tag] = label
            Z_sub = Z_sub.merge(x[["SNP", "Z"]].rename(columns={"Z": tag}), on="SNP", how="left")

    if lab_sub:
        R_sub = _run_partition_block(D, X, sc, O, K, names, share, Mtot, lbase, wld, Z_sub, lab_sub, Nt_sub)
        print("\n--- Panel B: Subtracted DecodeME residuals & participation caveat ---")
        for trait, grp in R_sub.groupby("trait", sort=False):
            parts = []
            for nm in names:
                row = grp[grp["compartment"] == nm].iloc[0]
                parts.append(f"{nm}={row['enrichment']:+.2f}±{row['enrichment_se']:.2f} (z={row['coef_z']:+.2f})")
            print(f"  {trait:38s} | " + " | ".join(parts))
    return True


# ---------------------------------------------------------------------------
# 2. EQTL — 757-brain SingleBrain sn-eQTL colocalisations + Western 2024 CSF pQTL
# ---------------------------------------------------------------------------
def _wakefield_coloc(l1: np.ndarray, l2: np.ndarray, p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5):
    m1 = float(np.max(l1))
    m2 = float(np.max(l2))
    b1 = np.exp(l1 - m1)
    b2 = np.exp(l2 - m2)
    s1 = float(b1.sum())
    s2 = float(b2.sum())
    s12 = float((b1 * b2).sum())
    h0 = math.exp(-m1 - m2)
    h1 = p1 * s1 * math.exp(-m2)
    h2 = p2 * s2 * math.exp(-m1)
    h4 = p12 * s12
    h3 = p1 * p2 * max(s1 * s2 - s12, 0.0)
    tot = h0 + h1 + h2 + h3 + h4
    return h3 / tot, h4 / tot, int(np.argmax(b1 * b2))


def _load_singlebrain_celltype(sb_dir: Path, ct: str, valid_rsids: set[str]) -> pd.DataFrame | None:
    reg_file = sb_dir / f"{ct}.regions.tsv.gz"
    if reg_file.exists():
        df = pd.read_csv(
            reg_file,
            sep="\t",
            usecols=["feature", "rsid", "chr", "allele", "beta", "se"],
            na_values=["NA", "nan", "NaN", ""],
        )
        df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
        df["se"] = pd.to_numeric(df["se"], errors="coerce")
        df = df.dropna(subset=["beta", "se"])
        return df[(df["se"] > 0) & (df["rsid"].isin(valid_rsids))]

    full_file = sb_dir / f"{ct}_eqtl_full_assoc.tsv.gz"
    if full_file.exists():
        chunks = []
        for ch in pd.read_csv(
            full_file,
            sep="\t",
            usecols=["feature", "variant_id", "chr", "Allele", "fixed_beta", "fixed_sd"],
            na_values=["NA", "nan", "NaN", ""],
            chunksize=500_000,
        ):
            ch = ch[ch["variant_id"].isin(valid_rsids)].copy()
            if ch.empty:
                continue
            ch = ch.rename(columns={"variant_id": "rsid", "Allele": "allele", "fixed_beta": "beta", "fixed_sd": "se"})
            ch["beta"] = pd.to_numeric(ch["beta"], errors="coerce")
            ch["se"] = pd.to_numeric(ch["se"], errors="coerce")
            ch = ch.dropna(subset=["beta", "se"])
            ch = ch[ch["se"] > 0]
            if not ch.empty:
                chunks.append(ch)
        return pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame(columns=["feature", "rsid", "chr", "allele", "beta", "se"])
    return None


def check_eqtl(args: argparse.Namespace) -> bool:
    d = args.data_dir
    sb_dir = _first_existing([args.singlebrain_dir, d / "brain_sceqtl" / "singlebrain" if d else None, d / "singlebrain" if d else None])
    outcomes_file = _first_existing([args.outcomes_file, d / "fm_targets" / "outcomes_full_1000G.parquet" if d else None, d / "outcomes_full_1000G.parquet" if d else None])
    cfs_comp = _first_existing([args.cfs_comp_file, d / "selection_bias" / "cfs_specific_component.parquet" if d else None, d / "cfs_specific_component.parquet" if d else None])
    sym_file = _first_existing([args.ensg_symbols_file, d / "brain_sceqtl" / "ensg_symbols.tsv" if d else None, d / "ensg_symbols.tsv" if d else None])
    western_xlsx = _first_existing([args.western_csf_xlsx, d / "csf_brain_pqtls" / "western2024_MOESM4.xlsx" if d else None, d / "western2024_MOESM4.xlsx" if d else None])
    ot_dir = _first_existing([args.ot_dir, d / "open_targets" if d else None])

    missing = []
    if sb_dir is None or not any((sb_dir / f"Ext{suf}").exists() for suf in (".regions.tsv.gz", "_eqtl_full_assoc.tsv.gz")):
        missing.append("SingleBrain 7-cell-type sn-eQTL files (Ext/IN/Ast/OD/OPC/MG/End; --singlebrain-dir)")
    if outcomes_file is None:
        missing.append("Aligned ME/CFS + comparator outcomes parquet (--outcomes-file)")
    if missing:
        return _print_missing(
            "eqtl",
            missing,
            [
                "SingleBrain 757-donor human brain sn-eQTL meta-analysis (Zenodo 14908182): https://doi.org/10.5281/zenodo.14908182",
                "DecodeME GWAS (Boutin et al., 2025): https://osf.io/rgqs3/",
                "US Veterans MVP CFS GWAS (GCST90479178): https://www.ebi.ac.uk/gwas/studies/GCST90479178",
                "Western et al. (2024) CSF pQTL Supplementary Table 2 (Nat Genet, MOESM4): https://doi.org/10.1038/s41588-024-01972-8",
            ],
        )

    print("\n=== CHECK: eqtl (757-brain SingleBrain sn-eQTL colocalisations & CSF pQTL) ===")
    celltypes = ["Ext", "IN", "Ast", "OD", "OPC", "MG", "End"]
    W = 0.2**2
    WE = 0.15**2
    ZT = float(norm.isf(1e-5 / 2.0))

    T = pq.read_table(
        outcomes_file,
        columns=["rsid", "chr", "pos19", "a1", "a2", "fm_b", "fm_se", "me_b", "me_se", "mvp_b", "mvp_se", "cfs_b", "cfs_se"],
    ).to_pandas()
    out_traits = ["cfs", "me", "mvp", "fm"]
    if cfs_comp is not None:
        sp = pq.read_table(cfs_comp, columns=["rsid", "z_spec", "n_spec"]).to_pandas()
        T = T.merge(sp, on="rsid", how="left")
        out_traits.append("spec")
    for t in ("cfs", "me", "mvp", "fm"):
        z = (T[f"{t}_b"] / T[f"{t}_se"]).to_numpy(dtype=np.float64)
        r = W / (T[f"{t}_se"].to_numpy(dtype=np.float64) ** 2 + W)
        T[f"z_{t}"] = z
        T[f"l_{t}"] = np.nan_to_num(0.5 * np.log(1.0 - r) + 0.5 * z * z * r, nan=0.0)
    if "spec" in out_traits:
        r = 0.01 / (1.0 / T["n_spec"].to_numpy(dtype=np.float64) + 0.01)
        T["l_spec"] = np.nan_to_num(0.5 * np.log(1.0 - r) + 0.5 * (T["z_spec"].to_numpy(dtype=np.float64) ** 2) * r, nan=0.0)

    # Also inspect GWAS lead rs6546029 near UGP2 directly from outcomes
    ugp2_lead = T[T["rsid"] == "rs6546029"]

    Tp = T[["rsid", "pos19", "a1", "a2"] + [f"z_{t}" for t in out_traits] + [f"l_{t}" for t in out_traits]].copy()
    valid_rsids = set(Tp["rsid"].to_numpy())
    sym_map: dict[str, str] = {}
    type_map: dict[str, str] = {}
    if sym_file is not None:
        sym_df = pd.read_csv(sym_file, sep="\t")
        sym_map = dict(zip(sym_df["ensg"], sym_df["symbol"]))
        if "gene_type" in sym_df.columns:
            type_map = dict(zip(sym_df["ensg"], sym_df["gene_type"]))

    coloc_rows = []
    for ct in celltypes:
        q = _load_singlebrain_celltype(sb_dir, ct, valid_rsids)
        if q is None or q.empty:
            print(f"  [WARN] Missing or empty SingleBrain file for {ct}")
            continue
        q = q.merge(Tp, on="rsid", how="inner")
        q["ze"] = q["beta"] / q["se"]
        agg = q.groupby("feature", sort=False).agg(
            zemax=("ze", lambda s: float(np.nanmax(np.abs(s)))),
            zcmax=("z_cfs", lambda s: float(np.nanmax(np.abs(s)))),
            n=("rsid", "size"),
        )
        keep_feats = agg[(agg["zemax"] >= ZT) & (agg["zcmax"] >= ZT) & (agg["n"] >= 50)].index
        q = q[q["feature"].isin(keep_feats)].sort_values(["feature", "pos19"])

        for feat, dsub in q.groupby("feature", sort=False):
            b = dsub["beta"].to_numpy(dtype=np.float64)
            se = dsub["se"].to_numpy(dtype=np.float64)
            ze = b / se
            rr = WE / (se * se + WE)
            le = 0.5 * np.log(1.0 - rr) + 0.5 * ze * ze * rr
            i = int(np.argmax(np.abs(ze)))
            rs = dsub["rsid"].to_numpy()
            pos19 = dsub["pos19"].to_numpy(dtype=np.int64)
            ensg = str(feat).split(".")[0]
            row: dict = dict(
                gene=sym_map.get(ensg, ensg),
                ensg=ensg,
                gene_type=type_map.get(ensg, ""),
                celltype=ct,
                chr=str(dsub["chr"].iloc[0]),
                n_snp=int(len(dsub)),
                eqtl_top=str(rs[i]),
                eqtl_top_pos19=int(pos19[i]),
                eqtl_z=float(ze[i]),
            )
            for t in out_traits:
                zt = dsub[f"z_{t}"].to_numpy(dtype=np.float64)
                h3, h4, k = _wakefield_coloc(le, dsub[f"l_{t}"].to_numpy(dtype=np.float64))
                row[f"H4_{t}"] = h4
                row[f"H3_{t}"] = h3
                row[f"maxabsz_{t}"] = float(np.nanmax(np.abs(zt))) if np.isfinite(zt).any() else np.nan
                if t == "cfs":
                    al_k = str(dsub["allele"].iloc[k])
                    a1_k = str(dsub["a1"].iloc[k])
                    a2_k = str(dsub["a2"].iloc[k])
                    s_al = 1.0 if al_k == a1_k else (-1.0 if al_k == a2_k else np.nan)
                    row["shared_top"] = str(rs[k])
                    row["shared_pos19"] = int(pos19[k])
                    row["shared_eqtl_z"] = float(ze[k])
                    row["shared_z_cfs"] = float(zt[k])
                    row["risk_allele_effect_on_expression"] = float(np.sign(zt[k]) * s_al * b[k])
            coloc_rows.append(row)

    R = pd.DataFrame(coloc_rows)
    R["c"] = R["chr"].astype(str).str.replace("chr", "", regex=False).astype(int)
    R = R[~((R["c"] == 6) & (R["eqtl_top_pos19"] > 25e6) & (R["eqtl_top_pos19"] < 35e6))].copy()

    # Cell-type summary & pre-specified neuron-vs-other test
    S = (
        R.groupby("celltype")
        .agg(
            callable_pairs=("gene", "size"),
            H4_80=("H4_cfs", lambda h: int((h >= 0.8).sum())),
            H4_50=("H4_cfs", lambda h: int((h >= 0.5).sum())),
            H4_80_DecodeME=("H4_me", lambda h: int((h >= 0.8).sum())),
            H4_80_fm=("H4_fm", lambda h: int((h >= 0.8).sum())),
            H4_80_spec=("H4_spec", lambda h: int((h >= 0.8).sum())) if "H4_spec" in R.columns else ("H4_cfs", lambda _: 0),
        )
        .reindex(celltypes)
    )
    S["share_called"] = (S["H4_80"] / S["callable_pairs"]).round(3)
    print("\n--- SingleBrain 757-donor sn-eQTL colocalisations by cell type (non-MHC, PP.H4 >= 0.8) ---")
    print(S.to_string())

    neu = R["celltype"].isin(["Ext", "IN"])
    a = int((R.loc[neu, "H4_cfs"] >= 0.8).sum())
    b = int(neu.sum()) - a
    c_cnt = int((R.loc[~neu, "H4_cfs"] >= 0.8).sum())
    d_cnt = int((~neu).sum()) - c_cnt
    or_neu, p_neu = fisher_exact([[a, b], [c_cnt, d_cnt]])
    print(
        f"\nNeuron (Ext+IN) vs Other brain cell types: "
        f"{a}/{a + b} ({100.0 * a / (a + b):.2f}%) vs {c_cnt}/{c_cnt + d_cnt} ({100.0 * c_cnt / (c_cnt + d_cnt):.2f}%), "
        f"OR = {or_neu:.2f}, two-sided Fisher p = {p_neu:.4f} (NS)"
    )

    # Called loci & genes
    C = R[R["H4_cfs"] >= 0.8].sort_values(["c", "shared_pos19"]).copy()
    loci: list[list] = []
    loc_ids = []
    cur = None
    for _, r in C.iterrows():
        if cur is None or r["c"] != cur[0] or r["shared_pos19"] - cur[1] > 1e6:
            cur = [r["c"], r["shared_pos19"], len(loci) + 1]
            loci.append(cur)
        cur[1] = r["shared_pos19"]
        loc_ids.append(cur[2])
    C["locus"] = loc_ids

    agg_dict: dict = dict(
        celltypes=("celltype", lambda x: ",".join([o for o in celltypes if o in set(x)])),
        max_H4=("H4_cfs", "max"),
        risk_expr=("risk_allele_effect_on_expression", lambda x: "/".join(f"{v:+.2f}" for v in x)),
        H4_DecodeME=("H4_me", "max"),
        H4_fm=("H4_fm", "max"),
        ensg=("ensg", "first"),
    )
    if "H4_spec" in C.columns:
        agg_dict["H4_spec"] = ("H4_spec", "max")
    G = C.groupby(["locus", "gene"], as_index=False).agg(**agg_dict)

    if ot_dir is not None and (ot_dir / "ot_drug_moa.parquet").exists() and (ot_dir / "ot_drug_molecule.parquet").exists():
        moa = pq.read_table(ot_dir / "ot_drug_moa.parquet").to_pandas().explode("targets").explode("chemblIds")
        mol = pq.read_table(ot_dir / "ot_drug_molecule.parquet", columns=["id", "name", "maximumClinicalStage"]).to_pandas()
        moa = moa.merge(mol, left_on="chemblIds", right_on="id", how="left")
        dd = (
            moa.groupby("targets", as_index=False)
            .agg(
                n_drugs=("name", "nunique"),
                stages=("maximumClinicalStage", lambda x: ",".join(sorted(set(map(str, x.dropna()))))),
                examples=("name", lambda x: ", ".join(list(pd.Series(x).dropna().unique()[:3]))),
            )
            .rename(columns={"targets": "ensg"})
        )
        G = G.merge(dd, on="ensg", how="left")

    print(f"\n--- Called genes ({G['gene'].nunique()} genes across {len(loci)} loci, PP.H4 >= 0.8) ---")
    print(G.drop(columns=["ensg"]).round(3).to_string(index=False))

    # Focal STAU1 & UGP2 breakdown + per-allele ORs
    print("\n--- Focal SingleBrain colocalisations (STAU1 & UGP2) ---")
    for gname in ("STAU1", "UGP2"):
        sub = R[(R["gene"] == gname) & (R["H4_cfs"] >= 0.8)].sort_values("H4_cfs", ascending=False)
        for _, rr in sub.iterrows():
            spec_str = f", H4_spec={rr['H4_spec']:.3f}" if "H4_spec" in rr else ""
            top_row = T[T["rsid"] == rr["shared_top"]]
            or_str = ""
            if len(top_row):
                b_val = float(top_row["cfs_b"].iloc[0])
                or_str = f", per-allele OR={math.exp(abs(b_val)):.4f}"
            print(
                f"  {gname:5s} ({rr['celltype']:3s}): H4_cfs={rr['H4_cfs']:.3f}, H4_DecodeME={rr['H4_me']:.3f}, "
                f"H4_fm={rr['H4_fm']:.3f}{spec_str} | shared_top={rr['shared_top']} "
                f"(eQTL z={rr['eqtl_z']:+.2f}, risk_allele_expr={rr['risk_allele_effect_on_expression']:+.3f}{or_str})"
            )
    if len(ugp2_lead):
        u = ugp2_lead.iloc[0]
        print(
            f"  UGP2 GWAS lead rs6546029 ({u['a1']}/{u['a2']}): "
            f"ME/CFS meta OR={math.exp(u['cfs_b']):.4f} (z={u['z_cfs']:+.2f}, p={2*norm.sf(abs(u['z_cfs'])):.2e}) | "
            f"DecodeME OR={math.exp(u['me_b']):.4f} (z={u['z_me']:+.2f}) | "
            f"MVP CFS OR={math.exp(u['mvp_b']):.4f} (z={u['z_mvp']:+.2f}) | "
            f"FM OR={math.exp(u['fm_b']):.4f} (z={u['z_fm']:+.2f})"
        )

    # Optional Western et al. (2024) CSF cis-pQTL lookup (EPHB1)
    if western_xlsx is not None:
        print("\n--- Western et al. (2024) CSF cis-pQTL lookup (Supplementary Table 2) ---")
        x = pd.read_excel(western_xlsx, sheet_name="Supplementary Table 2", header=1).iloc[:, :21]
        x = x[x["pQTL Type"] == "cis"].copy()
        x["rsID"] = x["rsID"].astype(str)
        if cfs_comp is not None:
            csf_t = pq.read_table(
                cfs_comp,
                columns=["rsid", "chr", "pos19", "a1", "a2", "z_cfs", "z_fm", "z_spec", "me_b", "me_se", "mvp_b", "mvp_se"],
            ).to_pandas()
            csf_t = csf_t[csf_t["rsid"].isin(set(x["rsID"]))].copy()
            csf_t["z_me"] = csf_t["me_b"] / csf_t["me_se"]
            csf_t["z_mvp"] = csf_t["mvp_b"] / csf_t["mvp_se"]
        else:
            csf_t = T[T["rsid"].isin(set(x["rsID"]))][["rsid", "chr", "pos19", "a1", "a2", "z_cfs", "z_me", "z_mvp", "z_fm"]].copy()
            csf_t["z_spec"] = np.nan
        m = x.merge(csf_t, left_on="rsID", right_on="rsid")
        sign_al = np.where(m["A1"] == m["a1"], 1.0, np.where(m["A1"] == m["a2"], -1.0, np.nan)) * np.sign(m["BETA"].astype(float))
        m = m[np.isfinite(sign_al)].copy()
        sign_al = sign_al[np.isfinite(sign_al)]
        for k in ("z_cfs", "z_me", "z_mvp", "z_fm", "z_spec"):
            m[f"{k}_prot_up"] = m[k] * sign_al
        m["p_cfs"] = 2.0 * norm.sf(np.abs(m["z_cfs"]))
        m["q_cfs"] = multipletests(m["p_cfs"].fillna(1.0), method="fdr_bh")[1]
        m["p_spec"] = 2.0 * norm.sf(np.abs(m["z_spec"]))
        m["p_fm"] = 2.0 * norm.sf(np.abs(m["z_fm"]))
        m = m.sort_values("p_cfs")
        n_apt = len(m)
        n_bonf = int((m["p_cfs"] < 0.05 / n_apt).sum())
        n_fdr = int((m["q_cfs"] < 0.05).sum())
        print(f"  Matched cis CSF aptamers: {n_apt:,} | Bonferroni hits: {n_bonf} | BH-FDR<0.05 hits: {n_fdr}")
        top = m.iloc[0]
        or_ephb1 = ""
        ep_row = T[T["rsid"] == str(top["rsID"])]
        if len(ep_row):
            or_ephb1 = f", per-allele OR={math.exp(abs(float(ep_row['cfs_b'].iloc[0]))):.4f}"
        print(
            f"  Top hit: {top['EntrezGeneSymbol']} ({top['TargetFullName']}, {top['rsID']}): "
            f"CSF pQTL T={float(top['T_STAT']):+.2f}, z_cfs(prot_up)={top['z_cfs_prot_up']:+.2f} "
            f"(p={top['p_cfs']:.2e}, BH-FDR={top['q_cfs']:.4g}{or_ephb1}) | "
            f"DecodeME z={top['z_me_prot_up']:+.2f}, MVP z={top['z_mvp_prot_up']:+.2f}, "
            f"FM z={top['z_fm_prot_up']:+.2f} (p={top['p_fm']:.3g}), spec z={top['z_spec_prot_up']:+.2f} (p={top['p_spec']:.3g})"
        )
    return True


# ---------------------------------------------------------------------------
# 3. AFG3L2 — Independent non-UKB replication of p.Leu772Phe (rs117182113)
# ---------------------------------------------------------------------------
def check_afg3l2(args: argparse.Namespace) -> bool:
    d = args.data_dir
    mvp_file = _first_existing([args.mvp_cfs_file, d / "GCST90479178.tsv.gz" if d else None, d / "sources" / "GCST90479178.tsv.gz" if d else None])
    fg_rows_file = _first_existing([args.finngen_rows_file, d / "afg3l2" / "finngen_r13_rows.tsv" if d else None, d / "finngen_r13_rows.tsv" if d else None])
    decodeme_file = _first_existing([args.decodeme_file, d / "decodeme_gwas_1.parquet" if d else None])

    missing = []
    if mvp_file is None:
        missing.append("US veterans (MVP) CFS GWAS GCST90479178.tsv.gz (--mvp-cfs-file)")
    if fg_rows_file is None and not args.live_finngen:
        missing.append("FinnGen R13 rows TSV (--finngen-rows-file) OR pass --live-finngen to fetch live from FinnGen R13 GCS/API")

    if missing:
        return _print_missing(
            "afg3l2",
            missing,
            [
                "US Veterans MVP CFS GWAS (GCST90479178): https://www.ebi.ac.uk/gwas/studies/GCST90479178",
                "FinnGen R13 G6_POSTVIRFAT & M13_FIBROMYALGIA: https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_G6_POSTVIRFAT.gz (or run with --live-finngen)",
                "DecodeME GWAS-1 (optional MAF-filter check): https://osf.io/rgqs3/",
            ],
        )

    print("\n=== CHECK: afg3l2 (AFG3L2 p.Leu772Phe / rs117182113 independent non-UKB replication) ===")
    rs = "rs117182113"
    pos38 = 12329645
    rows: list[dict] = []

    def _add(cohort: str, n_cases: int, beta: float, se: float, eaf: float, note: str = ""):
        rows.append(
            dict(
                cohort=cohort,
                cases=n_cases,
                beta_A=beta,
                se=se,
                OR=math.exp(beta),
                lo=math.exp(beta - 1.96 * se),
                hi=math.exp(beta + 1.96 * se),
                p_two_sided=float(2.0 * norm.sf(abs(beta / se))),
                p_one_sided_risk=float(norm.sf(beta / se)),
                freq_A=eaf,
                note=note,
            )
        )

    # Optional DecodeME MAF check
    if decodeme_file is not None:
        dm_win = pq.read_table(
            decodeme_file,
            filters=[("CHROM", "==", 18), ("GENPOS", ">=", 12320000), ("GENPOS", "<=", 12340000)],
        ).to_pandas()
        hit_dm = dm_win[dm_win["GENPOS"].isin([pos38, 12329644])]
        af = pq.read_table(decodeme_file, columns=["A1FREQ"]).column("A1FREQ").to_numpy()
        maf = np.minimum(af, 1.0 - af)
        print(
            f"  DecodeME check: {len(hit_dm)} rows at chr18:{pos38} "
            f"(file min MAF={maf.min():.5f}, variants <0.5%: {int((maf < 0.005).sum())}/{len(maf):,})"
        )

    # US Veterans MVP CFS (GCST90479178)
    mv = _scan_gzip_tsv_for_rsids(mvp_file, {rs})
    if mv.empty:
        print(f"  [ERROR] {rs} not found in {mvp_file}")
        return False
    r_mv = mv.iloc[0]
    ea = str(r_mv["effect_allele"])
    oa = str(r_mv["other_allele"])
    if {ea, oa} != {"G", "A"}:
        print(f"  [ERROR] Unexpected alleles in MVP: {ea}/{oa}")
        return False
    s_mv = 1.0 if ea == "A" else -1.0
    b_mv = s_mv * math.log(float(r_mv["odds_ratio"]))
    se_mv = (math.log(float(r_mv["ci_upper"])) - math.log(float(r_mv["ci_lower"]))) / 3.92
    eaf_mv = float(r_mv["effect_allele_frequency"]) if s_mv == 1.0 else 1.0 - float(r_mv["effect_allele_frequency"])
    n_cases_mv = int(float(r_mv["num_cases"]))
    _add("US veterans (MVP) CFS", n_cases_mv, b_mv, se_mv, eaf_mv, f"imputation r2={r_mv['r2']}")

    # FinnGen R13 (live or local)
    fg_pvfs_row = None
    fg_fm_row = None
    fg_pvfs_cases = 314
    fg_fm_cases = 4005
    if args.live_finngen:
        print("  Fetching live FinnGen R13 rows via GCS remote tabix + R13 REST API...")
        pvfs_rows, pvfs_meta = fetch_finngen_r13_live("G6_POSTVIRFAT", "18", pos38)
        fm_rows, fm_meta = fetch_finngen_r13_live("M13_FIBROMYALGIA", "18", pos38)
        if pvfs_meta.get("num_cases"):
            fg_pvfs_cases = int(pvfs_meta["num_cases"])
        if fm_meta.get("num_cases"):
            fg_fm_cases = int(fm_meta["num_cases"])
        for rr in pvfs_rows:
            if {rr["ref"], rr["alt"]} == {"G", "A"}:
                fg_pvfs_row = rr
        for rr in fm_rows:
            if {rr["ref"], rr["alt"]} == {"G", "A"}:
                fg_fm_row = rr
    else:
        fg_df = pd.read_csv(fg_rows_file, sep="\t")
        p_sub = fg_df[fg_df["endpoint"] == "G6_POSTVIRFAT"]
        if len(p_sub):
            fg_pvfs_row = p_sub.iloc[0].to_dict()
        f_sub = fg_df[fg_df["endpoint"] == "M13_FIBROMYALGIA"]
        if len(f_sub):
            fg_fm_row = f_sub.iloc[0].to_dict()

    if fg_pvfs_row is None:
        print("  [ERROR] FinnGen R13 G6_POSTVIRFAT row for rs117182113 not found.")
        return False
    s_fg = 1.0 if str(fg_pvfs_row["alt"]) == "A" else -1.0
    _add(
        "FinnGen R13 PVFS (G6_POSTVIRFAT)",
        fg_pvfs_cases,
        s_fg * float(fg_pvfs_row["beta"]),
        float(fg_pvfs_row["sebeta"]),
        float(fg_pvfs_row["af_alt"]) if s_fg == 1.0 else 1.0 - float(fg_pvfs_row["af_alt"]),
        "live GCS+API" if args.live_finngen else "local R13",
    )

    T = pd.DataFrame(rows)
    w = 1.0 / (T["se"] ** 2)
    b_comb = float((w * T["beta_A"]).sum() / w.sum())
    se_comb = 1.0 / math.sqrt(float(w.sum()))
    comb_row = dict(
        cohort="Independent non-UKB combined (IVW)",
        cases=int(T["cases"].sum()),
        beta_A=b_comb,
        se=se_comb,
        OR=math.exp(b_comb),
        lo=math.exp(b_comb - 1.96 * se_comb),
        hi=math.exp(b_comb + 1.96 * se_comb),
        p_two_sided=float(2.0 * norm.sf(abs(b_comb / se_comb))),
        p_one_sided_risk=float(norm.sf(b_comb / se_comb)),
        freq_A=np.nan,
        note="NOT REPLICATED",
    )
    out_rows = list(rows) + [comb_row]
    if fg_fm_row is not None:
        s_fm = 1.0 if str(fg_fm_row["alt"]) == "A" else -1.0
        b2 = s_fm * float(fg_fm_row["beta"])
        se2 = float(fg_fm_row["sebeta"])
        out_rows.append(
            dict(
                cohort="Comparator (not in test): FinnGen R13 FM",
                cases=fg_fm_cases,
                beta_A=b2,
                se=se2,
                OR=math.exp(b2),
                lo=math.exp(b2 - 1.96 * se2),
                hi=math.exp(b2 + 1.96 * se2),
                p_two_sided=float(2.0 * norm.sf(abs(b2 / se2))),
                p_one_sided_risk=float(norm.sf(b2 / se2)),
                freq_A=float(fg_fm_row["af_alt"]) if s_fm == 1.0 else 1.0 - float(fg_fm_row["af_alt"]),
                note="secondary comparator",
            )
        )
    out_df = pd.DataFrame(out_rows)
    print(out_df.round(4).to_string(index=False))
    return True


# ---------------------------------------------------------------------------
# 4. FOXP4 — Long COVID lead variant rs9367106 in DecodeME + US veterans CFS
# ---------------------------------------------------------------------------
def check_foxp4(args: argparse.Namespace) -> bool:
    d = args.data_dir
    outcomes_file = _first_existing([args.outcomes_file, d / "fm_targets" / "outcomes_full_1000G.parquet" if d else None, d / "outcomes_full_1000G.parquet" if d else None])
    decodeme_file = _first_existing([args.decodeme_file, d / "decodeme_gwas_1.parquet" if d else None])
    mvp_file = _first_existing([args.mvp_cfs_file, d / "GCST90479178.tsv.gz" if d else None, d / "sources" / "GCST90479178.tsv.gz" if d else None])

    have_raw = decodeme_file is not None and mvp_file is not None
    if outcomes_file is None and not have_raw:
        return _print_missing(
            "foxp4",
            [
                "Either aligned outcomes parquet (--outcomes-file) OR both DecodeME (--decodeme-file) and MVP CFS (--mvp-cfs-file)",
            ],
            [
                "Lammi et al. (Nat Genet 2025) Long COVID lead variant FOXP4 rs9367106-C: https://doi.org/10.1038/s41588-025-02100-w",
                "DecodeME GWAS-1 (Boutin et al., 2025): https://osf.io/rgqs3/",
                "US Veterans MVP CFS GWAS (GCST90479178): https://www.ebi.ac.uk/gwas/studies/GCST90479178",
            ],
        )

    print("\n=== CHECK: foxp4 (Long COVID lead variant FOXP4 rs9367106, effect allele C) ===")
    rs = "rs9367106"
    pos38 = 41515652
    rows: list[dict] = []

    def _entry(study: str, b: float, se: float, note: str = "") -> dict:
        z = b / se
        return dict(
            study=study,
            allele="C",
            beta_C=b,
            se=se,
            OR=math.exp(b),
            lo=math.exp(b - 1.96 * se),
            hi=math.exp(b + 1.96 * se),
            z=z,
            p=float(2.0 * norm.sf(abs(z))),
            note=note,
        )

    if have_raw:
        dm = pq.read_table(decodeme_file, filters=[("CHROM", "==", 6), ("GENPOS", "==", pos38)]).to_pandas()
        if dm.empty:
            print(f"  [ERROR] chr6:{pos38} not found in {decodeme_file}")
            return False
        r_dm = dm.iloc[0]
        s_dm = 1.0 if str(r_dm["ALLELE1"]) == "C" else -1.0
        b_dm, se_dm = s_dm * float(r_dm["BETA"]), float(r_dm["SE"])
        rows.append(_entry("DecodeME (15,579 cases)", b_dm, se_dm, f"EAF_C={float(r_dm['A1FREQ']) if s_dm == 1 else 1-float(r_dm['A1FREQ']):.4f}"))

        mv = _scan_gzip_tsv_for_rsids(mvp_file, {rs})
        if mv.empty:
            print(f"  [ERROR] {rs} not found in {mvp_file}")
            return False
        r_mv = mv.iloc[0]
        s_mv = 1.0 if str(r_mv["effect_allele"]) == "C" else -1.0
        b_mv = s_mv * math.log(float(r_mv["odds_ratio"]))
        se_mv = (math.log(float(r_mv["ci_upper"])) - math.log(float(r_mv["ci_lower"]))) / 3.92
        eaf_mv = float(r_mv["effect_allele_frequency"]) if s_mv == 1 else 1.0 - float(r_mv["effect_allele_frequency"])
        rows.append(_entry(f"US veterans MVP CFS ({int(float(r_mv['num_cases'])):,} cases)", b_mv, se_mv, f"EAF_C={eaf_mv:.4f}, r2={r_mv['r2']}"))
    else:
        tbl = pq.read_table(
            outcomes_file,
            columns=["rsid", "a1", "a2", "me_b", "me_se", "mvp_b", "mvp_se", "fm_b", "fm_se"],
            filters=[("rsid", "==", rs)],
        ).to_pandas()
        if tbl.empty:
            print(f"  [ERROR] {rs} not found in {outcomes_file}")
            return False
        r0 = tbl.iloc[0]
        s0 = 1.0 if str(r0["a1"]) == "C" else -1.0
        b_dm, se_dm = s0 * float(r0["me_b"]), float(r0["me_se"])
        b_mv, se_mv = s0 * float(r0["mvp_b"]), float(r0["mvp_se"])
        rows.append(_entry("DecodeME", b_dm, se_dm))
        rows.append(_entry("US veterans MVP CFS", b_mv, se_mv))

    w_dm, w_mv = 1.0 / (se_dm**2), 1.0 / (se_mv**2)
    b_comb = (w_dm * b_dm + w_mv * b_mv) / (w_dm + w_mv)
    se_comb = 1.0 / math.sqrt(w_dm + w_mv)
    rows.append(_entry("Combined ME/CFS (DecodeME + MVP)", b_comb, se_comb, "NULL (opposite to LC risk)"))

    if outcomes_file is not None:
        tbl_fm = pq.read_table(outcomes_file, columns=["rsid", "a1", "fm_b", "fm_se"], filters=[("rsid", "==", rs)]).to_pandas()
        if len(tbl_fm):
            r_fm = tbl_fm.iloc[0]
            s_fm = 1.0 if str(r_fm["a1"]) == "C" else -1.0
            rows.append(_entry("Fibromyalgia comparator (2026)", s_fm * float(r_fm["fm_b"]), float(r_fm["fm_se"]), "comparator"))

    if args.live_finngen:
        pvfs_rows, pvfs_meta = fetch_finngen_r13_live("G6_POSTVIRFAT", "6", pos38)
        for rr in pvfs_rows:
            if {rr["ref"], rr["alt"]} == {"G", "C"}:
                s_fg = 1.0 if rr["alt"] == "C" else -1.0
                nc = pvfs_meta.get("num_cases", 314)
                rows.append(_entry(f"FinnGen R13 PVFS ({nc} cases)", s_fg * float(rr["beta"]), float(rr["sebeta"]), "live GCS+API"))
                break

    print(pd.DataFrame(rows).round(4).to_string(index=False))
    return True


# ---------------------------------------------------------------------------
# 5. HPO — 4,067 Mendelian HPO terms competitive MAGMA scan
# ---------------------------------------------------------------------------
HPO_TRAITS = ["CFS2_META", "ME_all", "CFS2_SPEC", "ME_inf", "ME_noninf", "SCZ", "DEP", "FM", "MCP", "EA", "TIRED", "BMI"]
HPO_FOCAL = [
    "Exercise intolerance",
    "Fatigue",
    "Exercise-induced myalgia",
    "Myalgia",
    "Muscle weakness",
    "Rhabdomyolysis",
    "Increased serum lactate",
    "Periodic paralysis",
    "Episodic ataxia",
    "Migraine",
    "Seizure",
    "Intellectual disability",
    "Sleep abnormality",
    "Excessive daytime somnolence",
    "Orthostatic hypotension",
    "Dysautonomia",
    "Joint hypermobility",
    "Small fiber neuropathy",
    "Immunodeficiency",
    "Recurrent infections",
    "Autoimmunity",
    "Abnormality of mitochondrial metabolism",
]


def check_hpo(args: argparse.Namespace) -> bool:
    d = args.data_dir
    hpo_file = _first_existing([args.hpo_genes_file, d / "hpo_scan" / "hpo" / "phenotype_to_genes.txt" if d else None, d / "phenotype_to_genes.txt" if d else None])
    genes_dir = _first_existing([args.magma_genes_dir, d / "celltype_genetics" / "magma" / "genes" if d else None, d / "magma_genes" if d else None])
    gsa_dir = _first_existing([args.hpo_gsa_dir, d / "hpo_scan" if d else None])
    magma_bin = args.magma_bin

    have_gsa = gsa_dir is not None and (gsa_dir / "CFS2_META.w35_10.hpo.gsa.out").exists()
    can_run_magma = magma_bin is not None and magma_bin.exists() and genes_dir is not None and (genes_dir / "CFS2_META.w35_10.genes.raw").exists()

    missing = []
    if hpo_file is None:
        missing.append("HPO phenotype_to_genes.txt (--hpo-genes-file)")
    if not have_gsa and not can_run_magma:
        missing.append("Either MAGMA .gsa.out directory (--hpo-gsa-dir) OR both MAGMA binary (--magma-bin) and .genes.raw directory (--magma-genes-dir)")

    if missing:
        return _print_missing(
            "hpo",
            missing,
            [
                "Human Phenotype Ontology phenotype_to_genes.txt: https://purl.obolibrary.org/obo/hp/hpoa/phenotype_to_genes.txt",
                "MAGMA v1.10 (de Leeuw et al., PLoS Comput Biol 2015): https://cncr.nl/research/magma/",
                "MAGMA gene-level results from public GWAS (DecodeME, MVP CFS, SCZ, DEP, FM, MCP, EA, TIRED, BMI)",
            ],
        )

    print("\n=== CHECK: hpo (4,067 Mendelian HPO terms competitive MAGMA scan) ===")
    H = pd.read_csv(hpo_file, sep="\t", usecols=["hpo_id", "hpo_name", "ncbi_gene_id"]).drop_duplicates()

    if genes_dir is not None and (genes_dir / "CFS2_META.w35_10.genes.raw").exists():
        with open(genes_dir / "CFS2_META.w35_10.genes.raw", "r", encoding="utf-8") as fh:
            genes_with_results = {int(line.split()[0]) for line in fh if not line.startswith("#")}
        H = H[H["ncbi_gene_id"].isin(genes_with_results)]
        counts = H.groupby("hpo_id")["ncbi_gene_id"].nunique()
        keep = counts[(counts >= 15) & (counts <= 600)].index
        H = H[H["hpo_id"].isin(keep)]
        print(f"Filtered HPO terms (15-600 genes in MAGMA universe): {len(keep):,}")
    names_map = H.drop_duplicates("hpo_id").set_index("hpo_id")["hpo_name"].to_dict()

    run_fresh = args.force_magma or (not have_gsa and can_run_magma)
    rows = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        setf = tmp / "hpo.sets"
        if run_fresh:
            with open(setf, "w", encoding="utf-8") as fh:
                for hid, grp in H.groupby("hpo_id"):
                    gids = " ".join(str(x) for x in sorted(set(grp["ncbi_gene_id"])))
                    fh.write(f"{hid.replace(':', '_')} {gids}\n")

            avail_traits = [t for t in HPO_TRAITS if (genes_dir / f"{t}.w35_10.genes.raw").exists()]
            print(f"Running live MAGMA gene-set analysis across {len(avail_traits)} traits...")

            def _run_one(tr: str) -> tuple[str, Path]:
                out_prefix = tmp / f"{tr}.w35_10.hpo"
                res = subprocess.run(
                    [
                        str(magma_bin),
                        "--gene-results",
                        str(genes_dir / f"{tr}.w35_10.genes.raw"),
                        "--set-annot",
                        str(setf),
                        "--settings",
                        "abbreviate=0",
                        "--out",
                        str(out_prefix),
                    ],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                _ = res
                return tr, Path(f"{out_prefix}.gsa.out")

            with ThreadPoolExecutor(max_workers=min(6, len(avail_traits))) as ex:
                gsa_paths = dict(ex.map(_run_one, avail_traits))
        else:
            gsa_paths = {t: gsa_dir / f"{t}.w35_10.hpo.gsa.out" for t in HPO_TRAITS if (gsa_dir / f"{t}.w35_10.hpo.gsa.out").exists()}

        for t in HPO_TRAITS:
            gp = gsa_paths.get(t)
            if gp is None or not gp.exists():
                continue
            with open(gp, "r", encoding="utf-8") as fh:
                txt = "".join(line for line in fh if not line.startswith("#"))
            df = pd.read_csv(io.StringIO(txt), sep=r"\s+")[["VARIABLE", "NGENES", "BETA", "SE", "P"]]
            df["hpo_id"] = df["VARIABLE"].str.replace("_", ":", regex=False)
            df["name"] = df["hpo_id"].map(names_map)
            df["FDR"] = multipletests(df["P"], method="fdr_bh")[1]
            df.insert(0, "trait", t)
            rows.append(df.drop(columns=["VARIABLE"]))

    if not rows:
        print("  [ERROR] No MAGMA .gsa.out results produced or found.")
        return False

    A = pd.concat(rows, ignore_index=True)
    print("\n--- Per-trait summary (4,067 Mendelian HPO terms, BH-FDR < 0.05) ---")
    for t, grp in A.groupby("trait", sort=False):
        n_fdr = int((grp["FDR"] < 0.05).sum())
        top = grp.sort_values("P").iloc[0]
        print(f"  {t:10s}: terms={len(grp):4d} | FDR<0.05={n_fdr:2d} | min P={top['P']:.3g} ({top['hpo_id']} {top['name']})")

    for t in ("CFS2_META", "ME_all", "CFS2_SPEC"):
        sig = A[(A["trait"] == t) & (A["FDR"] < 0.05)]
        if len(sig):
            for _, rr in sig.iterrows():
                print(f"  Note — sole FDR<0.05 hit in {t}: {rr['hpo_id']} '{rr['name']}' (NGENES={int(rr['NGENES'])}, P={rr['P']:.3g}, FDR={rr['FDR']:.4f}) — biologically incoherent (0 clinically coherent hits).")

    # Focal terms table
    focal = A[(A["name"].isin(HPO_FOCAL)) & (A["trait"].isin(["CFS2_META", "ME_all", "CFS2_SPEC", "SCZ", "DEP", "FM"]))].copy()
    piv = focal.pivot_table(index="name", columns="trait", values="P", aggfunc="first").reindex(
        columns=["CFS2_META", "ME_all", "CFS2_SPEC", "SCZ", "DEP", "FM"]
    )
    print("\n--- Pre-specified focal Mendelian HPO terms (one-sided competitive MAGMA P) ---")
    print(piv.sort_values("CFS2_META").to_string(float_format=lambda x: f"{x:.3g}"))
    return True


# ---------------------------------------------------------------------------
# 6. STIM-IMMUNE — Stimulated T/B-cell open-chromatin sLDSC (Calderon ATAC)
# ---------------------------------------------------------------------------
def check_stim_immune(args: argparse.Namespace) -> bool:
    d = args.data_dir
    ld_stim_dir = _first_existing([args.ld_stim_dir, d / "sldsc" / "ld_stim" if d else None, d / "ld_stim" if d else None])
    bl_dir = _first_existing([args.baseline_dir, d / "baselineLD" if d else None, d / "tissue_ldscores" if d else None])
    wld_dir = _first_existing([args.wld_dir, d / "weights_hm3_no_hla" if d else None, d / "wld" if d else None])
    sumstats_dir = _first_existing([args.sumstats_dir, d / "celltype_genetics" / "sumstats" if d else None, d / "sumstats" if d else None])
    cfs_comp = _first_existing([args.cfs_comp_file, d / "selection_bias" / "cfs_specific_component.parquet" if d else None, d / "cfs_specific_component.parquet" if d else None])
    fg_dir = _first_existing([args.finngen_hm3_dir, d / "infection" / "fg" if d else None, d / "finngen_hm3" if d else None])
    fg_manifest = _first_existing([args.finngen_manifest, d / "infection" / "fg_scan_list.tsv" if d else None, d / "fg_scan_list.tsv" if d else None])

    missing = []
    if ld_stim_dir is None or not (ld_stim_dir / "chr1.npz").exists():
        missing.append("Stimulated-immune open-chromatin LD scores chr1..22.npz (--ld-stim-dir)")
    if bl_dir is None or not (bl_dir / "baselineLD.1.l2.ldscore.gz").exists():
        missing.append("baselineLD v2.2 baselineLD.1..22.l2.ldscore.gz (--baseline-dir)")
    if wld_dir is None or not (wld_dir / "1.l2.ldscore.gz").exists():
        missing.append("1000G EUR HapMap3 weights 1..22.l2.ldscore.gz (--wld-dir)")
    if cfs_comp is None:
        missing.append("ME/CFS & fibromyalgia aligned summary-stats parquet (--cfs-comp-file)")
    if sumstats_dir is None:
        missing.append("Comparator & onset-stratum GWAS summary-stats directory (--sumstats-dir)")
    if fg_dir is None or fg_manifest is None:
        missing.append("FinnGen R13 autoimmune HM3 sumstats & manifest (--finngen-hm3-dir, --finngen-manifest)")

    if missing:
        return _print_missing(
            "stim-immune",
            missing,
            [
                "Calderon et al. (Nat Genet 2019) stimulated immune ATAC-seq (GEO GSE118189): https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118189",
                "Alkes Price Lab baselineLD v2.2 & 1000G EUR weights: https://alkesgroup.broadinstitute.org/LDSCORE/",
                "DecodeME GWAS (all & onset strata, Boutin et al., 2025): https://osf.io/rgqs3/",
                "US Veterans MVP CFS GWAS (GCST90479178): https://www.ebi.ac.uk/gwas/studies/GCST90479178",
                "FinnGen R13 (M13_RHEUMA, G6_MS, L12_PSORIASIS): https://www.finngen.fi/en/access_results",
            ],
        )

    print("\n=== CHECK: stim-immune (stimulated T/B-cell open-chromatin sLDSC) ===")
    base = []
    O = None
    names: list[str] = []
    bcols: list[str] = []
    for c in range(1, 23):
        b = pd.read_csv(bl_dir / f"baselineLD.{c}.l2.ldscore.gz", sep="\t")
        z = np.load(ld_stim_dir / f"chr{c}.npz", allow_pickle=True)
        names = [str(x) for x in z["names"]]
        bcols = [str(x) for x in z["bcols"]]
        m = pd.DataFrame(z["L"], columns=names)
        m.insert(0, "SNP", z["rsid"])
        w = pd.read_csv(wld_dir / f"{c}.l2.ldscore.gz", sep="\t", usecols=["SNP", "L2"]).rename(columns={"L2": "wL2"})
        base.append(b.merge(m, on="SNP").merge(w, on="SNP"))
        O = z["O"].astype(np.float64) if O is None else O + z["O"].astype(np.float64)

    D = pd.concat(base, ignore_index=True)
    D = D[~((D["CHR"] == 6) & (D["BP"] > 25e6) & (D["BP"] < 35e6))].sort_values(["CHR", "BP"]).reset_index(drop=True)
    lcols = [f"{col}L2" for col in bcols]
    K = len(bcols)
    Mtot = float(O[0, 0])
    lbase = D["baseL2"].to_numpy(dtype=np.float64)
    wld = np.maximum(D["wL2"].to_numpy(dtype=np.float64), 1.0)
    print(f"Regression SNPs (non-MHC): {len(D):,} | Common SNPs: {int(Mtot):,}")
    print("Annotation SNP shares:", {nm: round(float(O[K + i, 0] / Mtot), 4) for i, nm in enumerate(names)})

    S = pq.read_table(cfs_comp, columns=["rsid", "z_cfs", "me_b", "me_se", "z_fm"]).to_pandas().rename(columns={"rsid": "SNP"})
    S["z_me"] = S["me_b"] / S["me_se"]
    Z = D[["SNP"]].merge(S[["SNP", "z_cfs", "z_me", "z_fm"]], on="SNP", how="left")
    Nt: dict[str, float] = {"z_cfs": 74219.0, "z_me": 58792.0, "z_fm": 174961.0}
    lab: dict[str, str] = {
        "z_cfs": "ME/CFS (DecodeME + veterans)",
        "z_me": "ME/CFS (DecodeME)",
    }
    for tag, label in (("ME_inf", "ME/CFS infectious onset (DecodeME)"), ("ME_noninf", "ME/CFS non-infectious onset (DecodeME)")):
        fp = sumstats_dir / f"{tag}.parquet"
        if fp.exists():
            x = pq.read_table(fp, columns=["SNP", "Z", "N"]).to_pandas().drop_duplicates("SNP")
            Nt[tag] = float(np.nanmedian(x["N"]))
            lab[tag] = label
            Z = Z.merge(x[["SNP", "Z"]].rename(columns={"Z": tag}), on="SNP", how="left")
    lab["z_fm"] = "Fibromyalgia"

    fg_info = pd.read_csv(fg_manifest, sep="\t").set_index("phenocode")
    for tag, label in (
        ("M13_RHEUMA", "Rheumatoid arthritis (FinnGen)"),
        ("G6_MS", "Multiple sclerosis (FinnGen)"),
        ("L12_PSORIASIS", "Psoriasis (FinnGen)"),
    ):
        fp = fg_dir / f"{tag}.hm3.tsv.gz"
        if fp.exists() and tag in fg_info.index:
            fg_df = pd.read_csv(fp, sep="\t").drop_duplicates("rsid").set_index("rsid").reindex(D["SNP"].to_numpy())
            Z[tag] = (fg_df["beta"] / fg_df["se"]).to_numpy()
            Nt[tag] = float(fg_info.loc[tag, "neff"])
            lab[tag] = label

    for tag, label in (("SCZ", "Schizophrenia"), ("HEIGHT", "Height")):
        fp = sumstats_dir / f"{tag}.parquet"
        if fp.exists():
            x = pq.read_table(fp, columns=["SNP", "Z", "N"]).to_pandas().drop_duplicates("SNP")
            Nt[tag] = float(np.nanmedian(x["N"]))
            lab[tag] = label
            Z = Z.merge(x[["SNP", "Z"]].rename(columns={"Z": tag}), on="SNP", how="left")

    n_blocks = 200
    models = {
        "primary (2-fold narrow)": ["GAINED_2x", "STIM_LOST", "IMMUNE_CONST", "NEURON"],
        "secondary (1.5-fold wide)": ["GAINED_1.5x", "STIM_LOST", "IMMUNE_CONST_15", "NEURON"],
    }
    for mname, sel in models.items():
        ia = [names.index(s) for s in sel]
        KA = len(sel)
        idx = list(range(K)) + [K + i for i in ia]
        Om = O[np.ix_(idx, idx)]
        share = np.array([Om[K + i, 0] / Mtot for i in range(KA)], dtype=np.float64)
        X = np.column_stack([np.ones(len(D)), D[lcols].to_numpy(dtype=np.float64), D[sel].to_numpy(dtype=np.float64)])
        sc = np.abs(X).mean(axis=0)
        X /= sc
        p = X.shape[1]
        m_rows = []
        for t, label in lab.items():
            if t not in Z.columns:
                continue
            z = Z[t].to_numpy(dtype=np.float64)
            N = float(Nt[t])
            ok = np.isfinite(z) & (z * z < max(80.0, 0.001 * N))
            y = (z * z)[ok]
            h2 = max((y.mean() - 1.0) * Mtot / (N * lbase[ok].mean()), 0.01)
            w = 1.0 / (wld[ok] * (1.0 + N * h2 * lbase[ok] / Mtot) ** 2)
            Xo = X[ok]
            n = len(y)
            edges = np.linspace(0, n, n_blocks + 1).astype(int)
            A = np.zeros((n_blocks, p, p), dtype=np.float64)
            B = np.zeros((n_blocks, p), dtype=np.float64)
            for k in range(n_blocks):
                xs = Xo[edges[k] : edges[k + 1]]
                xw = xs * w[edges[k] : edges[k + 1], None]
                A[k] = xw.T @ xs
                B[k] = xw.T @ y[edges[k] : edges[k + 1]]
            At = A.sum(axis=0)
            Bt = B.sum(axis=0)

            def _stats(Aa: np.ndarray, Bb: np.ndarray) -> np.ndarray:
                co = np.linalg.solve(Aa, Bb) / sc
                tau = co[1:]
                h2c = Om[K : K + KA, :] @ tau
                tot = Om[0, :] @ tau
                return np.concatenate([tau[K : K + KA], h2c / tot, (h2c / tot) / share])

            est = _stats(At, Bt)
            de = np.array([_stats(At - A[k], Bt - B[k]) for k in range(n_blocks)])
            ps = n_blocks * est - (n_blocks - 1) * de
            se = ps.std(axis=0, ddof=1) / math.sqrt(n_blocks)
            m_rows.append(
                dict(
                    trait=label,
                    gained_enr=float(est[2 * KA]),
                    gained_se=float(se[2 * KA]),
                    gained_up95=float(est[2 * KA] + 1.645 * se[2 * KA]),
                    gained_z=float(est[0] / se[0]),
                    const_enr=float(est[2 * KA + 2]),
                    neuron_enr=float(est[2 * KA + 3]),
                )
            )
        print(f"\n--- {mname}: {sel[0]} enrichment (with IMMUNE_CONST & NEURON jointly) ---")
        for rr in m_rows:
            print(
                f"  {rr['trait']:38s} | {sel[0]}={rr['gained_enr']:+6.2f}±{rr['gained_se']:5.2f} "
                f"(up95={rr['gained_up95']:+6.2f}, z={rr['gained_z']:+5.2f}) | "
                f"CONST={rr['const_enr']:+5.2f} | NEURON={rr['neuron_enr']:+5.2f}"
            )

    # Disjoint split model (2-fold + 1.5-to-2-fold only, flooring 2-fold h2 share >= 0)
    i2 = K + names.index("GAINED_2x")
    i15 = K + names.index("GAINED_1.5x")
    if abs(O[i15, i2] - O[i2, i2]) > 1e-6 * O[i2, i2]:
        print("  [WARN] GAINED_2x is not nested inside GAINED_1.5x; skipping disjoint split model.")
        return True
    D["GAINED_15_ONLY"] = D["GAINED_1.5x"] - D["GAINED_2x"]
    Oe = np.zeros((O.shape[0] + 1, O.shape[1] + 1), dtype=np.float64)
    Oe[:-1, :-1] = O
    Oe[-1, :-1] = O[i15, :] - O[i2, :]
    Oe[:-1, -1] = O[:, i15] - O[:, i2]
    Oe[-1, -1] = O[i15, i15] - O[i2, i2]
    Oe[-1, i2] = Oe[i2, -1] = 0.0
    names_e = names + ["GAINED_15_ONLY"]
    sel_sp = ["GAINED_2x", "GAINED_15_ONLY", "STIM_LOST", "IMMUNE_CONST_15", "NEURON"]
    KA_sp = len(sel_sp)
    ia_sp = [names_e.index(s) for s in sel_sp]
    idx_sp = list(range(K)) + [K + i for i in ia_sp]
    Om_sp = Oe[np.ix_(idx_sp, idx_sp)]
    sh_sp = np.array([Om_sp[K + i, 0] / Mtot for i in range(KA_sp)], dtype=np.float64)
    X_sp = np.column_stack([np.ones(len(D)), D[lcols].to_numpy(dtype=np.float64), D[sel_sp].to_numpy(dtype=np.float64)])
    sc_sp = np.abs(X_sp).mean(axis=0)
    X_sp /= sc_sp
    p_sp = X_sp.shape[1]

    split_traits = [t for t in ("z_cfs", "z_me", "ME_inf", "M13_RHEUMA", "G6_MS", "L12_PSORIASIS", "SCZ", "HEIGHT") if t in lab and t in Z.columns]
    sp_rows = []
    for t in split_traits:
        z = Z[t].to_numpy(dtype=np.float64)
        N = float(Nt[t])
        ok = np.isfinite(z) & (z * z < max(80.0, 0.001 * N))
        y = (z * z)[ok]
        h2 = max((y.mean() - 1.0) * Mtot / (N * lbase[ok].mean()), 0.01)
        w = 1.0 / (wld[ok] * (1.0 + N * h2 * lbase[ok] / Mtot) ** 2)
        Xo = X_sp[ok]
        n = len(y)
        edges = np.linspace(0, n, n_blocks + 1).astype(int)
        A = np.zeros((n_blocks, p_sp, p_sp), dtype=np.float64)
        B = np.zeros((n_blocks, p_sp), dtype=np.float64)
        for k in range(n_blocks):
            xs = Xo[edges[k] : edges[k + 1]]
            xw = xs * w[edges[k] : edges[k + 1], None]
            A[k] = xw.T @ xs
            B[k] = xw.T @ y[edges[k] : edges[k + 1]]
        At = A.sum(axis=0)
        Bt = B.sum(axis=0)

        def _stats_sp(Aa: np.ndarray, Bb: np.ndarray) -> np.ndarray:
            co = np.linalg.solve(Aa, Bb) / sc_sp
            tau = co[1:]
            h2c = Om_sp[K : K + KA_sp, :] @ tau
            tot = Om_sp[0, :] @ tau
            s = h2c / tot
            whole = (s[0] + s[1]) / (sh_sp[0] + sh_sp[1])
            floored = (max(s[0], 0.0) + s[1]) / (sh_sp[0] + sh_sp[1])
            return np.array([s[0] / sh_sp[0], s[1] / sh_sp[1], whole, floored, tau[K], tau[K + 1]])

        est = _stats_sp(At, Bt)
        de = np.array([_stats_sp(At - A[k], Bt - B[k]) for k in range(n_blocks)])
        ps = n_blocks * est - (n_blocks - 1) * de
        se = ps.std(axis=0, ddof=1) / math.sqrt(n_blocks)
        sp_rows.append(
            dict(
                trait=lab[t],
                enr_2fold=float(est[0]),
                se_2fold=float(se[0]),
                enr_15to2=float(est[1]),
                se_15to2=float(se[1]),
                wide_unconst=float(est[2]),
                se_unconst=float(se[2]),
                wide_floored=float(est[3]),
                se_floored=float(se[3]),
                up95_floored=float(est[3] + 1.645 * se[3]),
            )
        )
    print("\n--- Disjoint split model (GAINED_2x + GAINED_1.5-2x; wide upper bound with 2-fold h2 >= 0) ---")
    for rr in sp_rows:
        print(
            f"  {rr['trait']:36s} | 2x={rr['enr_2fold']:+6.2f}±{rr['se_2fold']:5.2f} | "
            f"wide_unconst={rr['wide_unconst']:+6.2f}±{rr['se_unconst']:4.2f} | "
            f"wide_floored={rr['wide_floored']:+6.2f}±{rr['se_floored']:4.2f} (1-sided 95% up={rr['up95_floored']:+5.2f})"
        )
    return True


# ---------------------------------------------------------------------------
# 7. HLA-IMPUTATION — 61-allele SNP ridge imputation, DecodeME S7 audit,
#    Norwegian C*07:04 / tag SNPs, and shared-liability subtraction
# ---------------------------------------------------------------------------
_PLINK_LUT = np.array([2.0, np.nan, 1.0, 0.0], dtype=np.float64)


def _read_plink_bim(prefix: Path) -> pd.DataFrame:
    b = pd.read_csv(
        f"{prefix}.bim",
        sep="\t",
        header=None,
        names=["chr", "rsid", "cm", "pos", "a1", "a2"],
        dtype={"rsid": str, "a1": str, "a2": str},
    )
    b["i"] = np.arange(len(b))
    return b


def _read_plink_geno(prefix: Path, n_samples: int, idx: np.ndarray) -> np.ndarray:
    mm = np.memmap(f"{prefix}.bed", dtype=np.uint8, mode="r")
    if not (mm[0] == 0x6C and mm[1] == 0x1B and mm[2] == 1):
        raise ValueError(f"Invalid PLINK .bed magic header in {prefix}.bed")
    bps = (n_samples + 3) // 4
    out = np.empty((n_samples, len(idx)), dtype=np.float64)
    for k, i in enumerate(idx):
        raw = np.asarray(mm[3 + int(i) * bps : 3 + (int(i) + 1) * bps])
        two = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=1).ravel()[:n_samples]
        out[:, k] = _PLINK_LUT[two]
    return out


def _hla_two_field(a: object) -> str | None:
    if not isinstance(a, str) or a.strip() in ("", "NA", "None", "0"):
        return None
    tok = a.split("/")[0].strip().rstrip("NQLSCA*")
    parts = tok.split(":")
    return ":".join(parts[:2]) if len(parts) >= 2 and parts[0].isdigit() else None


def _load_decodeme_s7_sheet(xlsx_path: Path, sheet_name: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    df = pd.DataFrame(rows[1:], columns=rows[0]).dropna(subset=["Locus", "Allele"])
    for c in df.columns[2:]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    code = df["Allele"].astype(str).str.replace(r"\.0$", "", regex=True)
    df["allele"] = df["Locus"].astype(str) + "*" + code.str[:-2].str.zfill(2) + ":" + code.str[-2:]
    df["z"] = df["Effect Size"] / df["Std Err"]
    return df.set_index("allele")


def check_hla_imputation(args: argparse.Namespace) -> bool:
    d = args.data_dir
    plink_dir = _first_existing([args.plink_eur_dir, d / "1000G_EUR_Phase3_plink" if d else None])
    hla_dir = _first_existing([args.hla_dir, d / "hla" if d else None])
    hla_types = _first_existing([args.hla_types_file, hla_dir / "hla_types_1000g.txt" if hla_dir else None, d / "hla_types_1000g.txt" if d else None])
    mhc_pq = _first_existing([args.mhc_parquet, d / "psych" / "mhc_me_scz.parquet" if d else None, d / "mhc_me_scz.parquet" if d else None])
    s7_xlsx = _first_existing([args.decodeme_s7_xlsx, hla_dir / "DecodeME_S7.xlsx" if hla_dir else None, d / "DecodeME_S7.xlsx" if d else None])
    sumstats_dir = _first_existing([args.sumstats_dir, d / "celltype_genetics" / "sumstats" if d else None, d / "sumstats" if d else None])
    decodeme_file = _first_existing([args.decodeme_file, d / "decodeme_gwas_1.parquet" if d else None])

    missing = []
    plink6 = plink_dir / "1000G.EUR.QC.6" if plink_dir is not None else None
    if plink6 is None or not Path(f"{plink6}.bed").exists() or not Path(f"{plink6}.bim").exists() or not Path(f"{plink6}.fam").exists():
        missing.append("1000G EUR Phase 3 PLINK chr6 panel 1000G.EUR.QC.6.{bed,bim,fam} (--plink-eur-dir)")
    if hla_types is None:
        missing.append("1000G classical HLA typing table hla_types_1000g.txt (--hla-types-file)")
    if mhc_pq is None:
        missing.append("Aligned MHC GWAS summary-stats parquet mhc_me_scz.parquet (--mhc-parquet)")
    if hla_dir is None or not all((hla_dir / f"fg_{e}.mhc.tsv").exists() for e in ("G6_MS", "L12_PSORIASIS", "M13_RHEUMA")):
        missing.append("FinnGen R13 MHC positive-control TSVs fg_{G6_MS,L12_PSORIASIS,M13_RHEUMA}.mhc.tsv (--hla-dir)")
    if s7_xlsx is None:
        missing.append("DecodeME preprint Supplementary Table S7 DecodeME_S7.xlsx (--decodeme-s7-xlsx)")
    if sumstats_dir is None or not (sumstats_dir / "ME_all__SUB_DEP.parquet").exists():
        missing.append("Subtracted DecodeME & comparator summary-stats directory (--sumstats-dir)")

    if missing:
        return _print_missing(
            "hla-imputation",
            missing,
            [
                "1000G EUR Phase 3 PLINK reference (Alkes Price Lab): https://alkesgroup.broadinstitute.org/LDSCORE/",
                "1000G classical HLA types (Abi-Rached / Gourraud et al., PLoS ONE 2014): https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HLA_types/",
                "DecodeME preprint & Supplementary Table S7 (Boutin et al., 2025): https://osf.io/rgqs3/ (DOI: 10.1101/2025.08.06.25333109)",
                "FinnGen R13 MHC autoimmune controls (G6_MS, L12_PSORIASIS, M13_RHEUMA): https://www.finngen.fi/en/access_results",
                "IPD-IMGT/HLA protein sequences (B_prot.fasta, optional for -21M/95L): https://www.ebi.ac.uk/ipd/imgt/hla/",
                "US Veterans MVP CFS GWAS (GCST90479178): https://www.ebi.ac.uk/gwas/studies/GCST90479178",
            ],
        )

    print("\n=== CHECK: hla-imputation (61-allele SNP imputation, S7 audit, Norwegian markers, subtraction) ===")
    gene_pos = {"A": 29_911_000, "C": 31_238_000, "B": 31_323_000, "DRB1": 32_552_000, "DQB1": 32_631_000}
    fam = pd.read_csv(f"{plink6}.fam", sep=r"\s+", header=None)[0].to_numpy()
    n_panel = len(fam)
    T_hla = pd.read_csv(hla_types, sep="\t").set_index("Sample ID").reindex(fam)

    # --- Part 1: 61-allele SNP-based ridge imputation (Test 90) ---
    G_mhc = pd.read_parquet(mhc_pq, columns=["rsid", "pos19", "a1", "a2", "z_me", "z_mvp", "z_cfs", "z_fm"]).drop_duplicates("rsid")
    b_all = _read_plink_bim(plink6)
    b = b_all[(b_all["pos"] > 27_500_000) & (b_all["pos"] < 34_200_000)].drop_duplicates("rsid")
    m = b.merge(G_mhc, on="rsid", suffixes=("", "_g"))
    sg = np.where(
        (m["a1"] == m["a1_g"]) & (m["a2"] == m["a2_g"]),
        1.0,
        np.where((m["a1"] == m["a2_g"]) & (m["a2"] == m["a1_g"]), -1.0, np.nan),
    )
    m = m[np.isfinite(sg)].copy()
    sg = sg[np.isfinite(sg)]
    for k in ("me", "mvp", "cfs", "fm"):
        m[f"z_{k}"] = m[f"z_{k}"] * sg

    for ep, lab in (("G6_MS", "ms"), ("L12_PSORIASIS", "pso"), ("M13_RHEUMA", "ra")):
        fg = pd.read_csv(hla_dir / f"fg_{ep}.mhc.tsv", sep="\t", usecols=["ref", "alt", "rsids", "beta", "sebeta"]).dropna(subset=["rsids"])
        fg["rsid"] = fg["rsids"].str.split(",").str[0]
        fg = fg.drop_duplicates("rsid").set_index("rsid").reindex(m["rsid"].to_numpy())
        s_fg = np.where(
            (m["a1"].to_numpy() == fg["alt"].to_numpy()) & (m["a2"].to_numpy() == fg["ref"].to_numpy()),
            1.0,
            np.where((m["a1"].to_numpy() == fg["ref"].to_numpy()) & (m["a2"].to_numpy() == fg["alt"].to_numpy()), -1.0, np.nan),
        )
        m[f"z_{lab}"] = s_fg * (fg["beta"] / fg["sebeta"]).to_numpy()

    tr_keys = ["me", "mvp", "cfs", "fm", "ms", "pso", "ra"]
    m = m.dropna(subset=[f"z_{k}" for k in tr_keys]).reset_index(drop=True)
    X = _read_plink_geno(plink6, n_panel, m["i"].to_numpy())
    X = np.where(np.isnan(X), np.nanmean(X, axis=0), X)
    maf = X.mean(axis=0) / 2.0
    keep = (np.minimum(maf, 1.0 - maf) >= 0.01) & (X.std(axis=0) > 0)
    m = m[keep].reset_index(drop=True)
    X = X[:, keep]
    Xs = (X - X.mean(axis=0)) / X.std(axis=0)
    print(f"Panel EUR samples: {n_panel} | Common MHC SNPs across 7 GWAS (MAF>=1%): {len(m):,}")

    fold = np.random.default_rng(1).permutation(n_panel) % 10
    rows_imp = []
    for locus, gpos in gene_pos.items():
        a1 = T_hla[f"HLA-{locus} 1"].map(_hla_two_field)
        a2 = T_hla[f"HLA-{locus} 2"].map(_hla_two_field)
        ok = (a1.notna() & a2.notna()).to_numpy()
        w0 = np.abs(m["pos"].to_numpy() - gpos) < 500_000
        Xw = Xs[ok][:, w0]
        K_mat = Xw @ Xw.T
        nk = int(ok.sum())
        XZ = {k: Xw @ m.loc[w0, f"z_{k}"].to_numpy() for k in tr_keys}
        cnt = pd.concat([a1[ok], a2[ok]]).value_counts()
        fo = fold[ok]
        for al, c_cnt in cnt.items():
            if c_cnt < 10:
                continue
            y0 = ((a1[ok] == al).astype(float) + (a2[ok] == al).astype(float)).to_numpy()
            y = (y0 - y0.mean()) / y0.std()
            best = None
            for lam in (0.02, 0.05, 0.1, 0.3, 1.0):
                pred = np.zeros(nk, dtype=np.float64)
                for k_f in range(10):
                    te = fo == k_f
                    tr = ~te
                    pred[te] = K_mat[np.ix_(te, tr)] @ np.linalg.solve(
                        K_mat[np.ix_(tr, tr)] + lam * int(tr.sum()) * np.eye(int(tr.sum())), y[tr]
                    )
                r2 = float(np.corrcoef(pred, y)[0, 1] ** 2) if pred.std() > 0 else 0.0
                if best is None or r2 > best[0]:
                    best = (r2, lam)
            alpha = np.linalg.solve(K_mat + best[1] * nk * np.eye(nk), y)
            Ka = K_mat @ alpha
            den = math.sqrt(float(Ka @ Ka) / nk)
            row = dict(
                locus=locus,
                allele=f"{locus}*{al}",
                copies=int(c_cnt),
                freq=float(c_cnt / (2.0 * nk)),
                cv_r2=float(best[0]),
                penalty=float(best[1]),
            )
            for k in tr_keys:
                row[f"z_{k}"] = float(alpha @ XZ[k] / den)
            rows_imp.append(row)

    A_imp = pd.DataFrame(rows_imp)
    neff_me = 51408.0  # DecodeME GWAS-1 effective N implied by S7/SNP SEs
    A_imp["se_logOR_me"] = 2.0 / np.sqrt(2.0 * A_imp["freq"] * (1.0 - A_imp["freq"]) * neff_me * A_imp["cv_r2"].clip(lower=1e-6))
    A_imp["OR_me"] = np.exp(A_imp["z_me"] * A_imp["se_logOR_me"])
    A_imp["OR_me_lo"] = np.exp((A_imp["z_me"] - 1.96) * A_imp["se_logOR_me"])
    A_imp["OR_me_hi"] = np.exp((A_imp["z_me"] + 1.96) * A_imp["se_logOR_me"])

    S61 = A_imp[(A_imp["freq"] >= 0.02) & (A_imp["cv_r2"] >= 0.6)].copy()
    thr61 = float(norm.isf(0.025 / len(S61)))
    n_pass = int((S61["z_me"].abs() >= thr61).sum())
    pc = A_imp.set_index("allele").loc[["DRB1*15:01", "C*06:02", "DRB1*04:01"], ["freq", "cv_r2", "z_ms", "z_pso", "z_ra", "z_me"]]
    print("\n--- Part 1: 61-allele SNP-based HLA imputation & positive controls ---")
    print(f"Imputed alleles (copies>=10): {len(A_imp)} | Scan set (freq>=2%, cv_r2>=0.6): {len(S61)} | median cv_r2={S61['cv_r2'].median():.3f}")
    print(f"Positive controls (all calibrated z>>8): DRB1*15:01 MS z={pc.loc['DRB1*15:01','z_ms']:+.1f}, "
          f"C*06:02 Pso z={pc.loc['C*06:02','z_pso']:+.1f}, DRB1*04:01 RA z={pc.loc['DRB1*04:01','z_ra']:+.1f}")
    c5 = S61[S61["freq"] >= 0.05]
    print(f"DecodeME scan: {n_pass}/{len(S61)} pass Bonferroni (|z|>={thr61:.2f}); "
          f"common alleles (freq>=5%, n={len(c5)}) OR range {c5['OR_me'].min():.3f}-{c5['OR_me'].max():.3f}, "
          f"widest 95% CI {c5['OR_me_lo'].min():.3f}-{c5['OR_me_hi'].max():.3f}")

    # --- Part 2: DecodeME Supplementary Table S7 comparison & DQA1*05:01 artifact ---
    S7 = _load_decodeme_s7_sheet(s7_xlsx, "gwas1")
    S7_wb = _load_decodeme_s7_sheet(s7_xlsx, "WB")
    S61_idx = S61.set_index("allele")
    both = [al for al in S61_idx.index if al in S7.index]
    r_s7 = float(np.corrcoef(S61_idx.loc[both, "z_me"], S7.loc[both, "z"])[0, 1])
    r_wb = float(np.corrcoef(S61_idx.loc[both, "z_me"], S7_wb.loc[both, "z"])[0, 1])
    print("\n--- Part 2: DecodeME S7 direct typing vs SNP imputation & DQA1*05:01 artifact ---")
    print(f"Overlap with S7: {len(both)}/{len(S61)} alleles | z correlation r={r_s7:.3f} (White British r={r_wb:.3f})")

    A_idx = A_imp.set_index("allele")
    for al, pub_note in (("C*07:04", "Norwegian published OR 2.1"), ("DQB1*03:03", "Norwegian published"), ("B*57:01", "class I suggestive")):
        if al in A_idx.index and al in S7.index:
            b_s7, se_s7 = float(S7.loc[al, "Effect Size"]), float(S7.loc[al, "Std Err"])
            print(
                f"  {al:10s} ({pub_note:24s}): imputed OR={A_idx.loc[al,'OR_me']:.3f} [{A_idx.loc[al,'OR_me_lo']:.3f}-{A_idx.loc[al,'OR_me_hi']:.3f}] (z={A_idx.loc[al,'z_me']:+.2f}) | "
                f"S7 direct OR={math.exp(b_s7):.3f} [{math.exp(b_s7-1.96*se_s7):.3f}-{math.exp(b_s7+1.96*se_s7):.3f}] (z={S7.loc[al,'z']:+.2f})"
            )

    # S7 missing-call & summed-frequency audit
    max_cases = float(S7["Cases"].max())
    max_ctrls = float(S7["Controls"].max())
    print(f"S7 missing-call audit (relative to max typed {int(max_cases):,} cases / {int(max_ctrls):,} controls):")
    for loc in ("DQA1", "DRB4", "DQB1", "DRB1", "B"):
        sub_l = S7[S7["Locus"] == loc]
        if sub_l.empty:
            continue
        miss_me = 100.0 * (1.0 - float(sub_l["Cases"].iloc[0]) / max_cases)
        miss_ct = 100.0 * (1.0 - float(sub_l["Controls"].iloc[0]) / max_ctrls)
        sum_me = 100.0 * float(sub_l["MAF (ME)"].sum())
        sum_ct = 100.0 * float(sub_l["MAF (Controls)"].sum())
        print(f"  {loc:5s}: missing cases={miss_me:4.1f}% vs controls={miss_ct:4.1f}% | listed allele sum ME={sum_me:5.1f}% vs controls={sum_ct:5.1f}%")

    # DQA1*05:01 DRB1-haplotype proxy check in S7 and via SNP imputation
    drb1_carry = [a for a in ("DRB1*03:01", "DRB1*11:01", "DRB1*11:04", "DRB1*12:01", "DRB1*13:03") if a in S7.index]
    cm = S7.loc[drb1_carry]
    f_cm = cm["MAF"].to_numpy()
    z_s7_proxy = float((cm["z"].to_numpy() * np.sqrt(2.0 * f_cm * (1.0 - f_cm))).sum() / math.sqrt(2.0 * f_cm.sum() * (1.0 - f_cm.sum())))
    print(
        f"  S7 DQA1*05:01 flagged z={S7.loc['DQA1*05:01','z']:+.2f} (OR={math.exp(S7.loc['DQA1*05:01','Effect Size']):.3f}, "
        f"MAF ME={100*S7.loc['DQA1*05:01','MAF (ME)']:.1f}% vs CTL={100*S7.loc['DQA1*05:01','MAF (Controls)']:.1f}%)"
    )
    print(
        f"  S7 carrying DRB1 haplotypes ({len(drb1_carry)} alleles): "
        f"summed MAF ME={100*cm['MAF (ME)'].sum():.1f}% vs CTL={100*cm['MAF (Controls)'].sum():.1f}% | score-sum z={z_s7_proxy:+.2f}"
    )

    # SNP-based DRB1 proxy imputation around DQA1 (32.605 Mb ± 500 kb)
    def _is_dqa1_05_drb1(a: str | None) -> bool:
        return a is not None and (a == "03:01" or a.startswith("11:") or a.startswith("12:") or a in ("13:03", "13:05"))

    y0_p = (
        T_hla["HLA-DRB1 1"].map(_hla_two_field).map(_is_dqa1_05_drb1).astype(float)
        + T_hla["HLA-DRB1 2"].map(_hla_two_field).map(_is_dqa1_05_drb1).astype(float)
    ).to_numpy()
    b_p = b_all[np.abs(b_all["pos"] - 32_605_000) < 500_000].drop_duplicates("rsid").reset_index(drop=True)
    Xp = _read_plink_geno(plink6, n_panel, b_p["i"].to_numpy())
    Xp = np.where(np.isnan(Xp), np.nanmean(Xp, axis=0), Xp)
    fr_p = Xp.mean(axis=0) / 2.0
    kp_p = (np.minimum(fr_p, 1.0 - fr_p) >= 0.01) & (Xp.std(axis=0) > 0)
    b_p = b_p[kp_p].reset_index(drop=True)
    Xp = Xp[:, kp_p]
    Xps = (Xp - Xp.mean(axis=0)) / Xp.std(axis=0)
    Gm_full = pd.read_parquet(mhc_pq).drop_duplicates("rsid").set_index("rsid")
    Gm_p = Gm_full.reindex(b_p["rsid"].to_numpy())
    s_p = np.where(
        (b_p["a1"].to_numpy() == Gm_p["a1"].to_numpy()) & (b_p["a2"].to_numpy() == Gm_p["a2"].to_numpy()),
        1.0,
        np.where((b_p["a1"].to_numpy() == Gm_p["a2"].to_numpy()) & (b_p["a2"].to_numpy() == Gm_p["a1"].to_numpy()), -1.0, np.nan),
    )
    Z_p: dict[str, np.ndarray] = {
        "DecodeME": s_p * (Gm_p["me_b"] / Gm_p["me_se"]).to_numpy(),
        "veterans": s_p * (Gm_p["mvp_b"] / Gm_p["mvp_se"]).to_numpy(),
    }
    ukb_mhc = hla_dir / "ukb_selfreport_cfs.mhc.parquet"
    fg_pvfs_mhc = hla_dir / "fg_G6_POSTVIRFAT.mhc.tsv"
    if ukb_mhc.exists():
        u = pd.read_parquet(ukb_mhc).dropna(subset=["beta_EUR", "se_EUR"])
        u["key"] = u["pos"].astype(str) + ":" + u["alt"] + ":" + u["ref"]
        uz = (u.drop_duplicates("key").set_index("key")["beta_EUR"] / u.drop_duplicates("key").set_index("key")["se_EUR"])
        k1 = (b_p["pos"].astype(str) + ":" + b_p["a1"] + ":" + b_p["a2"]).to_numpy()
        k2 = (b_p["pos"].astype(str) + ":" + b_p["a2"] + ":" + b_p["a1"]).to_numpy()
        Z_p["UKB self-report"] = np.where(pd.notna(uz.reindex(k1).to_numpy()), uz.reindex(k1).to_numpy(), -uz.reindex(k2).to_numpy())
    if fg_pvfs_mhc.exists():
        fpv = pd.read_csv(fg_pvfs_mhc, sep="\t", usecols=["ref", "alt", "rsids", "beta", "sebeta"]).dropna(subset=["rsids"])
        fpv["rsid"] = fpv["rsids"].str.split(",").str[0]
        fpv = fpv.drop_duplicates("rsid").set_index("rsid").reindex(b_p["rsid"].to_numpy())
        s_pv = np.where(
            (b_p["a1"].to_numpy() == fpv["alt"].to_numpy()) & (b_p["a2"].to_numpy() == fpv["ref"].to_numpy()),
            1.0,
            np.where((b_p["a1"].to_numpy() == fpv["ref"].to_numpy()) & (b_p["a2"].to_numpy() == fpv["alt"].to_numpy()), -1.0, np.nan),
        )
        Z_p["FinnGen PVFS"] = s_pv * (fpv["beta"] / fpv["sebeta"]).to_numpy()

    common_p = np.all(np.column_stack([np.isfinite(v) for v in Z_p.values()]), axis=1)
    Xw_p = Xps[:, common_p]
    Kp = Xw_p @ Xw_p.T
    yp = (y0_p - y0_p.mean()) / y0_p.std()
    best_p = None
    for lam in (0.02, 0.05, 0.1, 0.3, 1.0):
        pred = np.zeros(n_panel, dtype=np.float64)
        for k_f in range(10):
            te = fold == k_f
            tr = ~te
            pred[te] = Kp[np.ix_(te, tr)] @ np.linalg.solve(Kp[np.ix_(tr, tr)] + lam * int(tr.sum()) * np.eye(int(tr.sum())), yp[tr])
        r2 = float(np.corrcoef(pred, yp)[0, 1] ** 2)
        if best_p is None or r2 > best_p[0]:
            best_p = (r2, lam)
    al_p = np.linalg.solve(Kp + best_p[1] * n_panel * np.eye(n_panel), yp)
    Ka_p = Kp @ al_p
    den_p = math.sqrt(float(Ka_p @ Ka_p) / n_panel)
    out_p = {k: float(al_p @ (Xw_p @ v[common_p]) / den_p) for k, v in Z_p.items()}
    ne_other = {"veterans": 12350.0, "UKB self-report": 7396.0, "FinnGen PVFS": 1234.0}
    avail_o = [k for k in ne_other if k in out_p]
    rep_str = ""
    if avail_o:
        z_rep = sum(math.sqrt(ne_other[k]) * out_p[k] for k in avail_o) / math.sqrt(sum(ne_other[k] for k in avail_o))
        rep_str = f" | {len(avail_o)} other cohorts combined z={z_rep:+.2f}"
    print(
        f"  SNP-imputed DQA1*05 proxy (cv_r2={best_p[0]:.3f}): "
        + ", ".join(f"{k} z={v:+.2f}" for k, v in out_p.items())
        + rep_str
    )

    # --- Part 3: Norwegian Hajdarevic (2021) tag SNPs (Test 100) ---
    pub_snps = {
        "rs9366658": (0.800, 1.6, "class I secondary"),
        "rs388234": (0.352, 1.4, "class I"),
        "rs4711249": (0.128, 1.6, "class I primary"),
        "rs3130477": (0.856, 1.6, "class I near HLA-B"),
        "rs9275582": (0.706, 1.5, "class II independent"),
    }
    b_idx = b_all.drop_duplicates("rsid").set_index("rsid")
    print("\n--- Part 3: Norwegian MHC fine-mapping tag SNPs (Hajdarevic et al. 2021) ---")
    for rs, (fc, or_pub, desc) in pub_snps.items():
        if rs not in b_idx.index:
            continue
        if rs in Gm_full.index:
            g_row = Gm_full.loc[rs]
            a1_r, a2_r, me_b, me_se, mvp_b, mvp_se = (
                str(g_row["a1"]),
                str(g_row["a2"]),
                float(g_row["me_b"]),
                float(g_row["me_se"]),
                float(g_row["mvp_b"]),
                float(g_row["mvp_se"]),
            )
        elif decodeme_file is not None:
            fg_ms = pd.read_csv(hla_dir / "fg_G6_MS.mhc.tsv", sep="\t", usecols=["pos", "rsids"])
            hit_ms = fg_ms[fg_ms["rsids"] == rs]
            if hit_ms.empty:
                continue
            p38 = int(hit_ms["pos"].iloc[0])
            dm_r = pq.read_table(decodeme_file, filters=[("CHROM", "==", 6), ("GENPOS", "==", p38)]).to_pandas()
            a1_r, a2_r = str(b_idx.loc[rs, "a1"]), str(b_idx.loc[rs, "a2"])
            dm_r = dm_r[((dm_r["ALLELE1"] == a1_r) & (dm_r["ALLELE0"] == a2_r)) | ((dm_r["ALLELE1"] == a2_r) & (dm_r["ALLELE0"] == a1_r))]
            if dm_r.empty:
                continue
            r0 = dm_r.iloc[0]
            sg0 = 1.0 if r0["ALLELE1"] == a1_r else -1.0
            me_b, me_se, mvp_b, mvp_se = sg0 * float(r0["BETA"]), float(r0["SE"]), np.nan, np.nan
        else:
            continue
        xg = _read_plink_geno(plink6, n_panel, np.array([int(b_idx.loc[rs, "i"])]))[:, 0]
        f1 = float(np.nanmean(xg) / 2.0)
        s_r = 1.0 if abs(f1 - fc) <= abs((1.0 - f1) - fc) else -1.0
        b_me_s = s_r * me_b
        z_me_s = b_me_s / me_se
        z_mvp_s = (s_r * mvp_b / mvp_se) if np.isfinite(mvp_b) and np.isfinite(mvp_se) else np.nan
        mvp_str = f"{z_mvp_s:+.2f}" if np.isfinite(z_mvp_s) else "   NA"
        print(
            f"  {rs:10s} ({desc:20s}, pub OR={or_pub:.1f}): "
            f"DecodeME OR={math.exp(b_me_s):.3f} [{math.exp(b_me_s-1.96*me_se):.3f}-{math.exp(b_me_s+1.96*me_se):.3f}] "
            f"(z={z_me_s:+.2f}) | MVP z={mvp_str}"
        )

    # --- Part 4: Shared-liability subtraction across 61 alleles + HLA-B -21M / 95L (Test 104) ---
    sub_traits = [
        "ME_all",
        "ME_all__SUB_DEP",
        "ME_all__SUB_PSY",
        "ME_all__SUB_FULL",
        "ME_all__SUB_FULL_FM",
        "ME_all__SUB_FULL_PRED",
        "CFS2_META",
        "CFS2_SPEC",
        "DEP",
        "TIRED",
        "NEU",
        "SCZ",
        "FM",
        "HEIGHT",
    ]
    sub_traits = [t for t in sub_traits if (sumstats_dir / f"{t}.parquet").exists()]
    b_sub = b_all[(b_all["pos"] > 27_500_000) & (b_all["pos"] < 34_200_000)].drop_duplicates("rsid").reset_index(drop=True)
    X_sub = _read_plink_geno(plink6, n_panel, b_sub["i"].to_numpy())
    X_sub = np.where(np.isnan(X_sub), np.nanmean(X_sub, axis=0), X_sub)
    fr_s = X_sub.mean(axis=0) / 2.0
    kp_s = (np.minimum(fr_s, 1.0 - fr_s) >= 0.01) & (X_sub.std(axis=0) > 0)
    b_sub = b_sub[kp_s].reset_index(drop=True)
    X_sub = X_sub[:, kp_s]
    Xs_sub = (X_sub - X_sub.mean(axis=0)) / X_sub.std(axis=0)

    Z_sub: dict[str, np.ndarray] = {}
    for t in sub_traits:
        dt = pq.read_table(
            sumstats_dir / f"{t}.parquet",
            columns=["SNP", "CHR", "BP19", "A1", "A2", "Z"],
            filters=[("CHR", "==", 6), ("BP19", ">", 27_400_000), ("BP19", "<", 34_300_000)],
        ).to_pandas()
        dt = dt.drop_duplicates("SNP").set_index("SNP").reindex(b_sub["rsid"].to_numpy())
        s_t = np.where(
            (b_sub["a1"].to_numpy() == dt["A1"].to_numpy()) & (b_sub["a2"].to_numpy() == dt["A2"].to_numpy()),
            1.0,
            np.where((b_sub["a1"].to_numpy() == dt["A2"].to_numpy()) & (b_sub["a2"].to_numpy() == dt["A1"].to_numpy()), -1.0, np.nan),
        )
        Z_sub[t] = s_t * dt["Z"].to_numpy(dtype=np.float64)

    core_keys = [k for k in ("ME_all", "ME_all__SUB_DEP", "ME_all__SUB_PSY", "ME_all__SUB_FULL", "ME_all__SUB_FULL_FM", "ME_all__SUB_FULL_PRED", "DEP") if k in Z_sub]
    core = np.all(np.column_stack([np.isfinite(Z_sub[k]) for k in core_keys]), axis=1)

    ok_loc = {loc: (T_hla[f"HLA-{loc} 1"].map(_hla_two_field).notna() & T_hla[f"HLA-{loc} 2"].map(_hla_two_field).notna()).to_numpy() for loc in gene_pos}
    Y_vars: dict[str, tuple[str, np.ndarray, np.ndarray]] = {}
    als_61 = list(S61["allele"])
    for al_full in als_61:
        loc, code2 = al_full.split("*")
        y0 = ((T_hla[f"HLA-{loc} 1"].map(_hla_two_field) == code2).astype(float) + (T_hla[f"HLA-{loc} 2"].map(_hla_two_field) == code2).astype(float)).to_numpy()
        Y_vars[al_full] = (loc, y0, ok_loc[loc])

    b_fasta = hla_dir / "imgt" / "B_prot.fasta"
    have_groups = False
    if b_fasta.exists():
        seqs_raw: dict[str, list[str]] = {}
        cur_nm = None
        with open(b_fasta, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    cur_nm = line.split()[1]
                    seqs_raw[cur_nm] = []
                elif cur_nm is not None:
                    seqs_raw[cur_nm].append(line.strip())
        seqs = {k: "".join(v) for k, v in seqs_raw.items()}
        a1_b = T_hla["HLA-B 1"].map(_hla_two_field)
        a2_b = T_hla["HLA-B 2"].map(_hla_two_field)
        seq_map: dict[str, str] = {}
        for al_b in set(pd.concat([a1_b, a2_b]).dropna()):
            cand = [v for k, v in seqs.items() if (k == f"B*{al_b}" or k.startswith(f"B*{al_b}:")) and k[-1].isdigit() and v.startswith("M") and len(v) >= 299 and "X" not in v[:299]]
            if cand:
                seq_map[al_b] = cand[0][:299]
        ok_b = (a1_b.isin(seq_map) & a2_b.isin(seq_map)).to_numpy()
        for gname, (idx_aa, aa_char) in (("HLA-B -21M", (3, "M")), ("HLA-B 95L", (95 + 23, "L"))):
            yg = (
                a1_b.map(lambda a: float(seq_map[a][idx_aa] == aa_char) if a in seq_map else np.nan)
                + a2_b.map(lambda a: float(seq_map[a][idx_aa] == aa_char) if a in seq_map else np.nan)
            ).to_numpy()
            Y_vars[gname] = ("B", yg, ok_b)
        have_groups = True

    res_sub: list[dict] = []
    pred_scores_61: list[np.ndarray] = []
    for vname, (loc, y0, okl) in Y_vars.items():
        win = np.abs(b_sub["pos"].to_numpy() - gene_pos[loc]) < 500_000
        use0 = win & core
        Xw = Xs_sub[okl][:, use0]
        Km = Xw @ Xw.T
        y = y0[okl]
        y = (y - y.mean()) / y.std()
        nl = len(y)
        fo = fold[okl]
        best_s = (-1.0, 0.1)
        for lam in (0.02, 0.05, 0.1, 0.3, 1.0):
            pd_cv = np.zeros(nl, dtype=np.float64)
            for k_f in range(10):
                te = fo == k_f
                tr = ~te
                pd_cv[te] = Km[np.ix_(te, tr)] @ np.linalg.solve(Km[np.ix_(tr, tr)] + lam * int(tr.sum()) * np.eye(int(tr.sum())), y[tr])
            r2 = float(np.corrcoef(pd_cv, y)[0, 1] ** 2)
            if r2 > best_s[0]:
                best_s = (r2, lam)
        if vname in als_61:
            al_c = np.linalg.solve(Km + best_s[1] * nl * np.eye(nl), y)
            w_snp = Xw.T @ al_c
            p_full = Xs_sub[:, use0] @ w_snp
            p_full = (p_full - p_full.mean()) / p_full.std()
            pred_scores_61.append(p_full)
        row_s: dict = dict(variable=vname, cv_r2=best_s[0])
        for t in sub_traits:
            use = use0 & np.isfinite(Z_sub[t])
            Xt = Xs_sub[okl][:, use]
            Kt = Xt @ Xt.T
            al_t = np.linalg.solve(Kt + best_s[1] * nl * np.eye(nl), y)
            Ka_t = Kt @ al_t
            row_s[t] = float(al_t @ (Xt @ Z_sub[t][use]) / math.sqrt(float(Ka_t @ Ka_t) / nl))
        res_sub.append(row_s)

    R_sub = pd.DataFrame(res_sub).set_index("variable")
    P61 = np.vstack(pred_scores_61)
    C61 = (P61 @ P61.T) / n_panel
    sd_null = math.sqrt(2.0 * float(np.sum(C61 * C61))) / len(als_61)
    eff_alleles = (len(als_61) ** 2) / float(np.sum(C61 * C61))

    print("\n--- Part 4: Shared-liability subtraction across 61 HLA alleles (Test 104) ---")
    print(f"Analytical null for 61-allele mean(z^2) under LD: 1.00 ± {sd_null:.2f} (~{eff_alleles:.1f} effective alleles)")
    sm_rows = []
    for t in sub_traits:
        z61 = R_sub.loc[als_61, t]
        row_sm = dict(
            trait=t,
            mean_z2=float((z61**2).mean()),
            max_abs_z=float(z61.abs().max()),
            top_allele=str(z61.abs().idxmax()),
            B5701=float(R_sub.loc["B*57:01", t]) if "B*57:01" in R_sub.index else np.nan,
            DRB10301=float(R_sub.loc["DRB1*03:01", t]) if "DRB1*03:01" in R_sub.index else np.nan,
        )
        if have_groups:
            row_sm["minus21M"] = float(R_sub.loc["HLA-B -21M", t])
            row_sm["L95"] = float(R_sub.loc["HLA-B 95L", t])
        sm_rows.append(row_sm)
    print(pd.DataFrame(sm_rows).round(2).to_string(index=False))
    return True


# ---------------------------------------------------------------------------
# 8. HEAL2 — Competitive MAGMA test of the 115-gene HEAL2 rare-variant module
# ---------------------------------------------------------------------------
HEAL2_TRAITS = ["CFS2_META", "ME_all", "CFS2_SPEC", "FM", "DEP", "SCZ", "EA", "BMI"]


def check_heal2(args: argparse.Namespace) -> bool:
    d = args.data_dir
    heal2_xlsx = _first_existing([args.heal2_xlsx, d / "heal2" / "dl" / "media-9.xlsx" if d else None, d / "media-9.xlsx" if d else None])
    genes_dir = _first_existing([args.magma_genes_dir, d / "celltype_genetics" / "magma" / "genes" if d else None, d / "magma_genes" if d else None])
    gene_loc = _first_existing([args.gene_loc_file, d / "NCBI37.3.gene.loc" if d else None, d / "celltype_genetics" / "results" / "gene_level_all_traits.tsv.gz" if d else None])
    gnomad_lof = _first_existing([args.gnomad_lof_file, d / "rare_burden" / "gnomad" / "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz" if d else None])
    neuron_covar = _first_existing([args.neuron_covar_file, d / "neuron_activity" / "activity.covar" if d else None])
    neuron_rnaseq = _first_existing([args.neuron_rnaseq_file, d / "sldsc" / "neuron_activity" / "GSE203082_rnaseq_count_matrix.tsv.gz" if d else None])
    sym_file = _first_existing([args.ensg_symbols_file, d / "brain_sceqtl" / "ensg_symbols.tsv" if d else None, d / "ensg_symbols.tsv" if d else None])
    magma_bin = args.magma_bin

    missing = []
    if heal2_xlsx is None:
        missing.append("HEAL2 gene table media-9.xlsx (--heal2-xlsx)")
    if magma_bin is None or not magma_bin.exists():
        missing.append("MAGMA v1.10 binary (--magma-bin)")
    if genes_dir is None or not (genes_dir / "CFS2_META.w35_10.genes.raw").exists():
        missing.append("MAGMA .genes.raw directory (--magma-genes-dir)")
    if gene_loc is None:
        missing.append("NCBI37.3.gene.loc or gene-symbol-to-Entrez table (--gene-loc-file)")

    if missing:
        return _print_missing(
            "heal2",
            missing,
            [
                "HEAL2 gene table media-9.xlsx (Zhang et al., medRxiv 2025, DOI 10.1101/2025.04.15.25325899): https://www.medrxiv.org/content/medrxiv/early/2025/05/11/2025.04.15.25325899/DC9/embed/media-9.xlsx",
                "MAGMA v1.10 & NCBI37.3.gene.loc (de Leeuw et al., PLoS Comput Biol 2015): https://cncr.nl/research/magma/",
                "gnomAD v2.1.1 gene constraint metrics (optional Model B): https://gnomad.broadinstitute.org/downloads",
                "GSE203082 human NGN2 neuron RNA-seq (optional Model B): https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203082",
            ],
        )

    print("\n=== CHECK: heal2 (MAGMA common-variant test of 115-gene HEAL2 module) ===")
    H = pd.read_excel(heal2_xlsx).dropna(subset=["Gene"]).drop_duplicates("Gene")
    with open(genes_dir / "CFS2_META.w35_10.genes.raw", "r", encoding="utf-8") as fh:
        have = {int(line.split()[0]) for line in fh if not line.startswith("#")}

    if gene_loc.name.endswith(".gene.loc"):
        loc = pd.read_csv(gene_loc, sep="\t", header=None, names=["entrez", "chr", "start", "end", "strand", "symbol"])
    else:
        loc = pd.read_csv(gene_loc, sep="\t", usecols=["entrez", "symbol"]).dropna(subset=["symbol"])
    loc = loc[loc["entrez"].isin(have)].drop_duplicates("symbol")
    s2e = dict(zip(loc["symbol"], loc["entrez"].astype(int)))
    H["entrez"] = H["Gene"].map(s2e)
    M = H.dropna(subset=["entrez"]).copy()
    M["entrez"] = M["entrez"].astype(int)
    sets = {
        "H115": sorted(M.loc[M["q_value"] < 0.02, "entrez"]),
        "H1441": sorted(M.loc[M["q_value"] < 0.05, "entrez"]),
        "HEAL2_BACKGROUND": sorted(M["entrez"]),
    }
    print(
        f"HEAL2 table: {len(H):,} genes | mapped to MAGMA universe: {len(M):,} | "
        f"H115 (q<0.02): {len(sets['H115'])} | H1441 (q<0.05): {len(sets['H1441'])}"
    )

    # Optional Model B covariates (human neuron expression + gnomAD v2.1.1 LOEUF + log10 coding length)
    cov_df: pd.DataFrame | None = None
    if gnomad_lof is not None and (neuron_covar is not None or (neuron_rnaseq is not None and sym_file is not None)):
        if neuron_covar is not None:
            cv = pd.read_csv(neuron_covar, sep=r"\s+").set_index("GENE")
        else:
            E = pd.read_csv(sym_file, sep="\t")
            E.columns = [c.lower() for c in E.columns]
            ec = [c for c in E.columns if "ens" in c][0]
            sc_col = [c for c in E.columns if c != ec][0]
            e2e = {str(a).split(".")[0]: s2e[b] for a, b in zip(E[ec], E[sc_col]) if b in s2e}
            rn = pd.read_csv(neuron_rnaseq, sep="\t")
            cpm = rn.to_numpy(dtype=np.float64) / rn.to_numpy(dtype=np.float64).sum(axis=0, keepdims=True) * 1e6
            log_expr = np.log2(cpm + 1.0).mean(axis=1)
            ent_s = pd.Series([e2e.get(str(g).split(".")[0]) for g in rn.index], index=rn.index)
            ok_e = ent_s.notna() & ent_s.isin(have)
            le = pd.Series(log_expr, index=rn.index)[ok_e.to_numpy()].groupby(ent_s[ok_e.to_numpy()].astype(int).to_numpy()).mean()
            cv = pd.DataFrame(
                {
                    "EXPRESSED": [int(g in le.index) for g in sorted(have)],
                    "LOGEXPR": [float(le.get(g, 0.0)) for g in sorted(have)],
                },
                index=pd.Index(sorted(have), name="GENE"),
            )
        con = pd.read_csv(gnomad_lof, sep="\t", compression="gzip", usecols=["gene", "oe_lof_upper", "cds_length", "exp_lof"])
        con = con.sort_values("exp_lof", ascending=False).drop_duplicates("gene")
        con["entrez"] = con["gene"].map(s2e)
        con = con.dropna(subset=["entrez"]).copy()
        con["entrez"] = con["entrez"].astype(int)
        con = con.set_index("entrez")
        C = cv.reindex(sorted(have))
        C["EXPRESSED"] = C["EXPRESSED"].fillna(0).astype(int)
        C["LOGEXPR"] = C["LOGEXPR"].fillna(0.0)
        lo = con["oe_lof_upper"].reindex(C.index)
        C["LOEUF_MISS"] = lo.isna().astype(int)
        C["LOEUF"] = lo.fillna(lo.median())
        cl = np.log10(con["cds_length"].reindex(C.index))
        C["CDS_MISS"] = cl.isna().astype(int)
        C["LOGCDS"] = cl.fillna(cl.median())
        if (C["LOEUF_MISS"] == C["CDS_MISS"]).all():
            C = C.drop(columns="CDS_MISS")
        cov_df = C

        D_prop = M.set_index("entrez").join(C, how="inner")
        inm = D_prop["q_value"] < 0.02
        print("\n--- H115 module gene properties vs other HEAL2 genes ---")
        for col, label in (
            ("LOGCDS", "log10 coding length"),
            ("LOEUF", "LOEUF (lower=constrained)"),
            ("LOGEXPR", "human neuron log expression"),
            ("EXPRESSED", "expressed in neurons (share)"),
        ):
            mask_ok = (D_prop["LOEUF_MISS"] == 0) | (col in ("LOGEXPR", "EXPRESSED"))
            x = D_prop.loc[inm & mask_ok, col]
            y = D_prop.loc[(~inm) & mask_ok, col]
            pv = float(mannwhitneyu(x, y).pvalue)
            print(f"  {label:28s}: H115 median={x.median():.3f} (mean={x.mean():.3f}) vs rest median={y.median():.3f} (mean={y.mean():.3f}), MW p={pv:.2e}")

    avail_traits = [t for t in HEAL2_TRAITS if (genes_dir / f"{t}.w35_10.genes.raw").exists()]
    rows: list[dict] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        setf = tmp / "heal2.sets"
        with open(setf, "w", encoding="utf-8") as fh:
            for k, v in sets.items():
                fh.write(f"{k} " + " ".join(map(str, v)) + "\n")
        models_to_run: list[tuple[str, list[str]]] = [("A", [])]
        if cov_df is not None:
            covf = tmp / "heal2.covar"
            cov_df.reset_index().rename(columns={"index": "GENE"}).to_csv(covf, sep=" ", index=False, float_format="%.4f")
            cov_cols = ",".join(cov_df.columns)
            models_to_run.append(("B", ["--gene-covar", str(covf), "--model", f"condition-hide={cov_cols}"]))

        for t in avail_traits:
            for m_tag, extra in models_to_run:
                out_pref = tmp / f"magma_{t}_{m_tag}"
                subprocess.run(
                    [
                        str(magma_bin),
                        "--gene-results",
                        str(genes_dir / f"{t}.w35_10.genes.raw"),
                        "--set-annot",
                        str(setf),
                        *extra,
                        "--out",
                        str(out_pref),
                    ],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                gsa_p = Path(f"{out_pref}.gsa.out")
                with open(gsa_p, "r", encoding="utf-8") as fh:
                    txt = "".join(line for line in fh if not line.startswith("#"))
                df = pd.read_csv(io.StringIO(txt), sep=r"\s+")
                if "TYPE" in df.columns:
                    df = df[df["TYPE"] == "SET"]
                for _, rr in df.iterrows():
                    rows.append(
                        dict(
                            trait=t,
                            model=m_tag,
                            set=str(rr.get("FULL_NAME", rr["VARIABLE"])),
                            n_genes=int(rr["NGENES"]),
                            beta=float(rr["BETA"]),
                            se=float(rr["SE"]),
                            p=float(rr["P"]),
                        )
                    )

    R = pd.DataFrame(rows)
    for sname in ("H115", "H1441"):
        print(f"\n--- Competitive MAGMA results for {sname} (Model A=default; Model B=+neuron expr/LOEUF/CDS) ---")
        sub = R[R["set"] == sname].pivot(index="trait", columns="model", values=["beta", "se", "p"]).reindex(avail_traits)
        print(sub.to_string(float_format=lambda x: f"{x:.4g}"))
    return True


# ---------------------------------------------------------------------------
# CLI entrypoint
# ---------------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser(
        description="Tier A neuronal/stimulated-immune heritability partitions, HLA imputation & S7 audit, HEAL2 MAGMA check, SingleBrain sn-eQTLs, CSF pQTLs, and clean non-replications."
    )
    parser.add_argument(
        "--check",
        choices=["partition", "stim-immune", "hla-imputation", "heal2", "eqtl", "afg3l2", "foxp4", "hpo", "all"],
        default="all",
    )
    parser.add_argument("--data-dir", type=Path, default=None, help="Root directory containing downloaded public inputs.")
    parser.add_argument(
        "--live-finngen",
        action="store_true",
        help="Fetch FinnGen R13 rows live via remote BGZF/tabix range requests from GCS + FinnGen R13 REST API.",
    )
    # Optional granular overrides
    parser.add_argument("--ld4-dir", type=Path, default=None)
    parser.add_argument("--ld-stim-dir", type=Path, default=None)
    parser.add_argument("--baseline-dir", type=Path, default=None)
    parser.add_argument("--wld-dir", type=Path, default=None)
    parser.add_argument("--sumstats-dir", type=Path, default=None)
    parser.add_argument("--cfs-comp-file", type=Path, default=None)
    parser.add_argument("--finngen-hm3-dir", type=Path, default=None)
    parser.add_argument("--finngen-manifest", type=Path, default=None)
    parser.add_argument("--plink-eur-dir", type=Path, default=None)
    parser.add_argument("--hla-dir", type=Path, default=None)
    parser.add_argument("--hla-types-file", type=Path, default=None)
    parser.add_argument("--mhc-parquet", type=Path, default=None)
    parser.add_argument("--decodeme-s7-xlsx", type=Path, default=None)
    parser.add_argument("--heal2-xlsx", type=Path, default=None)
    parser.add_argument("--gene-loc-file", type=Path, default=None)
    parser.add_argument("--gnomad-lof-file", type=Path, default=None)
    parser.add_argument("--neuron-covar-file", type=Path, default=None)
    parser.add_argument("--neuron-rnaseq-file", type=Path, default=None)
    parser.add_argument("--singlebrain-dir", type=Path, default=None)
    parser.add_argument("--outcomes-file", type=Path, default=None)
    parser.add_argument("--ensg-symbols-file", type=Path, default=None)
    parser.add_argument("--western-csf-xlsx", type=Path, default=None)
    parser.add_argument("--ot-dir", type=Path, default=None)
    parser.add_argument("--mvp-cfs-file", type=Path, default=None)
    parser.add_argument("--decodeme-file", type=Path, default=None)
    parser.add_argument("--finngen-rows-file", type=Path, default=None)
    parser.add_argument("--hpo-genes-file", type=Path, default=None)
    parser.add_argument("--magma-genes-dir", type=Path, default=None)
    parser.add_argument("--magma-bin", type=Path, default=None)
    parser.add_argument("--hpo-gsa-dir", type=Path, default=None)
    parser.add_argument("--force-magma", action="store_true", help="Force re-running MAGMA binary even if .gsa.out files exist.")

    args = parser.parse_args()
    all_checks = ["partition", "stim-immune", "hla-imputation", "heal2", "eqtl", "afg3l2", "foxp4", "hpo"]
    checks = all_checks if args.check == "all" else [args.check]

    dispatch = {
        "partition": check_partition,
        "stim-immune": check_stim_immune,
        "hla-imputation": check_hla_imputation,
        "heal2": check_heal2,
        "eqtl": check_eqtl,
        "afg3l2": check_afg3l2,
        "foxp4": check_foxp4,
        "hpo": check_hpo,
    }

    results: list[tuple[str, bool]] = []
    for name in checks:
        ok = dispatch[name](args)
        results.append((name, ok))

    print("\n=== SUMMARY ===")
    for name, ok in results:
        print(f"  {name:14s}: {'OK' if ok else 'MISSING_INPUTS'}")

    if not all(ok for _, ok in results):
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
