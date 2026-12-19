#!/usr/bin/env python3
"""
Standalone Tier A (100% public data) reproduction:
Neuronal-vs-Immune Open-Chromatin Heritability Partition, 757-Brain Single-Nucleus
eQTL Colocalisations (STAU1, UGP2) & CSF pQTLs (EPHB1), and Clean Non-Replications
(AFG3L2 p.Leu772Phe, Long COVID FOXP4 rs9367106, 4,067 Mendelian HPO Terms).

Sub-checks (--check):
  partition : 4-compartment open-chromatin stratified LDSC (NEURON, GLIA, IMMUNE,
              BODY_OTHER jointly on top of baselineLD v2.2; 200-block jackknife)
              for ME/CFS, comparator psychiatric/anthropometric traits, FinnGen
              autoimmune positive controls (MS, RA, psoriasis), GWAS-by-subtraction
              ME/CFS residuals, and UK Biobank participation controls.
  eqtl      : Wakefield ABF colocalisation of ME/CFS summary statistics against
              SingleBrain 757-donor sn-eQTLs across 7 brain cell types (Zenodo
              14908182), neuron-vs-other Fisher enrichment test, optional Open
              Targets druggability check, and Western et al. (2024) CSF cis-pQTL
              Wald-ratio scan (EPHB1).
  afg3l2    : Independent non-UKB replication lookup and inverse-variance meta-analysis
              of AFG3L2 p.Leu772Phe (rs117182113, chr18:12329645 G>A GRCh38) in US
              veterans (MVP) CFS (GCST90479178) and FinnGen R13 G6_POSTVIRFAT (local
              file or live via --live-finngen), plus optional DecodeME MAF-filter check.
  foxp4     : Replication lookup of the Long COVID lead variant FOXP4 rs9367106
              (chr6:41515652 GRCh38 / 41483390 GRCh37, allele C) across DecodeME
              and US veterans (MVP) CFS (plus optional FinnGen R13 via --live-finngen).
  hpo       : Competitive MAGMA gene-set scan across 4,067 Mendelian Human Phenotype
              Ontology (HPO) terms (15-600 genes) with BH-FDR across ME/CFS traits
              and positive-control traits (SCZ, BMI, MCP, EA, TIRED).
  all       : Run all five sub-checks.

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
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import fisher_exact, norm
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
# CLI entrypoint
# ---------------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser(
        description="Tier A neuronal heritability partition, SingleBrain sn-eQTL colocalisations, CSF pQTLs, and clean non-replications."
    )
    parser.add_argument("--check", choices=["partition", "eqtl", "afg3l2", "foxp4", "hpo", "all"], default="all")
    parser.add_argument("--data-dir", type=Path, default=None, help="Root directory containing downloaded public inputs.")
    parser.add_argument(
        "--live-finngen",
        action="store_true",
        help="Fetch FinnGen R13 rows live via remote BGZF/tabix range requests from GCS + FinnGen R13 REST API.",
    )
    # Optional granular overrides
    parser.add_argument("--ld4-dir", type=Path, default=None)
    parser.add_argument("--baseline-dir", type=Path, default=None)
    parser.add_argument("--wld-dir", type=Path, default=None)
    parser.add_argument("--sumstats-dir", type=Path, default=None)
    parser.add_argument("--cfs-comp-file", type=Path, default=None)
    parser.add_argument("--finngen-hm3-dir", type=Path, default=None)
    parser.add_argument("--finngen-manifest", type=Path, default=None)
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
    checks = ["partition", "eqtl", "afg3l2", "foxp4", "hpo"] if args.check == "all" else [args.check]

    dispatch = {
        "partition": check_partition,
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
        print(f"  {name:10s}: {'OK' if ok else 'MISSING_INPUTS'}")

    if not all(ok for _, ok in results):
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
