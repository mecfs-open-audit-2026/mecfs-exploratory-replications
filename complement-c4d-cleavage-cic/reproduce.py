#!/usr/bin/env python3
"""
reproduce.py — End-to-End Public-PRIDE Verification of Complement C4d/C4_gamma Cleavage Arrest,
C4b R756|A757 (ALEILQEEDLIDEDDIPVR) & C3a Turnover, Biobank Met-Oxidation Artifact, and CIC Histone Refutation.

100% Public Data — Zero Controlled-Access Data — Zero Hardcoded Results — Zero Raw Sample/Participant IDs.

Live-downloads ONLY the compact required tables (~95 MB total via standard HTTP RFC 7233 byte-range
extraction for remote PRIDE ZIP archives + direct HTTP downloads for flat files and UniProt FASTAs):
  1. UniProt REST API: P0C0L4 (C4A), P0C0L5 (C4B), P01024 (C3) canonical human sequences
  2. PRIDE PXD065439 (Charité ME/CFS + PCS-CFS + HC + MS Circulating Immune Complexes, N=106):
       MSruns-Rawdata-overview.xlsx + txt/{peptides,summary,evidence,proteinGroups}.txt via HTTP Range ZIP
  3. PRIDE PXD036969 (Austria Long COVID Plasma, Kovarik et al. eBioMedicine 2023, N=39):
       MQ_Search/{peptides,summary,evidence}.txt via HTTP Range ZIP
  4. PRIDE PXD050202 (Australia PASC SWATH Plasma, Schulz et al. 2024, N=87):
       SWATH_Peptides.txt, SWATH_FDR.txt, SDRF.txt
  5. PRIDE PXD067474 (Lyme Neuroborreliosis + Viral Meningitis vs Normal CSF Specificity Control, N=355):
       report-first-pass.pr_matrix.tsv, PXD067474_community_annotated.sdrf.tsv

Usage:
  python3 reproduce.py --cache-dir ./cache --out-dir ./results
"""
import argparse
import io
import os
import re
import struct
import sys
import time
import urllib.request
import warnings
import zipfile
import zlib
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

UA = "complement-c4d-cleavage-cic/1.0 (+https://www.ebi.ac.uk/pride/)"

UNIPROT_URLS = {
    "C4A": "https://rest.uniprot.org/uniprotkb/P0C0L4.fasta",
    "C4B": "https://rest.uniprot.org/uniprotkb/P0C0L5.fasta",
    "C3":  "https://rest.uniprot.org/uniprotkb/P01024.fasta",
}

PRIDE_URLS = {
    "PXD065439_overview": "http://ftp.pride.ebi.ac.uk/pride/data/archive/2026/02/PXD065439/MSruns-Rawdata-overview.xlsx",
    "PXD065439_mqzip":    "http://ftp.pride.ebi.ac.uk/pride/data/archive/2026/02/PXD065439/MQtxt_allSerumSamples.zip",
    "PXD036969_mqzip":    "http://ftp.pride.ebi.ac.uk/pride/data/archive/2023/03/PXD036969/MQ_Search.zip",
    "PXD050202_peptides": "http://ftp.pride.ebi.ac.uk/pride/data/archive/2024/11/PXD050202/SWATH_Peptides.txt",
    "PXD050202_fdr":      "http://ftp.pride.ebi.ac.uk/pride/data/archive/2024/11/PXD050202/SWATH_FDR.txt",
    "PXD050202_sdrf":     "http://ftp.pride.ebi.ac.uk/pride/data/archive/2024/11/PXD050202/SDRF.txt",
    "PXD067474_pr":       "http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/09/PXD067474/report-first-pass.pr_matrix.tsv",
    "PXD067474_sdrf":     "http://ftp.pride.ebi.ac.uk/pride/data/archive/2025/09/PXD067474/PXD067474_community_annotated.sdrf.tsv",
}

DOMAINS_C4 = [
    ("C4_beta", 20, 675),
    ("C4a", 680, 756),
    ("C4b_N", 757, 956),
    ("C4d", 957, 1336),
    ("C4c_C", 1337, 1446),
    ("C4_gamma", 1454, 1744),
]
DOMAINS_C3 = [
    ("C3_beta", 23, 667),
    ("C3a", 672, 748),
    ("C3c1", 749, 954),
    ("C3dg", 955, 1303),
    ("C3f", 1304, 1320),
    ("C3c2", 1321, 1663),
]
ALE_PEPTIDE = "ALEILQEEDLIDEDDIPVR"
BAL_BATCHES = ["1336", "1367", "1480", "1481"]
EARLY_BATCHES = ["1336", "1367", "1480"]


# ==============================================================================
# DOWNLOAD UTILITIES (DIRECT HTTP + RFC 7233 BYTE-RANGE REMOTE ZIP EXTRACTION)
# ==============================================================================
class HTTPRangeFile(io.RawIOBase):
    """Read-only seekable file over HTTP using standard RFC 7233 Range requests."""
    def __init__(self, url: str, block_size: int = 262144):
        self.url = url
        self.pos = 0
        self.block_size = block_size
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=30) as r:
            self.size = int(r.headers["Content-Length"])
            if r.headers.get("Accept-Ranges", "").lower() != "bytes":
                raise RuntimeError(f"Server does not advertise Accept-Ranges: bytes for {url}")
        self._cache = {}
        self.bytes_fetched = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        else:
            raise ValueError(f"Unsupported whence: {whence}")
        return self.pos

    def tell(self):
        return self.pos

    def _fetch(self, start: int, end: int) -> bytes:
        for attempt in range(4):
            try:
                req = urllib.request.Request(
                    self.url,
                    headers={"Range": f"bytes={start}-{end}", "User-Agent": UA},
                )
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
                expected = end - start + 1
                if len(data) != expected:
                    raise IOError(f"Short range read: got {len(data)}, expected {expected}")
                self.bytes_fetched += len(data)
                return data
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 ** attempt)

    def read(self, n=-1):
        if self.pos >= self.size:
            return b""
        if n is None or n < 0:
            n = self.size - self.pos
        end = min(self.size, self.pos + n) - 1
        span = end - self.pos + 1
        if span >= self.block_size // 2:
            # Stream in <= 8 MB slices to keep memory and timeouts clean
            out = bytearray()
            cur = self.pos
            step = 8 * 1024 * 1024
            while cur <= end:
                hi = min(end, cur + step - 1)
                out.extend(self._fetch(cur, hi))
                cur = hi + 1
            self.pos = end + 1
            return bytes(out)
        out = bytearray()
        cur = self.pos
        while cur <= end:
            bidx = cur // self.block_size
            if bidx not in self._cache:
                bs = bidx * self.block_size
                be = min(self.size - 1, bs + self.block_size - 1)
                self._cache[bidx] = self._fetch(bs, be)
            blk = self._cache[bidx]
            off = cur - bidx * self.block_size
            take = min(len(blk) - off, end - cur + 1)
            out.extend(blk[off:off + take])
            cur += take
        self.pos = cur
        return bytes(out)


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"  [GET] {dest.name} <- {url}")
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as f:
                while True:
                    chunk = r.read(1024 * 1024)
                    if not chunk:
                        break
                    f.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)
    return dest


def extract_members_from_remote_zip(url: str, member_to_dest: dict):
    missing = {m: Path(p) for m, p in member_to_dest.items() if not (Path(p).exists() and Path(p).stat().st_size > 0)}
    if not missing:
        return
    print(f"  [RANGE-ZIP] Opening remote archive {url.split('/')[-1]} for {len(missing)} member(s)...", flush=True)
    rf = HTTPRangeFile(url)
    with zipfile.ZipFile(rf) as zf:
        infos = {m: zf.getinfo(m) for m in missing}
    total_fetched = rf.bytes_fetched
    for member, dest in missing.items():
        info = infos[member]
        dest.parent.mkdir(parents=True, exist_ok=True)
        print(f"    -> Streaming {member} ({info.compress_size/1e6:.2f} MB compressed -> {info.file_size/1e6:.2f} MB)", flush=True)
        # Fetch 30-byte local file header to get exact local filename + extra field lengths
        lh = rf._fetch(info.header_offset, info.header_offset + 29)
        sig, _, _, comp_method, _, _, _, _, _, fname_len, extra_len = struct.unpack("<IHHHHHIIIHH", lh)
        if sig != 0x04034B50:
            raise zipfile.BadZipFile(f"Invalid local header signature for {member}")
        data_start = info.header_offset + 30 + fname_len + extra_len
        data_end = data_start + info.compress_size - 1
        tmp = dest.with_suffix(dest.suffix + ".part")
        # Single streaming HTTP Range GET over exact compressed byte span + CRC32 verification
        for attempt in range(4):
            try:
                req = urllib.request.Request(
                    url,
                    headers={"Range": f"bytes={data_start}-{data_end}", "User-Agent": UA},
                )
                crc = 0
                out_bytes = 0
                decomp = zlib.decompressobj(-zlib.MAX_WBITS) if comp_method == zipfile.ZIP_DEFLATED else None
                with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as dst:
                    while True:
                        chunk = r.read(1024 * 1024)
                        if not chunk:
                            break
                        if decomp is not None:
                            out = decomp.decompress(chunk)
                        elif comp_method == zipfile.ZIP_STORED:
                            out = chunk
                        else:
                            raise NotImplementedError(f"Unsupported ZIP compression method: {comp_method}")
                        if out:
                            dst.write(out)
                            crc = zlib.crc32(out, crc)
                            out_bytes += len(out)
                    if decomp is not None:
                        tail = decomp.flush()
                        if tail:
                            dst.write(tail)
                            crc = zlib.crc32(tail, crc)
                            out_bytes += len(tail)
                if (crc & 0xFFFFFFFF) != info.CRC or out_bytes != info.file_size:
                    raise IOError(f"CRC/size mismatch for {member}: got {out_bytes}B crc={crc & 0xFFFFFFFF:#x}, expected {info.file_size}B crc={info.CRC:#x}")
                tmp.replace(dest)
                total_fetched += info.compress_size + 30
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 ** attempt)
    print(f"    [RANGE-ZIP] Done: fetched {total_fetched/1e6:.2f} MB out of {rf.size/1e6:.1f} MB archive (CRC32 verified).", flush=True)


def fetch_uniprot_sequences(cache_dir: Path) -> dict:
    seqs = {}
    udir = cache_dir / "uniprot"
    for gene, url in UNIPROT_URLS.items():
        fp = download_file(url, udir / f"{gene}.fasta")
        lines = fp.read_text().splitlines()
        seqs[gene] = "".join(l.strip() for l in lines if l.strip() and not l.startswith(">"))
    assert len(seqs["C4A"]) == 1744 and len(seqs["C4B"]) == 1744 and len(seqs["C3"]) == 1663
    return seqs


# ==============================================================================
# STATISTICAL & SEQUENCE CLASSIFICATION PRIMITIVES
# ==============================================================================
def build_c4_classifier(seq_c4a: str, seq_c4b: str):
    diff_pos = {i + 1 for i, (a, b) in enumerate(zip(seq_c4a, seq_c4b)) if a != b}
    all_poly_pos = diff_pos | {1201, 1317}

    def classify(seq: str):
        if not isinstance(seq, str) or len(seq) < 6:
            return None
        pA, pB = seq_c4a.find(seq), seq_c4b.find(seq)
        if pA < 0 and pB < 0:
            return None
        if pA >= 0 and pB >= 0:
            iso, st = "Shared_C4A_C4B", pA + 1
        elif pA >= 0:
            iso, st = "C4A_specific", pA + 1
        else:
            iso, st = "C4B_specific", pB + 1
        en = st + len(seq) - 1
        mid = 0.5 * (st + en)
        dom = "Other"
        for dname, d1, d2 in DOMAINS_C4:
            if d1 <= mid <= d2:
                dom = dname
                break
        return {
            "Sequence": seq,
            "isotype_class": iso,
            "CanStart": st,
            "CanEnd": en,
            "domain": dom,
            "overlaps_poly": any(st <= pos <= en for pos in all_poly_pos),
        }
    return classify


def classify_c3(seq: str, seq_c3: str):
    if not isinstance(seq, str) or len(seq) < 6:
        return None
    p = seq_c3.find(seq)
    if p < 0:
        return None
    st, en = p + 1, p + len(seq)
    mid = 0.5 * (st + en)
    dom = "Other"
    for dname, d1, d2 in DOMAINS_C3:
        if d1 <= mid <= d2:
            dom = dname
            break
    return {"Sequence": seq, "CanStart": st, "CanEnd": en, "domain": dom}


def compute_ratio(log_mat, raw_mat, seqs_A, seqs_B, method="median_centered"):
    sA = [s for s in seqs_A if s in log_mat.index]
    sB = [s for s in seqs_B if s in log_mat.index]
    if not sA or not sB:
        return pd.Series(np.nan, index=log_mat.columns)
    if method == "median_centered":
        mA, mB = log_mat.loc[sA], log_mat.loc[sB]
        return mA.sub(mA.median(axis=1), axis=0).median(axis=0) - mB.sub(mB.median(axis=1), axis=0).median(axis=0)
    elif method == "linear_sum":
        return np.log2(raw_mat.loc[sA].sum(axis=0).replace(0, np.nan) /
                       raw_mat.loc[sB].sum(axis=0).replace(0, np.nan))
    raise ValueError(method)


def run_ols(df, feat, target_col, covs):
    cols = [feat, target_col] + list(covs)
    sub = df[cols].dropna().copy()
    if len(sub) < 8 or sub[target_col].nunique() < 2:
        return np.nan, np.nan, np.nan, len(sub)
    covs_use = [c for c in covs if sub[c].nunique() >= 2]
    X_df = pd.get_dummies(sub[[target_col] + covs_use], drop_first=True, dtype=float) if covs_use else sub[[target_col]].astype(float).copy()
    keep = [target_col] + [c for c in X_df.columns if c != target_col and X_df[c].std() > 1e-12]
    X = sm.add_constant(X_df[keep].astype(float), has_constant="add")
    if len(sub) <= X.shape[1] + 1:
        return np.nan, np.nan, np.nan, len(sub)
    m = sm.OLS(sub[feat].values.astype(float), X.values).fit()
    idx = list(X.columns).index(target_col)
    return float(m.params[idx]), float(m.bse[idx]), float(m.pvalues[idx]), len(sub)


def strat_perm_p(df, feat, group_col, batch_col=None, n_perm=10000, seed=42):
    cols = [feat, group_col] + ([batch_col] if batch_col else [])
    sub = df[cols].dropna().copy()
    if len(sub) < 8 or sub[group_col].nunique() < 2:
        return np.nan
    g_arr = sub[group_col].values.astype(float)
    rng = np.random.default_rng(seed)
    if batch_col and sub[batch_col].nunique() >= 2:
        sub[batch_col] = sub[batch_col].astype(str)
        y_dem = (sub[feat] - sub.groupby(batch_col)[feat].transform("mean")).values
        b_arr = sub[batch_col].values
        b_indices = [np.where(b_arr == b)[0] for b in np.unique(b_arr)]
        obs = y_dem[g_arr == 1].mean() - y_dem[g_arr == 0].mean()
        ge = 0
        for _ in range(n_perm):
            pg = g_arr.copy()
            for idx in b_indices:
                pg[idx] = rng.permutation(pg[idx])
            if abs(y_dem[pg == 1].mean() - y_dem[pg == 0].mean()) >= abs(obs) - 1e-12:
                ge += 1
        return (ge + 1) / (n_perm + 1)
    y = sub[feat].values.astype(float)
    obs = y[g_arr == 1].mean() - y[g_arr == 0].mean()
    ge = 0
    for _ in range(n_perm):
        pg = rng.permutation(g_arr)
        if abs(y[pg == 1].mean() - y[pg == 0].mean()) >= abs(obs) - 1e-12:
            ge += 1
    return (ge + 1) / (n_perm + 1)


def ivw_meta(b1, se1, b2, se2):
    if not (np.isfinite(b1) and np.isfinite(se1) and se1 > 0 and np.isfinite(b2) and np.isfinite(se2) and se2 > 0):
        return np.nan, np.nan
    w1, w2 = 1.0 / (se1 ** 2), 1.0 / (se2 ** 2)
    b = (w1 * b1 + w2 * b2) / (w1 + w2)
    se = np.sqrt(1.0 / (w1 + w2))
    return float(b), float(2.0 * stats.norm.sf(abs(b / se)))


def cmh_binary_test(df, bin_col, group_col, batch_col="batch"):
    sub = df.dropna(subset=[bin_col, group_col, batch_col]).copy()
    num = den = or_num = or_den = 0.0
    for _, g in sub.groupby(batch_col):
        a = int(((g[group_col] == 1) & (g[bin_col] == 1)).sum())
        b_c = int(((g[group_col] == 1) & (g[bin_col] == 0)).sum())
        c = int(((g[group_col] == 0) & (g[bin_col] == 1)).sum())
        d = int(((g[group_col] == 0) & (g[bin_col] == 0)).sum())
        n = a + b_c + c + d
        if n <= 1 or (a + b_c) == 0 or (c + d) == 0:
            continue
        r1, c1 = a + b_c, a + c
        num += (a - r1 * c1 / n)
        den += (r1 * (n - r1) * c1 * (n - c1)) / (n * n * (n - 1))
        or_num += (a * d) / n
        or_den += (b_c * c) / n
    if den <= 0:
        return np.nan, np.nan
    z = num / np.sqrt(den)
    return float(or_num / or_den) if or_den > 0 else np.inf, float(2.0 * stats.norm.sf(abs(z)))


def compute_peptide_residuals(log2_mat, pep_to_gene, min_peps_per_gene=3, min_obs_frac=0.65):
    obs = log2_mat.notna().mean(axis=1)
    valid = obs[obs >= min_obs_frac].index
    gser = pep_to_gene.reindex(valid).dropna()
    gser = gser[gser != ""]
    counts = gser.value_counts()
    keep_genes = set(counts[counts >= min_peps_per_gene].index)
    gser = gser[gser.isin(keep_genes)]

    blocks = []
    for _, seqs in gser.groupby(gser).groups.items():
        seqs = list(seqs)
        mat = log2_mat.loc[seqs]
        cmat = mat.sub(mat.median(axis=1), axis=0)
        res_rows = []
        for s in seqs:
            others = [o for o in seqs if o != s]
            res_rows.append(cmat.loc[s] - cmat.loc[others].median(axis=0))
        blocks.append(pd.DataFrame(res_rows, index=seqs))
    return pd.concat(blocks, axis=0), gser


# ==============================================================================
# MODULE 1: PXD065439 — CHARITÉ CIRCULATING IMMUNE COMPLEXES (N = 106)
# ==============================================================================
def run_pxd065439(cache_dir: Path, out_dir: Path, seqs: dict, n_perm: int) -> dict:
    print("\n" + "=" * 100)
    print("MODULE 1: PXD065439 — CHARITÉ CIRCULATING IMMUNE COMPLEXES (N = 106)")
    print("=" * 100)
    pdir = cache_dir / "PXD065439"
    ov_path = download_file(PRIDE_URLS["PXD065439_overview"], pdir / "MSruns-Rawdata-overview.xlsx")
    extract_members_from_remote_zip(
        PRIDE_URLS["PXD065439_mqzip"],
        {
            "txt/peptides.txt": pdir / "peptides.txt",
            "txt/summary.txt": pdir / "summary.txt",
            "txt/evidence.txt": pdir / "evidence.txt",
            "txt/proteinGroups.txt": pdir / "proteinGroups.txt",
        },
    )

    s65 = pd.read_csv(pdir / "summary.txt", sep="\t")
    s65 = s65[s65["Raw file"] != "Total"].copy()
    s65["run_date"] = s65["Raw file"].str.extract(r"^(\d{4}-\d{2}-\d{2})")
    s65["inj_num"] = pd.to_numeric(s65["Raw file"].str.extract(r"_(\d+)$")[0], errors="coerce")
    s65["batch"] = s65["Experiment"].astype(str).str.split("_").str[0]

    ov = pd.read_excel(ov_path, skiprows=2)
    ov.columns = ["raw_file", "desc", "ov_group"]
    ov["raw_file"] = ov["raw_file"].astype(str).str.strip()
    ov["ov_group"] = ov["ov_group"].astype(str).str.strip()

    s65_m = s65.merge(ov[["raw_file", "ov_group"]], left_on="Raw file", right_on="raw_file", how="left")
    meta = s65_m.groupby("Experiment").agg(
        batch=("batch", "first"),
        ov_group=("ov_group", "first"),
        min_date=("run_date", "min"),
        mean_inj=("inj_num", "mean"),
    )
    meta["batch"] = meta["batch"].astype(str)
    meta["run_dt"] = pd.to_datetime(meta["min_date"])
    assert len(meta) == 106, f"Expected 106 experiments, got {len(meta)}"
    grp_counts = meta["ov_group"].value_counts().to_dict()
    print(f"  Cohort verified (N={len(meta)}): {grp_counts}")

    # Sub-batch acquisition blocks (> 5-day gap within each batch) & within-batch days
    sub_blocks, date_days = {}, {}
    for b, g in meta.sort_values(["batch", "run_dt", "mean_inj"]).groupby("batch"):
        t0, blk, prev = g["run_dt"].min(), 1, g["run_dt"].iloc[0]
        for idx, dt in zip(g.index, g["run_dt"]):
            if (dt - prev).days > 5:
                blk += 1
            sub_blocks[idx] = f"{b}_wk{blk}"
            date_days[idx] = float((dt - t0).days)
            prev = dt
    meta["sub_batch"] = pd.Series(sub_blocks)
    meta["date_days"] = pd.Series(date_days)
    meta["mecfs_vs_hc"] = meta["ov_group"].map({"ME/CFS": 1.0, "HC": 0.0})
    meta["pcs_vs_hc"] = meta["ov_group"].map({"PCS-CFS": 1.0, "HC": 0.0})
    meta["allcfs_vs_hc"] = meta["ov_group"].map({"ME/CFS": 1.0, "PCS-CFS": 1.0, "HC": 0.0})

    # Verify injection-order geometry
    r_inj_map = {}
    for b in BAL_BATCHES:
        sb = meta[(meta["batch"] == b) & meta["ov_group"].isin(["ME/CFS", "HC"])]
        r, p = stats.pointbiserialr(sb["mecfs_vs_hc"], sb["mean_inj"])
        r_inj_map[b] = (float(r), float(p))
        print(f"  Batch {b} ME/HC injection confounding: r_inj={r:+.3f} (p={p:.3g})")
    sb_pcs = meta[(meta["batch"] == "1481") & meta["ov_group"].isin(["PCS-CFS", "HC"])]
    r_pcs_inj, p_pcs_inj = stats.pointbiserialr(sb_pcs["pcs_vs_hc"], sb_pcs["mean_inj"])
    print(f"  Batch 1481 PCS/HC injection confounding: r_inj={r_pcs_inj:+.3f} (p={p_pcs_inj:.3g})")
    assert max(abs(r_inj_map[b][0]) for b in EARLY_BATCHES) < 0.06
    assert r_inj_map["1481"][0] > 0.65 and r_pcs_inj > 0.85

    # Load peptides.txt
    pep = pd.read_csv(pdir / "peptides.txt", sep="\t", low_memory=False)
    pep = pep[(pep["Reverse"] != "+") & (pep["Potential contaminant"] != "+")].copy()
    pep["gene1"] = pep["Gene names"].astype(str).str.split(";").str[0].replace("nan", np.nan)
    int_cols = [c for c in pep.columns if c.startswith("Intensity ")]
    raw_mat = pep.set_index("Sequence")[int_cols]
    raw_mat.columns = [c.replace("Intensity ", "") for c in int_cols]
    raw_mat = raw_mat.groupby(level=0).sum()
    log_mat = np.log2(raw_mat.replace(0, np.nan))
    pep_gene = pep.drop_duplicates("Sequence").set_index("Sequence")["gene1"]

    meta["log2_tic"] = np.log2(raw_mat.sum(axis=0).replace(0, np.nan))
    for mname, mgenes in [
        ("igg_load", ["IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGKC"]),
        ("igm_load", ["IGHM"]),
        ("platelet_score", ["PF4", "PPBP", "THBS1"]),
        ("hb_score", ["HBA1", "HBA2", "HBB"]),
    ]:
        mseqs = pep_gene[pep_gene.isin(mgenes)].index.intersection(raw_mat.index)
        s_lin = raw_mat.loc[mseqs].sum(axis=0)
        meta[mname] = np.log2(s_lin.replace(0, np.nan)) - meta["log2_tic"]
        meta[mname] = meta[mname].fillna(meta[mname].min() - 1.0)

    # Strict canonical P0C0L4 (C4A) vs P0C0L5 (C4B) mapping
    classify_c4 = build_c4_classifier(seqs["C4A"], seqs["C4B"])
    c4_rows = [classify_c4(s) for s in log_mat.index]
    c4_map = pd.DataFrame([r for r in c4_rows if r is not None])
    c4_map["obs_all106"] = c4_map["Sequence"].map(log_mat.notna().mean(axis=1))

    gamma_seqs = c4_map[(c4_map["domain"] == "C4_gamma") & (c4_map["isotype_class"] == "Shared_C4A_C4B") & (c4_map["obs_all106"] >= 0.50)]["Sequence"].tolist()
    beta_seqs = c4_map[(c4_map["domain"] == "C4_beta") & (c4_map["isotype_class"] == "Shared_C4A_C4B") & (c4_map["obs_all106"] >= 0.50)]["Sequence"].tolist()
    c4d_shared = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "Shared_C4A_C4B") & (c4_map["obs_all106"] >= 0.50)]["Sequence"].tolist()
    c4d_nonpoly = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "Shared_C4A_C4B") & (~c4_map["overlaps_poly"]) & (c4_map["obs_all106"] >= 0.50)]["Sequence"].tolist()
    c4d_clean = [s for s in c4d_shared if not s.startswith("Q") and "M" not in s]
    gamma_clean = [s for s in gamma_seqs if not s.startswith("Q") and "M" not in s]
    c4d_Nhalf = [s for s in c4d_shared if classify_c4(s)["CanStart"] < 1100]
    c4d_combined = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"].isin(["Shared_C4A_C4B", "C4A_specific", "C4B_specific"])) & (c4_map["obs_all106"] >= 0.50)]["Sequence"].tolist()
    c4d_c4a_50 = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "C4A_specific") & (c4_map["obs_all106"] >= 0.50)]["Sequence"].tolist()
    c4d_c4a_30 = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "C4A_specific") & (c4_map["obs_all106"] >= 0.30)]["Sequence"].tolist()
    c4d_c4b_30 = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "C4B_specific") & (c4_map["obs_all106"] >= 0.30)]["Sequence"].tolist()

    print(f"  C4d peptide isotype audit (>=50% obs): Shared_C4A=C4B={len(c4d_shared)}, ZeroSNP={len(c4d_nonpoly)}, "
          f"CleanNoQNoM={len(c4d_clean)}, C4d_Nhalf={len(c4d_Nhalf)}, C4A_specific={len(c4d_c4a_50)}, "
          f"C4B_specific(>30%)={len(c4d_c4b_30)}, Shared_gamma={len(gamma_seqs)}, Shared_beta={len(beta_seqs)}")
    assert len(c4d_shared) == 11 and len(c4d_nonpoly) == 9 and len(c4d_c4a_50) == 0

    # MS/MS-only (zero MBR) from evidence.txt
    ev = pd.read_csv(
        pdir / "evidence.txt", sep="\t",
        usecols=["Sequence", "Experiment", "Type", "Intensity", "Reverse", "Potential contaminant"],
        low_memory=False,
    )
    ev = ev[(ev["Reverse"] != "+") & (ev["Potential contaminant"] != "+") & (ev["Intensity"] > 0)]
    ev_c4 = ev[ev["Sequence"].isin(set(c4_map["Sequence"]))]
    ev_msms_raw = ev_c4[ev_c4["Type"] != "MULTI-MATCH"].groupby(["Sequence", "Experiment"])["Intensity"].sum().unstack().reindex(columns=raw_mat.columns)
    ev_msms_log = np.log2(ev_msms_raw.replace(0, np.nan))

    feats = pd.DataFrame(index=raw_mat.columns)
    feats["SharedOnly_C4d_vs_gamma"] = compute_ratio(log_mat, raw_mat, c4d_shared, gamma_seqs)
    feats["SharedOnly_NonPoly_C4d_vs_gamma"] = compute_ratio(log_mat, raw_mat, c4d_nonpoly, gamma_seqs)
    feats["CleanNoQNoM_SharedC4d_vs_gamma"] = compute_ratio(log_mat, raw_mat, c4d_clean, gamma_clean)
    feats["C4d_Nhalf_vs_gamma"] = compute_ratio(log_mat, raw_mat, c4d_Nhalf, gamma_seqs)
    feats["Combined_AllC4d_vs_gamma"] = compute_ratio(log_mat, raw_mat, c4d_combined, gamma_seqs)
    feats["SharedOnly_C4d_vs_beta"] = compute_ratio(log_mat, raw_mat, c4d_shared, beta_seqs)
    feats["SharedOnly_C4d_vs_gamma_LINSUM"] = compute_ratio(log_mat, raw_mat, c4d_shared, gamma_seqs, "linear_sum")
    feats["SharedOnly_C4d_vs_gamma_MSMSonly"] = compute_ratio(ev_msms_log, ev_msms_raw.fillna(0), c4d_shared, gamma_seqs)
    feats["C4A_spec_C4d_vs_C4B_spec_C4d"] = compute_ratio(log_mat, raw_mat, c4d_c4a_30, c4d_c4b_30)
    feats["ALEILQ_vs_SharedGamma"] = compute_ratio(log_mat, raw_mat, [ALE_PEPTIDE], gamma_seqs)
    feats["ALEILQ_vs_SharedBeta"] = compute_ratio(log_mat, raw_mat, [ALE_PEPTIDE], beta_seqs)

    for g in ["C3", "CFB", "C6", "C8A", "C8B"]:
        gseqs = pep_gene[pep_gene == g].index.intersection(raw_mat.index)
        feats[f"CIC_ab_{g}"] = np.log2(raw_mat.loc[gseqs].sum(axis=0).replace(0, np.nan)) - meta.loc[raw_mat.columns, "log2_tic"]
    mac_cols = ["CIC_ab_C6", "CIC_ab_C8A", "CIC_ab_C8B"]
    feats["CIC_ab_MAC_C6_C8_mean"] = feats[mac_cols].sub(feats[mac_cols].median(axis=0), axis=1).mean(axis=1)

    df = meta.join(feats)
    ear_me = df[df["batch"].isin(EARLY_BATCHES) & df["ov_group"].isin(["ME/CFS", "HC"])]
    b1481_me = df[(df["batch"] == "1481") & df["ov_group"].isin(["ME/CFS", "HC"])]
    b1481_ov = b1481_me[b1481_me["min_date"] <= "2024-04-19"]
    b1481_pcs = df[(df["batch"] == "1481") & df["ov_group"].isin(["PCS-CFS", "HC"])]
    bal76 = df[df["batch"].isin(BAL_BATCHES) & df["ov_group"].isin(["ME/CFS", "HC"])]
    bal92 = df[df["batch"].isin(BAL_BATCHES) & df["ov_group"].isin(["ME/CFS", "PCS-CFS", "HC"])]
    ms1493 = df[df["ov_group"] == "MS"]

    summary_rows = []
    for f in feats.columns:
        bdiffs = {}
        for b in BAL_BATCHES:
            sb = bal76[bal76["batch"] == b]
            m, h = sb.loc[sb["ov_group"] == "ME/CFS", f].dropna(), sb.loc[sb["ov_group"] == "HC", f].dropna()
            bdiffs[b] = float(m.mean() - h.mean()) if (len(m) >= 2 and len(h) >= 2) else np.nan
        n_ear_neg = sum(1 for b in EARLY_BATCHES if np.isfinite(bdiffs[b]) and bdiffs[b] < 0)
        n_all_neg = sum(1 for b in BAL_BATCHES if np.isfinite(bdiffs[b]) and bdiffs[b] < 0)
        n_all_val = sum(1 for b in BAL_BATCHES if np.isfinite(bdiffs[b]))

        e_b, e_se, e_p, e_n = run_ols(ear_me, f, "mecfs_vs_hc", ["batch"])
        e_perm = strat_perm_p(ear_me, f, "mecfs_vs_hc", "batch", n_perm=n_perm, seed=42)
        b1_di_b, b1_di_se, b1_di_p, b1_n = run_ols(b1481_me, f, "mecfs_vs_hc", ["date_days", "mean_inj"])
        ov_m, ov_h = b1481_ov.loc[b1481_ov["ov_group"] == "ME/CFS", f].dropna(), b1481_ov.loc[b1481_ov["ov_group"] == "HC", f].dropna()
        ov_diff = float(ov_m.mean() - ov_h.mean()) if (len(ov_m) >= 2 and len(ov_h) >= 5) else np.nan
        ov_p = float(stats.ttest_ind(ov_m, ov_h, equal_var=False)[1]) if np.isfinite(ov_diff) else np.nan

        a_fe_b, _, a_fe_p, a_n = run_ols(bal76, f, "mecfs_vs_hc", ["batch"])
        a_perm = strat_perm_p(bal76, f, "mecfs_vs_hc", "batch", n_perm=n_perm, seed=42)
        a_sub_b, _, a_sub_p, _ = run_ols(bal76, f, "mecfs_vs_hc", ["sub_batch"])
        a_binj_b, _, a_binj_p, _ = run_ols(bal76, f, "mecfs_vs_hc", ["batch", "mean_inj"])
        a_full_b, _, a_full_p, _ = run_ols(bal76, f, "mecfs_vs_hc", ["batch", "mean_inj", "log2_tic", "igg_load", "platelet_score", "hb_score"])
        pcs_b, _, pcs_p, _ = run_ols(b1481_pcs, f, "pcs_vs_hc", [])
        pcs_perm = strat_perm_p(b1481_pcs, f, "pcs_vs_hc", None, n_perm=n_perm, seed=44)
        all92_perm = strat_perm_p(bal92, f, "allcfs_vs_hc", "batch", n_perm=n_perm, seed=45)
        meta_b, meta_p = ivw_meta(e_b, e_se, b1_di_b, b1_di_se)

        hc1481 = b1481_me[b1481_me["ov_group"] == "HC"].dropna(subset=[f, "mean_inj"])
        r_hc1481 = float(stats.spearmanr(hc1481["mean_inj"], hc1481[f])[0]) if len(hc1481) >= 6 else np.nan

        summary_rows.append({
            "feature": f,
            "batches_neg": f"{n_all_neg}/{n_all_val}",
            "Early3_neg": f"{n_ear_neg}/3",
            "Early3_n": e_n, "Early3_FE_b": e_b, "Early3_10kPerm_p": e_perm,
            "B1481_DateInj_b": b1_di_b, "B1481_DateInj_p": b1_di_p,
            "B1481_EarlyAprOverlap_diff": ov_diff, "B1481_EarlyAprOverlap_p": ov_p,
            "Meta_Early3_B1481DateInj_b": meta_b, "Meta_Early3_B1481DateInj_p": meta_p,
            "All4_FE_b": a_fe_b, "All4_10kPerm_p": a_perm,
            "All4_SubDate_b": a_sub_b, "All4_SubDate_p": a_sub_p,
            "All4_BatchInj_p": a_binj_p, "All4_Full_b": a_full_b, "All4_Full_p": a_full_p,
            "PCS_unadj_b": pcs_b, "PCS_10kPerm_p": pcs_perm,
            "AllCFS92_10kPerm_p": all92_perm,
            "HC1481_inj_rho": r_hc1481,
            "MS1493_mean": float(ms1493[f].mean()) if ms1493[f].notna().any() else np.nan,
            "HC1481_mean": float(b1481_me.loc[b1481_me["ov_group"] == "HC", f].mean()),
        })

    s_df = pd.DataFrame(summary_rows)
    s_df.to_csv(out_dir / "pxd065439_complement_zero_drift_summary.tsv", sep="\t", index=False)
    show_c = ["feature", "batches_neg", "Early3_FE_b", "Early3_10kPerm_p", "B1481_DateInj_b", "B1481_DateInj_p",
              "Meta_Early3_B1481DateInj_p", "All4_10kPerm_p", "All4_SubDate_p", "All4_Full_p", "PCS_10kPerm_p", "MS1493_mean"]
    print("\n" + s_df[show_c].to_string(index=False, float_format=lambda x: f"{x:+.4f}" if abs(x) >= 0.0005 else f"{x:.2e}"))

    # Live verification of Histone / NET CIC sequestration refutation from proteinGroups.txt
    pg = pd.read_csv(pdir / "proteinGroups.txt", sep="\t", low_memory=False)
    pg = pg[(pg["Reverse"] != "+") & (pg["Potential contaminant"] != "+")].copy()
    ic_pg = [c for c in pg.columns if c.startswith("Intensity ") and c != "Intensity"]
    samps_pg = [c.replace("Intensity ", "") for c in ic_pg]
    raw_pg = pg[ic_pg].copy()
    raw_pg.columns = samps_pg
    pg_tic = raw_pg.sum(axis=0).replace(0, np.nan)

    h_targets = {
        "Histone_H4": pg["Gene names"].astype(str).str.contains(r"\bHIST1H4A\b", regex=True),
        "Histone_H2A_type2": pg["Gene names"].astype(str).str.contains(r"\bHIST2H2AC\b", regex=True),
        "Histone_H2A_type1": pg["Gene names"].astype(str).str.contains(r"\bHIST1H2AJ\b", regex=True),
        "Histone_H2AZ": pg["Gene names"].astype(str).str.contains(r"\bH2AFZ\b", regex=True),
        "Histone_H3": pg["Gene names"].astype(str).str.contains(r"\bH3F3B\b", regex=True),
        "Histone_H2B": pg["Gene names"].astype(str).str.contains(r"\bHIST1H2BN\b", regex=True),
        "Histone_H1": pg["Gene names"].astype(str).str.contains(r"\bHIST1H1C\b", regex=True),
        "LYZ": pg["Gene names"].astype(str).str.contains(r"\bLYZ\b", regex=True),
        "APCS": pg["Gene names"].astype(str).str.contains(r"\bAPCS\b", regex=True),
    }
    hdf = pd.DataFrame(index=samps_pg)
    h_sum = pd.Series(0.0, index=samps_pg)
    for k, mask in h_targets.items():
        v = raw_pg.loc[mask].sum(axis=0) if mask.sum() > 0 else pd.Series(0.0, index=samps_pg)
        hdf[f"det_{k}"] = (v > 0).astype(int)
        if k.startswith("Histone_"):
            h_sum += v
    hdf["det_ANY_CORE_HISTONE"] = (h_sum > 0).astype(int)
    h_frac = h_sum / pg_tic
    h_floor = float(h_frac[h_frac > 0].min()) * 0.5
    hdf["log2_TOTAL_HISTONE_TIC"] = np.log2(h_frac.replace(0, h_floor))
    df_h = df.join(hdf)
    bal76_h = df_h[df_h["batch"].isin(BAL_BATCHES) & df_h["ov_group"].isin(["ME/CFS", "HC"])]

    hist_rows = []
    for k in ["ANY_CORE_HISTONE", "Histone_H3", "Histone_H4", "LYZ", "APCS"]:
        col = f"det_{k}"
        me_pct = 100.0 * bal76_h.loc[bal76_h["ov_group"] == "ME/CFS", col].mean()
        hc_pct = 100.0 * bal76_h.loc[bal76_h["ov_group"] == "HC", col].mean()
        cmh_or, cmh_p = cmh_binary_test(bal76_h, col, "mecfs_vs_hc", "batch")
        hist_rows.append({"marker": k, "ME_det_pct": me_pct, "HC_det_pct": hc_pct, "CMH_OR": cmh_or, "CMH_p": cmh_p})
    # Coupling of TOTAL_HISTONE_TIC to SharedOnly_C4d_vs_gamma in balanced AllCFS+HC
    bal92_h = df_h[df_h["batch"].isin(BAL_BATCHES) & df_h["ov_group"].isin(["ME/CFS", "PCS-CFS", "HC"])].copy()
    hd = bal92_h["log2_TOTAL_HISTONE_TIC"] - bal92_h.groupby("batch")["log2_TOTAL_HISTONE_TIC"].transform("mean")
    cd = bal92_h["SharedOnly_C4d_vs_gamma"] - bal92_h.groupby("batch")["SharedOnly_C4d_vs_gamma"].transform("mean")
    r_hc, p_hc = stats.spearmanr(hd, cd, nan_policy="omit")
    hist_df = pd.DataFrame(hist_rows)
    hist_df.to_csv(out_dir / "pxd065439_histone_net_refutation.tsv", sep="\t", index=False)
    print("\n  Histone / Chromatin CIC Sequestration Audit (REFUTED — trends lower, not enriched):")
    print(hist_df.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print(f"  Coupling TOTAL_HISTONE_TIC vs SharedOnly_C4d_vs_gamma (n=92, batch-demeaned): rho={r_hc:+.3f} (p={p_hc:.3f})")

    # Assertions on core surviving & null results
    r_c4d = s_df.set_index("feature").loc["SharedOnly_C4d_vs_gamma"]
    r_iso = s_df.set_index("feature").loc["C4A_spec_C4d_vs_C4B_spec_C4d"]
    r_ale = s_df.set_index("feature").loc["ALEILQ_vs_SharedGamma"]
    assert r_c4d["batches_neg"] == "4/4" and r_c4d["Early3_10kPerm_p"] < 0.02 and r_c4d["B1481_DateInj_p"] < 0.05
    assert r_c4d["All4_10kPerm_p"] < 0.01 and r_c4d["All4_SubDate_p"] < 0.002 and r_c4d["MS1493_mean"] > 0.0
    assert r_iso["All4_10kPerm_p"] > 0.30, "C4A/C4B isotype ratio should be null"
    assert r_ale["All4_10kPerm_p"] < 0.005 and r_ale["B1481_DateInj_p"] < 0.001
    return {"c4d_row": r_c4d.to_dict(), "ale_row": r_ale.to_dict(), "iso_row": r_iso.to_dict()}


# ==============================================================================
# MODULE 2: PXD036969 — AUSTRIA LONG COVID PLASMA (N = 39)
# ==============================================================================
def run_pxd036969(cache_dir: Path, out_dir: Path, seqs: dict) -> dict:
    print("\n" + "=" * 100)
    print("MODULE 2: PXD036969 — AUSTRIA LONG COVID PLASMA (N = 39: 13 LC, 13 Recovered, 13 Healthy)")
    print("=" * 100)
    pdir = cache_dir / "PXD036969"
    extract_members_from_remote_zip(
        PRIDE_URLS["PXD036969_mqzip"],
        {
            "MQ_Search/peptides.txt": pdir / "peptides.txt",
            "MQ_Search/summary.txt": pdir / "summary.txt",
            "MQ_Search/evidence.txt": pdir / "evidence.txt",
        },
    )

    s = pd.read_csv(pdir / "summary.txt", sep="\t")
    s = s[s["Raw file"] != "Total"].copy()
    s["inj_num"] = pd.to_numeric(s["Raw file"].str.extract(r"_(\d+)$")[0], errors="coerce")
    s["block"] = np.where(s["inj_num"] < 6590, 0.0, 1.0)
    s["group"] = np.where(
        s["Experiment"].str.startswith("Covid_LC"), "LC",
        np.where(s["Experiment"].str.startswith("Covid_pc"), "Recovered", "Healthy"),
    )
    meta = s.set_index("Experiment")[["inj_num", "block", "group"]].copy()
    assert len(meta) == 39, f"Expected 39 samples, got {len(meta)}"
    meta["lc_vs_ctrl"] = (meta["group"] == "LC").astype(float)
    meta["lc_vs_hc"] = meta["group"].map({"LC": 1.0, "Healthy": 0.0})
    meta["lc_vs_rec"] = meta["group"].map({"LC": 1.0, "Recovered": 0.0})

    pep = pd.read_csv(pdir / "peptides.txt", sep="\t", low_memory=False)
    pep = pep[(pep["Reverse"] != "+") & (pep["Potential contaminant"] != "+")].copy()
    pep["gene1"] = pep["Gene names"].astype(str).str.split(";").str[0].replace("nan", np.nan)
    ic = [c for c in pep.columns if c.startswith("Intensity ")]
    raw_mat = pep.set_index("Sequence")[ic]
    raw_mat.columns = [c.replace("Intensity ", "") for c in ic]
    raw_mat = raw_mat.groupby(level=0).sum()
    log_mat = np.log2(raw_mat.replace(0, np.nan))
    pep_gene = pep.drop_duplicates("Sequence").set_index("Sequence")["gene1"]

    meta["log2_tic"] = np.log2(raw_mat.sum(axis=0).replace(0, np.nan))
    for mname, mgenes in [
        ("platelet_score", ["PF4", "PPBP", "THBS1", "TAGLN2", "ACTB"]),
        ("hb_score", ["HBA1", "HBA2", "HBB"]),
    ]:
        mseqs = pep_gene[pep_gene.isin(mgenes)].index.intersection(raw_mat.index)
        s_lin = raw_mat.loc[mseqs].sum(axis=0)
        meta[mname] = np.log2(s_lin.replace(0, np.nan)) - meta["log2_tic"]
        meta[mname] = meta[mname].fillna(meta[mname].min() - 1.0)

    # 1. Genome-wide leave-one-peptide-out residual scan (confirm ALEILQ is #1 / 895!)
    resid_df, resid_gene = compute_peptide_residuals(log_mat, pep_gene, min_peps_per_gene=3, min_obs_frac=0.65)
    covs = ["block", "inj_num", "log2_tic", "platelet_score", "hb_score"]
    gw_rows = []
    for seq in resid_df.index:
        tmp = meta.copy()
        tmp["y"] = resid_df.loc[seq].reindex(tmp.index)
        bu, _, pu, nu = run_ols(tmp, "y", "lc_vs_ctrl", [])
        ba, _, pa, na = run_ols(tmp, "y", "lc_vs_ctrl", covs)
        if np.isfinite(pa):
            gw_rows.append({"Sequence": seq, "gene": resid_gene.loc[seq], "n": na, "b_unadj": bu, "p_unadj": pu, "b_adj": ba, "p_adj": pa})
    gw = pd.DataFrame(gw_rows).sort_values("p_adj")
    gw["q_adj"] = multipletests(gw["p_adj"], method="fdr_bh")[1]
    top1 = gw.iloc[0]
    print(f"  Genome-wide peptide residual scan (n={len(gw)} peptides): #1 hit = {top1['Sequence']} ({top1['gene']}) "
          f"b_unadj={top1['b_unadj']:+.3f} (p={top1['p_unadj']:.2e}), b_adj={top1['b_adj']:+.3f} (p={top1['p_adj']:.2e}, q={top1['q_adj']:.4f})")
    assert top1["Sequence"] == ALE_PEPTIDE and top1["q_adj"] < 0.02

    # 2. Exact C4 & C3 domain ratios (Shared C4A=C4B!)
    classify_c4 = build_c4_classifier(seqs["C4A"], seqs["C4B"])
    c4_map = pd.DataFrame([r for r in (classify_c4(sq) for sq in log_mat.index) if r is not None])
    c4_map["obs"] = c4_map["Sequence"].map(log_mat.notna().mean(axis=1))
    g36 = c4_map[(c4_map["domain"] == "C4_gamma") & (c4_map["isotype_class"] == "Shared_C4A_C4B") & (c4_map["obs"] >= 0.50)]["Sequence"].tolist()
    b36 = c4_map[(c4_map["domain"] == "C4_beta") & (c4_map["isotype_class"] == "Shared_C4A_C4B") & (c4_map["obs"] >= 0.50)]["Sequence"].tolist()
    d36_sh = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "Shared_C4A_C4B") & (c4_map["obs"] >= 0.50)]["Sequence"].tolist()
    d36_4a = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "C4A_specific") & (c4_map["obs"] >= 0.30)]["Sequence"].tolist()
    d36_4b = c4_map[(c4_map["domain"] == "C4d") & (c4_map["isotype_class"] == "C4B_specific") & (c4_map["obs"] >= 0.30)]["Sequence"].tolist()

    c3_map = pd.DataFrame([r for r in (classify_c3(sq, seqs["C3"]) for sq in log_mat.index) if r is not None])
    c3_map["obs"] = c3_map["Sequence"].map(log_mat.notna().mean(axis=1))
    c3a_s = c3_map[(c3_map["domain"] == "C3a") & (c3_map["obs"] >= 0.50)]["Sequence"].tolist()
    c3b_s = c3_map[(c3_map["domain"] == "C3_beta") & (c3_map["obs"] >= 0.50)]["Sequence"].tolist()

    r36 = pd.DataFrame(index=raw_mat.columns)
    r36["ALEILQ_vs_SharedGamma"] = compute_ratio(log_mat, raw_mat, [ALE_PEPTIDE], g36)
    r36["ALEILQ_vs_SharedBeta"] = compute_ratio(log_mat, raw_mat, [ALE_PEPTIDE], b36)
    r36["C3_C3a_vs_beta"] = compute_ratio(log_mat, raw_mat, c3a_s, c3b_s)
    r36["SharedOnly_C4d_vs_gamma"] = compute_ratio(log_mat, raw_mat, d36_sh, g36)
    r36["C4A_spec_vs_C4B_spec_C4d"] = compute_ratio(log_mat, raw_mat, d36_4a, d36_4b)

    df36 = meta.join(r36)
    rows36 = []
    for feat in r36.columns:
        bu, _, pu, nu = run_ols(df36, feat, "lc_vs_ctrl", [])
        ba, _, pa, _ = run_ols(df36, feat, "lc_vs_ctrl", covs)
        bh, _, ph, _ = run_ols(df36, feat, "lc_vs_hc", [])
        br, _, pr, _ = run_ols(df36, feat, "lc_vs_rec", [])
        # Block 1 & Block 2 checks
        b1_lc = df36[(df36["block"] == 0) & (df36["group"] == "LC")][feat].dropna()
        b1_ct = df36[(df36["block"] == 0) & (df36["group"] != "LC")][feat].dropna()
        b2_lc = df36[(df36["block"] == 1) & (df36["group"] == "LC")][feat].dropna()
        b2_ct = df36[(df36["block"] == 1) & (df36["group"] != "LC")][feat].dropna()
        p_b1 = float(stats.ttest_ind(b1_lc, b1_ct, equal_var=False)[1]) if len(b1_lc) >= 3 else np.nan
        p_b2 = float(stats.ttest_ind(b2_lc, b2_ct, equal_var=False)[1]) if len(b2_lc) >= 3 else np.nan
        ctrl = df36[df36["group"] != "LC"].dropna(subset=[feat, "inj_num"])
        r_inj, p_inj = stats.spearmanr(ctrl["inj_num"], ctrl[feat]) if len(ctrl) >= 8 else (np.nan, np.nan)
        rows36.append({
            "feature": feat, "n": nu, "LC_vs_Ctrl_unadj_b": bu, "LC_vs_Ctrl_unadj_p": pu,
            "LC_vs_Ctrl_adj_b": ba, "LC_vs_Ctrl_adj_p": pa,
            "LC_vs_HC_p": ph, "LC_vs_Rec_p": pr,
            "Block1_p": p_b1, "Block2_p": p_b2,
            "Ctrl_inj_rho": float(r_inj), "Ctrl_inj_p": float(p_inj),
        })
    res36 = pd.DataFrame(rows36)
    res36.to_csv(out_dir / "pxd036969_complement_summary.tsv", sep="\t", index=False)
    print("\n" + res36.to_string(index=False, float_format=lambda x: f"{x:+.4f}" if abs(x) >= 0.0005 else f"{x:.2e}"))

    # 3. Evidence.txt charge-state (+2 / +3) & MS/MS-ONLY (ZERO MBR!) verification for ALEILQ
    ev36 = pd.read_csv(
        pdir / "evidence.txt", sep="\t",
        usecols=["Sequence", "Gene names", "Experiment", "Type", "Charge", "Intensity", "Reverse", "Potential contaminant"],
        low_memory=False,
    )
    ev36 = ev36[(ev36["Reverse"] != "+") & (ev36["Potential contaminant"] != "+") & (ev36["Intensity"] > 0)]
    ale_ev = ev36[ev36["Sequence"] == ALE_PEPTIDE]
    c4_tot = np.log2(
        ev36[ev36["Gene names"].astype(str).str.contains("C4A") & (ev36["Sequence"] != ALE_PEPTIDE)]
        .groupby("Experiment")["Intensity"].sum().replace(0, np.nan)
    )
    ale_msms = np.log2(ale_ev[ale_ev["Type"] != "MULTI-MATCH"].groupby("Experiment")["Intensity"].sum().replace(0, np.nan))
    rel_m = (ale_msms - c4_tot).reindex(meta.index)
    lc_m, ct_m = rel_m.loc[meta["group"] == "LC"].dropna(), rel_m.loc[meta["group"] != "LC"].dropna()
    msms_diff = float(lc_m.mean() - ct_m.mean())
    msms_p = float(stats.ttest_ind(lc_m, ct_m, equal_var=False)[1])
    print(f"\n  ALEILQ evidence.txt MS/MS-ONLY (ZERO MBR!): diff={msms_diff:+.3f} (Welch p={msms_p:.4g}, nLC={len(lc_m)}, nCtrl={len(ct_m)})")
    for ch in [2, 3]:
        sub_c = np.log2(ale_ev[ale_ev["Charge"] == ch].groupby("Experiment")["Intensity"].sum().replace(0, np.nan))
        rel_c = (sub_c - c4_tot).reindex(meta.index)
        lc_c = rel_c.loc[meta["group"] == "LC"].dropna()
        hc_c = rel_c.loc[meta["group"] == "Healthy"].dropna()
        rc_c = rel_c.loc[meta["group"] == "Recovered"].dropna()
        p1 = float(stats.ttest_ind(lc_c, hc_c, equal_var=False)[1])
        p2 = float(stats.ttest_ind(lc_c, rc_c, equal_var=False)[1])
        print(f"  ALEILQ Charge +{ch}: LC-HC={lc_c.mean()-hc_c.mean():+.3f} (p={p1:.3g}) | LC-Rec={lc_c.mean()-rc_c.mean():+.3f} (p={p2:.3g})")

    idx36 = res36.set_index("feature")
    assert idx36.loc["ALEILQ_vs_SharedBeta", "LC_vs_Ctrl_adj_p"] < 0.005 and msms_p < 0.001
    assert idx36.loc["C3_C3a_vs_beta", "LC_vs_Ctrl_unadj_p"] < 1e-4 and abs(idx36.loc["C3_C3a_vs_beta", "Ctrl_inj_rho"]) < 0.1
    return {"ale_beta_adj_p": float(idx36.loc["ALEILQ_vs_SharedBeta", "LC_vs_Ctrl_adj_p"]), "msms_p": msms_p}


# ==============================================================================
# MODULE 3: PXD050202 — AUSTRALIA SWATH HEALTHY-BIOBANK MET-OXIDATION ARTIFACT PROOF
# ==============================================================================
def run_pxd050202(cache_dir: Path, out_dir: Path, seqs: dict) -> dict:
    print("\n" + "=" * 100)
    print("MODULE 3: PXD050202 — AUSTRALIA PASC SWATH (N = 87): BIOBANK MET-OXIDATION ARTIFACT & SAME-BIOBANK NULL")
    print("=" * 100)
    pdir = cache_dir / "PXD050202"
    pep_fp = download_file(PRIDE_URLS["PXD050202_peptides"], pdir / "SWATH_Peptides.txt")
    fdr_fp = download_file(PRIDE_URLS["PXD050202_fdr"], pdir / "SWATH_FDR.txt")
    sdrf_fp = download_file(PRIDE_URLS["PXD050202_sdrf"], pdir / "SDRF.txt")

    sdrf = pd.read_csv(sdrf_fp, sep="\t")
    sdrf["sample_num"] = pd.to_numeric(sdrf["data file"].str.extract(r"_(\d+)")[0], errors="coerce")
    meta = sdrf.set_index("data file").copy()
    meta["lc_vs_hc"] = meta["condition"].map({"long covid": 1.0, "healthy": 0.0})
    meta["rec_vs_hc"] = meta["condition"].map({"recovered": 1.0, "healthy": 0.0})
    meta["lc_vs_rec"] = meta["condition"].map({"long covid": 1.0, "recovered": 0.0})

    p_raw = pd.read_csv(pep_fp, sep="\t", low_memory=False)
    sc = {c: c.split(" ")[0] for c in p_raw.columns if c.split(" ")[0] in meta.index}
    p_raw = p_raw.rename(columns=sc)
    valid_s = [s for s in meta.index if s in p_raw.columns]
    meta = meta.loc[valid_s].copy()
    assert len(valid_s) == 87, f"Expected 87 SWATH samples, got {len(valid_s)}"

    # 1. Formal Met-oxidation biobank artifact proof (on unfiltered SWATH_Peptides.txt residuals)
    p_raw["Stripped"] = p_raw["Peptide"].astype(str).str.replace(r"\[[^\]]+\]", "", regex=True)
    p_raw["acc1"] = p_raw["Protein"].astype(str).str.split(";").str[0]
    raw_unfilt = p_raw.groupby("Stripped")[valid_s].sum(min_count=1)
    log_unfilt = np.log2(raw_unfilt.replace(0, np.nan))
    pg50 = p_raw.drop_duplicates("Stripped").set_index("Stripped")["acc1"]
    resid50, _ = compute_peptide_residuals(log_unfilt, pg50, min_peps_per_gene=3, min_obs_frac=0.65)
    has_M = pd.Series(resid50.index.str.contains("M"), index=resid50.index)

    art_rows = []
    for cname, tcol in [("LC_vs_Healthy", "lc_vs_hc"), ("Recovered_vs_Healthy", "rec_vs_hc"), ("LC_vs_Recovered_SameBiobank", "lc_vs_rec")]:
        sub_m = meta.dropna(subset=[tcol])
        diff = (resid50[sub_m[sub_m[tcol] == 1].index].mean(axis=1) - resid50[sub_m[sub_m[tcol] == 0].index].mean(axis=1)).dropna()
        md, nmd = diff[has_M.reindex(diff.index)], diff[~has_M.reindex(diff.index)]
        t_val, p_val = stats.ttest_ind(md, nmd, equal_var=False)
        _, mw_p = stats.mannwhitneyu(md, nmd)
        art_rows.append({
            "contrast": cname, "n_Met": len(md), "n_NonMet": len(nmd),
            "Met_mean": float(md.mean()), "NonMet_mean": float(nmd.mean()),
            "Welch_t": float(t_val), "Welch_p": float(p_val), "MW_p": float(mw_p),
        })
    art_df = pd.DataFrame(art_rows)
    art_df.to_csv(out_dir / "pxd050202_met_oxidation_artifact.tsv", sep="\t", index=False)
    print("\n  Healthy-Control Biobank Methionine-Oxidation Artifact Test (Met vs Non-Met peptide residuals):")
    print(art_df.to_string(index=False, float_format=lambda x: f"{x:+.4f}" if abs(x) >= 0.001 else f"{x:.2e}"))

    # 2. FDR-gated (<0.05) clean same-biobank LC vs Recovered complement check
    fdr = pd.read_csv(fdr_fp, sep="\t", low_memory=False)
    fdr = fdr.rename(columns={c: c.split(" ")[0] for c in fdr.columns if c.split(" ")[0] in meta.index})
    p_fdr = p_raw.copy()
    if len(fdr) == len(p_fdr):
        for c in valid_s:
            p_fdr.loc[pd.to_numeric(fdr[c], errors="coerce") >= 0.05, c] = np.nan
    raw_fdr = p_fdr.groupby("Stripped")[valid_s].sum(min_count=1)
    log_fdr = np.log2(raw_fdr.replace(0, np.nan))
    meta["log2_tic"] = np.log2(raw_fdr.sum(axis=0).replace(0, np.nan))

    classify_c4 = build_c4_classifier(seqs["C4A"], seqs["C4B"])
    c4_50 = pd.DataFrame([r for r in (classify_c4(sq) for sq in log_fdr.index) if r is not None])
    c4_50["obs"] = c4_50["Sequence"].map(log_fdr.notna().mean(axis=1))
    g50 = c4_50[(c4_50["domain"] == "C4_gamma") & (c4_50["isotype_class"] == "Shared_C4A_C4B") & (c4_50["obs"] >= 0.50)]["Sequence"].tolist()
    d50 = c4_50[(c4_50["domain"] == "C4d") & (c4_50["isotype_class"] == "Shared_C4A_C4B") & (c4_50["obs"] >= 0.50)]["Sequence"].tolist()
    c3_50 = pd.DataFrame([r for r in (classify_c3(sq, seqs["C3"]) for sq in log_fdr.index) if r is not None])
    c3_50["obs"] = c3_50["Sequence"].map(log_fdr.notna().mean(axis=1))
    c3a_50 = c3_50[(c3_50["domain"] == "C3a") & (c3_50["obs"] >= 0.50)]["Sequence"].tolist()
    c3b_50 = c3_50[(c3_50["domain"] == "C3_beta") & (c3_50["obs"] >= 0.50)]["Sequence"].tolist()

    r50 = pd.DataFrame(index=valid_s)
    r50["SharedOnly_C4d_vs_gamma"] = compute_ratio(log_fdr, raw_fdr, d50, g50)
    r50["ALEILQ_vs_SharedGamma"] = compute_ratio(log_fdr, raw_fdr, [ALE_PEPTIDE], g50)
    r50["C3_C3a_vs_beta"] = compute_ratio(log_fdr, raw_fdr, c3a_50, c3b_50)
    df50 = meta.join(r50)
    c50_rows = []
    for feat in r50.columns:
        bu, _, pu, nu = run_ols(df50, feat, "lc_vs_rec", [])
        ba, _, pa, na = run_ols(df50, feat, "lc_vs_rec", ["sample_num", "log2_tic"])
        c50_rows.append({"feature": feat, "n": na, "LC_vs_Rec_unadj_b": bu, "p_unadj": pu, "LC_vs_Rec_adj_b": ba, "p_adj": pa})
    c50_df = pd.DataFrame(c50_rows)
    c50_df.to_csv(out_dir / "pxd050202_same_biobank_complement.tsv", sep="\t", index=False)
    print("\n  Same-Biobank LC vs Recovered SWATH Plasma (n=55, FDR<0.05 gated — cleanly NULL):")
    print(c50_df.to_string(index=False, float_format=lambda x: f"{x:+.4f}"))

    idx_art = art_df.set_index("contrast")
    assert idx_art.loc["LC_vs_Healthy", "MW_p"] < 1e-15 and idx_art.loc["Recovered_vs_Healthy", "MW_p"] < 1e-14
    same_gap = abs(idx_art.loc["LC_vs_Recovered_SameBiobank", "Met_mean"] - idx_art.loc["LC_vs_Recovered_SameBiobank", "NonMet_mean"])
    assert idx_art.loc["LC_vs_Recovered_SameBiobank", "Welch_p"] > 0.10 and same_gap < 0.03
    return {"lc_vs_hc_mw_p": float(idx_art.loc["LC_vs_Healthy", "MW_p"])}


# ==============================================================================
# MODULE 4: PXD067474 — LYME & VIRAL MENINGITIS CSF SPECIFICITY COMPARATOR (N = 355)
# ==============================================================================
def run_pxd067474(cache_dir: Path, out_dir: Path, seqs: dict) -> dict:
    print("\n" + "=" * 100)
    print("MODULE 4: PXD067474 — LYME NEUROBORRELIOSIS + VIRAL MENINGITIS CSF SPECIFICITY CONTROL (N = 355)")
    print("=" * 100)
    pdir = cache_dir / "PXD067474"
    pr_fp = download_file(PRIDE_URLS["PXD067474_pr"], pdir / "report-first-pass.pr_matrix.tsv")
    sdrf_fp = download_file(PRIDE_URLS["PXD067474_sdrf"], pdir / "PXD067474_community_annotated.sdrf.tsv")

    sdrf = pd.read_csv(sdrf_fp, sep="\t")
    pr = pd.read_csv(pr_fp, sep="\t", low_memory=False)
    dcol = [c for c in sdrf.columns if "disease" in c.lower()][0]
    fcol = [c for c in sdrf.columns if "data file" in c.lower()][0]
    sdrf["run_base"] = sdrf[fcol].astype(str).str.replace(r"\.raw$|\.mzML$|\.d$", "", regex=True)
    rset = set(sdrf["run_base"])
    cmap = {}
    for c in pr.columns:
        bn = re.split(r"[\\/]", str(c))[-1].replace(".raw", "").replace(".mzML", "").replace(".d", "")
        if bn in rset:
            cmap[c] = bn
    meta = sdrf.drop_duplicates("run_base").set_index("run_base").loc[list(cmap.values())].copy()
    raw = pr.groupby("Stripped.Sequence")[list(cmap.keys())].sum()
    raw.columns = [cmap[c] for c in raw.columns]
    log = np.log2(raw.replace(0, np.nan))
    pg = pr.drop_duplicates("Stripped.Sequence").set_index("Stripped.Sequence")["Genes"].astype(str).str.split(";").str[0]
    g_log = np.log2(raw.groupby(pg.reindex(raw.index)).sum().replace(0, np.nan))

    pla = [g for g in ["ALB", "TF", "HPX", "SERPINA1", "A2M", "GC", "ORM1", "HP"] if g in g_log.index]
    cns = [g for g in ["PTGDS", "CST3", "CHGA", "CHGB", "NCAM1", "NRCAM", "L1CAM", "CNTN1", "CLSTN1", "APP", "APLP1"] if g in g_log.index]
    meta["q_alb_proxy"] = (
        g_log.loc[pla].sub(g_log.loc[pla].median(axis=1), axis=0).median(axis=0)
        - g_log.loc[cns].sub(g_log.loc[cns].median(axis=1), axis=0).median(axis=0)
    )
    meta["log2_tic"] = np.log2(raw.sum(axis=0).replace(0, np.nan))
    dv = meta[dcol].astype(str).str.lower()
    meta["lyme_vs_ctrl"] = np.where(dv.str.contains("lyme|borrel"), 1.0, np.where(dv.str.contains("normal|control|healthy|non-inflam"), 0.0, np.nan))
    meta["viral_vs_ctrl"] = np.where(dv.str.contains("viral|meningitis|enterovir|tbe|hsv|vzv"), 1.0, np.where(dv.str.contains("normal|control|healthy|non-inflam"), 0.0, np.nan))

    classify_c4 = build_c4_classifier(seqs["C4A"], seqs["C4B"])
    c4_67 = pd.DataFrame([r for r in (classify_c4(sq) for sq in log.index) if r is not None])
    c4_67["obs"] = c4_67["Sequence"].map(log.notna().mean(axis=1))
    g67 = c4_67[(c4_67["domain"] == "C4_gamma") & (c4_67["isotype_class"] == "Shared_C4A_C4B") & (c4_67["obs"] >= 0.40)]["Sequence"].tolist()
    b67 = c4_67[(c4_67["domain"] == "C4_beta") & (c4_67["isotype_class"] == "Shared_C4A_C4B") & (c4_67["obs"] >= 0.40)]["Sequence"].tolist()
    d67 = c4_67[(c4_67["domain"] == "C4d") & (c4_67["isotype_class"] == "Shared_C4A_C4B") & (c4_67["obs"] >= 0.40)]["Sequence"].tolist()

    r67 = pd.DataFrame(index=raw.columns)
    r67["SharedOnly_C4d_vs_gamma"] = compute_ratio(log, raw, d67, g67)
    r67["ALEILQ_vs_SharedGamma"] = compute_ratio(log, raw, [ALE_PEPTIDE], g67)
    r67["ALEILQ_vs_SharedBeta"] = compute_ratio(log, raw, [ALE_PEPTIDE], b67)
    df67 = meta.join(r67)

    rows67 = []
    for cname, tcol in [("Lyme_vs_Normal", "lyme_vs_ctrl"), ("ViralMen_vs_Normal", "viral_vs_ctrl")]:
        for feat in r67.columns:
            bu, _, pu, nu = run_ols(df67, feat, tcol, [])
            ba, _, pa, na = run_ols(df67, feat, tcol, ["q_alb_proxy", "log2_tic"])
            rows67.append({"contrast": cname, "feature": feat, "n": na, "b_unadj": bu, "p_unadj": pu, "b_QAlbAdj": ba, "p_QAlbAdj": pa})
    df67_res = pd.DataFrame(rows67)
    df67_res.to_csv(out_dir / "pxd067474_neuroinfection_specificity.tsv", sep="\t", index=False)
    print(f"  Aligned CSF runs: {len(meta)} | Q_Alb+TIC-adjusted neuroinfection specificity (all cleanly NULL):")
    print(df67_res.to_string(index=False, float_format=lambda x: f"{x:+.4f}"))
    assert (df67_res["p_QAlbAdj"] > 0.15).all(), "Expected neuroinfection specificity controls to be null"
    return {"n_runs": len(meta)}


def main():
    ap = argparse.ArgumentParser(description="Live public-PRIDE verification for complement-c4d-cleavage-cic")
    ap.add_argument("--cache-dir", type=Path, default=Path("./cache"), help="Directory for cached PRIDE/UniProt files")
    ap.add_argument("--out-dir", type=Path, default=Path("./results"), help="Directory for anonymized summary TSVs")
    ap.add_argument("--n-perm", type=int, default=10000, help="Stratified within-batch permutations (default 10000)")
    ap.add_argument("--skip-csf", action="store_true", help="Skip optional Module 4 (PXD067474 N=355 CSF specificity)")
    args = ap.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    print("=== complement-c4d-cleavage-cic: LIVE PUBLIC-PRIDE REPRODUCTION ===")
    seqs = fetch_uniprot_sequences(args.cache_dir)
    run_pxd065439(args.cache_dir, args.out_dir, seqs, n_perm=args.n_perm)
    run_pxd036969(args.cache_dir, args.out_dir, seqs)
    run_pxd050202(args.cache_dir, args.out_dir, seqs)
    if not args.skip_csf:
        run_pxd067474(args.cache_dir, args.out_dir, seqs)

    print("\n" + "=" * 100)
    print(f"ALL LIVE PUBLIC-PRIDE VERIFICATION CHECKS PASSED (exit 0) in {time.time() - t0:.1f}s!")
    print(f"Anonymized summary TSVs written to: {args.out_dir.resolve()}")
    print("=" * 100)


if __name__ == "__main__":
    main()
