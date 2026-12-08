# Generated from docs/LD_METHODS.md by docs/ld_methods/tangle.py. Edit the document, not this file.
# Run from the repository root: python docs/ld_methods/ld_methods.py /path/to/hapmap.hmp.txt OUT_DIR

# ---- settings ---------------------------------------------------------------
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HMP = Path(sys.argv[1])                          # SoySNP50K HapMap (.hmp.txt or .hmp.txt.gz)
OUT = Path(sys.argv[2] if len(sys.argv) >= 3 else "ld_methods_py")
OUT.mkdir(parents=True, exist_ok=True)

MAF_MIN = 0.05     # minor allele frequency, per sample of accessions
CALL_MIN = 0.8     # fraction of accessions with a homozygous call
MIN_SHARED = 20    # accessions called at both SNPs of a pair
MAX_DIST = 3e6     # longest pair distance, bp
MAX_OFF = 400      # longest pair distance in SNPs (map order)
N_ACC = 200        # accessions per species in this walkthrough
PCA_EVERY = 13     # every 13th SNP of the HapMap goes into the PCA
K_NN = 15          # neighbours used to assign species
N_PC = 6           # principal components used for the neighbours

# bin edges in bp: bin k holds BINS_BP[k] <= d < BINS_BP[k + 1]
BINS_BP = np.array([0, 500, 1e3, 1.5e3, 2e3, 3e3, 4e3, 5e3, 6e3, 7.5e3, 10e3, 12.5e3, 15e3, 20e3,
                    25e3, 30e3, 40e3, 50e3, 60e3, 75e3, 100e3, 125e3, 150e3, 200e3, 250e3, 300e3,
                    400e3, 500e3, 750e3, 1e6, 1.5e6, 2e6, 3e6])


# ---- reading the HapMap -----------------------------------------------------
def open_text(path):
    """Open plain or gzip/BGZF text."""
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rb") if gz else open(path, "rb")


def read_hmp(path, every=None, cols=None):
    """rows: `every` keeps every n-th SNP (None = all); cols: accession names (None = all).
    Returns (snp table, accession names, SNPs x accessions array of one-letter calls)."""
    with open_text(path) as fh:
        head = fh.readline().rstrip(b"\r\n").decode().split("\t")
        first = 11 if head[10] == "QCcode" else 10          # first accession column (0-based)
        idx = list(range(first, len(head))) if cols is None else [head.index(c) for c in cols]
        ids, alleles, calls = [], [], []
        for k, line in enumerate(fh):
            if every is not None and k % every != 0:
                continue
            f = line.rstrip(b"\r\n").split(b"\t")
            ids.append(f[0].decode()); alleles.append(f[1].decode())
            calls.append(np.array([f[c] for c in idx], dtype="S1"))
    snps = pd.DataFrame({"ss_id": ids, "alleles": alleles})
    return snps, [head[c] for c in idx], np.vstack(calls)


def hom_code(calls, alleles):
    """Homozygous calls -> 0 (first allele) / 1 (second allele); heterozygous and missing -> NaN."""
    al = [a.split("/") for a in alleles]
    a1 = np.array([a[0] for a in al], dtype="S1")[:, None]
    a2 = np.array([a[-1] for a in al], dtype="S1")[:, None]
    X = np.full(calls.shape, np.nan)
    X[calls == a1] = 0
    X[calls == a2] = 1          # a monomorphic SNP ("A") ends up all 1 and fails the MAF filter
    return X


# ---- species groups -----------------------------------------------------------
def norm_pi(s):
    return s.replace(" ", "").upper()


def pca_scores(X, n_pc):
    mu = np.nanmean(X, axis=1, keepdims=True)
    X = X - mu                                  # centre each SNP
    X[np.isnan(X)] = 0                          # missing = mean
    s = np.sqrt((X ** 2).mean(axis=1))          # population standard deviation
    X = X[s > 0] / s[s > 0, None]
    val, vec = np.linalg.eigh(X @ X.T)          # SNP x SNP; eigenvalues in increasing order
    u = vec[:, ::-1][:, :n_pc]
    return X.T @ u                              # accessions x n_pc scores


def assign_species(P, samples, taxa):
    ref = dict(zip(taxa.accession.map(norm_pi), taxa.taxon))
    lab = np.array([ref.get(norm_pi(s), "") for s in samples])
    L = np.flatnonzero(lab != "")
    y = (lab[L] == "G. soja").astype(float)
    frac = np.empty(len(P))
    for s in range(0, len(P), 2000):            # in chunks to bound memory
        rows = np.arange(s, min(s + 2000, len(P)))
        D2 = np.zeros((len(rows), len(L)))
        for k in range(P.shape[1]):
            D2 += (P[rows, k][:, None] - P[L, k][None, :]) ** 2
        D = np.sqrt(D2)
        D[rows[:, None] == L[None, :]] = np.inf  # no voting for oneself
        nn = np.argsort(D, axis=1, kind="stable")[:, :K_NN]
        w = 1 / (np.take_along_axis(D, nn, axis=1) + 1e-6)
        frac[rows] = (w * y[nn]).sum(1) / w.sum(1)
    group = np.where(frac >= 0.8, "G. soja", np.where(frac <= 0.2, "G. max", "intermediate"))
    return pd.DataFrame({"accession": samples, "soja_neighbour_frac": frac, "group": group})


# ---- choosing the accessions ----------------------------------------------------
def pick_every_kth(groups, species, n):
    acc = sorted(groups.loc[groups.group == species, "accession"])     # byte order
    k = len(acc) // n
    return acc[::k][:n]


# ---- SNP positions and filters --------------------------------------------------
pos = pd.read_csv("data/positions/marker_positions.tsv.gz", sep="\t", low_memory=False,
                  usecols=["ss_id", "chrom_gnm4", "pos_gnm4", "chrom_gnm2", "pos_gnm2"])


def place(snps):
    """SNP table with gnm4 positions, kept rows in chromosome/position order."""
    s = snps[["ss_id"]].assign(row=np.arange(len(snps))).merge(pos, on="ss_id", how="left")
    s = s[s.chrom_gnm4.fillna("").str.match(r"^Gm\d\d$") & s.pos_gnm4.notna()]
    return s.sort_values(["chrom_gnm4", "pos_gnm4"], kind="stable").reset_index(drop=True)


def snp_filter(X):
    n = (~np.isnan(X)).sum(1)                   # homozygous calls per SNP
    p = np.nansum(X, 1) / np.maximum(n, 1)      # frequency of the second allele
    maf = np.minimum(p, 1 - p)
    return (n >= CALL_MIN * X.shape[1]) & (maf >= MAF_MIN)


# ---- r2 between two SNPs ----------------------------------------------------------
def r2_pairs(X0, V, i, j):
    W = V[i] & V[j]                                     # accessions called at both SNPs
    n = W.sum(1)
    a = X0[i] * W
    b = X0[j] * W
    pa = a.sum(1) / np.maximum(n, 1)                    # allele frequency at SNP i
    pb = b.sum(1) / np.maximum(n, 1)                    # allele frequency at SNP j
    D = (a * b).sum(1) / np.maximum(n, 1) - pa * pb     # LD coefficient
    den = pa * (1 - pa) * pb * (1 - pb)
    ok = (den > 0) & (n >= MIN_SHARED)
    return np.where(ok, D ** 2 / np.where(ok, den, 1), np.nan)


# ---- all SNP pairs up to 3 Mb apart ---------------------------------------------
def pairs_r2(X0, V, chrom, bp):
    m = len(bp)
    res = []
    for off in range(1, min(MAX_OFF, m - 1) + 1):
        i = np.arange(m - off)
        j = i + off
        ok = (chrom[i] == chrom[j]) & (bp[j] - bp[i] <= MAX_DIST)
        if not ok.any():
            break
        i, j = i[ok], j[ok]
        res.append(pd.DataFrame({"left": i, "d": bp[j] - bp[i], "r2": r2_pairs(X0, V, i, j)}))
    out = pd.concat(res, ignore_index=True)
    return out[out.r2.notna()].reset_index(drop=True)


# ---- background r2 ------------------------------------------------------------------
def unlinked_r2(X0, V, chrom):
    m = len(chrom)
    i = np.arange(m)
    j = (i + m // 2) % m
    ok = chrom[i] != chrom[j]
    return float(np.nanmean(r2_pairs(X0, V, i[ok], j[ok])))


# ---- binning --------------------------------------------------------------------------
def bin_means(d, r2):
    k = np.digitize(d, BINS_BP)                     # bin index, 1 to 32 (as in R)
    nb = len(BINS_BP) - 1
    n = np.array([(k == b).sum() for b in range(1, nb + 1)])
    s = np.array([r2[k == b].sum() for b in range(1, nb + 1)])
    return pd.DataFrame({"bin_start_bp": BINS_BP[:-1], "bin_end_bp": BINS_BP[1:], "n_pairs": n,
                         "mean_r2": np.where(n >= 20, s / np.maximum(n, 1), np.nan)})


# ---- the decay curve -------------------------------------------------------------------
def pava_dec(y, w):
    """Weighted isotonic regression, non-increasing (pool adjacent violators)."""
    vals, wts, cnts = [], [], []
    for yi, wi in zip(y, w):
        vals.append(yi); wts.append(wi); cnts.append(1)
        while len(vals) > 1 and vals[-2] < vals[-1]:              # a rise: pool the two blocks
            v2, w2, c2 = vals.pop(), wts.pop(), cnts.pop()
            v1, w1, c1 = vals.pop(), wts.pop(), cnts.pop()
            vals.append((v1 * w1 + v2 * w2) / (w1 + w2)); wts.append(w1 + w2); cnts.append(c1 + c2)
    return np.repeat(vals, cnts)


def decay_curve(bins):
    b = bins[(bins.n_pairs >= 20) & bins.mean_r2.notna()]
    mid = np.sqrt(np.maximum(b.bin_start_bp, 250) * b.bin_end_bp).to_numpy()   # geometric midpoints
    y = pava_dec(b.mean_r2.to_numpy(), b.n_pairs.to_numpy(float))
    # a function of distance (bp); np.interp stays flat beyond the end bins
    return lambda d: np.interp(np.log10(np.maximum(np.asarray(d, float), 1)), np.log10(mid), y)


# ---- half-decay and threshold distances ----------------------------------------------
def dist_at(curve, target, lo=100.0, hi=3e6):
    if curve(lo) <= target or curve(hi) > target:
        return np.nan
    for _ in range(100):
        mid = np.sqrt(lo * hi)                   # bisection on log distance
        lo, hi = (mid, hi) if curve(mid) > target else (lo, mid)
    return hi


# ---- arms and pericentromeres -----------------------------------------------------------
het = pd.read_csv("data/raw/reference/heterochromatin_song2016.tsv", sep="\t")


def snp_region(s):
    h = het.set_index("chromosome")
    start = s.chrom_gnm2.map(h.heterochromatin_start_bp).to_numpy(float)
    end = s.chrom_gnm2.map(h.heterochromatin_end_bp).to_numpy(float)
    p2 = np.where(s.chrom_gnm2 == s.chrom_gnm4, s.pos_gnm2, np.nan).astype(float)
    return np.where(np.isnan(p2) | np.isnan(start), "",
                    np.where((p2 >= start) & (p2 <= end), "pericentromeric", "euchromatic"))


# ---- how much of the genome the arrays cover ------------------------------------------
chroms = pd.read_csv("data/raw/reference/chromosomes.tsv", sep="\t")
mk = pd.read_csv("data/markers/soysnp50k.tsv.gz", sep="\t", usecols=["ss_id", "on_array", "in_6k"])
arr_pos = mk.merge(pos, on="ss_id")
arr_pos = arr_pos[arr_pos.chrom_gnm4.fillna("").str.match(r"^Gm\d\d$") & arr_pos.pos_gnm4.notna()]
arrays = {"SoySNP50K": arr_pos[arr_pos.on_array == "yes"], "SoySNP6K": arr_pos[arr_pos.in_6k == "yes"]}


def grid_distances(a, step=1000):
    """Distance from each grid point to the nearest marker, and the point's region."""
    out = []
    for r in chroms.itertuples():
        L = r.length_gnm4
        p = np.sort(a.loc[a.chrom_gnm4 == r.chromosome, "pos_gnm4"].to_numpy(float))
        g = np.arange(step / 2, L, step)
        k = np.searchsorted(p, g, side="right")     # markers at or left of each point
        left = np.where(k > 0, g - p[np.maximum(k - 1, 0)], np.inf)
        right = np.where(k < len(p), p[np.minimum(k, len(p) - 1)] - g, np.inf)
        h = het[het.chromosome == r.chromosome].iloc[0]
        sc = L / r.length_gnm2                      # gnm2 boundaries scaled to gnm4 length
        peri = (g >= h.heterochromatin_start_bp * sc) & (g <= h.heterochromatin_end_bp * sc)
        out.append(pd.DataFrame({"near": np.minimum(left, right),
                                 "region": np.where(peri, "pericentromeric", "euchromatic")}))
    return pd.concat(out, ignore_index=True)


# ---- running everything --------------------------------------------------------------------
def fmt(df):                                     # 6 significant digits, as in R
    df = df.copy()
    for c in df.columns:
        if df[c].dtype == float:
            df[c] = [("" if np.isnan(v) else "%.6g" % v) for v in df[c]]
    return df


# species groups
print(f"reading every {PCA_EVERY}th SNP for the PCA")
snps, samples, calls = read_hmp(HMP, every=PCA_EVERY)
P = pca_scores(hom_code(calls, snps.alleles), N_PC)
groups = assign_species(P, samples, pd.read_csv("config/reference_taxa.tsv", sep="\t"))
del snps, samples, calls, P
fmt(groups).to_csv(OUT / "accession_groups.tsv", sep="\t", index=False)
print(groups.group.value_counts())

# accessions and their genotypes
chosen = {"max": pick_every_kth(groups, "G. max", N_ACC),
          "soja": pick_every_kth(groups, "G. soja", N_ACC)}
print(f"reading all SNPs for {2 * N_ACC} accessions")
snps, samples, calls = read_hmp(HMP, cols=chosen["max"] + chosen["soja"])
s = place(snps)                                  # positioned SNPs in map order
Xall = hom_code(calls, snps.alleles)[s.row.to_numpy()]
col = {a: k for k, a in enumerate(samples)}
region_snp = snp_region(s)

bins_out, summ_out, half = [], [], {}
for sp, accs in chosen.items():
    X = Xall[:, [col[a] for a in accs]]
    keep = snp_filter(X)
    X = X[keep]
    V = ~np.isnan(X)
    X0 = np.where(V, X, 0)
    chrom = s.chrom_gnm4.to_numpy()[keep]
    bp = s.pos_gnm4.to_numpy(float)[keep]
    pr = pairs_r2(X0, V, chrom, bp)
    bg = unlinked_r2(X0, V, chrom)
    reg = region_snp[keep][pr.left.to_numpy()]   # each pair takes its left SNP's region
    for rg in ("all", "euchromatic", "pericentromeric"):
        sel = np.ones(len(pr), bool) if rg == "all" else reg == rg
        d, r2 = pr.d.to_numpy()[sel], pr.r2.to_numpy()[sel]
        b = bin_means(d, r2)
        cv = decay_curve(b)
        r0 = float(cv(250.0))
        half[(sp, rg)] = dist_at(cv, bg + (r0 - bg) / 2)
        bins_out.append(b.assign(species=sp, region=rg))
        summ_out.append({"species": sp, "region": rg, "n_accessions": X.shape[1], "n_snps": X.shape[0],
                         "n_pairs": int(sel.sum()), "r2_unlinked": bg, "r2_first_bin": r0,
                         "mean_r2_0_10kb": r2[d < 10e3].mean(), "half_decay_bp": half[(sp, rg)],
                         "d_r2_0.3_bp": dist_at(cv, 0.3), "d_r2_0.2_bp": dist_at(cv, 0.2),
                         "d_r2_0.1_bp": dist_at(cv, 0.1)})
    print(f"{sp}: {X.shape[0]} SNPs, {len(pr)} pairs, half-decay {half[(sp, 'all')] / 1e3:.1f} kb")
B = pd.concat(bins_out, ignore_index=True)
B = B[["species", "region"] + [c for c in B.columns if c not in ("species", "region")]]
fmt(B).to_csv(OUT / "ld_bins.tsv", sep="\t", index=False)
fmt(pd.DataFrame(summ_out)).to_csv(OUT / "ld_summary.tsv", sep="\t", index=False)

# array coverage
tag_out = []
for arr, a in arrays.items():
    gd = grid_distances(a)
    for sp in chosen:
        hd = np.where(gd.region == "euchromatic", half[(sp, "euchromatic")], half[(sp, "pericentromeric")])
        for rg in ("genome", "euchromatic", "pericentromeric"):
            sel = np.ones(len(gd), bool) if rg == "genome" else (gd.region == rg).to_numpy()
            tag_out.append({"array": arr, "species": sp, "region": rg, "frac_genome": sel.mean(),
                            "median_dist_to_nearest_marker_bp": float(np.median(gd.near[sel])),
                            "frac_within_half_decay": float((gd.near[sel] <= hd[sel]).mean())})
fmt(pd.DataFrame(tag_out)).to_csv(OUT / "array_tagging.tsv", sep="\t", index=False)
print("done:", OUT)
