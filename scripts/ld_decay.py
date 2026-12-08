"""Linkage-disequilibrium decay in G. max and G. soja on the SoySNP50K, and what it means for
marker density.

    python scripts/ld_decay.py --hmp /path/to/glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt[.gz]

The input is the public SoySNP50K genotype set of the USDA Soybean Germplasm Collection (Song et
al. 2015; SoyBase "SNP50K Wm82.a4 HapMap", about 128 MB, not committed because of its size; see
docs/LD.md). The script

  1. reads the HapMap (cached as a .npz next to it),
  2. assigns each accession to G. max or G. soja from the first principal component of the
     genotypes, anchored by the 303 lines of the GRKN panel with known species
     (config/grkn_panel.tsv); intermediate accessions are left out,
  3. computes r2 between every pair of SNPs up to `--max-dist` apart within each group
     (homozygous calls only, pairwise-complete), for the whole collection and for the GRKN panel,
  4. fits the Hill & Weir (1988) expectation to the r2-vs-distance cloud, and
  5. relates the decay to the spacing of the SoySNP50K and SoySNP6K markers (data/positions).

Outputs go to data/ld/ and figures/. Random subsampling uses a fixed seed, so reruns reproduce.
"""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

from common import DATA, RAW, ROOT, write_tsv

SEED = 20261208
BINS_BP = np.array([0, 500, 1e3, 1.5e3, 2e3, 3e3, 4e3, 5e3, 6e3, 7.5e3, 10e3, 12.5e3, 15e3, 20e3, 25e3, 30e3, 40e3,
                    50e3, 60e3, 75e3, 100e3, 125e3, 150e3, 200e3, 250e3, 300e3, 400e3, 500e3, 750e3, 1e6, 1.5e6,
                    2e6, 3e6])
MAF_MIN, CALL_MIN = 0.05, 0.8


# ----------------------------------------------------------------------------- input

def read_hmp(path: Path) -> tuple[pd.DataFrame, list[str], np.ndarray]:
    """HapMap -> (snp table, sample ids, int8 genotypes [snp x sample]: 0/2 homozygous, 1 het, -1 missing).

    0 = homozygous for the first allele in the `alleles` column, 2 = for the second.
    """
    cache = path.with_suffix(path.suffix + ".npz")
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        return pd.DataFrame(z["snps"], columns=["ss_id", "alleles", "chrom", "pos"]), list(z["samples"]), z["G"]
    with open(path, "rb") as fh:
        op = gzip.open if fh.read(2) == b"\x1f\x8b" else open
    snps, rows = [], []
    lut = np.full(256, -1, np.int8)
    with op(path, "rb") as fh:
        header = fh.readline().rstrip(b"\r\n").split(b"\t")
        first = 11 if header[10] == b"QCcode" else 10
        samples = [h.decode() for h in header[first:]]
        for line in fh:
            f = line.rstrip(b"\r\n").split(b"\t", first)
            al = f[1].decode().split("/")
            a1, a2 = al[0], al[-1]
            lut[:] = 1  # any other IUPAC code = heterozygous
            lut[ord(a1)], lut[ord(a2)] = 0, 2
            lut[ord("N")] = lut[ord("-")] = lut[ord("0")] = -1
            calls = np.frombuffer(f[first], np.uint8)[::2]
            rows.append(lut[calls])
            snps.append((f[0].decode(), f[1].decode(), f[2].decode().split(".")[-1].upper().replace("GM", "Gm"), int(f[3])))
    G = np.vstack(rows)
    snps = np.array(snps, dtype=object)
    np.savez(cache, snps=snps, samples=np.array(samples, dtype=object), G=G)
    return pd.DataFrame(snps, columns=["ss_id", "alleles", "chrom", "pos"]), samples, G


def norm_pi(s: str) -> str:
    return s.replace(" ", "").upper()


# ----------------------------------------------------------------------------- species groups

def classify(G: np.ndarray, samples: list[str], panel: pd.DataFrame, taxa: pd.DataFrame, rng,
             n_pc: int = 6, k: int = 15) -> pd.DataFrame:
    """Assign accessions to G. max / G. soja by k-nearest neighbours in genotype PC space.

    PCs come from a random 3,000-SNP subset (homozygous calls, mean-imputed, standardised). Labelled
    accessions are the GRKN panel (config/grkn_panel.tsv, species as recorded) plus GRIN taxonomy for
    genotyped accessions in the pedigree explorer (config/reference_taxa.tsv). An accession is G. soja
    when >= 80% of its k labelled neighbours (distance-weighted) are soja, G. max when <= 20%, otherwise
    intermediate. Labelled accessions do not vote for themselves, so their group is a genotype-based
    check of the recorded species. PC1 alone is not enough: a group of old Chinese G. max cultivars (Peking, Kingwa,
    Wilson ...) lies as far along PC1 as the wild accessions but on a different PC2 arm.
    """
    idx = rng.choice(G.shape[0], 3000, replace=False)
    X = G[idx].astype(float)
    X[(X < 0) | (X == 1)] = np.nan
    mu = np.nanmean(X, 1, keepdims=True)
    X = np.where(np.isnan(X), mu, X) - mu
    sd = X.std(1)
    X = X[sd > 0] / sd[sd > 0, None]
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    P = (vt[:n_pc] * s[:n_pc, None]).T
    pc = pd.DataFrame({"accession": samples, "pc1": P[:, 0], "pc2": P[:, 1]})
    pc["acc_norm"] = pc.accession.map(norm_pi)
    sp = dict(zip(panel.line.map(norm_pi), panel.species))
    pc["panel_species"] = pc.acc_norm.map(sp).fillna("")
    ref = dict(zip(taxa.accession.map(norm_pi), taxa.taxon))
    lab = pc.panel_species.where(pc.panel_species != "", pc.acc_norm.map(ref).fillna(""))
    L = np.flatnonzero(lab.to_numpy() != "")
    y = (lab.to_numpy()[L] == "G. soja").astype(float)
    frac = np.empty(len(pc))
    for i0 in range(0, len(pc), 2000):
        D = np.sqrt(((P[i0:i0 + 2000, None, :] - P[None, L, :]) ** 2).sum(-1))
        rows_ = np.arange(i0, min(i0 + 2000, len(pc)))
        self_ = rows_[:, None] == L[None, :]
        D[self_] = np.inf  # an accession does not vote for itself (leave-one-out)
        nn = np.argsort(D, 1)[:, :k]
        w = 1 / (np.take_along_axis(D, nn, 1) + 1e-6)
        frac[i0:i0 + 2000] = (w * y[nn]).sum(1) / w.sum(1)
    if pc.loc[pc.panel_species == "G. soja", "pc1"].median() < 0:
        pc[["pc1", "pc2"]] *= -1
    pc["soja_neighbour_frac"] = frac
    pc["group"] = np.where(frac >= 0.8, "G. soja", np.where(frac <= 0.2, "G. max", "intermediate"))
    pc["in_grkn_panel"] = np.where(pc.panel_species != "", "yes", "no")
    pc["label_used"] = lab.str.replace("G. ", "", regex=False)
    return pc[["accession", "pc1", "pc2", "soja_neighbour_frac", "group", "in_grkn_panel", "label_used", "panel_species"]]


# ----------------------------------------------------------------------------- r2

def prep(G: np.ndarray, cols: np.ndarray, keep_snp: np.ndarray):
    """Homozygous-only 0/1 matrix and validity mask for the chosen samples; filtered SNP index."""
    g = G[:, cols]
    valid = (g == 0) | (g == 2)
    x = (g == 2).astype(np.float32)
    n = valid.sum(1)
    p = np.where(n > 0, (x * valid).sum(1) / np.maximum(n, 1), 0)
    maf = np.minimum(p, 1 - p)
    ok = keep_snp & (n >= CALL_MIN * len(cols)) & (maf >= MAF_MIN)
    return x[ok], valid[ok], np.flatnonzero(ok), maf[ok]


def pair_r2(x, v, chrom, pos, max_dist: float, max_off: int = 400):
    """r2 for every SNP pair on the same chromosome within max_dist (pairwise-complete)."""
    out_d, out_r, out_i = [], [], []
    m = len(pos)
    for off in range(1, max_off + 1):
        i = np.arange(m - off)
        j = i + off
        same = (chrom[i] == chrom[j]) & ((pos[j] - pos[i]) <= max_dist)
        if not same.any():
            break
        i, j = i[same], j[same]
        w = v[i] & v[j]
        n = w.sum(1).astype(np.float64)
        a, b = x[i] * w, x[j] * w
        sa, sb, sab = a.sum(1), b.sum(1), (a * b).sum(1)
        pa, pb = sa / np.maximum(n, 1), sb / np.maximum(n, 1)
        cov = sab / np.maximum(n, 1) - pa * pb
        den = pa * (1 - pa) * pb * (1 - pb)
        r2 = np.where((den > 0) & (n >= 20), cov ** 2 / np.where(den > 0, den, 1), np.nan)
        out_d.append(pos[j] - pos[i]); out_r.append(r2); out_i.append(i)
    d, r, ii = np.concatenate(out_d), np.concatenate(out_r), np.concatenate(out_i)
    ok = ~np.isnan(r)
    return d[ok], r[ok], ii[ok]


def unlinked_r2(x, v, chrom, rng, n_pairs=20000) -> float:
    """Mean r2 between random SNPs on different chromosomes (background from structure + sampling)."""
    m = len(chrom)
    i, j = rng.integers(0, m, n_pairs), rng.integers(0, m, n_pairs)
    keep = chrom[i] != chrom[j]
    i, j = i[keep], j[keep]
    w = v[i] & v[j]
    n = w.sum(1)
    a, b = x[i] * w, x[j] * w
    pa, pb = a.sum(1) / np.maximum(n, 1), b.sum(1) / np.maximum(n, 1)
    cov = (a * b).sum(1) / np.maximum(n, 1) - pa * pb
    den = pa * (1 - pa) * pb * (1 - pb)
    r2 = np.where(den > 0, cov ** 2 / np.where(den > 0, den, 1), np.nan)
    return float(np.nanmean(r2))


def hill_weir(d, rho, n):
    C = rho * d
    return ((10 + C) / ((2 + C) * (11 + C))) * (1 + ((3 + C) * (12 + 12 * C + C ** 2)) / (n * (2 + C) * (11 + C)))


def fit_decay(d, r2, n):
    """Fit Hill & Weir with a free plateau scale: r2 = bg + (top) * HW(rho d)/HW(0); return params."""
    def f(dd, log_rho, top, bg):
        rho = np.exp(log_rho)
        return bg + top * hill_weir(dd, rho, n) / hill_weir(0.0, rho, n)
    # fit on bin means (weights = pair counts) to keep it fast and robust
    p0 = [np.log(1e-4), max(r2[d < 5e3].mean() if (d < 5e3).any() else r2.mean(), 0.05), 0.02]
    (lr, top, bg), _ = curve_fit(f, d, r2, p0=p0, bounds=([np.log(1e-9), 0, 0], [np.log(1), 1, 0.5]), maxfev=20000)
    return np.exp(lr), top, bg, (lambda dd: f(dd, lr, top, bg))


def dist_at(curve, target, lo=100.0, hi=3e6):
    """Smallest distance where a decreasing curve falls to target; nan if it is below target already
    at `lo` or still above it at `hi`."""
    if curve(lo) <= target or curve(hi) > target:
        return np.nan
    for _ in range(100):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if curve(mid) > target else (lo, mid)
    return hi


def bin_stats(d, r2):
    b = np.digitize(d, BINS_BP) - 1
    out = []
    for k in range(len(BINS_BP) - 1):
        s = b == k
        out.append((BINS_BP[k], BINS_BP[k + 1], int(s.sum()), r2[s].mean() if s.sum() >= 20 else np.nan,
                    np.median(r2[s]) if s.sum() >= 20 else np.nan, np.quantile(r2[s], 0.9) if s.sum() >= 20 else np.nan))
    return out


def pava_dec(y, w):
    """Weighted non-increasing isotonic regression."""
    vals, wts, cnts = [], [], []
    for yi, wi in zip(y, w):
        vals.append(yi); wts.append(wi); cnts.append(1)
        while len(vals) > 1 and vals[-2] < vals[-1]:
            v2, w2, c2 = vals.pop(), wts.pop(), cnts.pop()
            v1, w1, c1 = vals.pop(), wts.pop(), cnts.pop()
            vals.append((v1 * w1 + v2 * w2) / (w1 + w2)); wts.append(w1 + w2); cnts.append(c1 + c2)
    return np.repeat(vals, cnts)


def empirical_curve(stats):
    """Decay curve from binned mean r2: isotonic (non-increasing) in distance, linear in log10 distance
    between bin midpoints (geometric), constant beyond the first and last bins."""
    st = [r for r in stats if r[2] >= 20 and not np.isnan(r[3])]
    mid = np.array([np.sqrt(max(r[0], 250.0) * r[1]) for r in st])
    y = pava_dec(np.array([r[3] for r in st]), np.array([r[2] for r in st], float))
    lx = np.log10(mid)
    return lambda dd: np.interp(np.log10(np.maximum(np.asarray(dd, float), 1.0)), lx, y)


# ----------------------------------------------------------------------------- marker spacing

def euchromatic(chrom: np.ndarray, pos2: np.ndarray, het: pd.DataFrame) -> np.ndarray:
    h = het.set_index("chromosome")
    s = pd.Series(chrom).map(h.heterochromatin_start_bp).to_numpy(float)
    e = pd.Series(chrom).map(h.heterochromatin_end_bp).to_numpy(float)
    res = np.where(np.isnan(pos2) | np.isnan(s), "", np.where((pos2 >= s) & (pos2 <= e), "pericentromeric", "euchromatic"))
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hmp", required=True, type=Path)
    ap.add_argument("--max-dist", type=float, default=3e6)
    ap.add_argument("--n-max", type=int, default=1000, help="G. max accessions sampled from the collection")
    ap.add_argument("--n-soja", type=int, default=1000, help="G. soja accessions sampled from the collection")
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    out = DATA / "ld"
    figdir = ROOT / "figures"

    snps, samples, G = read_hmp(args.hmp)
    print(f"  {G.shape[0]:,} SNPs x {G.shape[1]:,} accessions")
    panel = pd.read_csv(ROOT / "config" / "grkn_panel.tsv", sep="\t")
    pos = pd.read_csv(DATA / "positions" / "marker_positions.tsv.gz", sep="\t", low_memory=False)
    het = pd.read_csv(RAW / "reference" / "heterochromatin_song2016.tsv", sep="\t")

    # use the current SoyBase gnm4 coordinates (the HapMap predates the 2025 off-by-one fix)
    snps = snps.merge(pos[["ss_id", "chrom_gnm4", "pos_gnm4", "chrom_gnm2", "pos_gnm2"]], on="ss_id", how="left")
    keep = (snps.chrom_gnm4.fillna("").str.match(r"Gm\d\d$") & snps.pos_gnm4.notna()).to_numpy()
    order = np.lexsort((snps.pos_gnm4.fillna(0).to_numpy(), snps.chrom_gnm4.fillna("Z").to_numpy()))
    snps, G, keep = snps.iloc[order].reset_index(drop=True), G[order], keep[order]
    chrom = snps.chrom_gnm4.fillna("").to_numpy()
    p4 = snps.pos_gnm4.fillna(-1).to_numpy(float)
    region = euchromatic(snps.chrom_gnm2.fillna("").to_numpy(),
                         np.where(snps.chrom_gnm2 == snps.chrom_gnm4, snps.pos_gnm2, np.nan).astype(float), het)

    # ---- species groups
    taxa = pd.read_csv(ROOT / "config" / "reference_taxa.tsv", sep="\t")
    groups = classify(G, samples, panel, taxa, rng)
    write_tsv(groups.drop(columns=["panel_species"]).round({"pc1": 3, "pc2": 3, "soja_neighbour_frac": 3}),
              out / "accession_groups.tsv.gz")
    gc = groups.group.value_counts()
    print("  groups:", gc.to_dict())
    pan = groups[groups.in_grkn_panel == "yes"]
    mis = pan[pan.group != pan.panel_species]
    print(f"  GRKN panel lines found: {len(pan)}; PC group differs from recorded species for {len(mis)}: "
          f"{mis.accession.tolist()[:10]}")

    sets = {}
    acc = groups.reset_index(drop=True)
    for sp, n_take, tag in (("G. max", args.n_max, "max"), ("G. soja", args.n_soja, "soja")):
        idx = np.flatnonzero((acc.group == sp).to_numpy())
        take = np.sort(rng.choice(idx, min(n_take, len(idx)), replace=False))
        sets[f"collection_{tag}"] = (sp, "USDA collection (SoySNP50K, Song et al. 2015)", take)
        pidx = np.flatnonzero(((acc.in_grkn_panel == "yes") & (acc.panel_species == sp)).to_numpy())
        sets[f"grkn_panel_{tag}"] = (sp, "GRKN GWAS panel (same genotypes)", pidx)
    # equal-size comparison: the panel's soja count sets n for a matched max sample
    n_ps = len(sets["grkn_panel_soja"][2])
    idx = np.flatnonzero((acc.group == "G. max").to_numpy())
    sets["collection_max_n_matched"] = ("G. max", f"USDA collection, {n_ps} random G. max (n matched to panel soja)",
                                        np.sort(rng.choice(idx, n_ps, replace=False)))
    idx = np.flatnonzero((acc.group == "G. soja").to_numpy())
    sets["collection_soja_n_matched"] = ("G. soja", f"USDA collection, {n_ps} random G. soja (n matched to panel soja)",
                                         np.sort(rng.choice(idx, n_ps, replace=False)))

    bins_rows, summ_rows, reg_rows, chr_rows, curves = [], [], [], [], {}
    mids = np.sqrt(BINS_BP[:-1] * BINS_BP[1:]); mids[0] = BINS_BP[1] / 2
    for name, (sp, desc, cols) in sets.items():
        x, v, ix, maf = prep(G, cols, keep)
        d, r2, ii = pair_r2(x, v, chrom[ix], p4[ix], args.max_dist)
        bg = unlinked_r2(x, v, chrom[ix], rng)
        n = len(cols)
        rg = region[ix][ii]
        for lab, sel in (("all", np.ones(len(d), bool)), ("euchromatic", rg == "euchromatic"),
                         ("pericentromeric", rg == "pericentromeric")):
            st = bin_stats(d[sel], r2[sel])
            for r in st:
                bins_rows.append({"set": name, "region": lab, "bin_start_bp": int(r[0]), "bin_end_bp": int(r[1]),
                                  "n_pairs": r[2], "mean_r2": r[3], "median_r2": r[4], "q90_r2": r[5]})
            cr = empirical_curve(st)
            curves[name if lab == "all" else f"{name}|{lab}"] = cr
            r0 = cr(250.0)
            row = {"set": name, "species": sp, "description": desc, "region": lab, "n_accessions": n,
                   "n_snps": len(ix), "n_pairs": int(sel.sum()), "r2_unlinked": bg, "r2_first_bin": r0,
                   "mean_r2_0_10kb": r2[sel & (d < 10e3)].mean(),
                   "mean_r2_10_25kb": r2[sel & (d >= 10e3) & (d < 25e3)].mean(),
                   "mean_r2_50_100kb": r2[sel & (d >= 50e3) & (d < 100e3)].mean(),
                   "mean_r2_250_500kb": r2[sel & (d >= 250e3) & (d < 500e3)].mean(),
                   "half_decay_bp": dist_at(cr, bg + (r0 - bg) / 2),
                   "d_r2_0.5_bp": dist_at(cr, 0.5), "d_r2_0.3_bp": dist_at(cr, 0.3),
                   "d_r2_0.2_bp": dist_at(cr, 0.2), "d_r2_0.1_bp": dist_at(cr, 0.1)}
            if lab == "all":
                sub = rng.choice(len(d), min(len(d), 300000), replace=False)
                try:
                    rho, *_ = fit_decay(d[sub], r2[sub], n)
                except RuntimeError:
                    rho = np.nan
                row["rho_hill_weir_per_bp"] = rho
                summ_rows.append(row)
            else:
                reg_rows.append(row)
        print(f"  {name}: n={n}, {len(ix):,} SNPs, {len(d):,} pairs, half-decay "
              f"{summ_rows[-1]['half_decay_bp'] / 1e3:.1f} kb, r2 0-10 kb {summ_rows[-1]['mean_r2_0_10kb']:.2f}")
        # per chromosome: nonparametric distance where binned mean r2 first falls below 0.2
        cc = chrom[ix][ii]
        for c in sorted(set(cc)):
            s = cc == c
            mm = pd.Series(r2[s]).groupby(np.digitize(d[s], BINS_BP)).mean()
            below = [BINS_BP[k - 1] for k, val in mm.items() if val < 0.2]
            chr_rows.append({"set": name, "chromosome": c, "n_pairs": int(s.sum()),
                             "mean_r2_0_25kb": r2[s & (d < 25e3)].mean(),
                             "mean_r2_50_100kb": r2[s & (d >= 50e3) & (d < 100e3)].mean(),
                             "first_bin_below_0.2_bp": min(below) if below else np.nan})

    write_tsv(pd.DataFrame(bins_rows), out / "ld_decay_bins.tsv", float_format="%.4f")
    S = pd.DataFrame(summ_rows).drop(columns=["region"])
    Ltot = float(pd.read_csv(RAW / "reference" / "chromosomes.tsv", sep="\t").length_gnm4.sum())
    # evenly spaced markers needed so that no point is farther than the given distance from one
    S["markers_needed_half_decay"] = np.ceil(Ltot / (2 * S.half_decay_bp))
    S["markers_needed_r2_0.2"] = np.ceil(Ltot / (2 * S["d_r2_0.2_bp"]))
    write_tsv(S, out / "ld_decay_summary.tsv", float_format="%.4g")
    R = pd.DataFrame(reg_rows).drop(columns=["description", "species", "n_accessions", "n_snps"])
    write_tsv(R, out / "ld_decay_by_region.tsv", float_format="%.4g")
    write_tsv(pd.DataFrame(chr_rows), out / "ld_decay_by_chromosome.tsv", float_format="%.4g")

    # ---- marker spacing and how much of the genome the arrays tag
    chroms = pd.read_csv(RAW / "reference" / "chromosomes.tsv", sep="\t")
    pos_ok = pos[pos.chrom_gnm4.fillna("").str.match(r"Gm\d\d$") & pos.pos_gnm4.notna()]
    mk = pd.read_csv(DATA / "markers" / "soysnp50k.tsv.gz", sep="\t", usecols=["ss_id", "on_array", "in_6k"])
    pos_ok = pos_ok.merge(mk, on="ss_id")
    arrays = {"SoySNP50K": pos_ok[pos_ok.on_array == "yes"], "SoySNP6K": pos_ok[pos_ok.in_6k == "yes"]}
    gap_rows, cov_rows = [], []
    step = 1000
    for arr, a in arrays.items():
        gaps_all, near_all, reg_all = [], [], []
        for r in chroms.itertuples():
            c, L = r.chromosome, int(r.length_gnm4)
            p = np.sort(a.loc[a.chrom_gnm4 == c, "pos_gnm4"].to_numpy(float))
            gaps = np.diff(p)
            gaps_all.append(gaps)
            grid = np.arange(step / 2, L, step)
            k = np.searchsorted(p, grid)
            left = np.where(k > 0, grid - p[np.clip(k - 1, 0, len(p) - 1)], np.inf)
            right = np.where(k < len(p), p[np.clip(k, 0, len(p) - 1)] - grid, np.inf)
            near = np.minimum(left, right)
            near_all.append(near)
            # region on gnm4 approximated by scaling the gnm2 boundaries by relative length
            hrow = het[het.chromosome == c].iloc[0]
            sc = L / float(r.length_gnm2)
            reg_all.append(np.where((grid >= hrow.heterochromatin_start_bp * sc) & (grid <= hrow.heterochromatin_end_bp * sc),
                                    "pericentromeric", "euchromatic"))
            gap_rows.append({"array": arr, "chromosome": c, "length_bp_gnm4": L, "n_markers": len(p),
                             "markers_per_Mb": len(p) / L * 1e6, "median_gap_bp": np.median(gaps),
                             "mean_gap_bp": gaps.mean(), "q90_gap_bp": np.quantile(gaps, 0.9),
                             "max_gap_bp": gaps.max()})
        g = np.concatenate(gaps_all)
        Ltot = int(chroms.length_gnm4.sum())
        gap_rows.append({"array": arr, "chromosome": "Genome", "length_bp_gnm4": Ltot, "n_markers": int(len(g) + 20),
                         "markers_per_Mb": (len(g) + 20) / Ltot * 1e6, "median_gap_bp": np.median(g),
                         "mean_gap_bp": g.mean(), "q90_gap_bp": np.quantile(g, 0.9), "max_gap_bp": g.max()})
        near, regs = np.concatenate(near_all), np.concatenate(reg_all)
        for name in ("collection_max", "collection_soja", "grkn_panel_max", "grkn_panel_soja"):
            e_all = np.empty(len(near))
            for lab in ("euchromatic", "pericentromeric"):
                sel = regs == lab
                e_all[sel] = curves.get(f"{name}|{lab}", curves[name])(near[sel])
            hd_r = {lab: dict(zip([r["region"] for r in reg_rows if r["set"] == name],
                                  [r["half_decay_bp"] for r in reg_rows if r["set"] == name])).get(lab, np.nan)
                    for lab in ("euchromatic", "pericentromeric")}
            hd_all = np.where(regs == "euchromatic", hd_r["euchromatic"], hd_r["pericentromeric"])
            for lab, sel in (("genome", np.ones(len(near), bool)), ("euchromatic", regs == "euchromatic"),
                             ("pericentromeric", regs == "pericentromeric")):
                e = e_all[sel]
                cov_rows.append({"array": arr, "set": name, "region": lab, "frac_genome": sel.mean(),
                                 "median_dist_to_nearest_marker_bp": np.median(near[sel]),
                                 "mean_expected_r2_nearest_marker": e.mean(),
                                 "frac_expected_r2_ge_0.2": (e >= 0.2).mean(),
                                 "frac_within_half_decay": (near[sel] <= hd_all[sel]).mean()})
    write_tsv(pd.DataFrame(gap_rows), out / "marker_spacing.tsv", float_format="%.6g")
    C = pd.DataFrame(cov_rows)
    write_tsv(C, out / "array_tagging.tsv", float_format="%.4g")

    # ---- curves for plotting
    dd = np.unique(np.concatenate([np.linspace(100, 2e4, 200), np.geomspace(100, args.max_dist, 300)]))
    cv = pd.DataFrame({"distance_bp": dd})
    for k, f in curves.items():
        cv[k] = f(dd)
    write_tsv(cv, out / "ld_decay_curves.tsv.gz", float_format="%.5g")


if __name__ == "__main__":
    main()
