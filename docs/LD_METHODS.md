# How the LD decay is calculated: a worked walkthrough in R and Python

This document walks through every step behind the LD numbers in [LD.md](LD.md), from the raw
HapMap file to the half-decay distance and the share of the genome the arrays cover. Each step has
a short explanation, then the same calculation in **R** and in **Python**, written to give the same
numbers. The code blocks run top to bottom as one script per language:

```sh
python docs/ld_methods/tangle.py                     # writes ld_methods.R and ld_methods.py from this file
Rscript docs/ld_methods/ld_methods.R  /path/to/glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt out_r
python  docs/ld_methods/ld_methods.py /path/to/glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt out_py
python docs/ld_methods/tangle.py --compare out_r out_py
```

Run them from the repository root. R needs `data.table` and `R.utils` (for reading .gz); Python needs `numpy` and `pandas`.
Each script takes about 5 to 10 minutes and 4 GB of memory.

**How the walkthrough differs from the production script.** [`scripts/ld_decay.py`](../scripts/ld_decay.py)
draws random samples (1,000 and 100 accessions per species, fixed seed) and random SNP and pair
subsets, which R and Python cannot reproduce from the same seed. The walkthrough replaces every
random draw with a fixed rule (every 13th SNP for the PCA, every k-th accession, a fixed pairing
for the background), so both languages pick exactly the same data, and it uses 200 accessions per
species. Everything else (filters, the r² formula, bins, smoothing, the half-decay definition,
regions and the tagging grid) is the same as in production. Its results come out close to the
published ones ([results](#results-of-the-walkthrough) at the end).

Contents

1. [Settings](#1-settings)
2. [Reading the HapMap](#2-reading-the-hapmap)
3. [Assigning accessions to _G. max_ and _G. soja_](#3-assigning-accessions-to-g-max-and-g-soja)
4. [Choosing the accessions](#4-choosing-the-accessions)
5. [SNP positions and filters](#5-snp-positions-and-filters)
6. [LD between two SNPs](#6-ld-between-two-snps)
7. [All SNP pairs up to 3 Mb apart](#7-all-snp-pairs-up-to-3-mb-apart)
8. [Background LD between unlinked SNPs](#8-background-ld-between-unlinked-snps)
9. [Binning by distance](#9-binning-by-distance)
10. [The decay curve](#10-the-decay-curve)
11. [Half-decay and threshold distances](#11-half-decay-and-threshold-distances)
12. [Arms and pericentromeres](#12-arms-and-pericentromeres)
13. [How much of the genome the arrays cover](#13-how-much-of-the-genome-the-arrays-cover)
14. [Running everything and writing the results](#14-running-everything-and-writing-the-results)

## 1. Settings

The inputs are the SoyBase SoySNP50K HapMap for the USDA collection (Song et al. 2015; Wm82.a4,
41,245 SNPs by 20,087 accessions; not in the repository because of its size) and tables that are
in the repository: marker positions, array membership, GRIN taxonomy labels, chromosome lengths and
heterochromatin boundaries.

The filter values are the ones used in production:

- **MAF ≥ 0.05** and **call rate ≥ 0.8** in each sample of accessions. Rare SNPs have a low maximum
  r² with anything, so including them would pull every bin down.
- **At least 20 accessions** called at both SNPs before r² is computed for a pair.
- Pairs up to **3 Mb** apart, and at most **400 SNPs** apart in map order.
- **32 distance bins**, narrow at short distance and wide at long distance.

```r
# ---- settings ---------------------------------------------------------------
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
HMP  <- args[1]                                   # SoySNP50K HapMap (.hmp.txt or .hmp.txt.gz)
OUT  <- if (length(args) >= 2) args[2] else "ld_methods_r"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MAF_MIN    <- 0.05    # minor allele frequency, per sample of accessions
CALL_MIN   <- 0.8     # fraction of accessions with a homozygous call
MIN_SHARED <- 20      # accessions called at both SNPs of a pair
MAX_DIST   <- 3e6     # longest pair distance, bp
MAX_OFF    <- 400     # longest pair distance in SNPs (map order)
N_ACC      <- 200     # accessions per species in this walkthrough
PCA_EVERY  <- 13      # every 13th SNP of the HapMap goes into the PCA
K_NN       <- 15      # neighbours used to assign species
N_PC       <- 6       # principal components used for the neighbours

# bin edges in bp: bin k holds BINS_BP[k] <= d < BINS_BP[k + 1]
BINS_BP <- c(0, 500, 1e3, 1.5e3, 2e3, 3e3, 4e3, 5e3, 6e3, 7.5e3, 10e3, 12.5e3, 15e3, 20e3,
             25e3, 30e3, 40e3, 50e3, 60e3, 75e3, 100e3, 125e3, 150e3, 200e3, 250e3, 300e3,
             400e3, 500e3, 750e3, 1e6, 1.5e6, 2e6, 3e6)
```

```python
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
```

## 2. Reading the HapMap

A HapMap file has one row per SNP: 11 description columns (`rs#` holds the dbSNP ss id,
`alleles` is like `A/G`), then one column per accession holding a single IUPAC letter: `A`, `C`,
`G` or `T` for a homozygous call, `R`, `Y`, `S`, `W`, `K` or `M` for a heterozygous call, `N` for
missing.

Soybean accessions are inbred, so a heterozygous call is more likely an error or residual
heterozygosity than information about phase. Like the production script, the walkthrough treats
heterozygous calls as missing and codes each homozygous call as an allele indicator:
**0** = homozygous for the first allele in `alleles`, **1** = homozygous for the second, `NA`
otherwise. Which allele counts as 1 does not matter: r² is the same either way.

Two reads are needed: every 13th SNP for all accessions (for the PCA in step 3), and all SNPs for
the 400 chosen accessions (step 4 onward).

```r
# ---- reading the HapMap -----------------------------------------------------
# rows: "every" keeps every n-th SNP (NULL = all); cols: accession names (NULL = all)
read_hmp <- function(path, every = NULL, cols = NULL) {
  cmd <- sprintf("zcat -f '%s'", path)                    # zcat -f also reads plain text
  if (!is.null(every))
    cmd <- sprintf("%s | awk 'NR == 1 || (NR - 2) %% %d == 0'", cmd, every)
  head <- names(fread(cmd = paste(cmd, "| head -1"), sep = "\t", header = TRUE))
  first <- if (head[11] == "QCcode") 12 else 11           # first accession column
  keep <- c(1:4, if (is.null(cols)) first:length(head) else match(cols, head))
  h <- fread(cmd = cmd, sep = "\t", select = keep, colClasses = "character")
  list(snps  = data.table(ss_id = h[[1]], alleles = h[[2]]),
       calls = as.matrix(h[, -(1:4)]))                    # SNPs x accessions, one letter each
}

# homozygous calls -> 0 (first allele) / 1 (second allele); heterozygous and missing -> NA
hom_code <- function(calls, alleles) {
  al <- strsplit(alleles, "/", fixed = TRUE)
  a1 <- vapply(al, function(a) a[1], "")
  a2 <- vapply(al, function(a) a[length(a)], "")
  X <- matrix(NA_real_, nrow(calls), ncol(calls), dimnames = dimnames(calls))
  X[calls == a1] <- 0         # a1 has one value per row and recycles down each column
  X[calls == a2] <- 1         # a monomorphic SNP ("A") ends up all 1 and fails the MAF filter
  X
}
```

```python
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
```

## 3. Assigning accessions to _G. max_ and _G. soja_

The USDA collection holds about 18,900 _G. max_ and 1,100 _G. soja_ accessions, but the HapMap
does not say which is which. Species is assigned from the genotypes, guided by the GRIN taxonomy
of 2,298 accessions that have it ([`config/reference_taxa.tsv`](../config/reference_taxa.tsv)):

1. **Principal components** from a subset of SNPs (here every 13th, 3,173 SNPs). Each SNP's
   indicators are centred on their mean, missing values set to the mean (0 after centring), and
   divided by their standard deviation. The PCs come from the eigenvectors of the SNP-by-SNP
   cross-product matrix; the accession scores are `t(X) %*% u`, which equal the SVD scores
   `V * d`. The sign of a PC is arbitrary, but distances between accessions do not depend on it.
2. **k nearest labelled neighbours.** For each accession, the 15 nearest labelled accessions in
   the first 6 PCs (Euclidean), each weighted by 1 / distance. An accession never counts as its
   own neighbour, so the labelled accessions get a genotype-based check of their recorded species.
3. **Rule.** Weighted share of _G. soja_ among the neighbours ≥ 0.8: _G. soja_; ≤ 0.2:
   _G. max_; in between: intermediate (left out of the LD analysis).

PC1 alone is not enough: a group of early Chinese _G. max_ introductions (Peking, Kingwa and
relatives) lies as far along PC1 as wild soybean, but on a separate PC2 arm, so several PCs and the
labels are needed.

```r
# ---- species groups -----------------------------------------------------------
norm_pi <- function(s) toupper(gsub(" ", "", s, fixed = TRUE))

pca_scores <- function(X, n_pc) {
  mu <- rowMeans(X, na.rm = TRUE)
  X <- X - mu                                  # centre each SNP (mu recycles down columns)
  X[is.na(X)] <- 0                             # missing = mean
  s <- sqrt(rowMeans(X^2))                     # population standard deviation
  X <- X[s > 0, ] / s[s > 0]
  e <- eigen(tcrossprod(X), symmetric = TRUE)  # SNP x SNP; eigenvalues in decreasing order
  crossprod(X, e$vectors[, 1:n_pc])            # accessions x n_pc scores
}

assign_species <- function(P, samples, taxa) {
  ref <- setNames(taxa$taxon, norm_pi(taxa$accession))
  lab <- unname(ref[norm_pi(samples)])         # NA where GRIN has no label
  L <- which(!is.na(lab))
  y <- as.numeric(lab[L] == "G. soja")
  frac <- numeric(nrow(P))
  for (s in seq(1, nrow(P), by = 2000)) {      # in chunks to bound memory
    rows <- s:min(s + 1999, nrow(P))
    D2 <- matrix(0, length(rows), length(L))
    for (k in seq_len(ncol(P))) D2 <- D2 + outer(P[rows, k], P[L, k], "-")^2
    D <- sqrt(D2)
    D[outer(rows, L, "==")] <- Inf             # no voting for oneself
    nn <- t(apply(D, 1, function(z) order(z, method = "radix")[1:K_NN]))
    w <- 1 / (matrix(D[cbind(rep(seq_along(rows), K_NN), as.vector(nn))], ncol = K_NN) + 1e-6)
    frac[rows] <- rowSums(w * matrix(y[nn], ncol = K_NN)) / rowSums(w)
  }
  data.table(accession = samples, soja_neighbour_frac = frac,
             group = ifelse(frac >= 0.8, "G. soja", ifelse(frac <= 0.2, "G. max", "intermediate")))
}
```

```python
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
```

## 4. Choosing the accessions

Within each species, accessions are sorted by name (byte order, so R and Python agree) and every
k-th one is taken, k = floor(group size / 200). This spreads the sample evenly over the PI number
range, which roughly follows when accessions entered the collection. Production takes random
samples instead.

```r
# ---- choosing the accessions ----------------------------------------------------
pick_every_kth <- function(groups, species, n) {
  acc <- sort(groups[group == species, accession], method = "radix")   # byte order
  k <- length(acc) %/% n
  acc[seq(1, by = k, length.out = n)]
}
```

```python
# ---- choosing the accessions ----------------------------------------------------
def pick_every_kth(groups, species, n):
    acc = sorted(groups.loc[groups.group == species, "accession"])     # byte order
    k = len(acc) // n
    return acc[::k][:n]
```

## 5. SNP positions and filters

The HapMap positions are 1 bp greater than the current SoyBase Wm82.a4 (gnm4) GFF3, so positions
come from [`data/positions/marker_positions.tsv.gz`](../data/positions/marker_positions.tsv.gz)
instead. SNPs without a gnm4 chromosome position (scaffolds, unplaced) are dropped, and the rest
are sorted by chromosome and position, so that SNPs next to each other in the matrix are next to
each other on the chromosome. The gnm2 position is kept for step 12.

Then, separately for each species sample: a SNP is kept if at least 80% of the accessions have a
homozygous call and its minor allele frequency among those calls is at least 0.05. A SNP that is
monomorphic in _G. soja_ but common in _G. max_ is kept for one species and not the other, which
is why the two species have different SNP counts.

```r
# ---- SNP positions and filters --------------------------------------------------
pos <- fread("data/positions/marker_positions.tsv.gz",
             select = c("ss_id", "chrom_gnm4", "pos_gnm4", "chrom_gnm2", "pos_gnm2"))

place <- function(snps) {
  # SNP table with gnm4 positions, kept rows in chromosome/position order
  s <- merge(snps[, .(row = .I, ss_id)], pos, by = "ss_id", all.x = TRUE, sort = FALSE)
  s <- s[grepl("^Gm[0-9][0-9]$", chrom_gnm4) & !is.na(pos_gnm4)]
  s[order(chrom_gnm4, pos_gnm4, method = "radix")]
}

snp_filter <- function(X) {
  n <- rowSums(!is.na(X))                       # homozygous calls per SNP
  p <- rowSums(X, na.rm = TRUE) / pmax(n, 1)    # frequency of the second allele
  maf <- pmin(p, 1 - p)
  n >= CALL_MIN * ncol(X) & maf >= MAF_MIN
}
```

```python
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
```

## 6. LD between two SNPs

For two SNPs coded as allele indicators x and y, over the n accessions called at both:

- p_A = mean(x), p_B = mean(y) (allele frequencies in those accessions)
- D = mean(x · y) − p_A · p_B (the LD coefficient: haplotype frequency minus its expectation)
- **r² = D² / (p_A (1 − p_A) p_B (1 − p_B))**

With homozygous inbred lines each accession carries one haplotype, so this is the usual
haplotype r² (Hill & Robertson 1968), and also the squared Pearson correlation of the two
indicator columns. Each pair uses only the accessions called at both SNPs ("pairwise complete"),
so a missing call at one SNP does not remove the accession from other pairs. Pairs with fewer than
20 shared accessions, or a SNP monomorphic among them, get no r².

The functions below take vectors of SNP row indices `i` and `j` and compute r² for all pairs
`(i[k], j[k])` at once. `X0` is the indicator matrix with `NA` replaced by 0 and `V` marks the
non-missing calls; multiplying by `W = V[i] & V[j]` zeroes accessions not called at both.

```r
# ---- r2 between two SNPs ----------------------------------------------------------
r2_pairs <- function(X0, V, i, j) {
  W  <- V[i, , drop = FALSE] & V[j, , drop = FALSE]     # accessions called at both SNPs
  n  <- rowSums(W)
  a  <- X0[i, , drop = FALSE] * W
  b  <- X0[j, , drop = FALSE] * W
  pa <- rowSums(a) / pmax(n, 1)                         # allele frequency at SNP i
  pb <- rowSums(b) / pmax(n, 1)                         # allele frequency at SNP j
  D  <- rowSums(a * b) / pmax(n, 1) - pa * pb           # LD coefficient
  den <- pa * (1 - pa) * pb * (1 - pb)
  ifelse(den > 0 & n >= MIN_SHARED, D^2 / den, NA_real_)
}
```

```python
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
```

## 7. All SNP pairs up to 3 Mb apart

Every pair of filtered SNPs on the same chromosome up to 3 Mb apart is used, not a sample of
pairs. With SNPs in map order, the pairs are visited by **offset**: offset 1 pairs each SNP with
the next one, offset 2 with the one after that, and so on. At each offset only pairs on the same
chromosome and within 3 Mb are kept. The loop stops at offset 400, or earlier when an offset
yields no pair. At 400 SNPs the 3 Mb limit binds almost everywhere, except in the sparsest
pericentromeric stretches. Each pair also records the index of its left SNP, which step 12 uses.

This gives about 5 million pairs per species with 1,000 accessions.

```r
# ---- all SNP pairs up to 3 Mb apart ---------------------------------------------
pairs_r2 <- function(X0, V, chrom, bp) {
  m <- length(bp)
  res <- list()
  for (off in seq_len(min(MAX_OFF, m - 1))) {
    i <- seq_len(m - off)
    j <- i + off
    ok <- chrom[i] == chrom[j] & bp[j] - bp[i] <= MAX_DIST
    if (!any(ok)) break
    i <- i[ok]; j <- j[ok]
    res[[off]] <- data.table(left = i, d = bp[j] - bp[i], r2 = r2_pairs(X0, V, i, j))
  }
  out <- rbindlist(res)
  out[!is.na(r2)]
}
```

```python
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
```

## 8. Background LD between unlinked SNPs

Even unlinked SNPs have r² above zero, from sampling (expected r² ≈ 1/n for n accessions) and from
population structure inside the species sample. LD has "decayed" when r² reaches this background,
not when it reaches zero, so it is measured directly from pairs of SNPs on **different
chromosomes**. Production uses 20,000 random pairs. The walkthrough pairs SNP i with SNP
i + m/2 (wrapping round), which in map order nearly always lands on another chromosome, and keeps
the pairs that do.

```r
# ---- background r2 ------------------------------------------------------------------
unlinked_r2 <- function(X0, V, chrom) {
  m <- length(chrom)
  i <- seq_len(m)
  j <- (i - 1 + m %/% 2) %% m + 1
  ok <- chrom[i] != chrom[j]
  mean(r2_pairs(X0, V, i[ok], j[ok]), na.rm = TRUE)
}
```

```python
# ---- background r2 ------------------------------------------------------------------
def unlinked_r2(X0, V, chrom):
    m = len(chrom)
    i = np.arange(m)
    j = (i + m // 2) % m
    ok = chrom[i] != chrom[j]
    return float(np.nanmean(r2_pairs(X0, V, i[ok], j[ok])))
```

## 9. Binning by distance

The pairs are grouped into the 32 distance bins and averaged. The mean (not the median) is used
because mean r² is what governs the power of a marker to stand in for a causal variant. A bin
needs at least 20 pairs to get a mean. `ld_decay_bins.tsv` in production also gives the median and
90th percentile of each bin.

```r
# ---- binning --------------------------------------------------------------------------
bin_means <- function(d, r2) {
  k <- findInterval(d, BINS_BP)                    # bin index, 1 to 32
  nb <- length(BINS_BP) - 1
  n <- tabulate(k, nbins = nb)
  s <- vapply(seq_len(nb), function(b) sum(r2[k == b]), 0)
  data.table(bin_start_bp = BINS_BP[-length(BINS_BP)], bin_end_bp = BINS_BP[-1],
             n_pairs = n, mean_r2 = ifelse(n >= 20, s / pmax(n, 1), NA_real_))
}
```

```python
# ---- binning --------------------------------------------------------------------------
def bin_means(d, r2):
    k = np.digitize(d, BINS_BP)                     # bin index, 1 to 32 (as in R)
    nb = len(BINS_BP) - 1
    n = np.array([(k == b).sum() for b in range(1, nb + 1)])
    s = np.array([r2[k == b].sum() for b in range(1, nb + 1)])
    return pd.DataFrame({"bin_start_bp": BINS_BP[:-1], "bin_end_bp": BINS_BP[1:], "n_pairs": n,
                         "mean_r2": np.where(n >= 20, s / np.maximum(n, 1), np.nan)})
```

## 10. The decay curve

The usual approach fits the Hill & Weir (1988) expectation of r² under drift and recombination.
It fits _G. soja_ well but not _G. max_, where r² drops quickly over the first few kb and then
declines slowly for hundreds of kb, a shape that domestication and breeding bottlenecks produce and
a single population-recombination parameter cannot. The production script still reports the fitted
ρ (`rho_hill_weir_per_bp`), but the distances come from a curve with no assumed shape:

1. Each bin is placed at the geometric midpoint of its edges (the first bin, 0 to 500 bp, at
   √(250 · 500) ≈ 354 bp, since the log of 0 is undefined).
2. The bin means are made **non-increasing** with distance by weighted isotonic regression (the
   pool-adjacent-violators algorithm, weights = number of pairs): wherever a bin's mean is higher
   than the bin before it, the two are replaced by their weighted average, repeated until the
   sequence never rises. Real LD does not increase with distance; a rise between bins is noise.
3. Between bin midpoints, the curve is **linear in log10 distance**. Before the first midpoint and
   after the last it stays flat.

```r
# ---- the decay curve -------------------------------------------------------------------
pava_dec <- function(y, w) {
  # weighted isotonic regression, non-increasing (pool adjacent violators)
  v <- numeric(0); wt <- numeric(0); cnt <- integer(0)
  for (k in seq_along(y)) {
    v <- c(v, y[k]); wt <- c(wt, w[k]); cnt <- c(cnt, 1L)
    while (length(v) > 1 && v[length(v) - 1] < v[length(v)]) {   # a rise: pool the two blocks
      L <- length(v)
      v[L - 1]   <- (v[L - 1] * wt[L - 1] + v[L] * wt[L]) / (wt[L - 1] + wt[L])
      wt[L - 1]  <- wt[L - 1] + wt[L]
      cnt[L - 1] <- cnt[L - 1] + cnt[L]
      v <- v[-L]; wt <- wt[-L]; cnt <- cnt[-L]
    }
  }
  rep(v, cnt)
}

decay_curve <- function(bins) {
  b <- bins[n_pairs >= 20 & !is.na(mean_r2)]
  mid <- sqrt(pmax(b$bin_start_bp, 250) * b$bin_end_bp)   # geometric bin midpoints
  y <- pava_dec(b$mean_r2, as.numeric(b$n_pairs))
  # a function of distance (bp); rule = 2 keeps it flat beyond the end bins
  function(d) approx(log10(mid), y, xout = log10(pmax(d, 1)), rule = 2)$y
}
```

```python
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
```

## 11. Half-decay and threshold distances

- **Short-range r²** r₀ = curve(250 bp), which is the value of the first bin.
- **Half-decay distance**: where the curve reaches halfway between r₀ and the background,
  bg + (r₀ − bg) / 2. This is the headline number in LD.md. Measuring from the background
  rather than from zero keeps it comparable between samples of different size (background r² is
  about 0.013 with 1,000 accessions and 0.02 to 0.025 with 100).
- **Distance at mean r² = 0.5, 0.3, 0.2 or 0.1**: fixed thresholds, as often quoted in GWAS
  papers. Missing when the curve starts below the threshold (r² = 0.5 in _G. soja_) or never
  reaches it within 3 Mb.

Because the curve never increases, the distance is found by bisection on the log scale between
100 bp and 3 Mb: 100 halvings of the log interval, far more precision than the data have.

```r
# ---- half-decay and threshold distances ----------------------------------------------
dist_at <- function(curve, target, lo = 100, hi = 3e6) {
  if (curve(lo) <= target || curve(hi) > target) return(NA_real_)
  for (it in 1:100) {
    mid <- sqrt(lo * hi)                         # bisection on log distance
    if (curve(mid) > target) lo <- mid else hi <- mid
  }
  hi
}
```

```python
# ---- half-decay and threshold distances ----------------------------------------------
def dist_at(curve, target, lo=100.0, hi=3e6):
    if curve(lo) <= target or curve(hi) > target:
        return np.nan
    for _ in range(100):
        mid = np.sqrt(lo * hi)                   # bisection on log distance
        lo, hi = (mid, hi) if curve(mid) > target else (lo, mid)
    return hi
```

## 12. Arms and pericentromeres

Soybean chromosomes have long, gene-poor pericentromeric regions with little recombination, about
half of the sequence, where LD runs much further than in the gene-rich arms. The boundaries are
from Song et al. (2016, BMC Genomics 17:33, Table 4), given on Wm82.a2 (gnm2)
([`data/raw/reference/heterochromatin_song2016.tsv`](../data/raw/reference/heterochromatin_song2016.tsv)).
Each SNP is labelled by its gnm2 position (only when it is on the same chromosome in gnm2 and
gnm4), and each pair takes the label of its left SNP. The bins, curve and distances are then
computed separately for pairs in the arms ("euchromatic") and in the pericentromeres.

```r
# ---- arms and pericentromeres -----------------------------------------------------------
het <- fread("data/raw/reference/heterochromatin_song2016.tsv")

snp_region <- function(s) {
  h <- het[match(s$chrom_gnm2, het$chromosome)]
  p2 <- ifelse(s$chrom_gnm2 == s$chrom_gnm4, s$pos_gnm2, NA)
  ifelse(is.na(p2) | is.na(h$heterochromatin_start_bp), "",
         ifelse(p2 >= h$heterochromatin_start_bp & p2 <= h$heterochromatin_end_bp,
                "pericentromeric", "euchromatic"))
}
```

```python
# ---- arms and pericentromeres -----------------------------------------------------------
het = pd.read_csv("data/raw/reference/heterochromatin_song2016.tsv", sep="\t")


def snp_region(s):
    h = het.set_index("chromosome")
    start = s.chrom_gnm2.map(h.heterochromatin_start_bp).to_numpy(float)
    end = s.chrom_gnm2.map(h.heterochromatin_end_bp).to_numpy(float)
    p2 = np.where(s.chrom_gnm2 == s.chrom_gnm4, s.pos_gnm2, np.nan).astype(float)
    return np.where(np.isnan(p2) | np.isnan(start), "",
                    np.where((p2 >= start) & (p2 <= end), "pericentromeric", "euchromatic"))
```

## 13. How much of the genome the arrays cover

To turn the decay into a statement about the arrays, the genome is divided into a **1-kb grid**
(points at 500, 1,500, 2,500 bp ... on each gnm4 chromosome). For each point, the distance to the
nearest array SNP is found, and the point counts as covered when that distance is no more than
the half-decay distance of its region (arms or pericentromere) in that species. The grid points
are labelled by scaling the gnm2 heterochromatin boundaries to the gnm4 chromosome length.

The array SNPs are all those on the array with a gnm4 position (49,866 for the SoySNP50K, 5,798 for
the SoySNP6K), not only the 50K SNPs that pass the MAF filter in a given species. Production also
reports the mean r² expected at each grid point (the curve evaluated at its distance) and the share
of points with expected r² ≥ 0.2.

```r
# ---- how much of the genome the arrays cover ------------------------------------------
chroms <- fread("data/raw/reference/chromosomes.tsv")
mk <- fread("data/markers/soysnp50k.tsv.gz", select = c("ss_id", "on_array", "in_6k"))
arr_pos <- merge(mk, pos, by = "ss_id")[grepl("^Gm[0-9][0-9]$", chrom_gnm4) & !is.na(pos_gnm4)]
arrays <- list(SoySNP50K = arr_pos[on_array == "yes"], SoySNP6K = arr_pos[in_6k == "yes"])

grid_distances <- function(a, step = 1000) {
  # distance from each grid point to the nearest marker, and the point's region
  rbindlist(lapply(seq_len(nrow(chroms)), function(r) {
    ch <- chroms$chromosome[r]; L <- chroms$length_gnm4[r]
    p <- sort(a[chrom_gnm4 == ch, pos_gnm4])
    g <- seq(step / 2, L - 1, by = step)
    k <- findInterval(g, p)                      # markers at or left of each point
    left  <- ifelse(k > 0, g - p[pmax(k, 1)], Inf)
    right <- ifelse(k < length(p), p[pmin(k + 1, length(p))] - g, Inf)
    h <- het[chromosome == ch]
    sc <- L / chroms$length_gnm2[r]              # gnm2 boundaries scaled to gnm4 length
    data.table(near = pmin(left, right),
               region = ifelse(g >= h$heterochromatin_start_bp * sc & g <= h$heterochromatin_end_bp * sc,
                               "pericentromeric", "euchromatic"))
  }))
}
```

```python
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
```

## 14. Running everything and writing the results

The steps put together: assign species, pick 200 accessions of each, read their genotypes, then
for each species filter SNPs, compute all pairs and the background, and summarise the whole genome,
the arms and the pericentromeres. Finally the array coverage. Each script writes
`accession_groups.tsv`, `ld_bins.tsv`, `ld_summary.tsv` and `array_tagging.tsv` to its output
folder, with numbers printed to 6 significant digits so that the two languages can be compared
line by line.

```r
# ---- running everything --------------------------------------------------------------------
fmt <- function(dt) {                            # 6 significant digits, as in Python
  for (c in names(dt)) if (is.double(dt[[c]]))
    set(dt, j = c, value = ifelse(is.na(dt[[c]]), "", sprintf("%.6g", dt[[c]])))
  dt
}

# species groups
cat("reading every", PCA_EVERY, "th SNP for the PCA\n")
h <- read_hmp(HMP, every = PCA_EVERY)
P <- pca_scores(hom_code(h$calls, h$snps$alleles), N_PC)
groups <- assign_species(P, colnames(h$calls), fread("config/reference_taxa.tsv"))
rm(h, P); invisible(gc())
fwrite(fmt(copy(groups)), file.path(OUT, "accession_groups.tsv"), sep = "\t", quote = FALSE)
print(groups[, .N, by = group])

# accessions and their genotypes
chosen <- list(max  = pick_every_kth(groups, "G. max",  N_ACC),
               soja = pick_every_kth(groups, "G. soja", N_ACC))
cat("reading all SNPs for", 2 * N_ACC, "accessions\n")
h <- read_hmp(HMP, cols = c(chosen$max, chosen$soja))
s <- place(h$snps)                               # positioned SNPs in map order
Xall <- hom_code(h$calls, h$snps$alleles)[s$row, ]
region_snp <- snp_region(s)

bins_out <- list(); summ_out <- list(); half <- list()
for (sp in names(chosen)) {
  X <- Xall[, chosen[[sp]]]
  keep <- snp_filter(X)
  X <- X[keep, ]
  V <- !is.na(X); X0 <- X; X0[!V] <- 0
  chrom <- s$chrom_gnm4[keep]; bp <- as.numeric(s$pos_gnm4[keep])
  pr <- pairs_r2(X0, V, chrom, bp)
  bg <- unlinked_r2(X0, V, chrom)
  reg <- region_snp[keep][pr$left]               # each pair takes its left SNP's region
  for (rg in c("all", "euchromatic", "pericentromeric")) {
    sel <- if (rg == "all") rep(TRUE, nrow(pr)) else reg == rg
    b <- bin_means(pr$d[sel], pr$r2[sel])
    cv <- decay_curve(b)
    r0 <- cv(250)
    half[[paste(sp, rg)]] <- dist_at(cv, bg + (r0 - bg) / 2)
    bins_out[[length(bins_out) + 1]] <- cbind(data.table(species = sp, region = rg), b)
    summ_out[[length(summ_out) + 1]] <- data.table(
      species = sp, region = rg, n_accessions = ncol(X), n_snps = nrow(X), n_pairs = sum(sel),
      r2_unlinked = bg, r2_first_bin = r0,
      mean_r2_0_10kb = mean(pr$r2[sel & pr$d < 10e3]),
      half_decay_bp = half[[paste(sp, rg)]],
      d_r2_0.3_bp = dist_at(cv, 0.3), d_r2_0.2_bp = dist_at(cv, 0.2), d_r2_0.1_bp = dist_at(cv, 0.1))
  }
  cat(sp, ": ", nrow(X), " SNPs, ", nrow(pr), " pairs, half-decay ",
      round(half[[paste(sp, "all")]] / 1e3, 1), " kb\n", sep = "")
}
fwrite(fmt(rbindlist(bins_out)), file.path(OUT, "ld_bins.tsv"), sep = "\t", quote = FALSE)
fwrite(fmt(rbindlist(summ_out)), file.path(OUT, "ld_summary.tsv"), sep = "\t", quote = FALSE)

# array coverage
tag_out <- list()
for (arr in names(arrays)) {
  gd <- grid_distances(arrays[[arr]])
  for (sp in names(chosen)) {
    hd <- ifelse(gd$region == "euchromatic", half[[paste(sp, "euchromatic")]],
                 half[[paste(sp, "pericentromeric")]])
    for (rg in c("genome", "euchromatic", "pericentromeric")) {
      sel <- if (rg == "genome") rep(TRUE, nrow(gd)) else gd$region == rg
      tag_out[[length(tag_out) + 1]] <- data.table(
        array = arr, species = sp, region = rg, frac_genome = mean(sel),
        median_dist_to_nearest_marker_bp = median(gd$near[sel]),
        frac_within_half_decay = mean(gd$near[sel] <= hd[sel]))
    }
  }
}
fwrite(fmt(rbindlist(tag_out)), file.path(OUT, "array_tagging.tsv"), sep = "\t", quote = FALSE)
cat("done:", OUT, "\n")
```

```python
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
```

## Results of the walkthrough

Both scripts produce **byte-identical** output files (checked with `tangle.py --compare` and
`cmp`). The Python output is committed in [`ld_methods/expected/`](ld_methods/expected/).

Species assignment agrees with the published [`accession_groups.tsv.gz`](../data/ld/accession_groups.tsv.gz)
for 99.8% of accessions (18,898 _G. max_, 1,078 _G. soja_, 111 intermediate here against 18,896,
1,109 and 82); the 41 that differ are borderline cases moving between a species and intermediate,
from using every 13th SNP instead of a random 3,000. No accession changes species.

The 200-accession samples give nearly the same numbers as the published 1,000-accession random
samples ([`ld_decay_summary.tsv`](../data/ld/ld_decay_summary.tsv),
[`ld_decay_by_region.tsv`](../data/ld/ld_decay_by_region.tsv),
[`array_tagging.tsv`](../data/ld/array_tagging.tsv)):

| | walkthrough, 200 | published, 1,000 |
|---|---|---|
| _G. max_ half-decay, genome / arms / pericentromeres | 64 / 55 / 558 kb | 59 / 51 / 598 kb |
| _G. max_ distance to mean r² = 0.2 | 303 kb | 279 kb |
| _G. soja_ half-decay, genome / arms / pericentromeres | 6.6 / 6.2 / 42 kb | 6.6 / 6.3 / 42 kb |
| _G. soja_ distance to mean r² = 0.2 | 9.8 kb | 9.6 kb |
| background r², _G. max_ / _G. soja_ | 0.017 / 0.016 | 0.013 / 0.013 |
| SoySNP50K covers, _G. max_ / _G. soja_ / _G. soja_ arms | 99% / 70% / 59% | 99% / 70% / 60% |
| SoySNP6K covers, _G. max_ / _G. soja_ | 84% / 15% | 84% / 15% |

"Covers" = share of the genome within the half-decay distance of an array SNP (step 13). The
_G. max_ numbers move a little with the sample because cultivated LD depends on which breeding
groups are drawn; the _G. soja_ numbers barely move.
