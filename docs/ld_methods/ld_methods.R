# Generated from docs/LD_METHODS.md by docs/ld_methods/tangle.py. Edit the document, not this file.
# Run from the repository root: Rscript docs/ld_methods/ld_methods.R /path/to/hapmap.hmp.txt OUT_DIR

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


# ---- choosing the accessions ----------------------------------------------------
pick_every_kth <- function(groups, species, n) {
  acc <- sort(groups[group == species, accession], method = "radix")   # byte order
  k <- length(acc) %/% n
  acc[seq(1, by = k, length.out = n)]
}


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


# ---- background r2 ------------------------------------------------------------------
unlinked_r2 <- function(X0, V, chrom) {
  m <- length(chrom)
  i <- seq_len(m)
  j <- (i - 1 + m %/% 2) %% m + 1
  ok <- chrom[i] != chrom[j]
  mean(r2_pairs(X0, V, i[ok], j[ok]), na.rm = TRUE)
}


# ---- binning --------------------------------------------------------------------------
bin_means <- function(d, r2) {
  k <- findInterval(d, BINS_BP)                    # bin index, 1 to 32
  nb <- length(BINS_BP) - 1
  n <- tabulate(k, nbins = nb)
  s <- vapply(seq_len(nb), function(b) sum(r2[k == b]), 0)
  data.table(bin_start_bp = BINS_BP[-length(BINS_BP)], bin_end_bp = BINS_BP[-1],
             n_pairs = n, mean_r2 = ifelse(n >= 20, s / pmax(n, 1), NA_real_))
}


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


# ---- half-decay and threshold distances ----------------------------------------------
dist_at <- function(curve, target, lo = 100, hi = 3e6) {
  if (curve(lo) <= target || curve(hi) > target) return(NA_real_)
  for (it in 1:100) {
    mid <- sqrt(lo * hi)                         # bisection on log distance
    if (curve(mid) > target) lo <- mid else hi <- mid
  }
  hi
}


# ---- arms and pericentromeres -----------------------------------------------------------
het <- fread("data/raw/reference/heterochromatin_song2016.tsv")

snp_region <- function(s) {
  h <- het[match(s$chrom_gnm2, het$chromosome)]
  p2 <- ifelse(s$chrom_gnm2 == s$chrom_gnm4, s$pos_gnm2, NA)
  ifelse(is.na(p2) | is.na(h$heterochromatin_start_bp), "",
         ifelse(p2 >= h$heterochromatin_start_bp & p2 <= h$heterochromatin_end_bp,
                "pericentromeric", "euchromatic"))
}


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
