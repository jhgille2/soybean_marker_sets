# Linkage disequilibrium in G. max and G. soja on the SoySNP50K

**Short version.** On the SoySNP50K, LD in wild soybean (_G. soja_) falls to half of its
short-range value within about **6.6 kb** and to a mean r² of 0.2 by about **10 kb**. In
cultivated soybean (_G. max_) the same points are about **59 kb** and **280 kb**. The SoySNP50K
places one SNP every 19 kb on average (median gap 7.8 kb), so it saturates the _G. max_ genome but
leaves about 30% of the _G. soja_ genome, and 40% of its gene-rich euchromatic arms, farther than
the half-decay distance from any array SNP. The 6K array covers only about 15% of the _G. soja_
genome by the same measure. Samples of 100 accessions give the same answer as samples of 1,000, so
these figures apply to panels of typical GWAS size.

![LD decay, max vs soja](../figures/ld_decay_usda_max_vs_soja.png)

## Numbers

From [`data/ld/ld_decay_summary.tsv`](../data/ld/ld_decay_summary.tsv) and
[`ld_decay_by_region.tsv`](../data/ld/ld_decay_by_region.tsv) (Wm82.a4 distances; USDA collection).

| sample | n | mean r², < 10 kb | 10-25 kb | 50-100 kb | half-decay | euchromatic arms | pericentromeric | mean r² = 0.2 at |
|---|---|---|---|---|---|---|---|---|
| _G. max_ | 1,000 | 0.63 | 0.51 | 0.36 | 59 kb | 51 kb | 598 kb | 279 kb |
| _G. max_ | 100 | 0.63 | 0.51 | 0.36 | 55 kb | 49 kb | 624 kb | 282 kb |
| _G. soja_ | 1,000 | 0.31 | 0.14 | 0.06 | 6.6 kb | 6.3 kb | 42 kb | 9.6 kb |
| _G. soja_ | 100 | 0.32 | 0.15 | 0.07 | 6.5 kb | 6.0 kb | 37 kb | 10 kb |

- Even at the shortest distances (< 500 bp) mean r² between two common 50K SNPs is only about
  0.48 in _G. soja_, against 0.75 in _G. max_.
- Pericentromeric regions (Song et al. 2016 boundaries; 53% of the sequence, few genes) hold LD
  roughly 6 to 12 times longer than the arms in both species.
- Random samples of the collection are broad. Breeding panels drawn from a narrow part of _G. max_
  (one maturity zone, elite material) usually show longer LD than these numbers; compute it on the
  panel itself with `scripts/ld_decay.py` if it matters.

![LD by region](../figures/ld_decay_by_region.png)

## What the arrays cover

From [`data/ld/array_tagging.tsv`](../data/ld/array_tagging.tsv): a 1-kb grid over Wm82.a4,
distance from each point to the nearest array SNP, judged against the half-decay distance of the
region the point is in (1,000-accession samples).

| array | median distance to nearest SNP | _G. max_ | _G. soja_ | _G. soja_, euchromatic arms |
|---|---|---|---|---|
| SoySNP50K (on-array SNPs placed on gnm4: 49,866) | 9.5 kb | 99% | 70% | 60% |
| SoySNP6K (5,798) | 60 kb | 84% | 15% | 13% |

![Array tagging](../figures/array_tagging.png)

`ld_decay_summary.tsv` also gives the number of evenly spaced markers needed so that no position
is farther than the half-decay distance from one: about 8,000 for _G. max_ and about 73,000 for
_G. soja_ (about 50,000 to keep mean r² ≥ 0.2). Real SNPs are not evenly spaced, so a design for
_G. soja_ needs more than that, concentrated in the euchromatic arms.

## Consequences

- **GWAS in wild soybean.** A causal allele can sit between 50K SNPs with no SNP in useful LD with
  it; in the euchromatic arms this is true for about 2 in 5 positions. A null 50K scan in a
  _G. soja_ panel is weak evidence that no locus exists. Denser genotyping (sequencing, or the
  180K/600K arrays) is needed for association mapping in _G. soja_.
- **Imputation.** 50K genotypes can impute common _G. max_ sequence variants from a large sequenced
  reference panel; for _G. soja_ the LD between array SNPs and untyped variants is too short for
  useful accuracy.
- **Rare alleles.** Mean r² is an average between common SNPs (MAF ≥ 0.05). A rare allele has a
  low maximum r² with any common SNP, whatever the distance, so the coverage figures are an upper
  bound for rare variants in both species.
- **Mapping resolution in _G. max_.** LD extends over hundreds of kb (Mb in pericentromeres), so a
  _G. max_ association signal defines a wide interval; resolving it needs recombination from crosses
  (see the [linkage map directory](https://github.com/jhgille2/soybean_linkage_map_directory)).

## Data and method

A step-by-step walkthrough of the calculation, with equivalent commented R and Python code that
runs on the HapMap and gives identical results in both languages, is in
[LD_METHODS.md](LD_METHODS.md). In brief:

- **Genotypes.** SoyBase "SNP50K Wm82.a4 HapMap" (`glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt`,
  BGZF, 128 MB; 41,245 SNPs x 20,087 USDA accessions; Song et al. 2015 G3 5:1999). Not committed
  (size). Its positions are 1 bp greater than the current SoyBase gnm4 GFF3 (fixed upstream in
  February 2025), so positions are taken from `data/positions/`. Its allele letters are in gnm1
  orientation (not complemented for SNPs on the gnm4 - strand).
- **Species groups** ([`data/ld/accession_groups.tsv.gz`](../data/ld/accession_groups.tsv.gz),
  [figure](../figures/accession_groups_pca.png)). PCs from 3,000 random SNPs; each accession takes
  the distance-weighted label of its 15 nearest labelled neighbours in the first 6 PCs (soja if at
  least 80% of the weight, max if at most 20%, otherwise intermediate). Labels: GRIN taxonomy of
  2,298 genotyped accessions ([`config/reference_taxa.tsv`](../config/reference_taxa.tsv), from the
  [pedigree explorer](https://github.com/jhgille2/soybase_grin_pedigree_explorer)); labelled
  accessions do not vote for themselves. Result: 18,896 _G. max_, 1,109 _G. soja_ (Song et al. 2015
  report about 1,168), 82 intermediate. PC1 alone is not enough: a group of early Chinese _G. max_
  introductions (Peking, Kingwa, Wilson, Arlington, Sooty, Virginia and relatives) lies as far along
  PC1 as wild soybean but on a separate PC2 arm.
- **Samples.** 1,000 and 100 random accessions of each species (fixed seed).
- **r².** Per sample: SNPs with MAF ≥ 0.05 and call rate ≥ 0.8; heterozygous calls set to missing
  (inbred accessions); r² of allele indicators for every SNP pair on the same chromosome within
  3 Mb, pairwise-complete (≥ 20 shared calls). Background r² from 20,000 random pairs on different
  chromosomes (0.013 for n = 1,000; 0.02-0.025 for n = 100).
- **Decay curves.** Mean r² in 32 distance bins, made monotone (isotonic) and interpolated on log
  distance. Half-decay = distance where the curve is halfway between the < 500-bp bin and background.
  A Hill & Weir (1988) fit is reported as `rho_hill_weir_per_bp` but not used: it fits _G. soja_ well
  and misses the fast short-range drop in _G. max_.
- **Regions.** Song et al. (2016) heterochromatin boundaries on gnm2, applied to the left SNP of each
  pair (gnm2 position) and, for the tagging grid, scaled to gnm4 chromosome length.
- **Reproduce.** `python scripts/build.py --hmp /path/to/glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt`
  (about 5 minutes and a few GB of RAM).
