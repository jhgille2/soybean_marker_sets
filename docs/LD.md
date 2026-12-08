# Linkage disequilibrium in G. max and G. soja on the SoySNP50K

**Short version.** On the SoySNP50K, LD in wild soybean (_G. soja_) falls to half of its
short-range value within about **6.6 kb** and to a mean r² of 0.2 by about **10 kb**. In
cultivated soybean (_G. max_) the same points are about **62 kb** and **290 kb**. The SoySNP50K
places one SNP every 19 kb on average (median gap 7.8 kb), so it saturates the _G. max_ genome
but leaves roughly 30% of the _G. soja_ genome, and about 40% of its gene-rich euchromatic arms,
farther than the half-decay distance from any array SNP. The 6K array covers only about 14% of the
_G. soja_ genome by the same measure. The 73 _G. soja_ lines of the GRKN panel behave exactly like
1,000 random _G. soja_ accessions of the USDA collection, so this is a property of the species, not
of a small panel.

![LD decay, max vs soja](../figures/ld_decay_max_vs_soja.png)

## Numbers

From [`data/ld/ld_decay_summary.tsv`](../data/ld/ld_decay_summary.tsv) and
[`ld_decay_by_region.tsv`](../data/ld/ld_decay_by_region.tsv) (Wm82.a4 distances).

| sample set | n | mean r², < 10 kb | 10-25 kb | 50-100 kb | half-decay | euchromatic arms | pericentromeric | mean r² = 0.2 at |
|---|---|---|---|---|---|---|---|---|
| _G. max_, USDA collection | 1,000 | 0.63 | 0.51 | 0.36 | 62 kb | 53 kb | 627 kb | 290 kb |
| _G. max_, GRKN panel | 149 | 0.70 | 0.60 | 0.47 | 129 kb | 114 kb | 1.0 Mb | 700 kb |
| _G. max_, 73 random | 73 | 0.64 | 0.52 | 0.38 | 66 kb | 56 kb | 703 kb | 326 kb |
| _G. soja_, USDA collection | 1,000 | 0.31 | 0.14 | 0.06 | 6.6 kb | 6.2 kb | 41 kb | 9.7 kb |
| _G. soja_, GRKN panel | 73 | 0.31 | 0.15 | 0.07 | 6.6 kb | 6.2 kb | 47 kb | 10 kb |
| _G. soja_, 73 random | 73 | 0.32 | 0.16 | 0.08 | 6.9 kb | 6.4 kb | 46 kb | 11 kb |

- Even at the shortest distances (< 500 bp) mean r² between two common 50K SNPs is only about
  0.48 in _G. soja_, against 0.75 in _G. max_.
- Pericentromeric regions (Song et al. 2016 boundaries, 53% of the sequence, few genes) hold LD
  roughly 6 to 10 times longer than the arms in both species.
- The GRKN _G. max_ set (149 lines, maturity groups IV and V) has about twice the LD extent of a
  random sample of the collection; sample size alone does not explain it (73 random _G. max_ give
  66 kb), so it reflects the narrower ancestry of that material.

![LD by region](../figures/ld_decay_by_region.png)

## What the arrays cover

From [`data/ld/array_tagging.tsv`](../data/ld/array_tagging.tsv): a 1-kb grid over Wm82.a4,
distance from each point to the nearest array SNP, judged against the half-decay distance of the
region the point is in.

| array | median distance to nearest SNP | _G. max_ | _G. soja_ | _G. soja_, euchromatic arms |
|---|---|---|---|---|
| SoySNP50K (on-array SNPs placed on gnm4: 49,866) | 9.5 kb | 99% | 70% | 59% |
| SoySNP6K (5,798) | 60 kb | 85% | 14% | 13% |

![Array tagging](../figures/array_tagging.png)

`ld_decay_summary.tsv` also gives the number of evenly spaced markers needed so that no position
is farther than the half-decay distance from one: about 7,700 for _G. max_ and about 73,000 for
_G. soja_ (about 50,000 to keep mean r² ≥ 0.2). Real SNPs are not evenly spaced, so a design for
_G. soja_ needs more than that, concentrated in the euchromatic arms.

## Consequences for the GRKN work

- A _G. soja_ resistance allele can sit between 50K SNPs with no SNP in useful LD with it, which is
  one more reason the 50K GWAS of the 73 soja lines could miss it (besides small n and the MAF
  filter). Absence of a 50K signal in soja is weak evidence of absence.
- 50K genotypes cannot be used to impute sequence variants or SVs into _G. soja_ lines with useful
  accuracy; that needs denser genotypes (sequencing or the 180K/600K arrays) on the soja lines
  themselves. In _G. max_, imputation from 50K into a large sequenced reference panel is reasonable.
- Mean r² is an average between common SNPs. A rare allele (for example a resistance allele carried
  by a few soja lines) has a much lower maximum r² with any common SNP, whatever the distance, so
  the coverage above is an upper bound for rare variants.
- For QTL-seq / bulk designs in a biparental population the relevant scale is recombination in the
  cross (cM), not population LD; see the linkage map directory for that.

## Data and method

- **Genotypes.** SoyBase "SNP50K Wm82.a4 HapMap" (`glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt`,
  BGZF, 128 MB; 41,245 SNPs x 20,087 USDA accessions; Song et al. 2015 G3 5:1999). Not committed
  (size). Its positions are 1 bp greater than the current SoyBase gnm4 GFF3 (fixed upstream in
  February 2025), so positions are taken from `data/positions/`. Its allele letters are in gnm1
  orientation (not complemented for SNPs on the gnm4 - strand).
- **Species groups** ([`data/ld/accession_groups.tsv.gz`](../data/ld/accession_groups.tsv.gz),
  [figure](../figures/accession_groups_pca.png)). PCs from 3,000 random SNPs; each accession takes
  the distance-weighted label of its 15 nearest labelled neighbours in the first 6 PCs. Labels: the
  GRKN panel's recorded species ([`config/grkn_panel.tsv`](../config/grkn_panel.tsv)) and GRIN
  taxonomy for 2,298 genotyped accessions ([`config/reference_taxa.tsv`](../config/reference_taxa.tsv),
  from the pedigree explorer). Labelled accessions do not vote for themselves. Result: 18,824 _G. max_,
  1,200 _G. soja_ (Song et al. 2015 report about 1,168), 63 intermediate. PC1 alone is not enough: a
  group of early Chinese _G. max_ introductions (Peking, Kingwa, Wilson, Arlington, Sooty, Virginia
  and their relatives) lies as far along PC1 as wild soybean but on a separate PC2 arm.
- **Samples.** 1,000 random accessions of each species from the collection; the GRKN panel lines
  present in the SoyBase set (all 73 soja, 149 of 230 max), by recorded species; 73 random of each
  species to match the panel's soja n.
- **r².** Per set: SNPs with MAF ≥ 0.05 and call rate ≥ 0.8 within the set; heterozygous calls set
  to missing (inbred accessions); r² of allele indicators for every SNP pair on the same chromosome
  within 3 Mb, pairwise-complete (≥ 20 shared calls). Background r² from 20,000 random pairs on
  different chromosomes (0.013 for n = 1,000; 0.02-0.03 for n = 73).
- **Decay curves.** Mean r² in 32 distance bins, made monotone (isotonic) and interpolated on log
  distance. Half-decay = distance where the curve is halfway between the < 500-bp bin and background.
  A Hill & Weir (1988) fit is reported as `rho_hill_weir_per_bp` but not used: it fits _G. soja_ well
  and misses the fast short-range drop in _G. max_.
- **Regions.** Song et al. (2016) heterochromatin boundaries on gnm2, applied to the left SNP of each
  pair (gnm2 position) and, for the tagging grid, scaled to gnm4 chromosome length.
- **Reproduce.** `python scripts/build.py --hmp /path/to/glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt`
  (about 5 minutes and a few GB of RAM; fixed random seed).

## Side findings about the GRKN panel

Five lines recorded as _G. soja_ do not group with wild soybean on 50K genotypes (leave-one-out
neighbour vote): **PI 639586** and **PI 639590B** group with _G. max_; **PI 407287**, **PI 549046**
and **PI 549047** are intermediate (possible semi-wild or admixed types). None is one of the five
resistant lines. 81 of the 230 GRKN _G. max_ lines are not in the SoyBase 50K set (newer accessions
genotyped separately), so the panel numbers above use 149.
