# Names, alleles and strands: how to convert between them

## One key: the ss id

Every SoySNP50K and BARCSoySNP6K SNP has a dbSNP submitted id (`ss715578672`). All tables are
keyed on it. To attach any genotype file, map its marker column to `ss_id` with
[`data/joins/marker_aliases.tsv.gz`](../data/joins/marker_aliases.tsv.gz), which lists every name
form seen in the sources:

| alias_type | example | where you meet it |
|---|---|---|
| `snp50k_name_gnm1` | `BARC_1.01_Gm01_2033_G_A` | SoySNP50K exports, SoybaseData |
| `snp_name_gnm1_no_prefix` | `Gm01_1013695_A_G` | BARCSoySNP6K manifest and GenomeStudio exports |
| `short_name_gnm1` | `Gm01_2033` | SoybaseData, many HapMap files |
| `snp_name_gnm2` / `short_name_gnm2` | `Chr01_138690_A_G` / `Gm01_138690` | SoyNAM files, Wm82.a2 tables |
| `short_name_gnm4`, `short_name_gnm6` | `Gm01_2033` | position-named files on newer assemblies |
| `ilmn_id_6k` | `Gm01_1013695_A_G-0_T_F_1604563816` | 6K manifest |
| `ss_id`, `ss_number`, `dbsnp_rs` | `ss715578672`, `715578672`, `rs121993113` | VCF ID columns, SoyBase |
| `barc_a1_name`, `barc_a2_name` | `BARC_a1_Gm01_281790` | the Wyandot 6K map table |

Short names are only positions, so a few collide (two SNPs at one position, or a position shared
across assemblies); those rows have `ambiguous = yes`. Filter on `alias_type` when you know which
form a file uses.

**6K <-> 50K.** All 6,000 6K SNPs are 50K SNPs with identical allele order in their names.
[`data/joins/snp6k_to_snp50k.tsv`](../data/joins/snp6k_to_snp50k.tsv) has every name form side by
side. To put a 6K-genotyped population on the 50K, join on `ss_id`; the other ~46,000 50K SNPs
are missing and need imputation.

```r
library(readr); library(dplyr)
al  <- read_tsv("data/joins/marker_aliases.tsv.gz")
geno <- read_tsv("my_6k_export.tsv")          # column `snp` holds names like Gm01_1013695_A_G
geno <- geno |> left_join(filter(al, ambiguous == "no") |> select(alias, ss_id), by = c(snp = "alias"))
```

## Orientations

| name here | meaning |
|---|---|
| **gnm1fwd** | + strand of Glyma1.01 (Wm82.a1). The SNP names (`..._G_A` = Williams 82 G, alternative A), the 60-bp flanking sequences, the SoybaseData "forward" tables, and the allele letters of the SoyBase SoySNP50K Wm82.a4 HapMap download (checked here: never complemented for - strand SNPs) are all in this orientation. |
| **TOP / BOT** | Illumina's sequence-based strand designation. On TOP, an unambiguous SNP is written [A/C] or [A/G]; the A allele is always the A base. Independent of assembly. |
| **A / B** | Illumina allele codes. A = the A base on TOP, B = the C/G base. GenomeStudio "AB" exports use these. |
| **gnmN (+ strand)** | + strand of a given assembly. About 4,600 SNPs (8%) sit in blocks that were re-oriented after Glyma1.01, so their alleles are complemented on gnm2-gnm6 (`strand_gnmN = -`). |

Use gnm1fwd letters to match files distributed by SoyBase or exported from the arrays; use the
gnmN columns only to match calls made against that assembly's sequence (for example a WGS VCF on
Wm82.a4), where - strand SNPs carry complemented letters.

## AB <-> nucleotides

[`data/conversions/genotype_lookup.tsv.gz`](../data/conversions/genotype_lookup.tsv.gz): one row per
SNP and genotype (AA, AB, BB) with the genotype in TOP, gnm1fwd and on the + strand of gnm2, gnm4,
gnm5 and gnm6. Join on `(ss_id, ab_genotype)`.

```python
import pandas as pd
lk = pd.read_csv("data/conversions/genotype_lookup.tsv.gz", sep="\t")
long = ab_export.melt(id_vars="ss_id", var_name="line", value_name="ab_genotype")
long = long.merge(lk[["ss_id", "ab_genotype", "gnm1fwd_genotype"]], on=["ss_id", "ab_genotype"], how="left")
```

[`data/conversions/allele_codes.tsv.gz`](../data/conversions/allele_codes.tsv.gz) has the same
information per SNP (A and B allele in each orientation, TOP/BOT of the flanking sequence, and
`ref_is_a_gnm4`).

**Where A/B comes from.** For the 6,000 6K SNPs, from the BARCSoySNP6K manifest (via SoybaseData).
For the other 50K SNPs, derived from the flanking sequence with Illumina's TOP/BOT rules (TOP/BOT of
the sequence; A = A on TOP). The derivation reproduces the 6K manifest for **6,000 of 6,000** SNPs,
and Illumina defines A/B from the sequence alone, so the derived codes should equal those of the
official SoySNP50K manifest. All 50K SNPs are unambiguous ([A/C], [A/G], [T/C], [T/G]); there are no
[A/T] or [C/G] SNPs on either array.

## Positions on other assemblies

[`data/positions/marker_positions.tsv.gz`](../data/positions/marker_positions.tsv.gz) has chromosome,
position, strand and reference base on gnm1, gnm2, gnm4, gnm5 and gnm6 (SoyBase / LegumeInfo marker
GFF3s, positions as published; the gnm4 positions include SoyBase's February 2025 off-by-one fix, so
they are 1 bp smaller than in older gnm4 HapMap files). It works as a coordinate converter.

How strand was assigned:

- gnm4 and gnm6: the GFF3 strand (written in the GFF3's phase column). It agrees with the
  orientation inferred from marker order against gnm1 for 99.97% of SNPs.
- gnm2 and gnm5: those GFF3s carry no usable strand, so strand = gnm4 strand x local orientation of
  the assembly against gnm4 (from marker order), falling back to orientation against gnm1. The two
  routes agree for 99.97% of SNPs.
- `ref_gnmN` is the assembly base on the + strand. SoyBase writes gnm4/gnm6 `ref_allele` in marker
  orientation; it is complemented here for - strand SNPs. `check_gnmN` compares it with the SNP's
  alleles: about 98.8% `wm82`, 1% `alt` (Williams 82 seed-source differences), 0.15% `mismatch` on
  gnm4/gnm6; gnm5 has 1.6% `mismatch`, so treat gnm5 strands with a little more care.

[`data/positions/placement_summary.tsv`](../data/positions/placement_summary.tsv) counts placed,
- strand and moved SNPs per assembly. Of the 52,041 on-array 50K SNPs, about 2,000 have no position
on gnm4-gnm6 and about 230 moved to a different chromosome than in gnm1.

## Illumina manifest fields

- [`data/manifests/soysnp6k_manifest.tsv`](../data/manifests/soysnp6k_manifest.tsv): the BARCSoySNP6K
  fields available from SoybaseData (IlmnID, Name, IlmnStrand, SNP, the F/R code in the IlmnID),
  plus Chr / MapInfo (gnm1), SourceSeq and TopGenomicSeq.
- [`data/manifests/soysnp50k_manifest_fields.tsv.gz`](../data/manifests/soysnp50k_manifest_fields.tsv.gz):
  the same fields rebuilt for all 60,800 SoySNP50K SNPs from the published design table. IlmnID,
  IlmnStrand (the probe strand, a design choice), probe sequences and bead addresses cannot be
  derived and are not included.

The official manifests (`SoySNP50K_10024581_A` .csv/.bpm and the BARCSoySNP6K .csv) are distributed
with GenomeStudio projects, not on a public page this repository can fetch. If you have them, put
them in `data/raw/illumina_manifests/` and add a parser to `scripts/build_markers.py`; the derived
tables can then be checked field by field.
