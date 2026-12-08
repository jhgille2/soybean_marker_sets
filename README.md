# Soybean marker sets

Lookup tables for the two Illumina SNP arrays most used in soybean, **SoySNP50K** and
**BARCSoySNP6K**: SNP metadata, positions on every Williams 82 assembly, joins between the arrays and
between name formats, A/B <-> nucleotide conversions in every orientation, Illumina manifest fields,
and how far linkage disequilibrium reaches in _G. max_ and _G. soja_ compared with the array density.
A companion to the [assembly directory](https://github.com/jhgille2/soybean_assembly_directory) and
the [linkage map directory](https://github.com/jhgille2/soybean_linkage_map_directory).

- Counts and headline numbers: [`data/SUMMARY.md`](data/SUMMARY.md)
- Machine-readable index of every table: [`data/catalog.json`](data/catalog.json)
- Column definitions: [`schema/tables.yaml`](schema/tables.yaml)
- Guide for AI agents (which table answers which question, pitfalls): [`AGENTS.md`](AGENTS.md)
- Names, alleles, strands and manifests: [`docs/CONVERSIONS.md`](docs/CONVERSIONS.md)
- LD decay in max vs soja and what the arrays tag: [`docs/LD.md`](docs/LD.md); how it is
  calculated, step by step in R and Python: [`docs/LD_METHODS.md`](docs/LD_METHODS.md)

![LD decay, max vs soja](figures/ld_decay_usda_max_vs_soja.png)

## Headline numbers

- SoySNP50K: 60,800 SNPs designed, **52,041 on the array**; BARCSoySNP6K: **6,000** SNPs, all of
  them SoySNP50K SNPs with the same allele order. Every SNP is keyed by its dbSNP ss id.
- About 4,600 SNPs (8%) lie in blocks re-oriented after Glyma1.01, so their alleles are complemented
  on Wm82.a2, a4, assembly 5 and a6. About 2,000 on-array 50K SNPs have no position on a4 or later.
- Illumina A/B codes derived from the flanking sequences reproduce the 6K manifest for 6,000 / 6,000
  SNPs, so the A/B tables cover all 50K SNPs.
- SoySNP50K mean spacing on Wm82.a4 is 19 kb (median 7.8 kb). LD half-decay on the 50K is about
  **59 kb in _G. max_ but 6.6 kb in _G. soja_** (USDA collection, 1,000 accessions each; 100-accession
  samples give the same). The 50K leaves about 30% of the _G. soja_ genome (40% of its euchromatic
  arms) farther than the half-decay distance from any SNP; for _G. max_ it is about 1%.

## What is in it

| Folder | Contents |
|---|---|
| [`data/markers/`](data/markers/) | `soysnp50k.tsv.gz`: every 50K SNP with names, alleles, flanking sequence, design scores, gene context, MAFs. `soysnp6k.tsv`: the 6K SNPs with 6K/50K names, IlmnID, positions on five assemblies, cM. |
| [`data/positions/`](data/positions/) | `marker_positions.tsv.gz`: chromosome, position, strand and reference base on gnm1, gnm2, gnm4, gnm5, gnm6. `placement_summary.tsv`. |
| [`data/joins/`](data/joins/) | `snp6k_to_snp50k.tsv` (6K <-> 50K crosswalk) and `marker_aliases.tsv.gz` (every name form -> ss id). |
| [`data/conversions/`](data/conversions/) | `allele_codes.tsv.gz` (A/B alleles in TOP, gnm1 forward and each assembly) and `genotype_lookup.tsv.gz` (AA/AB/BB -> nucleotide genotype per orientation). |
| [`data/manifests/`](data/manifests/) | Illumina manifest fields: the BARCSoySNP6K manifest columns available publicly, and manifest-style fields rebuilt for all 50K SNPs. |
| [`data/ld/`](data/ld/) | LD decay per species and sample set (binned, smoothed, by region and chromosome), array spacing, how much of the genome each array tags, species groups of 20,087 USDA accessions. |
| [`data/raw/`](data/raw/) | Source files, each folder with a `FETCH_LOG.tsv` (URL, size, SHA-256). |

## Quick start

```r
library(readr); library(dplyr)
pos <- read_tsv("data/positions/marker_positions.tsv.gz")      # positions on every assembly
al  <- read_tsv("data/joins/marker_aliases.tsv.gz")            # any marker name -> ss_id
lk  <- read_tsv("data/conversions/genotype_lookup.tsv.gz")     # AA/AB/BB -> nucleotides
# 6K names to Wm82.a4 positions
x6k <- read_tsv("data/joins/snp6k_to_snp50k.tsv") |> left_join(pos, by = "ss_id")
```

```python
import pandas as pd
m = pd.read_csv("data/markers/soysnp50k.tsv.gz", sep="\t")
on6k = m[m.in_6k == "yes"]
```

## Rebuilding

```bash
pip install -r requirements.txt
python scripts/build.py                     # marker tables from data/raw/, catalog, figures, validation
python scripts/build.py --hmp PATH          # also recompute LD from the SoyBase 50K HapMap (docs/LD.md)
python scripts/fetch_sources.py             # re-download data/raw/ (driven by config/sources.yaml)
```

Scripts: `build_markers.py` (markers, positions, joins, conversions, manifests), `ld_decay.py` (LD;
needs the 128 MB SoyBase "SNP50K Wm82.a4 HapMap", not committed), `plot_ld.py`, `build_catalog.py`,
`validate.py` (every table against `schema/tables.yaml`). The validate workflow rebuilds the marker
tables on each pull request and fails if a committed table differs from what the scripts produce.

## Sources and licences

- SoyBase / LegumeInfo Data Store marker GFF3s for SoySNP50K and SoySNP6K on five assemblies (public).
- [jhgille2/SoybaseData](https://github.com/jhgille2/SoybaseData) (commit `66b809a`): SoySNP50K design
  table and MAFs (Song et al. 2013 PLoS ONE 8:e54985), 50K/6K positional tables, dbSNP names,
  BARCSoySNP6K manifest fields (Song et al. 2020 Plant J 104:800).
- SoyBase SoySNP50K genotypes of the USDA Soybean Germplasm Collection (Song et al. 2015 G3 5:1999),
  used for LD only.
- Heterochromatin boundaries: Song et al. 2016 BMC Genomics 17:33 (CC BY 4.0), via the linkage map
  directory.

Cite the original publications when you use the data. No licence has been chosen yet for the scripts.
