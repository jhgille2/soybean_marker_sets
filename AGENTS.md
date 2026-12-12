# Guide for AI agents and scripts

This repository is a **data store of soybean SNP array lookup tables** (SoySNP50K, BARCSoySNP6K).
Everything is plain TSV (some gzip-compressed). Use it to identify SNPs, convert between name
formats and between arrays, move positions between Williams 82 assemblies, recode A/B genotypes to
nucleotides, and judge whether array density is adequate for LD in _G. max_ or _G. soja_.

## Start here

1. `data/catalog.json`: every table with path, rows, primary key, columns and description.
2. `schema/tables.yaml`: definition of every column. Read it before interpreting one.
3. `docs/CONVERSIONS.md` (names, orientations, A/B) and `docs/LD.md` (LD results and method).

## Which table answers which question

| Question | Table | Key columns |
|---|---|---|
| What is this SNP (alleles, flanking sequence, MAF, gene, on the array)? | `data/markers/soysnp50k.tsv.gz` | `ss_id`, `snp_name`, `on_array`, `in_6k` |
| Is it on the 6K; what is its 6K name / IlmnID? | `data/markers/soysnp6k.tsv`, `data/joins/snp6k_to_snp50k.tsv` | `name_6k`, `ss_id` |
| My file uses name form X; which SNP is it? | `data/joins/marker_aliases.tsv.gz` | `alias`, `alias_type`, `ss_id`, `ambiguous` |
| Position on Wm82.a1 / a2 / a4 / assembly 5 / a6; convert between them | `data/positions/marker_positions.tsv.gz` | `chrom_gnmN`, `pos_gnmN`, `strand_gnmN` |
| Recode AA/AB/BB to nucleotides (any orientation) | `data/conversions/genotype_lookup.tsv.gz` | `ss_id`, `ab_genotype`, `*_genotype` |
| A/B alleles, TOP/BOT, is the reference allele A? | `data/conversions/allele_codes.tsv.gz` | `a_allele_*`, `fwd_strand_topbot`, `ref_is_a_gnm4` |
| Illumina manifest fields | `data/manifests/soysnp6k_manifest.tsv`, `soysnp50k_manifest_fields.tsv.gz` | `IlmnID`, `Name`, `TopGenomicSeq` |
| How fast does LD decay in max vs soja; by region; per chromosome | `data/ld/ld_decay_summary.tsv`, `ld_decay_by_region.tsv`, `ld_decay_by_chromosome.tsv` | `half_decay_bp`, `d_r2_0.2_bp` |
| Is the 50K / 6K dense enough for species X? | `data/ld/array_tagging.tsv`, `marker_spacing.tsv` | `frac_within_half_decay` |
| Is accession X wild or cultivated on 50K genotypes? | `data/ld/accession_groups.tsv.gz` | `group`, `soja_neighbour_frac` |
| Does accession X carry segments of the other species; where; how common is a foreign haplotype here? | `data/ld/cross_species_ancestry.tsv.gz`, `cross_species_segments.tsv.gz`, `cross_species_windows.tsv.gz` | `foreign_pct`, `foreign_rare_pct`, `shared_in_max` |
| How many soja carry max-like segments and vice versa; does admixture change LD decay? | `data/ld/cross_species_summary.tsv`, `cross_species_ld.tsv` | `n_foreign_rare_ge_5pct`, `half_decay_bp` |

## Identifiers and conventions

- **Key:** dbSNP ss id (`ss715578672`) for every SNP of both arrays.
- **Assemblies:** `gnm1` = Glyma1.01 (Wm82.a1), `gnm2` = Wm82.a2.v1, `gnm4` = Wm82.a4.v1, `gnm5` =
  Wm82 assembly 5 (LegumeInfo), `gnm6` = Wm82.a6.v1. Chromosomes `Gm01`..`Gm20`; positions 1-based.
- **Orientation:** `gnm1fwd` = + strand of Glyma1.01 = orientation of the SNP names, flanking
  sequences and SoyBase genotype downloads. `gnmN` columns are on that assembly's + strand
  (complemented where `strand_gnmN` is `-`, about 8% of SNPs).
- Illumina A = the A base on the TOP strand. All SNPs are unambiguous (no A/T or C/G SNPs).

## Caveats to tell users

- The 50K A/B codes outside the 6K are **derived** from flanking sequences (checked: 6,000 / 6,000
  agreement with the 6K manifest). The official SoySNP50K manifest is not included; IlmnID, probe
  strand and probe sequences for the 50K are therefore absent.
- Strands on gnm2 and gnm5 are inferred from marker order; `check_gnm5` flags 1.6% of SNPs whose
  gnm5 reference base fits neither allele. Prefer gnm4 / gnm6 when strand matters.
- SoyBase genotype files on newer assemblies keep gnm1 allele letters (checked for the a4 HapMap);
  match them with `gnm1fwd`, not the `gnmN` columns. The a4 HapMap positions are 1 bp greater than
  the current GFF3 positions used here.
- LD numbers are mean r² between common 50K SNPs (MAF ≥ 0.05). Rare alleles have lower r² with any
  common SNP; array coverage figures are an upper bound for them.
- LD tables are not rebuilt by CI (the 128 MB genotype file is not committed); rebuild with
  `python scripts/build.py --hmp PATH`. The same holds for the `cross_species_*` tables.
- Cross-species painting uses windows of 25 diagnostic SNPs (about 2.5 Mb median), so it locates
  segments to a few Mb at best. A window painted soja-like in many _G. max_ accessions
  (`shared_in_max`) is a common haplotype, not evidence of recent introgression.

## Changing the data

- New source: add it to `config/sources.yaml`, fetch it into `data/raw/<id>/`, parse it in
  `scripts/build_markers.py`. New or changed columns must be documented in `schema/tables.yaml`
  (`scripts/validate.py` fails otherwise). Do not edit derived tables by hand.
- Candidates not yet included: SoySNP180K (Axiom), the 600K SoySNP array, the SoyNAM BARCSoyNAM6K
  panel (present in SoybaseData's NAM table), and the official Illumina manifests.
