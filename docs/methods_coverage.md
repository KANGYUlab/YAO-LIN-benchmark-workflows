# Methods coverage

This document maps Supplementary Methods analysis sections to either executable
code in this repository or an explicit documentation-only entry.

## Status legend

- **coded**: reproducible script/workflow present
- **documented**: command/parameters recorded, upstream tool not reimplemented
- **manual**: requires human review (IGV) or licensed software

| Methods section | Status | Where |
|---|---|---|
| T2T-LIN assembly / polishing / SAS evaluation | documented | points to T2T-YAO v2.0 pipeline |
| Cellular heterogeneity Approach 1 (Sniffles2 + IGV) | coded + manual | `workflow/00_identify_heterogeneity.sh` |
| Cellular heterogeneity Approach 2 (10-kb mean+2SD windows + IGV) | coded + manual | `scripts/scan_heterogeneity_windows.py` |
| Cellular heterogeneity Approach 3 (three-platform VAF filter/merge) | coded | `workflow/00_identify_heterogeneity.sh` |
| Final heterogeneity BED (merge + exclude rDNA) | coded | `workflow/00_identify_heterogeneity.sh` |
| Combine telomere / rDNA / base-error / heterogeneity masks | coded | `workflow/00b_combine_masks.sh` |
| Telomere / rDNA / base-error mask inputs | documented | supplied as BED inputs; generation follows T2T-YAO/SAS |
| Masking assemblies before dipcall | coded | `workflow/01_mask_and_dipcall.sh` |
| dipcall candidate discovery | coded | `workflow/01_mask_and_dipcall.sh` |
| Mask projection via PAF `cg:Z` | coded | `workflow/01b_project_masks.sh` |
| SAS-var pileup (mpileup + iVar) | coded | `workflow/02_sas_var_pileup.sh` |
| SAS-var validation / GT filtering / sex ploidy / classification | coded | `scripts/*.py` |
| Benchmark BED finalization | coded | `workflow/03_finalize_benchmark.sh` |
| Read alignment for benchmarking | documented | `workflow/README.md` |
| Small-variant / SV callers | documented | `workflow/README.md` |
| all3 merge priority | coded | `scripts/merge_all3_priority.py` |
| Virtual-genome generation | coded | `workflow/04_generate_virtual_genome.sh` |
| Merqury / SAS / GQC evaluation | documented | this file |
| Graph construction (Minigraph-Cactus) and vg giraffe/surject | documented | this file |
| hap.py / Truvari benchmarking | coded | `workflow/05_happy.sh`, `workflow/06_truvari.sh` |
| hap.py / Truvari metric extraction | coded | `scripts/extract_happy_metrics.py`, `scripts/extract_truvari_metrics.py` |
| GIAB lift (minimap2 + Transanno) | coded | `workflow/10_lift_giab.sh` |
| YAO stratification generation (GC, TR/homopolymer, SegDups, PAR, difficult union) | coded | `workflow/09_generate_stratifications.sh`, `docs/stratifications.md` |
| GEM mappability / RepeatMasker-TRF satellites / BISER SD discovery | documented | `docs/stratifications.md` |
| Stratification Total/GIAB-lifted/YAO-only partitions | coded | `workflow/08_partition_stratifications.sh` |
| Liftoff gene annotation / CN truth | coded helpers + documented Liftoff | `scripts/build_gene_cn_truth.py` |
| GIAB-priority gene assignment | coded | `scripts/assign_gene_partitions.py` |
| CNVkit direction agreement | coded | `workflow/07_cnvkit.sh` |
| Reference distance (Mash/Jaccard) and Het/Hom ratio | coded | `workflow/11_reference_distance.sh` |

Here, **coded** refers to the custom integration logic. It does not imply that
licensed callers, production inputs or manually reviewed intervals are bundled.
Rows marked **documented** intentionally provide the reported commands and
parameters instead of reimplementing established upstream software.

---

## Cellular heterogeneity

See `workflow/00_identify_heterogeneity.sh` and Approaches 1–3 in the Methods text.
IGV review remains manual; validated SV calls are supplied via `HET_VALIDATED_SV_VCF`.

---

## Genomic stratifications

See [stratifications.md](stratifications.md) for the full Methods mapping, including
segmental-duplication finalization (`SegDups`, `segdups_gt10kb`, complements),
GC strata, exact tandem-repeat/homopolymer detection, PAR definition and the
`alldifficultregions` union.

```bash
bash workflow/09_generate_stratifications.sh config/config.env
bash workflow/08_partition_stratifications.sh config/config.env strata_manifest.tsv
```

---

## Documented-only analysis content

### T2T-LIN assembly, polishing and SAS evaluation

Follows the T2T-YAO v2.0 pipeline (https://doi.org/10.1101/2025.08.01.667781).
This repository consumes the resulting assemblies and mask BEDs.

### Assembly k-mer- and variant-based evaluation

Residual assembly QC is recorded for completeness and follows the T2T-YAO v2.0
pipeline; its outputs are consumed here as mask inputs.

```bash
# k-mer QC and phasing (Merqury/Meryl, 21- and 31-mers)
meryl count k=21 ... ; meryl count k=31 ...
merqury.sh trusted.meryl assembly.fa prefix          # QV, completeness, phasing
merqury hapmers.sh ...                               # mat/pat hapmers

# residual structural survey (default parameters)
sniffles --input ont.bam --reference assembly.fa --vcf ont.sniffles.vcf.gz
flagger ...        # ONT alignments
nucflag ...        # PacBio SPRQ HiFi alignments

# residual base-level variant survey (GQ < 20 excluded; het excluded except
# haplotype-aware DeepPolisher calls)
run_deepvariant --model_type ONT_R104 ...            # ONT
run_deepvariant --model_type WGS ...                 # Element
deep_polisher ...                                    # PacBio SPRQ HiFi
gatk HaplotypeCaller -R assembly.fa -I element.bam -O element.g.vcf.gz
```

### Autosomal 31-mer reference distance and Het/Hom ratio

```bash
bash workflow/11_reference_distance.sh config/config.env
```

The workflow runs `scripts/jaccard_mash_distance.py` (canonical 31-mer Jaccard →
Mash distance matrix) and `scripts/het_hom_ratio.py` (dipcall Het/Hom
composition) and records the Mash/Meryl commands for the tree and the
presence/absence k-mer sets.

### Benchmarking alignments and caller commands

Platform-specific alignment and caller commands are recorded in
`workflow/README.md` and the Supplementary Methods. Commercial bundles are not
redistributed.

### Virtual-genome orthogonal evaluation

```bash
meryl count k=21 ...
meryl greater-than 1 ...
meryl union-sum ...
merqury.sh trusted.meryl virtual-genome.fasta prefix
# SAS and GQC: run from their maintained upstream distributions
```

### Graph analyses

Minigraph-Cactus builds `dipo.yao.v2`; reads are aligned with `vg giraffe` and
projected with `vg surject`. Native `vg call` was not used for the principal
virtual-genome analyses.

### GIAB projection

```bash
bash workflow/10_lift_giab.sh config/config.env
```

Uses minimap2 `-cx asm5 --cs`, Transanno `minimap2chain` / `liftbed` (unique mappings only), then `scripts/finalize_giab_partitions.py`.

### Gene annotation

```bash
liftoff -s 0.50 ...
liftoff -copies -sc 0.95 ...
```
