# Genomic stratifications (T2T-YAO v2.0)

This document mirrors the Supplementary Methods section *Genomic stratification
of T2T-YAO v2.0* and distinguishes custom public implementations from
precomputed annotation inputs. The repository does not claim to regenerate all
final Table S5 BED files without the upstream resources listed below.

Entry point:

```bash
bash workflow/09_generate_stratifications.sh config/config.env
```

Then partition strata for benchmarking:

```bash
bash workflow/10_lift_giab.sh config/config.env
python3 scripts/build_strata_manifest.py \
  --root /path/to/stratifications_build \
  --benchmark /path/to/YAO-LIN.benchmark.bed \
  --output config/strata_manifest.tsv
bash workflow/08_partition_stratifications.sh config/config.env config/strata_manifest.tsv
```

## Reference coordinate system

All strata are generated on T2T-YAO v2.0 linear reference sequences:

- maternal `chr1_hap1`–`chr22_hap1`, `chrX_hap1`
- paternal `chrY_hap2`

Coordinates are zero-based, half-open BED intervals, sorted/merged with BEDTools.

## Implemented here

| Stratum class | Methods rule | Implementation |
|---|---|---|
| GC content | GIAB-like windows; ±50 bp extend; nested threshold subtraction | `scripts/build_gc_strata.py` |
| Exact homopolymers / mono–tetra TRs | length bins; ±5 bp extend; unions | `scripts/find_homopolymers_and_trs.py` |
| SegDups / segdups_gt10kb / notin* | merge hap SD members; merged interval length >10 kb | `scripts/finalize_segdups.py` |
| PAR1/PAR2 / non-PAR | asm5 PAF; ≥95% identity; ≥50 kb; telomere proximity; 200 kb merge | `scripts/define_par_from_paf.py` |
| Gene-family components | undirected connected components after homology filtering | `scripts/build_gene_family_components.py` |
| alldifficultregions | union of TRs, homopolymers, rDNA, SegDups, satellites | `workflow/09_generate_stratifications.sh` |

## Segmental duplications (SD)

Methods procedure:

1. Run the CHM13 T2T SD workflow (`assembly_workflows` `sedef.smk`) separately on
   maternal and paternal T2T-YAO haplotypes.
2. Mask common repeats with RepeatMasker v4.1.9 and TRF v4.09.
3. Detect duplications with BISER v1.4 → `sd90_hap1.bed`, `sd90_hap2.bed`.
4. Combine, sort and merge → `SegDups.bed.gz`.
5. Keep merged member intervals with `(end - start) > 10000` →
   `segdups_gt10kb.bed.gz` (threshold is member BED length, not SD-pair span).
6. Compute complements → `notinSegDups.bed.gz`, `notinsegdups_gt10kb.bed.gz`.

Step 4–6 are automated by `finalize_segdups.py` once the haplotype BEDs exist.
Set `SD90_HAP1_BED` and `SD90_HAP2_BED` in `config/config.env`.

The public helper preserves the study's processing rule: overlapping or
adjacent SD member intervals are merged before the `>10 kb` threshold is
applied.

## External tool stages recorded in the workflow

These remain upstream binaries but are not omitted from the repository docs:

```bash
# Mappability (GEM)
gem-mappability -I YAO.gem -l 100 -m 2 -e 1 -o l100_m2_e1
gem-mappability -I YAO.gem -l 250 -m 0 -e 0 -o l250_m0_e0
# union -> lowmappabilityall.bed.gz ; complement -> notinlowmappabilityall.bed.gz

# X–Y PAF for PAR definition
minimap2 -cx asm5 chrX_hap1.fa chrY_hap2.fa > chrX_chrY.asm5.paf

# Gene / exon family alignments before connected-component construction
minimap2 -c --end-bonus 5 --eqx -N 50 -p 0.5 genome genes.fa
# retain identity >= 95% and 99% reciprocal coverage; remove self hits
```

Satellite / simple-repeat annotations from RepeatMasker and TRF should be supplied
as `SATELLITE_BED` when building `alldifficultregions`.

The published `alldifficultregions` set should be generated only after the
required rDNA, SegDups and satellite inputs have been supplied. The wrapper can
also produce partial exploratory outputs, but these should not be labelled as
the final Table S5 resource.

## Functional / immune strata

`gene_merge`, `cds.gene_merge`, `CMRG`, `HLA`, `KIR` and `V(D)J` intervals are
derived from T2T-YAO annotations (including releases under
`KANGYUlab/T2T-YAO-resources`). Convert selected records to BED and merge; they
are then included in the stratum manifest consumed by
`workflow/08_partition_stratifications.sh`.
