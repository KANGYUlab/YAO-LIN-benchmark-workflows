# Methods-to-code correspondence

| Manuscript analysis | Public implementation |
|---|---|
| Cellular heterogeneity Approaches 1–3 + rDNA exclusion | `workflow/00_identify_heterogeneity.sh`, `scripts/scan_heterogeneity_windows.py`, `scripts/vcf_sites_to_bed.py` |
| Combine telomere / rDNA / base-error / heterogeneity masks | `workflow/00b_combine_masks.sh`, `scripts/combine_beds.py` |
| YAO GC / TR / homopolymer / SegDups / PAR / difficult-region strata | `workflow/09_generate_stratifications.sh`, `docs/stratifications.md` |
| GIAB v4.2.1 lift to T2T-YAO and genome-wide partitions | `workflow/10_lift_giab.sh`, `scripts/finalize_giab_partitions.py` |
| Masking T2T-LIN before dipcall | `workflow/01_mask_and_dipcall.sh` |
| Assembly-derived candidate discovery | dipcall invocation in `workflow/01_mask_and_dipcall.sh` |
| Assembly-mask projection through PAF `cg:Z` strings | `scripts/project_bed_via_paf.py`, `workflow/01b_project_masks.sh` |
| SAS-var pileup generation | `workflow/02_sas_var_pileup.sh` |
| iVar/VCF representation matching and read validation | `scripts/validate_benchmark_vcf.py` |
| Complete phased-GT filtering and multiallelic recoding | `scripts/validate_benchmark_vcf.py` |
| SNV/indel/SV classification | `scripts/classify_benchmark_vcf.py` |
| X/Y non-PAR haploid GT conversion | `scripts/convert_sex_gt_haploid.py`, `scripts/prepare_small_variant_query.py` |
| Benchmark BED construction | `workflow/03_finalize_benchmark.sh`, `scripts/filter_bed_by_contigs.py` |
| Three-platform callset arbitration | `scripts/merge_all3_priority.py`, `workflow/04b_merge_all3.sh` |
| Virtual diploid genome preparation | `scripts/prepare_consensus_vcfs.py`, `workflow/04_generate_virtual_genome.sh` |
| hap.py/RTG query preprocessing and benchmarking | `scripts/prepare_small_variant_query.py`, `workflow/05_happy.sh`, `scripts/extract_happy_metrics.py` |
| PASS-only SV harmonization | `scripts/prepare_sv_query.py` (invoked by `workflow/06_truvari.sh`) |
| SV biallelic truth preparation and Truvari benchmarking | `scripts/decompose_vcf_biallelic.py`, `workflow/06_truvari.sh`, `scripts/extract_truvari_metrics.py` |
| GIAB-lifted/YAO-only partitions | `scripts/partition_stratifications.py`, `workflow/08_partition_stratifications.sh` |
| Gene-level copy-number truth | `scripts/build_gene_cn_truth.py` |
| GIAB-priority gene assignment for Table S8 | `scripts/assign_gene_partitions.py` |
| CNVkit gene-level direction evaluation | `scripts/evaluate_gcnv_direction.py`, `workflow/07_cnvkit.sh` |
| Autosomal 31-mer reference distance and Het/Hom ratio | `workflow/11_reference_distance.sh`, `scripts/jaccard_mash_distance.py`, `scripts/het_hom_ratio.py` |

See [methods_coverage.md](methods_coverage.md) for every Supplementary Methods section, including documented-only wet-lab, assembly, graph, Merqury/GQC and stratification-generation steps.

## Deliberately external steps

The following analyses are documented in the manuscript but remain delegated to their maintained upstream implementations: T2T assembly/polishing, SAS assembly evaluation, GEM mappability, BISER/SEDEF SD discovery, Minigraph-Cactus graph construction, vg giraffe/surject, Merqury, Mash, Meryl, GQC, Liftoff and individual variant callers. The repository records their versions and command entry points without copying third-party source code. IGV review of heterogeneous SV/window candidates is retained as a manual step.

## Confirmed correspondence checks

- Heterogeneity Approach 2 threshold: non-overlapping 10-kb windows with PASS-variant count > mean + 2 SD.
- Heterogeneity Approach 3 filter: `PASS && GQ>10 && 0.2<VAF<0.9 && DP>10`.
- SegDups: merge overlapping or adjacent haplotype SD member intervals; `segdups_gt10kb` retains merged intervals longer than 10,000 bp.
- PAR: X–Y asm5 blocks with identity ≥ 95%, length ≥ 50 kb; PAR1 within 3 Mb of p-arm tip; PAR2 within 1 Mb of q-arm tip; merge gap ≤ 200 kb.
- dipcall haplotype order: paternal assembly, then maternal assembly.
- SAS-var thresholds: same-platform `DP_TOTAL >= 20` and `AF_ALT >= 0.20`; no cross-platform pooling.
- Accepted phased genotypes before validation: `1|0`, `0|1`, `1|1`, `1|2`, `2|1`.
- Variant classes: SNV (`|REF|=|ALT|=1`), SV (`||REF|-|ALT|| >= 50`), otherwise indel; SMVR = SNV ∪ indel.
- hap.py truth: `YAO-LIN.SMVR.vcf.gz`; Truvari truth: `YAO-LIN.SV.biallelic.vcf.gz`.
- Truvari parameters: `-r 500 -p 0.7 -P 0.7 -s 50 -S 50 --sizemax 50000 --dup-to-ins --passonly`.
- CNVkit genemetrics: `-t 0.2 -m 1 --median`.
