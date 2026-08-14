# Workflow entry points and documented protocols

The numbered scripts cover the study-specific integration stages. They are not a
monolithic raw-read-to-figure pipeline: individual stages require different
software environments, production-scale inputs, licensed tools or manually
reviewed BED/VCF files. Standard upstream analyses are documented here when no
additional study-specific implementation was required.

Before a stage, configuration can be checked without running the analysis:

```bash
python3 scripts/check_config.py --config config/config.env --stage benchmark
python3 scripts/check_config.py --config config/config.env --stage stratification
python3 scripts/check_config.py --config config/config.env --stage evaluation
```

## Recommended stage order

```bash
bash workflow/00_identify_heterogeneity.sh config/config.env
bash workflow/00b_combine_masks.sh config/config.env
bash workflow/01_mask_and_dipcall.sh config/config.env
# Point MAT_PAF/PAT_PAF and *.reliable.bed at the local dipcall outputs, then:
bash workflow/01b_project_masks.sh config/config.env
bash workflow/02_sas_var_pileup.sh config/config.env Element
bash workflow/02_sas_var_pileup.sh config/config.env HiFi
bash workflow/02_sas_var_pileup.sh config/config.env ONT
bash workflow/03_finalize_benchmark.sh config/config.env
bash workflow/09_generate_stratifications.sh config/config.env
bash workflow/10_lift_giab.sh config/config.env
bash workflow/08_partition_stratifications.sh config/config.env config/strata_manifest.example.tsv
```

Stratification generation (GC, exact TR/homopolymers, SegDups finalization, PAR
and difficult-region union) is documented in
[`../docs/stratifications.md`](../docs/stratifications.md). Some source strata,
including mappability, satellite and functional annotations, are supplied as
precomputed inputs. Cellular-heterogeneity identification and its manual IGV
steps are mapped in
[`../docs/methods_coverage.md`](../docs/methods_coverage.md).

## Read alignment

Two HiFi alignment paths were used in the manuscript and must not be conflated:

1. **SAS-var support for truth construction** used minimap2 for both long-read platforms.
2. **Downstream variant-calling benchmarks reported in Tables S7–S8** used
   pbmm2 v26.2.0 for PacBio HiFi.

```bash
# Element UltraQ (SAS-var and benchmarking)
bwa mem REF R1.fastq.gz R2.fastq.gz | samtools sort -n -o name.bam -
samtools fixmate -m name.bam fixmate.bam
samtools sort -o coordinate.bam fixmate.bam
samtools markdup coordinate.bam element.bam

# PacBio HiFi for SAS-var / virtual-genome SV discovery
minimap2 -ax map-hifi REF reads.fastq.gz | samtools sort -o hifi.minimap2.bam

# PacBio HiFi for the reported small-variant and SV benchmarking tables
pbmm2 align REF.mmi reads.fastq.gz hifi.pbmm2.bam --preset HIFI --sort

# ONT R10
minimap2 -ax map-ont REF reads.fastq.gz | samtools sort -o ont.bam
```

## Small-variant callers

The reported analysis used:

- Clair3 1.2.0 (`ilmn`, `hifi` and `r1041_e82_400bps_sup_v410` models);
- DeepVariant 1.9.0 (`WGS`, `PACBIO` and `ONT_R104` models);
- Sentieon DNAscope 202503.03 with `DNAscopeElementBioWGS2.0.bundle`, `DNAscopePacBio2.1.bundle` and `DNAscopeONT2.1.bundle`;
- DRAGEN 07.031.818.4.5.4 for Element UltraQ;
- GATK HaplotypeCaller 4.1.2.0 for Element UltraQ.

Only PASS records were carried into the common benchmarking preparation. Commercial executables and model bundles must be supplied by licensed users.

## Structural-variant callers

- Element UltraQ: DELLY 2.0.0, Manta 1.6.0 and WHAM 1.7.0.
- PacBio HiFi: cuteSV 2.1.3, Sniffles2 2.7.0, SVIM 2.0.0 and PBSV 2.11.0 (pbmm2 BAM for Tables S7–S8).
- ONT R10: cuteSV 2.1.3, Sniffles2 2.7.0 and SVIM 2.0.0.

Caller-specific discovery parameters are retained in the Supplementary Methods. `workflow/06_truvari.sh` runs `scripts/prepare_sv_query.py` automatically before Truvari, applying the common PASS-only, SV type and minimum-length rules.

## Graph analyses

The diploid YAO graph was constructed from maternal and paternal T2T-YAO v2.0 haplotypes with Minigraph-Cactus. Reads were aligned using `vg giraffe`, and GAM alignments were projected to maternal YAO or CHM13 backbone paths with `vg surject`. DeepVariant and Sniffles2 were then run on the surjected BAMs. Native `vg call` output was not used for the principal virtual-genome analyses.

## Virtual-genome evaluation

Virtual genomes were evaluated independently using:

- Merqury 1.3 with a common trusted LIN 21-mer database;
- the SAS pipeline with default parameters;
- GQC 1.1.0 against the experimentally supported diploid T2T-LIN assembly.

These third-party workflows are invoked from their maintained upstream distributions rather than copied here.

## GIAB lifting

```bash
bash workflow/10_lift_giab.sh config/config.env
```

Projection of HG002 GIAB v4.2.1 confident regions from GRCh38 to T2T-YAO uses minimap2 `asm5`, Transanno `minimap2chain` / `liftbed` (unique mappings only), BEDTools merge, and intersection with `YAO-LIN.benchmark.bed`. The genome-wide intersection is written to `GIAB_LIFTED_BED` for `workflow/08_partition_stratifications.sh`. If lift-over has already been run, set `GIAB_LIFTED_RAW` and the workflow will skip minimap2/Transanno.

## Reference distance and Het/Hom

```bash
bash workflow/11_reference_distance.sh config/config.env
```

The autosomal 31-mer reference-distance analysis records two related procedures.
`scripts/jaccard_mash_distance.py` computes the exact canonical-k-mer
presence/absence Jaccard-to-Mash distances used for reference-bias analyses, and
`scripts/het_hom_ratio.py` summarizes dipcall genotype composition. The Mash
v2.3 `-k 31 -s 100000` sketch/dist commands used to prepare the Fig. 2 distance
input are documented by `workflow/11_reference_distance.sh`; tree visualization
is treated as a documented plotting step rather than silently selecting a new
tree-building implementation in this public repository.

## Assembly evaluation (k-mer and variant based)

Residual T2T-LIN assembly QC follows the T2T-YAO v2.0 pipeline and is recorded
for completeness; its outputs are consumed here as mask inputs. It includes
Merqury / Meryl (21- and 31-mer QV, completeness, phasing and hapmers), a
residual structural survey (Sniffles2 + Flagger on ONT, NucFlag on PacBio SPRQ
HiFi, default parameters) and a residual base-level survey (DeepVariant
`ONT_R104`/`WGS`, DeepPolisher for HiFi, GATK HaplotypeCaller for Element;
GQ < 20 excluded, heterozygous calls excluded except haplotype-aware
DeepPolisher calls).
