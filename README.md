# YAO–LIN benchmark workflows

This repository contains the custom scripts and workflow wrappers used to build
the YAO–LIN benchmark and evaluate variant-calling methods. It focuses on the
analysis steps specific to this study. Standard third-party procedures are
provided as shell entry points or documented commands rather than copied into
the repository.

Human sequencing data, genome assemblies, large intermediate files, licensed
software and commercial model bundles are not included. Running the complete
analysis therefore requires the FASTA, BAM, VCF and BED inputs described in the
Supplementary Methods and Data Availability statement.

## Repository contents

```text
config/                 example paths and analysis settings
docs/                   Methods-to-code and stratification documentation
scripts/                custom Python utilities
workflow/               shell entry points and documented external stages
tests/                  regression tests using small synthetic inputs
.github/workflows/      continuous-integration checks
software_versions.tsv   software versions used for the manuscript
```

The custom scripts cover allele validation, genotype recoding, VCF
classification, mask projection, benchmark-region construction, stratification
partitioning and metric extraction. The workflow wrappers cover the dipcall,
SAMtools/iVar, hap.py, Truvari and CNVkit stages. Upstream procedures that depend
on licensed software, large production datasets or manual review are described
in [`workflow/README.md`](workflow/README.md) and
[`docs/methods_coverage.md`](docs/methods_coverage.md).

## Requirements

The Python utilities require Python 3.9 or later and use only the standard
library. Individual workflow stages also require the relevant command-line
tools, including BEDTools, SAMtools/BCFtools, iVar, dipcall, hap.py with RTG
vcfeval, Truvari, CNVkit, minimap2, pbmm2 and Transanno. Versions used for the
manuscript are listed in [`software_versions.tsv`](software_versions.tsv).

An optional Conda environment is provided for commonly available dependencies:

```bash
conda env create -f environment.yml
conda activate yao-lin-benchmark-workflows
```

Commercial software and model bundles must be installed separately under their
respective licences.

## Reviewer demo and tested environment

A small synthetic demo, fixed expected output files, installation instructions and
measured timings are provided in [demo/README.md](demo/README.md).
It requires only Python and runs without human data or commercial dependencies:

```text
python demo/run_demo.py --output demo-output
```

Local verification used Windows 11 build 26200 and Python 3.12.14. The demo passed
in 0.642 seconds; clean virtual-environment setup took 0.280 seconds with Python
already installed (network/download time excluded). See the
[test record](docs/demo_test_record.json) for scope and hardware. The full production
pipeline has additional requirements and was not run as part of this demo test.
GitHub Actions checks core tests and the demo across the configured environments;
all four combinations passed in [run 36088927092](https://github.com/KANGYUlab/YAO-LIN-benchmark-workflows/actions/runs/36088927092) for commit `7e05eeb`.

## Quick start

Clone the repository and run the regression checks:

```bash
git clone https://github.com/KANGYUlab/YAO-LIN-benchmark-workflows.git
cd YAO-LIN-benchmark-workflows
python3 tests/test_core.py
bash tests/check_shell_syntax.sh
```

Create a local configuration file before running a workflow:

```bash
cp config/config.example.env config/config.env
vi config/config.env
python3 scripts/check_config.py --config config/config.env
```

Use absolute paths in `config/config.env`. This file, the input data and generated
results are excluded by `.gitignore`.

## Workflow

The stages can be run independently because several require different software
environments. The main entry points are shown below.

```bash
# LIN heterogeneity and assembly masks
bash workflow/00_identify_heterogeneity.sh config/config.env
bash workflow/00b_combine_masks.sh config/config.env

# Benchmark variants and regions
bash workflow/01_mask_and_dipcall.sh config/config.env
bash workflow/01b_project_masks.sh config/config.env
bash workflow/02_sas_var_pileup.sh config/config.env Element
bash workflow/02_sas_var_pileup.sh config/config.env HiFi
bash workflow/02_sas_var_pileup.sh config/config.env ONT
bash workflow/03_finalize_benchmark.sh config/config.env

# Stratifications and GIAB partitions
bash workflow/09_generate_stratifications.sh config/config.env
bash workflow/10_lift_giab.sh config/config.env
python3 scripts/build_strata_manifest.py \
  --root /path/to/stratifications_build \
  --benchmark /path/to/YAO-LIN.benchmark.bed \
  --output config/strata_manifest.tsv
bash workflow/08_partition_stratifications.sh \
  config/config.env config/strata_manifest.tsv

# Virtual-genome generation
bash workflow/04b_merge_all3.sh config/config.env
bash workflow/04_generate_virtual_genome.sh \
  calls.vcf.gz reference.fa small virtual.small.fa chr1_hap1,chr2_hap1,...

# Benchmark evaluation
bash workflow/05_happy.sh config/config.env query.vcf.gz out_prefix stratifications.tsv
bash workflow/06_truvari.sh config/config.env query.vcf.gz region.bed out_dir
bash workflow/07_cnvkit.sh config/config.env input.bam out_dir genes.bed truth.tsv

# Reference-distance and Het/Hom summaries
bash workflow/11_reference_distance.sh config/config.env
```

Inputs and outputs for each stage are listed in
[`workflow/README.md`](workflow/README.md). The correspondence between the
Supplementary Methods and the public code is recorded in
[`docs/methods_to_code.md`](docs/methods_to_code.md).

## Analysis conventions

- A candidate benchmark allele passed SAS-var validation when at least one
  sequencing platform had both a total anchor depth of 20 or more and an ALT
  fraction of 0.20 or more. Evidence was not pooled across platforms.
- Only complete phased dipcall genotypes were retained. When one allele in a
  multiallelic record failed validation, the record was recoded while preserving
  the original haplotype assignment.
- Benchmark SVs were sequence-resolved insertions or deletions with an absolute
  REF–ALT length difference of at least 50 bp.
- X- and Y-chromosome non-PAR genotypes were represented as haploid for
  male-ploidy evaluation; PAR genotypes remained diploid.
- Small-variant precision was calculated as
  `QUERY.TP / (QUERY.TP + QUERY.FP)`, and recall as
  `TRUTH.TP / (TRUTH.TP + TRUTH.FN)`.
- SV query callsets were evaluated after a common PASS-only filter.

## Testing and production inputs

Continuous integration runs the synthetic Python regression tests and shell
syntax checks. These tests cover the custom processing logic but do not download
the study data or run commercial callers. The production analysis additionally
requires the inputs and software environments described in the Supplementary
Methods.

Data accessions are provided in the manuscript Data Availability statement.
T2T-LIN and T2T-YAO assemblies, human sequencing reads, large BAM/VCF files and
external reference resources should be obtained from their designated
repositories or original providers.

## License

Custom code is released under the [MIT License](LICENSE). Third-party tools,
reference resources and model bundles remain subject to their own terms of use.
