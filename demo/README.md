# Synthetic reviewer demo

This demo runs four existing repository utilities on small, entirely synthetic inputs.
No human reads, reference assemblies, licensed software, GPU or network access are
needed after checkout. It demonstrates downstream processing; it does not run read
alignment, dipcall, iVar, hap.py, assembly polishing or a full genome benchmark.
The iVar-like evidence and hap.py-like counts are illustrative inputs, not outputs
from those external tools and not measurements from the manuscript.

## Requirements and installation

- Python 3.9 or later; standard library only. No pip or Conda packages are required.
- A normal CPU desktop is sufficient; no non-standard hardware is required for this demo.
- The locally tested environment is Windows 11 build 26200, Python 3.12.14,
  Intel Core i5-12400F (12 logical CPUs), 31.82 GiB RAM. This is the available
  test machine, not a minimum memory requirement. Demo execution is sequential.
- Linux shell workflow requirements are separate; see the main README and
  `software_versions.tsv`. The full workflow includes external and commercial tools.
- CI is configured for Ubuntu 24.04 and Windows Server 2022 with Python 3.9/3.12.
  All four combinations passed the core tests and demo in
  [GitHub Actions run 36088927092](https://github.com/KANGYUlab/YAO-LIN-benchmark-workflows/actions/runs/36088927092)
  for commit `7e05eeb`. Linux jobs also passed Bash syntax checks.

Use a normal clone, or skip large Git LFS stratification downloads for the demo:

Linux/macOS shell or Git Bash:

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/KANGYUlab/YAO-LIN-benchmark-workflows.git
cd YAO-LIN-benchmark-workflows
python3 -m venv --without-pip .venv-demo
.venv-demo/bin/python demo/run_demo.py --output demo-output
```

Windows PowerShell (with Python and Git already installed):

```powershell
$env:GIT_LFS_SKIP_SMUDGE = "1"
git clone https://github.com/KANGYUlab/YAO-LIN-benchmark-workflows.git
cd YAO-LIN-benchmark-workflows
python -m venv --without-pip .venv-demo
.venv-demo\Scripts\python.exe demo/run_demo.py --output demo-output
```

In Git Bash on Windows the virtual-environment interpreter is also under `Scripts`,
not `bin`. Alternatively use an existing suitable Python installation directly:

```text
python demo/run_demo.py --output demo-output
```

The output path must not already exist. For a repeat run use a new path, for example
`demo-output-2`; the runner refuses to overwrite existing results.

## Input data and independently specified expected results

`input/candidate.vcf` contains four phased records on the synthetic contig `toy`.
The `element.tsv`, `hifi.tsv` and `ont.tsv` fixtures use iVar-like column names.

| Position | Candidate | Evidence | Expected outcome |
| --- | --- | --- | --- |
| 10 | A>C, GT 1&#124;0 | Element 6/30 = 20% | Retained SNV, at the fraction threshold |
| 20 | A>AT, GT 0&#124;1 | HiFi 10/25 = 40% | Retained 1-bp insertion |
| 30 | A>A followed by 50 T bases, GT 1&#124;1 | ONT 30/40 = 75% | Retained SV at the 50-bp boundary |
| 40 | A>G, GT 1&#124;0 | Element 1/30 <20% | Removed |

All retained alleles meet total depth >=20 in at least one platform. Evidence is
not pooled across platforms. There are 3 retained records, with 1 SNV, 1 indel,
1 SV and 2 small-variant (SMVR) records. This fixture does not exercise multiallelic
genotype recoding; the existing core tests cover that implementation behavior.

BED coordinates are zero-based, half-open. Intersecting benchmark [0,100) with
stratum [20,80) gives Total [20,80). With GIAB-lifted [0,40), the corresponding
partitions are [20,40) and YAO-only [40,80).

The synthetic metrics fixture intentionally distinguishes QUERY.TP=7 from TRUTH.TP=8:
precision=7/(7+1)=0.875; recall=8/(8+2)=0.8; F1=56/67=0.8358208955.
The INDEL row has no truth variants and yields NA metrics, not zero.
These counts are a separate metric-extraction example, not derived from candidate.vcf.

## Outputs and verification

- `validated.vcf`: retained alleles and platform-support annotations.
- `truth.SNV.vcf`, `truth.INDEL.vcf`, `truth.SV.vcf`, `truth.SMVR.vcf`: classified records.
- `partitions/*.bed`: three interval partitions.
- `metrics.tsv`: precision, recall and F1 with separate truth/query counts.
- `summary.json`: portable results, checked against the fixed `expected/summary.json`.
- `run_report.json`: actual OS, Python version, per-step timings and pass/fail status.
- `manifest.tsv`, `stratifications.tsv`: runtime paths for the partitioning step.

Representative output files are included under `expected/`. The runner compares
all rows in the portable summary, ignoring platform-specific paths and line endings.
Any mismatch exits with a nonzero status. A successful run prints:

```text
PASS: synthetic demo matches all fixed expected results
```

## Measured installation and execution time

On the desktop described above (2026-09-25), creating a clean Python virtual
environment with `--without-pip` took 0.280 seconds; the demo took 0.642 seconds
in one measured run. The environment had no third-party packages. Installation
time covers only virtual-environment creation with Python already installed;
it excludes Python/Git installation, cloning, network transfer and Git LFS data.
This is an observed measurement, not a promise for other machines or the full workflow.
Machine-readable evidence is in `../docs/demo_test_record.json`.

## Use with your own data

The runner is deliberately a fixed verification example. To process your own inputs,
invoke the underlying tools as shown below and replace the toy paths. Obtain real
single-sample phased candidate calls and iVar evidence using the production workflows.
Do not use the synthetic metrics or evidence to assess real sequencing accuracy.

```text
python scripts/validate_benchmark_vcf.py --vcf candidates.vcf --element element.tsv --hifi hifi.tsv --ont ont.tsv --output validated.vcf
python scripts/classify_benchmark_vcf.py --vcf validated.vcf --output-prefix truth
python scripts/partition_stratifications.py --manifest strata.tsv --benchmark benchmark.bed --giab-lifted giab.bed --output-dir partitions --output-tsv partitions.tsv
python scripts/extract_happy_metrics.py --extended-csv real.extended.csv --output metrics.tsv
```

The manifest has two tab-separated columns: a stratum label and its BED path.
Create parent output directories as needed. Input headers are illustrated in `input/`;
full production input requirements and external stages are in `../workflow/README.md`.

## Additional checks

```text
python tests/test_core.py
```

On a system with Bash:

```bash
bash tests/check_shell_syntax.sh
```

Both checks passed locally alongside the demo. Automated checks exercise code
behavior; they do not independently establish the scientific validity of the truth set.
