#!/usr/bin/env python3
"""Run repository utilities on synthetic fixtures and compare with fixed expectations."""
import argparse
import csv
import json
import os
import platform
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "demo"

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New output directory; existing paths are refused")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    inputs = DEMO / "input"
    steps = []
    def run(script, *arguments):
        command = [sys.executable, str(ROOT / "scripts" / script), *map(str, arguments)]
        before = time.perf_counter()
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        steps.append({"script": script, "seconds": time.perf_counter()-before,
                      "stdout": result.stdout, "stderr": result.stderr})
    run("validate_benchmark_vcf.py", "--vcf", inputs / "candidate.vcf",
        "--element", inputs / "element.tsv", "--hifi", inputs / "hifi.tsv",
        "--ont", inputs / "ont.tsv", "--output", output / "validated.vcf")
    run("classify_benchmark_vcf.py", "--vcf", output / "validated.vcf", "--output-prefix", output / "truth")
    manifest = output / "manifest.tsv"
    manifest.write_text("toy_stratum\t" + str(inputs / "stratum.bed") + "\n", encoding="utf-8")
    run("partition_stratifications.py", "--manifest", manifest, "--benchmark", inputs / "benchmark.bed",
        "--giab-lifted", inputs / "giab-lifted.bed", "--output-dir", output / "partitions",
        "--output-tsv", output / "stratifications.tsv")
    run("extract_happy_metrics.py", "--extended-csv", inputs / "happy.extended.csv", "--output", output / "metrics.tsv")
    def records(path):
        return [line.split("\t") for line in path.read_text().splitlines() if line and not line.startswith("#")]
    summary = {
        "validated": [[int(r[1]), r[4], r[9]] for r in records(output / "validated.vcf")],
        "class_positions": {k: [int(r[1]) for r in records(output / ("truth."+k+".vcf"))]
                            for k in ["SNV", "INDEL", "SV", "SMVR"]},
        "partitions": {k: [[r[0], int(r[1]), int(r[2])] for r in records(output / "partitions" / ("toy_stratum__"+k+".bed"))]
                       for k in ["Total", "GIAB-lifted", "YAO-only"]},
        "metrics": list(csv.reader((output / "metrics.tsv").read_text().splitlines(), delimiter="\t"))[1:]
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    expected = json.loads((DEMO / "expected" / "summary.json").read_text())
    matched = summary == expected
    report = {"passed": matched, "python": platform.python_version(), "os": platform.platform(),
              "machine": platform.machine(), "processor": platform.processor(), "logical_cpus": os.cpu_count(),
              "elapsed_seconds": time.perf_counter()-start, "steps": steps}
    (output / "run_report.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    if not matched:
        raise SystemExit("FAIL: summary differs from demo/expected/summary.json; inspect output/summary.json")
    print("PASS: synthetic demo matches all fixed expected results")
    print("Elapsed: {:.3f} seconds".format(report["elapsed_seconds"]))
    print("Outputs: " + str(output))

if __name__ == "__main__":
    main()
