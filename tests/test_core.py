#!/usr/bin/env python3
"""Dependency-free regression tests for the public YAO-LIN utilities."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

from yao_lin_common import allele_change, intersect_intervals, subtract_intervals


def run(script: str, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)], check=True, text=True, capture_output=True)


def write_ivar(path: Path, rows: list[tuple[str, int, str, str, int, int]]) -> None:
    with open(path, "w") as output:
        output.write("REGION\tPOS\tREF\tALT\tALT_DP\tTOTAL_DP\n")
        for row in rows: output.write("\t".join(map(str, row)) + "\n")


def records(path: Path) -> list[list[str]]:
    return [line.rstrip().split("\t") for line in open(path) if not line.startswith("#")]


def test_common() -> None:
    assert allele_change("chr1", 10, "CAA", "C") == ("chr1", 11, "AA", "")
    assert allele_change("chr1", 10, "C", "CAA") == ("chr1", 11, "", "AA")
    assert intersect_intervals([(0, 10)], [(5, 12)]) == [(5, 10)]
    assert subtract_intervals([(0, 10)], [(3, 5), (7, 12)]) == [(0, 3), (5, 7)]


def test_validation_and_classification(tmp: Path) -> None:
    vcf = tmp / "candidate.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=Allele count>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLIN\n"
        "chr1_hap1\t10\t.\tA\tC,G\t.\tPASS\tAC=1,1\tGT\t1|2\n"
        "chr1_hap1\t20\t.\tA\tT\t.\tPASS\tAC=1\tGT\t1|0\n"
        "chr1_hap1\t30\t.\tA\tC\t.\tPASS\tAC=1\tGT\t.|1\n"
        "chr1_hap1\t40\t.\tA\tC,G\t.\tPASS\tAC=1,1\tGT\t1|2\n"
    )
    element, hifi, ont = tmp / "e.tsv", tmp / "h.tsv", tmp / "o.tsv"
    write_ivar(element, [("chr1_hap1", 10, "A", "C", 6, 30), ("chr1_hap1", 10, "A", "G", 2, 30), ("chr1_hap1", 40, "A", "C", 6, 30), ("chr1_hap1", 40, "A", "G", 2, 30)])
    write_ivar(hifi, [("chr1_hap1", 10, "A", "C", 1, 25), ("chr1_hap1", 10, "A", "G", 10, 25), ("chr1_hap1", 40, "A", "C", 1, 25), ("chr1_hap1", 40, "A", "G", 2, 25)])
    write_ivar(ont, [("chr1_hap1", 20, "A", "T", 1, 40)])
    validated = tmp / "validated.vcf"
    run("validate_benchmark_vcf.py", "--vcf", vcf, "--element", element, "--hifi", hifi, "--ont", ont, "--output", validated)
    kept = records(validated)
    assert len(kept) == 2 and kept[0][4] == "C,G" and kept[0][9] == "1|2"
    assert kept[1][4] == "C" and kept[1][7].startswith("AC=1;") and kept[1][9] == "1|0"

    prefix = tmp / "truth"
    run("classify_benchmark_vcf.py", "--vcf", validated, "--output-prefix", prefix)
    assert len(records(tmp / "truth.SNV.vcf")) == 2
    assert len(records(tmp / "truth.SMVR.vcf")) == 2
    assert len(records(tmp / "truth.SV.vcf")) == 0

    symbolic = tmp / "symbolic.vcf"
    symbolic.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLIN\n"
        "chr1_hap1\t50\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL\tGT\t1|1\n"
        "chr1_hap1\t60\t.\tA\tATTTTTTTTTTATTTTTTTTTTATTTTTTTTTTATTTTTTTTTTATTTTTTTTTT\t.\tPASS\t.\tGT\t1|1\n"
    )
    run("classify_benchmark_vcf.py", "--vcf", symbolic, "--output-prefix", tmp / "sym")
    assert len(records(tmp / "sym.SV.vcf")) == 1
    assert records(tmp / "sym.SV.vcf")[0][4].startswith("ATTT")
    assert len(records(tmp / "sym.SNV.vcf")) == 0


def test_sex_gt_and_sv(tmp: Path) -> None:
    vcf = tmp / "sex.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLIN\nchrX_hap1\t5\t.\tA\tC,G\t.\tPASS\t.\tGT\t1/2\nchrX_hap1\t15\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")
    xbed, ybed, out = tmp / "x.bed", tmp / "y.bed", tmp / "sex.out.vcf"
    xbed.write_text("chrX_hap1\t0\t10\n"); ybed.write_text("")
    run("convert_sex_gt_haploid.py", "--vcf", vcf, "--x-nonpar", xbed, "--y-nonpar", ybed, "--output", out)
    kept = records(out)
    assert kept[0][9] == "1" and kept[1][9] == "0/1"

    sv = tmp / "sv.vcf"
    sv.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1_hap1\t1\t.\tA\t<DUP:TANDEM>\t.\tPASS\tSVTYPE=DUP:TANDEM;SVLEN=100\tGT\t0/1\nchr1_hap1\t2\t.\tA\t<INV>\t.\tPASS\tSVTYPE=INV;SVLEN=100\tGT\t0/1\n")
    svout = tmp / "sv.out.vcf"
    run("prepare_sv_query.py", "--vcf", sv, "--output", svout, "--contigs", "chr1_hap1")
    kept = records(svout)
    assert len(kept) == 1 and kept[0][4] == "<DUP>" and "SVTYPE=DUP" in kept[0][7]


def test_projection_and_partitions(tmp: Path) -> None:
    bed, paf, out = tmp / "mask.bed", tmp / "map.paf", tmp / "projected.bed"
    bed.write_text("q\t12\t15\n")
    paf.write_text("q\t100\t10\t30\t+\tt\t100\t40\t60\t20\t20\t60\tcg:Z:20M\n")
    run("project_bed_via_paf.py", "--paf", paf, "--bed", bed, "--output", out)
    assert out.read_text().strip() == "t\t42\t45"

    reverse_bed, reverse_paf, reverse_out = tmp / "reverse.bed", tmp / "reverse.paf", tmp / "reverse.out.bed"
    reverse_bed.write_text("q\t85\t88\n")
    reverse_paf.write_text("q\t100\t70\t90\t-\tt\t100\t40\t60\t20\t20\t60\tcg:Z:20M\n")
    run("project_bed_via_paf.py", "--paf", reverse_paf, "--bed", reverse_bed, "--output", reverse_out)
    assert reverse_out.read_text().strip() == "t\t42\t45"

    benchmark, giab, stratum = tmp / "bench.bed", tmp / "giab.bed", tmp / "stratum.bed"
    benchmark.write_text("chr1\t0\t100\n"); giab.write_text("chr1\t0\t40\n"); stratum.write_text("chr1\t20\t80\n")
    manifest = tmp / "manifest.tsv"; manifest.write_text(f"test\t{stratum}\n")
    parts, table = tmp / "parts", tmp / "strat.tsv"
    run("partition_stratifications.py", "--manifest", manifest, "--benchmark", benchmark, "--giab-lifted", giab, "--output-dir", parts, "--output-tsv", table)
    assert (parts / "test__Total.bed").read_text().strip() == "chr1\t20\t80"
    assert (parts / "test__GIAB-lifted.bed").read_text().strip() == "chr1\t20\t40"
    assert (parts / "test__YAO-only.bed").read_text().strip() == "chr1\t40\t80"


def test_stratification_helpers(tmp: Path) -> None:
    fasta = tmp / "toy.fa"
    fasta.write_text(">chr1\n" + "A" * 20 + "GCGCGCGCGC" + "T" * 20 + "\n")
    gc_dir = tmp / "gc"
    run("build_gc_strata.py", "--fasta", fasta, "--window", "10", "--step", "10", "--extend", "0", "--output-dir", gc_dir)
    assert (gc_dir / "gc_lt30.bed").exists()

    lc_dir = tmp / "lc"
    run("find_homopolymers_and_trs.py", "--fasta", fasta, "--extend", "0", "--output-dir", lc_dir)
    assert (lc_dir / "homopolymer_gt11.bed").exists()
    assert (lc_dir / "dinucleotide_tr.bed").exists()

    hap1, hap2 = tmp / "sd1.bed", tmp / "sd2.bed"
    # Adjacent SD members are merged before the >10-kb length filter.
    hap1.write_text("chr1\t0\t6000\nchr1\t100\t200\n")
    hap2.write_text("chr1\t150\t250\nchr1\t6000\t12001\n")
    fai = tmp / "toy.fa.fai"
    fai.write_text("chr1\t50\t6\t50\t51\n")
    # Use a longer fai span for complement tests
    fai.write_text("chr1\t20000\t6\t50\t51\n")
    sd_dir = tmp / "sd"
    run("finalize_segdups.py", "--hap-beds", hap1, hap2, "--fai", fai, "--output-dir", sd_dir)
    seg = (sd_dir / "SegDups.bed").read_text().strip().splitlines()
    assert "chr1\t0\t12001" in seg
    gt = (sd_dir / "segdups_gt10kb.bed").read_text().strip()
    assert gt == "chr1\t0\t12001"
    assert (sd_dir / "notinSegDups.bed").exists()

    paf = tmp / "xy.paf"
    # q=chrX_hap1 (len 5e6), t=chrY_hap2 (len 5e6), 60kb block near p-arm
    paf.write_text("chrX_hap1\t5000000\t0\t60000\t+\tchrY_hap2\t5000000\t0\t60000\t60000\t60000\t60\n")
    par_dir = tmp / "par"
    run("define_par_from_paf.py", "--paf", paf, "--output-dir", par_dir)
    assert (par_dir / "chrX_PAR1.bed").read_text().startswith("chrX_hap1\t0\t60000")
    assert (par_dir / "chrX_nonPAR.bed").exists()


def test_heterogeneity_helpers(tmp: Path) -> None:
    vcf = tmp / "het.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLIN\n"
        "chr1\t5\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n"
        "chr1\t15\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
        "chr1\t25\t.\tA\tT\t.\tq10\t.\tGT\t0/1\n"
        "chr1\t100\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=150;SVLEN=-50\tGT\t0/1\n"
    )
    fai = tmp / "ref.fai"
    fai.write_text("chr1\t40\t0\t40\t41\n")
    all_windows, cand = tmp / "windows.tsv", tmp / "cand.bed"
    run(
        "scan_heterogeneity_windows.py",
        "--vcf", vcf,
        "--fai", fai,
        "--window", "10",
        "--sd-multiplier", "0",
        "--all-windows", all_windows,
        "--output-bed", cand,
    )
    # With sd_multiplier=0, any window above the mean is retained.
    assert cand.read_text().count("\n") >= 1
    bed = tmp / "sites.bed"
    run("vcf_sites_to_bed.py", "--vcf", vcf, "--output", bed, "--pass-only")
    rows = [line.split("\t") for line in bed.read_text().splitlines()]
    assert rows[0][:3] == ["chr1", "4", "5"]
    assert rows[-1][:3] == ["chr1", "99", "150"]


def test_prepare_consensus(tmp: Path) -> None:
    vcf = tmp / "calls.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLIN\n"
        "chr1\t10\t.\tA\tC,G\t.\tPASS\t.\tGT\t0/1\n"
        "chr1\t20\t.\tA\tT\t.\tPASS\t.\tGT\t1/1\n"
        "chr1\t30\t.\tA\tC\t.\tPASS\t.\tGT\t1/2\n"
        "chr1\t40\t.\tA\tC\t.\tq10\t.\tGT\t0/1\n"
    )
    hap1, hap2 = tmp / "hap1.vcf", tmp / "hap2.vcf"
    run("prepare_consensus_vcfs.py", "--vcf", vcf, "--hap1", hap1, "--hap2", hap2, "--mode", "small", "--contigs", "chr1")
    h1 = records(hap1)
    h2 = records(hap2)
    assert [row[1] for row in h1] == ["10", "20"]
    assert h1[0][4] == "C"
    assert [row[1] for row in h2] == ["20"]


def test_query_and_biallelic(tmp: Path) -> None:
    vcf = tmp / "query.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=AD>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLIN\n"
        "chrX_hap1\t5\t.\tA\tC,G\t.\tPASS\t.\tGT:AD\t1/2:1,2,3\n"
        "chrX_hap1\t15\t.\tA\tC\t.\tq10\t.\tGT:AD\t0/1:1,2\n"
    )
    xbed, ybed = tmp / "x.bed", tmp / "y.bed"
    xbed.write_text("chrX_hap1\t0\t10\n"); ybed.write_text("")
    query_out = tmp / "query.out.vcf"
    run("prepare_small_variant_query.py", "--vcf", vcf, "--x-nonpar", xbed, "--y-nonpar", ybed, "--contigs", "chrX_hap1", "--output", query_out)
    kept = records(query_out)
    assert len(kept) == 1 and kept[0][8] == "GT" and kept[0][9] == "1"
    assert "##FORMAT=<ID=AD" not in query_out.read_text()

    biallelic = tmp / "biallelic.vcf"
    run("decompose_vcf_biallelic.py", "--vcf", vcf, "--output", biallelic)
    split = records(biallelic)
    assert len(split) == 3
    assert split[0][4] == "C" and split[0][8] == "GT" and split[0][9] == "1/0"
    assert split[1][4] == "G" and split[1][9] == "0/1"


def test_masks_metrics_and_partitions(tmp: Path) -> None:
    a, b, out = tmp / "a.bed", tmp / "b.bed", tmp / "mask.bed"
    a.write_text("chr1_hap1\t0\t10\nchrUn\t0\t5\n")
    b.write_text("chr1_hap1\t8\t20\n")
    run("combine_beds.py", "--bed", a, "--bed", b, "--contigs", "chr1_hap1", "--output", out)
    assert out.read_text().strip() == "chr1_hap1\t0\t20"

    filtered = tmp / "filtered.bed"
    run("filter_bed_by_contigs.py", "--bed", a, "--contigs", "chr1_hap1", "--output", filtered)
    assert filtered.read_text().strip() == "chr1_hap1\t0\t10"

    lifted, bench = tmp / "lifted.bed", tmp / "bench.bed"
    lifted.write_text("chr1_hap1\t0\t40\nchr1_hap1\t80\t120\n")
    bench.write_text("chr1_hap1\t10\t100\n")
    giab_dir = tmp / "giab"
    run("finalize_giab_partitions.py", "--lifted", lifted, "--benchmark", bench, "--output-dir", giab_dir)
    assert (giab_dir / "GIAB_v4.2.1_lifted_to_YAO.intersect_benchmark.bed").read_text().strip() == "chr1_hap1\t10\t40\nchr1_hap1\t80\t100"
    assert (giab_dir / "YAO_only.benchmark.bed").read_text().strip() == "chr1_hap1\t40\t80"

    happy = tmp / "happy.extended.csv"
    happy.write_text(
        "Type,Subtype,Subset,Filter,Genotype,TRUTH.TP,TRUTH.FN,QUERY.TP,QUERY.FP\n"
        "SNP,*,*,PASS,*,8,2,7,1\n"
        "INDEL,*,*,PASS,*,0,0,0,0\n"
        "SNP,I16_PLUS,*,PASS,*,1,0,1,0\n"
    )
    happy_out = tmp / "happy.metrics.tsv"
    run("extract_happy_metrics.py", "--extended-csv", happy, "--output", happy_out)
    lines = happy_out.read_text().splitlines()
    assert lines[1].startswith("SNP") and lines[1].endswith("0.8") or "0.8" in lines[1]
    indel = [line for line in lines if line.startswith("INDEL")][0]
    assert "NA" in indel

    summary = tmp / "truvari" / "summary.json"
    summary.parent.mkdir()
    summary.write_text('{"TP-base": 10, "TP-comp": 9, "FP": 1, "FN": 2}')
    tru_out = tmp / "truvari.metrics.tsv"
    run("extract_truvari_metrics.py", "--summary", summary, "--output", tru_out)
    assert "0.9" in tru_out.read_text()

    truth = tmp / "cn.truth.tsv"
    truth.write_text("gene_id\tdirection\nGENEA\tgain\nGENEB\tloss\nGENEC\tgain\n")
    gene_bed = tmp / "genes.bed"
    gene_bed.write_text("chr1_hap1\t0\t20\tGENEA\nchr1_hap1\t50\t60\tGENEB\nchr2_hap1\t0\t10\tGENEC\n")
    giab_bed = tmp / "giab.bed"
    yao_bed = tmp / "yao.bed"
    giab_bed.write_text("chr1_hap1\t0\t30\n")
    yao_bed.write_text("chr1_hap1\t40\t80\n")
    assigned = tmp / "cn.assigned.tsv"
    run(
        "assign_gene_partitions.py",
        "--truth", truth,
        "--gene-bed", gene_bed,
        "--giab-lifted", giab_bed,
        "--yao-only", yao_bed,
        "--output", assigned,
    )
    text = assigned.read_text()
    assert "GENEA\tgain\tGIAB-covered" in text
    assert "GENEB\tloss\tYAO-LIN-only" in text
    assert "GENEC\tgain\tunassigned" in text

    merged = tmp / "merged.vcf"
    merged.write_text(
        "##fileformat=VCFv4.2\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHiFi\tONT\tElement\n"
        "chr1\t10\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\t./.\t1/1\n"
        "chr1\t20\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t0/1\n"
        "chr1\t30\t.\tA\tT\t.\tPASS\t.\tGT\t./.\t./.\t0/0\n"
    )
    collapsed = tmp / "all3.vcf"
    run("merge_all3_priority.py", "--vcf", merged, "--output", collapsed)
    kept = records(collapsed)
    assert len(kept) == 2
    assert kept[0][9] == "0/1" and kept[1][9] == "0/1"


def test_reference_distance(tmp: Path) -> None:
    dipcall = tmp / "dipcall.vcf"
    dipcall.write_text(
        "##fileformat=VCFv4.2\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLIN\n"
        "chr1_hap1\t10\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\n"
        "chr1_hap1\t20\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\n"
        "chr1_hap1\t30\t.\tA\tC\t.\tPASS\t.\tGT\t1|1\n"
        "chr1_hap1\t40\t.\tA\tC,G\t.\tPASS\t.\tGT\t1|2\n"
        "chr1_hap1\t50\t.\tA\tC\t.\tPASS\t.\tGT\t.|.\n"
        "chr1_hap1\t60\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\n"
        "chr1_hap1\t70\t.\tA\tC\t.\tPASS\t.\tGT\t1/1\n"
    )
    hethom = tmp / "dipcall.hethom.tsv"
    run("het_hom_ratio.py", "--vcf", dipcall, "--output", hethom)
    cells = hethom.read_text().splitlines()[1].split("\t")
    assert cells[0] == "2" and cells[1] == "2"
    assert abs(float(cells[2]) - 1.0) < 1e-9

    kmers = tmp / "kmers.tsv"
    kmers.write_text(
        "A\tK1\nA\tK2\nA\tK3\n"
        "B\tK2\nB\tK3\nB\tK4\nB\tK5\n"
        "C\tK6\n"
    )
    matrix_out = tmp / "jaccard.tsv"
    run("jaccard_mash_distance.py", "--input", kmers, "--output", matrix_out)
    lines = matrix_out.read_text().splitlines()
    header = lines[0].split("\t")
    matrix = {
        cells[0]: {header[i]: float(cells[i]) for i in range(1, len(cells))}
        for cells in (line.split("\t") for line in lines[1:])
    }
    assert matrix["A"]["A"] == 0.0
    assert matrix["C"]["C"] == 0.0
    assert abs(matrix["A"]["B"] - 0.01805212219146525) < 1e-4
    assert matrix["A"]["C"] == 1.0
    assert matrix["B"]["A"] == matrix["A"]["B"]


def test_public_release_helpers(tmp: Path) -> None:
    config = tmp / "config.env"
    config.write_text(
        "YAO_REF=/data/YAO.fa\n"
        "LIN_MAT=/data/LIN.mat.fa\n"
        "LIN_PAT=/data/LIN.pat.fa\n"
        "RESULTS=/data/results\n"
    )
    result = run("check_config.py", "--config", config)
    assert "configuration OK" in result.stdout

    placeholder = tmp / "placeholder.env"
    placeholder.write_text(
        "YAO_REF=/path/to/YAO.fa\n"
        "LIN_MAT=/data/LIN.mat.fa\n"
        "LIN_PAT=/data/LIN.pat.fa\n"
        "RESULTS=/data/results\n"
    )
    failed = subprocess.run(
        [sys.executable, str(SCRIPTS / "check_config.py"), "--config", str(placeholder)],
        text=True,
        capture_output=True,
    )
    assert failed.returncode != 0 and "placeholder remains" in failed.stderr

    strata = tmp / "strata"
    (strata / "gc").mkdir(parents=True)
    (strata / "gc" / "gc_lt30.bed").write_text("chr1\t0\t10\n")
    (strata / "gc" / "gc_lt30.bed.gz").write_bytes(b"compressed-copy-placeholder")
    (strata / "SegDups.bed.gz").write_bytes(b"not-read-by-builder")
    (strata / "union.inputs.bed").write_text("chr1\t0\t10\n")
    benchmark = tmp / "benchmark.bed"
    benchmark.write_text("chr1\t0\t100\n")
    manifest = tmp / "manifest.tsv"
    run(
        "build_strata_manifest.py",
        "--root",
        strata,
        "--benchmark",
        benchmark,
        "--output",
        manifest,
    )
    rows = [line for line in manifest.read_text().splitlines() if not line.startswith("#")]
    assert rows[0].startswith("Genome-wide\t")
    assert any(line.startswith("gc__gc_lt30\t") for line in rows)
    assert any(line.startswith("SegDups\t") for line in rows)
    assert not any(line.startswith("union.inputs\t") for line in rows)
    assert sum(line.startswith("gc__gc_lt30\t") for line in rows) == 1


def main() -> None:
    test_common()
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        test_validation_and_classification(tmp)
        test_sex_gt_and_sv(tmp)
        test_projection_and_partitions(tmp)
        test_stratification_helpers(tmp)
        test_heterogeneity_helpers(tmp)
        test_prepare_consensus(tmp)
        test_query_and_biallelic(tmp)
        test_masks_metrics_and_partitions(tmp)
        test_reference_distance(tmp)
        test_public_release_helpers(tmp)
    print("all core regression tests passed")


if __name__ == "__main__": main()
