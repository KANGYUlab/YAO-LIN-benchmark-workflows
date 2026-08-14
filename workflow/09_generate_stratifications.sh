#!/usr/bin/env bash
# Generate T2T-YAO genomic stratifications described in the Supplementary Methods.
#
# Fully automated here:
#   - GC strata
#   - exact homopolymers / mono-di-tri-tetra tandem repeats
#   - SegDups finalization from haplotype-specific SD member BEDs
#   - PAR / non-PAR from X–Y asm5 PAF
#   - alldifficultregions union + complements
#   - gene-family connected components (from prefiltered homology edges)
#
# External tool stages (commands recorded; run when tools are available):
#   - BISER/SEDEF SD discovery (sedef.smk)
#   - GEM mappability
#   - RepeatMasker / TRF satellite annotations
#   - minimap2 gene/exon family alignments before build_gene_family_components.py
set -euo pipefail

CONFIG=${1:?Usage: $0 config/config.env}
source "$CONFIG"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PYTHON=${PYTHON:-python3}

: "${YAO_REF:?}" "${YAO_REF_FAI:?}" "${STRAT_OUT_DIR:?}"
mkdir -p "$STRAT_OUT_DIR"/{gc,lowcomplexity,segdups,par,mappability,genefamilies,difficult}

echo "[1/7] GC-content strata"
"$PYTHON" "$ROOT/scripts/build_gc_strata.py" \
  --fasta "$YAO_REF" \
  --extend 50 \
  --output-dir "$STRAT_OUT_DIR/gc"

echo "[2/7] Exact homopolymers and tandem repeats"
"$PYTHON" "$ROOT/scripts/find_homopolymers_and_trs.py" \
  --fasta "$YAO_REF" \
  --extend 5 \
  --output-dir "$STRAT_OUT_DIR/lowcomplexity"

echo "[3/7] Segmental duplications (finalize hap-specific SD member BEDs)"
# Upstream SD discovery (Methods):
#   - mask common repeats with RepeatMasker + TRF
#   - run BISER v1.4 / assembly_workflows sedef.smk on maternal and paternal haplotypes
#   - write sd90_hap1.bed and sd90_hap2.bed
if [[ -n "${SD90_HAP1_BED:-}" && -n "${SD90_HAP2_BED:-}" ]]; then
  "$PYTHON" "$ROOT/scripts/finalize_segdups.py" \
    --hap-beds "$SD90_HAP1_BED" "$SD90_HAP2_BED" \
    --fai "$YAO_REF_FAI" \
    --output-dir "$STRAT_OUT_DIR/segdups"
  for bed in "$STRAT_OUT_DIR"/segdups/*.bed; do
    bgzip -f -c "$bed" > "${bed}.gz"
  done
else
  cat > "$STRAT_OUT_DIR/segdups/README.txt" <<'EOF'
Provide SD90_HAP1_BED and SD90_HAP2_BED in config.env.
Example upstream commands (per haplotype FASTA):
  RepeatMasker -pa $THREADS haplotype.fa
  trf haplotype.fa 2 7 7 80 10 50 500 -f -d -m
  biser -o sd90.bed haplotype.fa   # or sedef.smk from assembly_workflows
EOF
  echo "WARNING: SD haplotype BEDs not set; wrote $STRAT_OUT_DIR/segdups/README.txt" >&2
fi

echo "[4/7] PAR / non-PAR from X–Y PAF"
if [[ -n "${XY_PAF:-}" ]]; then
  "$PYTHON" "$ROOT/scripts/define_par_from_paf.py" \
    --paf "$XY_PAF" \
    --output-dir "$STRAT_OUT_DIR/par"
else
  cat > "$STRAT_OUT_DIR/par/README.txt" <<'EOF'
Generate an asm5 PAF then set XY_PAF:
  samtools faidx YAO-v2.matXY.fasta chrX_hap1 > chrX_hap1.fa
  samtools faidx YAO-v2.matXY.fasta chrY_hap2 > chrY_hap2.fa
  minimap2 -cx asm5 chrX_hap1.fa chrY_hap2.fa > chrX_chrY.asm5.paf
EOF
  echo "WARNING: XY_PAF not set; wrote $STRAT_OUT_DIR/par/README.txt" >&2
fi

echo "[5/7] Mappability (external GEM commands recorded)"
cat > "$STRAT_OUT_DIR/mappability/README.txt" <<'EOF'
Methods mappability models (GIAB v3.1 logic on T2T-YAO):
  gem-mappability -I YAO.gem -l 100 -m 2 -e 1 -o l100_m2_e1
  gem-mappability -I YAO.gem -l 250 -m 0 -e 0 -o l250_m0_e0
Convert low-mappability intervals to BED, then:
  cat l100.bed l250.bed | bedtools sort -i - | bedtools merge -i - > lowmappabilityall.bed
  bedtools complement -i lowmappabilityall.bed -g YAO.genome > notinlowmappabilityall.bed
EOF

echo "[6/7] Gene-family components (optional prefiltered edges)"
if [[ -n "${GENE_FAMILY_EDGES:-}" && -n "${GENE_BED:-}" ]]; then
  "$PYTHON" "$ROOT/scripts/build_gene_family_components.py" \
    --edges "$GENE_FAMILY_EDGES" \
    --gene-bed "$GENE_BED" \
    --output-prefix "$STRAT_OUT_DIR/genefamilies/proFam"
else
  cat > "$STRAT_OUT_DIR/genefamilies/README.txt" <<'EOF'
Methods gene-family construction:
  1. extract protein-coding gene (or exon / lncRNA) sequences from GFF
  2. minimap2 -c --end-bonus 5 --eqx -N 50 -p 0.5 genome query.fa
  3. keep alignments with identity >= 95% and 99% reciprocal coverage vs annotation
  4. remove self-locus hits; write query_gene\ttarget_gene edges
  5. run scripts/build_gene_family_components.py
Repeat for proFam, sproFam, linFam and slinFam.
CMRG/HLA/KIR/V(D)J intervals come from KANGYUlab/T2T-YAO-resources annotations.
EOF
fi

echo "[7/7] Combined difficult regions"
DIFF_OUT="$STRAT_OUT_DIR/difficult"
: > "$DIFF_OUT/union.inputs.bed"
missing_difficult_inputs=()
for bed in \
  "$STRAT_OUT_DIR/lowcomplexity/AllTandemRepeats.bed" \
  "$STRAT_OUT_DIR/lowcomplexity/AllHomopolymers_gt6orImperfect_gt10.bed" \
  "${RDNA_YAO_BED:-}" \
  "$STRAT_OUT_DIR/segdups/SegDups.bed" \
  "${SATELLITE_BED:-}"
do
  if [[ -n "$bed" && -s "$bed" ]]; then
    cat "$bed" >> "$DIFF_OUT/union.inputs.bed"
  else
    missing_difficult_inputs+=("${bed:-<unset>}")
  fi
done
if [[ -s "$DIFF_OUT/union.inputs.bed" ]]; then
  bedtools sort -i "$DIFF_OUT/union.inputs.bed" | bedtools merge -i - \
    > "$DIFF_OUT/alldifficultregions.bed"
  bedtools complement -i "$DIFF_OUT/alldifficultregions.bed" -g <(awk '{print $1"\t"$2}' "$YAO_REF_FAI") \
    > "$DIFF_OUT/notinalldifficultregions.bed"
  bgzip -f -c "$DIFF_OUT/alldifficultregions.bed" > "$DIFF_OUT/alldifficultregions.bed.gz"
  bgzip -f -c "$DIFF_OUT/notinalldifficultregions.bed" > "$DIFF_OUT/notinalldifficultregions.bed.gz"
  if (( ${#missing_difficult_inputs[@]} > 0 )); then
    printf 'WARNING: alldifficultregions is partial; missing input: %s\n' \
      "${missing_difficult_inputs[@]}" >&2
    cat > "$DIFF_OUT/PARTIAL_OUTPUT_WARNING.txt" <<EOF
This exploratory alldifficultregions output was generated without every input
required for the final manuscript resource. Missing inputs:
$(printf '%s\n' "${missing_difficult_inputs[@]}")
Do not use this output as the final Table S5 difficult-region stratification.
EOF
  else
    rm -f "$DIFF_OUT/PARTIAL_OUTPUT_WARNING.txt"
  fi
else
  echo "WARNING: insufficient inputs to build alldifficultregions" >&2
fi

echo "Stratification outputs under $STRAT_OUT_DIR"
echo "Next: build a stratum manifest and run workflow/08_partition_stratifications.sh"
