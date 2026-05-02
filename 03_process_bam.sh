#!/bin/bash
# =============================================================
# 03_process_bam.sh
# BAM processing following GATK Best Practices:
#   1. Mark duplicate reads (GATK MarkDuplicates)
#   2. Base Quality Score Recalibration (BQSR)
#
# Usage: bash scripts/03_process_bam.sh
# Output: data/bam/tumour_final.bam
#         data/bam/normal_final.bam
# =============================================================

set -euo pipefail

# ── Configuration ─────────────────────────────────────────────
GATK="gatk"                              # or full path: /path/to/gatk
REFERENCE="data/reference/hg38.fa"
BAM_DIR="data/bam"
KNOWN_SITES="data/reference/dbsnp_146.hg38.vcf.gz"   # download from GATK bundle
THREADS=8
# ──────────────────────────────────────────────────────────────

echo "============================================="
echo "  Variant Calling Pipeline — Step 3: BAM Processing"
echo "============================================="

# Check GATK
if ! command -v $GATK &> /dev/null; then
    echo "ERROR: GATK not found."
    echo "Download: https://gatk.broadinstitute.org/hc/en-us/articles/360036194592"
    exit 1
fi

for SAMPLE in tumour normal; do

    INPUT_BAM="$BAM_DIR/${SAMPLE}_sorted.bam"
    DEDUP_BAM="$BAM_DIR/${SAMPLE}_dedup.bam"
    METRICS="$BAM_DIR/${SAMPLE}_dup_metrics.txt"
    RECAL_TABLE="$BAM_DIR/${SAMPLE}_recal.table"
    FINAL_BAM="$BAM_DIR/${SAMPLE}_final.bam"

    echo ""
    echo "Processing: $SAMPLE"
    echo "─────────────────────────────────────────"

    # Step 1: Mark duplicates
    echo "  [1/3] Marking duplicates..."
    $GATK MarkDuplicates \
        --INPUT  "$INPUT_BAM" \
        --OUTPUT "$DEDUP_BAM" \
        --METRICS_FILE "$METRICS" \
        --REMOVE_DUPLICATES false \
        --CREATE_INDEX true

    DUP_PCT=$(grep -A 1 "ESTIMATED_LIBRARY_SIZE" "$METRICS" | tail -1 | awk '{print $9}')
    echo "        Duplication rate: $DUP_PCT"

    # Step 2: Base Quality Score Recalibration (BQSR) — generate table
    echo "  [2/3] Running BQSR (BaseRecalibrator)..."
    $GATK BaseRecalibrator \
        --input           "$DEDUP_BAM" \
        --reference       "$REFERENCE" \
        --known-sites     "$KNOWN_SITES" \
        --output          "$RECAL_TABLE"

    # Step 3: Apply BQSR
    echo "  [3/3] Applying BQSR (ApplyBQSR)..."
    $GATK ApplyBQSR \
        --input           "$DEDUP_BAM" \
        --reference       "$REFERENCE" \
        --bqsr-recal-file "$RECAL_TABLE" \
        --output          "$FINAL_BAM"

    echo "        Final BAM → $FINAL_BAM"

done

echo ""
echo "BAM processing complete for all samples."
echo "Next step → bash scripts/04_variant_calling.sh"
