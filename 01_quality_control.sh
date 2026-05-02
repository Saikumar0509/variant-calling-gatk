#!/bin/bash
# =============================================================
# 01_quality_control.sh
# FastQC quality control on raw FASTQ files
#
# Usage: bash scripts/01_quality_control.sh
# Output: results/fastqc/
# =============================================================

set -euo pipefail

# ── Configuration ─────────────────────────────────────────────
FASTQ_DIR="data/fastq"
OUTPUT_DIR="results/fastqc"
THREADS=4
# ──────────────────────────────────────────────────────────────

echo "============================================="
echo "  Variant Calling Pipeline — Step 1: FastQC"
echo "============================================="

mkdir -p "$OUTPUT_DIR"

# Check FastQC is installed
if ! command -v fastqc &> /dev/null; then
    echo "ERROR: FastQC not found. Install with: sudo apt install fastqc"
    exit 1
fi

# Check input directory exists
if [ ! -d "$FASTQ_DIR" ]; then
    echo "ERROR: FASTQ directory not found: $FASTQ_DIR"
    echo "Please place your FASTQ files in $FASTQ_DIR"
    exit 1
fi

# Count FASTQ files
N_FILES=$(ls "$FASTQ_DIR"/*.fastq.gz 2>/dev/null | wc -l)
echo "[1/2] Found $N_FILES FASTQ file(s) in $FASTQ_DIR"

if [ "$N_FILES" -eq 0 ]; then
    echo "ERROR: No .fastq.gz files found in $FASTQ_DIR"
    exit 1
fi

# Run FastQC on all FASTQ files
echo "[2/2] Running FastQC (threads=$THREADS)..."
fastqc "$FASTQ_DIR"/*.fastq.gz \
    --outdir "$OUTPUT_DIR" \
    --threads "$THREADS" \
    --quiet

echo ""
echo "FastQC complete."
echo "Results saved to: $OUTPUT_DIR"
echo ""
echo "Key things to check in the FastQC report:"
echo "  - Per base sequence quality (should be green/pass)"
echo "  - Sequence length distribution"
echo "  - Adapter content (remove if present)"
echo ""
echo "Next step → bash scripts/02_align_reads.sh"
