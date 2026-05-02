#!/bin/bash
# =============================================================
# 02_align_reads.sh
# Aligns tumour and normal FASTQ reads to reference genome
# using BWA-MEM, then converts to sorted BAM with SAMtools.
#
# Usage: bash scripts/02_align_reads.sh
# Output: data/bam/tumour_sorted.bam
#         data/bam/normal_sorted.bam
# =============================================================

set -euo pipefail

# ── Configuration ─────────────────────────────────────────────
REFERENCE="data/reference/hg38.fa"
FASTQ_DIR="data/fastq"
BAM_DIR="data/bam"
THREADS=8

# Sample names — update to match your FASTQ filenames
TUMOUR_R1="$FASTQ_DIR/tumour_R1.fastq.gz"
TUMOUR_R2="$FASTQ_DIR/tumour_R2.fastq.gz"
NORMAL_R1="$FASTQ_DIR/normal_R1.fastq.gz"
NORMAL_R2="$FASTQ_DIR/normal_R2.fastq.gz"

# Read group info (required by GATK)
TUMOUR_RG="@RG\tID:tumour\tSM:TUMOUR\tPL:ILLUMINA\tLB:lib1"
NORMAL_RG="@RG\tID:normal\tSM:NORMAL\tPL:ILLUMINA\tLB:lib1"
# ──────────────────────────────────────────────────────────────

echo "============================================="
echo "  Variant Calling Pipeline — Step 2: Alignment"
echo "============================================="

mkdir -p "$BAM_DIR"

# Check tools
for tool in bwa samtools; do
    if ! command -v $tool &> /dev/null; then
        echo "ERROR: $tool not found. Please install it first."
        exit 1
    fi
done

# Check reference genome
if [ ! -f "$REFERENCE" ]; then
    echo "ERROR: Reference genome not found: $REFERENCE"
    echo "Download hg38: https://www.ncbi.nlm.nih.gov/genome/guide/human/"
    exit 1
fi

# Index reference if not already indexed
if [ ! -f "${REFERENCE}.bwt" ]; then
    echo "[0/4] Indexing reference genome (one-time, takes ~1 hour)..."
    bwa index "$REFERENCE"
fi

# Align TUMOUR reads
echo "[1/4] Aligning tumour reads with BWA-MEM..."
bwa mem \
    -t "$THREADS" \
    -R "$TUMOUR_RG" \
    "$REFERENCE" \
    "$TUMOUR_R1" "$TUMOUR_R2" | \
samtools sort \
    -@ "$THREADS" \
    -o "$BAM_DIR/tumour_sorted.bam"

echo "      Tumour alignment complete → $BAM_DIR/tumour_sorted.bam"

# Align NORMAL reads
echo "[2/4] Aligning normal reads with BWA-MEM..."
bwa mem \
    -t "$THREADS" \
    -R "$NORMAL_RG" \
    "$REFERENCE" \
    "$NORMAL_R1" "$NORMAL_R2" | \
samtools sort \
    -@ "$THREADS" \
    -o "$BAM_DIR/normal_sorted.bam"

echo "      Normal alignment complete → $BAM_DIR/normal_sorted.bam"

# Index BAM files
echo "[3/4] Indexing BAM files..."
samtools index "$BAM_DIR/tumour_sorted.bam"
samtools index "$BAM_DIR/normal_sorted.bam"

# Alignment statistics
echo "[4/4] Alignment statistics:"
echo ""
echo "  --- TUMOUR ---"
samtools flagstat "$BAM_DIR/tumour_sorted.bam"
echo ""
echo "  --- NORMAL ---"
samtools flagstat "$BAM_DIR/normal_sorted.bam"

echo ""
echo "Alignment complete."
echo "Next step → bash scripts/03_process_bam.sh"
