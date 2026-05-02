#!/bin/bash
# =============================================================
# 04_variant_calling.sh
# Somatic variant calling using GATK Mutect2
# Tumour vs matched normal mode (GATK Best Practices)
#
# Usage: bash scripts/04_variant_calling.sh
# Output: results/vcf/somatic_raw.vcf.gz
# =============================================================

set -euo pipefail

# ── Configuration ─────────────────────────────────────────────
GATK="gatk"
REFERENCE="data/reference/hg38.fa"
BAM_DIR="data/bam"
VCF_DIR="results/vcf"
GERMLINE_RESOURCE="data/reference/af-only-gnomad.hg38.vcf.gz"  # GATK bundle
TUMOUR_BAM="$BAM_DIR/tumour_final.bam"
NORMAL_BAM="$BAM_DIR/normal_final.bam"
TUMOUR_SAMPLE="TUMOUR"
NORMAL_SAMPLE="NORMAL"
THREADS=8
# ──────────────────────────────────────────────────────────────

echo "============================================="
echo "  Variant Calling Pipeline — Step 4: Mutect2"
echo "============================================="

mkdir -p "$VCF_DIR"

# Validate inputs
for FILE in "$TUMOUR_BAM" "$NORMAL_BAM" "$REFERENCE"; do
    if [ ! -f "$FILE" ]; then
        echo "ERROR: File not found: $FILE"
        echo "Make sure previous pipeline steps completed successfully."
        exit 1
    fi
done

# Run Mutect2 — tumour vs normal mode
echo "[1/2] Running GATK Mutect2 (tumour vs normal)..."
echo "      Tumour : $TUMOUR_BAM"
echo "      Normal : $NORMAL_BAM"
echo "      This may take several hours for WGS data..."
echo ""

$GATK Mutect2 \
    --reference               "$REFERENCE" \
    --input                   "$TUMOUR_BAM" \
    --input                   "$NORMAL_BAM" \
    --tumor-sample            "$TUMOUR_SAMPLE" \
    --normal-sample           "$NORMAL_SAMPLE" \
    --germline-resource       "$GERMLINE_RESOURCE" \
    --output                  "$VCF_DIR/somatic_raw.vcf.gz" \
    --f1r2-tar-gz             "$VCF_DIR/f1r2.tar.gz" \
    --native-pair-hmm-threads "$THREADS"

echo "[2/2] Variant calling complete."
echo ""
echo "Raw VCF output → $VCF_DIR/somatic_raw.vcf.gz"
echo ""

# Quick summary
N_VARIANTS=$(zcat "$VCF_DIR/somatic_raw.vcf.gz" 2>/dev/null | \
             grep -v "^#" | wc -l || echo "N/A")
echo "Raw variants called: $N_VARIANTS"
echo ""
echo "Next step → bash scripts/05_filter_variants.sh"
