#!/bin/bash
# =============================================================
# 05_filter_variants.sh
# Filters somatic variants using GATK FilterMutectCalls
# following GATK Best Practices.
#
# Usage: bash scripts/05_filter_variants.sh
# Output: results/vcf/somatic_filtered.vcf.gz
#         results/vcf/somatic_PASS.vcf.gz  (PASS variants only)
# =============================================================

set -euo pipefail

# ── Configuration ─────────────────────────────────────────────
GATK="gatk"
REFERENCE="data/reference/hg38.fa"
VCF_DIR="results/vcf"
RAW_VCF="$VCF_DIR/somatic_raw.vcf.gz"
FILTERED_VCF="$VCF_DIR/somatic_filtered.vcf.gz"
PASS_VCF="$VCF_DIR/somatic_PASS.vcf.gz"
# ──────────────────────────────────────────────────────────────

echo "============================================="
echo "  Variant Calling Pipeline — Step 5: Filtering"
echo "============================================="

if [ ! -f "$RAW_VCF" ]; then
    echo "ERROR: Raw VCF not found: $RAW_VCF"
    echo "Run 04_variant_calling.sh first."
    exit 1
fi

# Step 1: Learn read orientation model
echo "[1/3] Learning read orientation model..."
$GATK LearnReadOrientationModel \
    --input  "$VCF_DIR/f1r2.tar.gz" \
    --output "$VCF_DIR/read_orientation_model.tar.gz"

# Step 2: Filter variants
echo "[2/3] Running FilterMutectCalls..."
$GATK FilterMutectCalls \
    --reference                "$REFERENCE" \
    --variant                  "$RAW_VCF" \
    --ob-priors                "$VCF_DIR/read_orientation_model.tar.gz" \
    --output                   "$FILTERED_VCF"

echo "      Filtered VCF → $FILTERED_VCF"

# Step 3: Extract PASS variants only
echo "[3/3] Extracting PASS variants..."
$GATK SelectVariants \
    --variant        "$FILTERED_VCF" \
    --exclude-filtered \
    --output         "$PASS_VCF"

# Summary statistics
RAW_COUNT=$(zcat "$RAW_VCF"      | grep -v "^#" | wc -l || echo "N/A")
PASS_COUNT=$(zcat "$PASS_VCF"    | grep -v "^#" | wc -l || echo "N/A")
SNV_COUNT=$(zcat  "$PASS_VCF"    | grep -v "^#" | awk 'length($4)==1 && length($5)==1' | wc -l || echo "N/A")
INDEL_COUNT=$(zcat "$PASS_VCF"   | grep -v "^#" | awk 'length($4)!=1 || length($5)!=1' | wc -l || echo "N/A")

echo ""
echo "Filtering Summary:"
echo "  ┌──────────────────────────────────────┐"
echo "  │  Raw variants        : $RAW_COUNT"
echo "  │  PASS variants       : $PASS_COUNT"
echo "  │  SNVs                : $SNV_COUNT"
echo "  │  INDELs              : $INDEL_COUNT"
echo "  └──────────────────────────────────────┘"
echo ""
echo "PASS variants → $PASS_VCF"
echo ""
echo "Next step → python scripts/parse_vcf.py"
