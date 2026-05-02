# 🔬 Somatic Variant Calling Pipeline (GATK)
> MSc Genomics Data Science — University of Galway (2025–2026)

## Overview

This project implements a **production-grade somatic variant calling pipeline** using GATK4, identifying cancer-specific mutations by comparing tumour and normal tissue samples from public WGS data.

The pipeline follows **GATK Best Practices** — the gold standard workflow used in clinical genomics, pharma R&D, and cancer research worldwide.

---

## Biological Question

> *Which somatic mutations are present in tumour tissue but absent in matched normal tissue, and what is their functional impact?*

Identifying somatic variants is critical for:
- Discovering cancer driver mutations
- Personalised medicine and targeted therapy selection
- Understanding tumour evolution and heterogeneity
- Clinical biomarker development

---

## Dataset

| Field | Details |
|-------|---------|
| Source | NCBI SRA / 1000 Genomes Project |
| Sample type | Tumour + matched normal WGS |
| Reference genome | GRCh38 (hg38) |
| Data format | FASTQ → BAM → VCF |

---

## Pipeline Overview

```
FASTQ (Tumour + Normal)
        │
        ▼
  Quality Control (FastQC)
        │
        ▼
  Read Alignment (BWA-MEM → SAMtools)
        │
        ▼
  BAM Processing
  ├── Sort & Index (SAMtools)
  ├── Mark Duplicates (GATK MarkDuplicates)
  └── Base Quality Score Recalibration (GATK BQSR)
        │
        ▼
  Variant Calling (GATK Mutect2)
  ├── Tumour vs Normal mode
  └── Panel of Normals (PoN)
        │
        ▼
  Variant Filtering (GATK FilterMutectCalls)
        │
        ▼
  Variant Annotation (ANNOVAR / SnpEff)
        │
        ▼
  Results & Visualisation
  ├── Variant summary statistics
  ├── Transition / Transversion ratio
  ├── Variant type distribution
  └── Mutational signature plot
```

---

## Tools & Technologies

| Tool | Purpose |
|------|---------|
| GATK4 | Variant calling (Mutect2), duplicate marking, BQSR |
| BWA-MEM | Read alignment to reference genome |
| SAMtools | BAM sorting, indexing, flagstat QC |
| Python 3 | Pipeline automation, results parsing, visualisation |
| Pandas / NumPy | Variant table processing |
| Matplotlib / Seaborn | Visualisation |
| Bash / Linux | Pipeline scripting |
| Jupyter Notebook | Interactive analysis walkthrough |

---

## Key Results

- Identified somatic SNVs and INDELs from tumour vs matched normal comparison
- Variants filtered and annotated for functional impact
- Transition/Transversion (Ti/Tv) ratio calculated as quality metric
- Mutational signatures analysed against COSMIC database patterns

---

## Repository Structure

```
variant-calling-gatk/
│
├── data/
│   └── sample_info.csv          # Sample metadata
│
├── scripts/
│   ├── 01_quality_control.sh    # FastQC on raw reads
│   ├── 02_align_reads.sh        # BWA-MEM alignment
│   ├── 03_process_bam.sh        # SAMtools + GATK BAM processing
│   ├── 04_variant_calling.sh    # GATK Mutect2 somatic calling
│   ├── 05_filter_variants.sh    # GATK FilterMutectCalls
│   └── parse_vcf.py             # Python VCF parser + visualisation
│
├── notebooks/
│   └── 01_variant_analysis.ipynb
│
├── results/
│   ├── figures/
│   │   ├── variant_summary.png
│   │   ├── titv_ratio.png
│   │   └── mutational_signatures.png
│   └── variants_annotated.csv
│
├── requirements.txt
└── README.md
```

---

## How to Run

### 1. Clone the repository
```bash
git clone https://github.com/Saikumar0509/variant-calling-gatk.git
cd variant-calling-gatk
```

### 2. Install dependencies
```bash
pip install -r requirements.txt
```

### 3. Run the full pipeline
```bash
# Step 1: Quality control
bash scripts/01_quality_control.sh

# Step 2: Align reads
bash scripts/02_align_reads.sh

# Step 3: Process BAM files
bash scripts/03_process_bam.sh

# Step 4: Call variants
bash scripts/04_variant_calling.sh

# Step 5: Filter variants
bash scripts/05_filter_variants.sh

# Step 6: Parse and visualise
python scripts/parse_vcf.py
```

### Or run interactively:
```bash
jupyter notebook notebooks/01_variant_analysis.ipynb
```

---

## Requirements

```
pandas>=2.0
numpy>=1.24
matplotlib>=3.7
seaborn>=0.12
scipy>=1.10
pysam>=0.21
jupyter
```

> **External tools required:**
> - GATK4: https://gatk.broadinstitute.org
> - BWA: https://github.com/lh3/bwa
> - SAMtools: http://www.htslib.org

---

## Background

Somatic variant calling identifies mutations that arise in tumour cells but are absent from the patient's germline (normal tissue). GATK Mutect2 is the industry-standard tool for this, using a Bayesian model to distinguish true somatic mutations from sequencing artefacts. The pipeline follows the **GATK Best Practices** guidelines developed by the Broad Institute — the same workflow used in clinical cancer genomics labs worldwide.

---

## Author

**Sai Kumar Kallepu**
MSc Genomics Data Science — University of Galway
[LinkedIn](https://www.linkedin.com/in/sai-kumar-kallepu-88335a277) | kallepusaikumar@gmail.com | [GitHub](https://github.com/Saikumar0509)

---

*This project was completed as part of the MSc Genomics Data Science programme at the University of Galway (2025–2026).*
