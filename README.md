# VCF Preprocessing Pipeline

A preprocessing pipeline for Whole Exome Sequencing (WES) VCF files, designed for case-control genetic association studies. This pipeline handles allele frequency calculation, quality filtering, allele alignment, and merging into a single PLINK-compatible dataset.

## Overview

```
Individual VCFs (Case/Control)
        │
        ▼
┌─────────────────────┐
│  AF Calculation     │  ← af_calculation.py
│  (per-sample AF)    │
└────────┬────────────┘
         ▼
┌─────────────────────┐
│  Merge VCFs         │  ← bcftools merge
│  (case / control)   │
└────────┬────────────┘
         ▼
┌─────────────────────┐
│  Quality Filtering  │  ← filter_annotation.py
│  (DP ≥ 30, AF ≥ 0.3)│
└────────┬────────────┘
         ▼
┌─────────────────────┐
│  PLINK Conversion   │  ← merging_case_ctrls.sh
│  + Allele Alignment │
│  + Strand Flipping  │
│ + Case-Control Merge│
└────────┬────────────┘
         ▼
   merged_data.{bed,bim,fam}
```

## Dependencies

- **Python 3.7+** with [pysam](https://pysam.readthedocs.io/)
- **[bcftools](http://www.htslib.org/)** (for VCF indexing, sorting, merging, and filtering)
- **[PLINK v1.9](https://www.cog-genomics.org/plink/)** (for binary file conversion and merging)
- **R** (for phenotype assignment)

Install the Python dependency:

```bash
pip install pysam
```

## Pipeline Components

### 1. Allele Frequency Calculation (`af_calculation.py`)

Computes per-sample allele frequency (AF = AD\[ALT\] / DP) and writes it to the `AF` FORMAT field in the output VCF.

```bash
python af_calculation.py --input sample.vcf.gz --output sample_with_af.vcf.gz
```

### 2. Quality Filtering (`filter_annotation.py`)

Applies two quality filters to a **merged** VCF file:

| Filter | Condition | Meaning |
|--------|-----------|---------|
| `DP30` | All samples have DP < 30 | Insufficient read depth |
| `AF03` | >50% of samples have AF < 0.3 | Low allele frequency support |

Variants passing both filters are labeled `PASS`.

```bash
python filter_annotation.py --input merged.vcf.gz --output filtered.vcf.gz
```

### 3. Case/Control Processing Scripts

- **`updating_cases.sh`** — Processes individual case VCFs: calculates AF → merges → filters → extracts PASS variants.
- **`updating_controls.sh`** — Same pipeline for control VCFs (with additional sort/compress step for uncompressed inputs).
- **`copy_controls.sh`** — (Optional) Helper script for copying VCF files from a source directory into a Docker container.

### 4. Case-Control Merging (`merging_case_ctrls.sh`)

Converts filtered VCFs to PLINK binary format and performs:

1. SNP overlap extraction between cases and controls
2. Genomic position alignment
3. Reference allele harmonization
4. Strand flip detection and correction
5. Removal of remaining mismatched SNPs
6. Final merge into a single `merged_data.{bed,bim,fam}`

### 5. Phenotype Assignment (`adding_phenotype.R`)

Assigns phenotype codes in the `.fam` file (case = 2, control = 1) based on sample ID matching.

## Quick Start

```bash
# Step 1: Process case VCFs
bash updating_cases.sh

# Step 2: Process control VCFs
bash updating_controls.sh

# Step 3: Merge cases and controls into PLINK format
bash merging_case_ctrls.sh
```

Output: `merged_data.bed`, `merged_data.bim`, `merged_data.fam`

## Project Structure

```
vcf_preprocess/
├── README.md
├── LICENSE
├── requirements.txt
├── .gitignore
├── af_calculation.py        # Allele frequency calculation
├── filter_annotation.py     # DP and AF quality filtering
├── adding_phenotype.R       # Phenotype label assignment
├── updating_cases.sh        # Case VCF processing pipeline
├── updating_controls.sh     # Control VCF processing pipeline
├── merging_case_ctrls.sh    # Case-control PLINK merging
└── copy_controls.sh         # (Optional) Copy VCFs into Docker
```

## Notes

- Input VCF files should contain `DP` (read depth) and `AD` (allelic depth) fields in the sample genotype data.
- The pipeline assumes human genome build **GRCh37 (hg19)** for variant ID formatting.
- The merging script uses `--missing-to-ref` to treat missing genotypes as reference alleles.

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
