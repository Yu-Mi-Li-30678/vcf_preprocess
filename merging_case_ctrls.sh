#!/bin/bash

# This script merges case and control PLINK binary files after:
#   1. Converting filtered VCF → PLINK bfile
#   2. Extracting overlapping SNPs
#   3. Aligning allele coding (reference allele + strand flip)
#   4. Merging into a single dataset
#   5. Adding phenotype labels
#
# Prerequisites:
#   - PLINK v1.9 and Rscript available in PATH
#   - Filtered VCF files at the paths specified below

# ---- Configuration ----
CASE_VCF="/root/data/cases/pass_merged_cases.vcf.gz"
CTRL_VCF="/root/data/controls/pass_merged_control.vcf.gz"
# ------------------------

# Create log file
log_file="merging_case_log_$(date +%Y%m%d).txt"
touch "${log_file}"

# Step 1: Convert case VCF to PLINK bfile
plink --vcf "${CASE_VCF}" \
  --autosome \
  --snps-only \
  --allow-no-sex \
  --set-missing-var-ids @:#[b37] \
  --double-id \
  --make-bed \
  --out case_1

cat case_1.log >> "${log_file}"

# Step 2: Convert control VCF to PLINK bfile
plink --vcf "${CTRL_VCF}" \
  --autosome \
  --snps-only \
  --allow-no-sex \
  --set-missing-var-ids @:#[b37] \
  --double-id \
  --make-bed \
  --out control_1

cat control_1.log >> "${log_file}"

# Step 3: Extract overlapping SNPs (case → control)
awk '{print $2}' case_1.bim > case_snps.txt

plink --bfile control_1 \
  --extract case_snps.txt \
  --make-bed \
  --out control_2

cat control_2.log >> "${log_file}"

# Step 4: Extract overlapping SNPs (control → case)
awk '{print $2}' control_2.bim > control_snps.txt

plink --bfile case_1 \
  --extract control_snps.txt \
  --recode \
  --make-bed \
  --out case_2

cat case_2.log >> "${log_file}"

# Step 5: Update genomic positions (map) in controls
awk '{print $2,$4}' case_2.map > buildmap.txt

echo "" >> "${log_file}"
echo "Updating control map positions..." >> "${log_file}"

plink --bfile control_2 \
  --update-map buildmap.txt \
  --make-bed --out control_3

cat control_3.log >> "${log_file}"
rm buildmap.txt

# Step 6: Align reference alleles
awk '{print $2, $5}' control_3.bim > ref_alleles.txt
echo "" >> "${log_file}"
echo "control_3.bim -> ref_alleles.txt" >> "${log_file}"

# NOTE: This step may produce many warnings — this is expected behavior.
plink --bfile case_2 \
  --reference-allele ref_alleles.txt \
  --make-bed --out case_3

cat case_3.log >> "${log_file}"

# Step 7: Detect and flip strand mismatches
awk '{print $2, $5, $6}' case_3.bim > case_3_tmp
awk '{print $2, $5, $6}' control_3.bim > control_3_tmp
echo "" >> "${log_file}"
echo "Comparing allele coding between cases and controls..." >> "${log_file}"

sort case_3_tmp control_3_tmp | uniq -u > all_difference.txt
awk '{print $1}' all_difference.txt | sort -u > flip_list.txt
echo "Generated: flip_list.txt" >> "${log_file}"

plink --bfile case_3 \
  --reference-allele ref_alleles.txt \
  --flip flip_list.txt \
  --make-bed \
  --out case_4

rm all_difference.txt flip_list.txt
cat case_4.log >> "${log_file}"

# Step 8: Remove remaining mismatched SNPs
awk '{print $2, $5, $6}' case_4.bim > case_4_tmp
sort case_4_tmp control_3_tmp | uniq -u > still_dif.txt
awk '{print $1}' still_dif.txt | sort -u > exclusion.txt

echo "After flip, generated exclusion.txt for remaining mismatches" >> "${log_file}"

plink --bfile case_4 \
  --exclude exclusion.txt \
  --make-bed \
  --out case_fin

cat case_fin.log >> "${log_file}"

plink --bfile control_3 \
  --exclude exclusion.txt \
  --make-bed \
  --out control_fin

cat control_fin.log >> "${log_file}"
rm still_dif.txt exclusion.txt ref_alleles.txt

# Step 9: Merge cases and controls
plink --bfile case_fin \
  --bmerge control_fin \
  --make-bed \
  --out merged_data

cat merged_data.log >> "${log_file}"

# Step 10: Add phenotype labels (case=2, control=1)
Rscript --no-save adding_phenotype.R

# Clean up intermediate files
rm -f *tmp
rm -f case_*
rm -f control_*

echo "Pipeline complete. Output: merged_data.{bed,bim,fam}" >> "${log_file}"
