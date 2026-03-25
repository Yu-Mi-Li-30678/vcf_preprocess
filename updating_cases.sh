#!/bin/bash

# This script processes individual case VCF files:
#   1. Index each VCF
#   2. Calculate allele frequency (AF) per sample
#   3. Merge all case VCFs
#   4. Apply DP and AF quality filters
#   5. Output only PASS variants
#
# Prerequisites:
#   - bcftools, pysam
#   - Input VCF files (sorted, .vcf.gz) in the working directory

pip install pysam

cd /root/data/cases || exit

find ./*.vcf.gz -maxdepth 1 -printf '%f\n' > list.txt

mkdir -p /root/data/cases/origin_data

cat list.txt | while read file
do
  bcftools index -t "${file}"
  python /root/data/vcf_preprocess/af_calculation.py \
    --input "${file}" \
    --output "${file/unsorted_/updated_}"
  rm "${file}.tbi"
  bcftools index -t "${file/unsorted_/updated_}"
  mv "${file}" /root/data/cases/origin_data
  echo "[SUCCESS] ${file} updated!"
done

bcftools merge updated_*.vcf.gz --missing-to-ref -Oz -o "non_filter_merged_cases.vcf.gz"
rm updated_*

bcftools index -t "non_filter_merged_cases.vcf.gz"
python /root/data/vcf_preprocess/filter_annotation.py \
  --input "non_filter_merged_cases.vcf.gz" \
  --output "filtered_merged_cases.vcf.gz"

bcftools filter --include 'FILTER="PASS"' "filtered_merged_cases.vcf.gz" \
  -Oz -o "pass_merged_cases.vcf.gz"
