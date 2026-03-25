#!/bin/bash

# This script processes individual control VCF files:
#   1. Compress to .vcf.gz if needed
#   2. Sort and index each VCF
#   3. Calculate allele frequency (AF) per sample
#   4. Merge all control VCFs
#   5. Apply DP and AF quality filters
#   6. Output only PASS variants
#
# Prerequisites:
#   - bcftools, bgzip, pysam
#   - Input VCF files (.vcf) in the working directory

cd /root/data/controls || exit

find ./*.vcf -maxdepth 1 -printf '%f\n' > list.txt

cat list.txt | while read file
do
  bgzip "${file}"
done

rm list.txt

find ./*.vcf.gz -maxdepth 1 -printf '%f\n' > list.txt

mkdir -p origin_data

cat list.txt | while read file
do
  # Strip platform-specific suffix if present, then sort and index
  output_name="${file%.vcf.gz}.sorted.vcf.gz"
  bcftools sort "${file}" -Oz -o "${output_name}"
  bcftools index -t "${output_name}"
  mv "${file}" origin_data
  echo "[SUCCESS] ${file} moved to origin_data"

  updated_name="${file%.vcf.gz}.updated.vcf.gz"
  python /root/data/vcf_preprocess/af_calculation.py \
    --input "${output_name}" \
    --output "${updated_name}"
  bcftools index -t "${updated_name}"
  echo "[SUCCESS] ${file} updated into ${updated_name}"
done

rm -f *.sorted.vcf.gz *.sorted.vcf.gz.tbi

bcftools merge *.updated.vcf.gz --missing-to-ref -Oz -o "non_filter_merged_controls.vcf.gz"
echo "[SUCCESS] Merged into non_filter_merged_controls.vcf.gz"

bcftools index -t "non_filter_merged_controls.vcf.gz"
python /root/data/vcf_preprocess/filter_annotation.py \
  --input "non_filter_merged_controls.vcf.gz" \
  --output "filtered_merged_controls.vcf.gz"

rm -f *.tbi *.updated.vcf.gz

bcftools filter --include 'FILTER="PASS"' "filtered_merged_controls.vcf.gz" \
  -Oz -o "pass_merged_control.vcf.gz"
