#!/bin/bash

# This script copies the original VCF data from WES into a Docker container.
# Prerequisites:
#   - Create /root/data/controls directory inside the Docker container
#   - Prepare a file list (file.txt) containing sample IDs to copy

# ---- Configuration (modify these paths for your environment) ----
SOURCE_FOLDER="/path/to/your/WES/report"
FILE_LIST="/path/to/your/file.txt"
# -----------------------------------------------------------------

read -p "PLEASE enter Docker container ID: " docker_id

cat "${FILE_LIST}" | while read file
do
  docker cp "${SOURCE_FOLDER}/${file}/${file}_MGI.vcf" "${docker_id}:/root/data/controls"
  echo -e "\nThe file ${file}_MGI.vcf has been copied into ${docker_id}!"
done
