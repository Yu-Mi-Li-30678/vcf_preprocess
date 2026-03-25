# Add phenotype labels to merged PLINK .fam file
#
# After converting VCF → PLINK bfile, phenotype information is lost.
# This script assigns:
#   - Case samples: phenotype = 2
#   - Control samples: phenotype = 1
#
# Identification is based on matching sample IDs from the case .fam file.

case <- read.table('case_fin.fam', header = FALSE)
data <- read.table('merged_data.fam', header = FALSE)

data$V6 <- ifelse(data$V1 %in% case$V1, 2, 1)

write.table(data, 'merged_data.fam', quote = FALSE, row.names = FALSE, col.names = FALSE)
q()
