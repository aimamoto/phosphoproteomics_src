# --- Phosphoproteomics Site-Level Table Generator ---
library(tidyverse)

# 1. Define Directories and Files
dirD = "/media/akira/argentee/proteome/250527_FragPipeAnalystR_1.0.5_MaxLFQ_Proteome_Prashant_Reorganized/20250527"
source = "combined_modified_peptide.tsv"
anno_data = "experiment_annotation_manually_edited3.tsv"

# 2. Load the data
# Using read_tsv inherently protects and preserves spaces in column headers
df_mod <- read_tsv(file.path(dirD, source), show_col_types = FALSE)
anno <- read_tsv(file.path(dirD, anno_data), show_col_types = FALSE)

# Extract the exact sample names (e.g., "P8E2_T338I_1")
sample_ids <- anno$sample_name  

# 3. Define the metrics based on your exact column headers
metrics <- c("MaxLFQ Intensity", "Intensity", "Spectral Count", "Localization", "Match Type")

# 4. Programmatically build the exact target headers
# This builds strings exactly like they appear in the file: "P8E2_T338I_1 MaxLFQ Intensity"
expected_cols <- expand_grid(sample_id = sample_ids, metric = metrics) %>%
  mutate(col_name = paste(sample_id, metric, sep = " ")) %>%
  pull(col_name)

# 5. Define the metadata columns we want to keep
metadata_cols <- c(
  "Protein", "Protein ID", "Entry Name", "Gene", "Protein Description", 
  "Peptide Sequence", "Modified Sequence", "Assigned Modifications", 
  "Start", "End", "Peptide Length", "Charges"
)

# 6. Intersect to find which expected columns ACTUALLY exist in the data
all_actual_cols <- colnames(df_mod)
cols_to_keep <- intersect(c(metadata_cols, expected_cols), all_actual_cols)

# 7. Create the final table
supplemental_table <- df_mod %>%
  select(all_of(cols_to_keep)) %>%
  filter(str_detect(`Modified Sequence`, "\\[")) # Keeps only phosphorylated/modified sites

# 8. Save the final file
output_file <- file.path(dirD, "Supplementary_Table_Sx_Site_Level_Data.csv")
write_csv(supplemental_table, output_file)

# Console summary
message("Success! Built Table S2.")
message(" - Saved to: ", output_file)
message(" - Total columns: ", ncol(supplemental_table))
message(" - Total modified sites: ", nrow(supplemental_table))
