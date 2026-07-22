#########################################################################
#### A0 (PER-KINASE version)
#### Modify combined_modified_peptide.tsv: add K-means clusters (pep & pro)
#### and per-kinase DE significance columns, for FYN and HCK separately.
####
#### CHANGES vs the SRC version:
####  - Cluster/DE source: Kclust_perKinase_pearson / DE_results_perKinase
####    (per-kinase, Pearson distance, bpca_vsn_50 only -- see the SCOPE
####    notes across scripts 3a-5d), NOT the old combined Kclust_all.
####  - Looped over kinase in c("FYN", "HCK") since clusters/DE are
####    kinase-specific (FYN's clusters are NOT comparable to HCK's).
####  - The SRC version's "Optional: proK4 subset sorted by
####    GFP_vs_P8E2_significant" step is replaced with a per-kinase
####    "interesting cluster" subset: HCK protein K4 was identified as the
####    strongest Del-redistributed cluster (see 4b/4c results); FYN has
####    no equivalent standout cluster (Del is ~silent), so that optional
####    export is skipped for FYN -- adjust `interesting_cluster` below if
####    your own reading of the stats differs.
#########################################################################

library(tidyverse)

dirD <- "/media/akira/argentee/proteome/260617_proteomics_curated_prashant"

dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
clustering_distance <- "pearson"
dirK    <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))
dirDEk  <- file.path(dirK, "DE_by_Kclusters")     # per-kinase DE+cluster tables (from 3a)

dirOUT <- file.path(dir0, "consensus_perKinase")
if (!dir.exists(dirOUT)) dir.create(dirOUT, recursive = TRUE)

## Optional "interesting cluster" to export separately per kinase, and the
## column to sort by (use the direct contrast where available -- see 4c).
## Set to NA to skip for a kinase.
interesting_cluster <- c(FYN = NA, HCK = 4)
sort_col_by_kinase   <- c(FYN = NA, HCK = "HCK_Del_vs_HCK_WT_significant")

#### Step 1: Read + simplify combined_modified_peptide.tsv (shared across kinases)
dfpepMOD <- read_tsv(file.path(dirD, "combined_modified_peptide.tsv"))
colnames(dfpepMOD) <- gsub(" ", "_", colnames(dfpepMOD))

## Obsolete gene symbols
dfpepMOD$Gene[dfpepMOD$Gene == "TTC26"]   <- "IFT56"
dfpepMOD$Gene[dfpepMOD$Gene == "C5orf51"] <- "RIMOC1"

dfpepMOD_simple_base <- dfpepMOD %>%
  select(Peptide_Sequence, Modified_Sequence, Protein_ID, Gene,
         ends_with("_MaxLFQ_Intensity"))

for (kinase in c("FYN", "HCK")) {

  message("Processing ", kinase)

  pepKDE_file <- file.path(dirDEk, kinase, paste0("DE_", kinase, "_bpca_vsn_50_Kclust_pep.csv"))
  proKDE_file <- file.path(dirDEk, kinase, paste0("DE_", kinase, "_bpca_vsn_50_Kclust_pro.csv"))

  if (!file.exists(pepKDE_file) || !file.exists(proKDE_file)) {
    message("  Missing DE/cluster file(s) for ", kinase, " -- skipping."); next
  }

  pepKDE <- read.csv(pepKDE_file)
  proKDE <- read.csv(proKDE_file)

  pepKDE_subset <- pepKDE %>% select(Peptide_Sequence, contains("_significant"), Cluster)

  dfpepMOD_simple <- dfpepMOD_simple_base %>%
    left_join(pepKDE_subset, by = "Peptide_Sequence") %>%
    drop_na()

  dfpepMOD_simple <- dfpepMOD_simple %>%
    mutate(Cluster = paste0("pepK", Cluster)) %>%
    rename(pep_Cluster = Cluster)

  dfpepMOD_simple <- dfpepMOD_simple %>%
    left_join(proKDE %>% select(Protein_ID, Cluster), by = "Protein_ID") %>%
    rename(pro_Cluster = Cluster)

  dfpepMOD_simple <- dfpepMOD_simple %>%
    mutate(pro_Cluster = if_else(is.na(pro_Cluster), NA_character_, paste0("proK", pro_Cluster))) %>%
    arrange(pro_Cluster)

  write.csv(dfpepMOD_simple,
            file.path(dirOUT, paste0("combined_modified_DE_Kclust_", kinase, ".csv")),
            row.names = FALSE)

  ## Optional: interesting-cluster subset, sorted by the most relevant
  ## significance column for that kinase (see config above).
  ic <- interesting_cluster[[kinase]]
  if (!is.na(ic)) {
    sort_col <- sort_col_by_kinase[[kinase]]
    subset_df <- dfpepMOD_simple %>% filter(pro_Cluster == paste0("proK", ic))
    if (!is.na(sort_col) && sort_col %in% names(subset_df)) {
      subset_df <- subset_df %>% arrange(desc(.data[[sort_col]]))
    }
    write.csv(subset_df,
              file.path(dirOUT, paste0("combined_modified_DE_", kinase, "_proK", ic, "_only.csv")),
              row.names = FALSE)
    message("  Wrote interesting-cluster subset: ", kinase, " proK", ic)
  } else {
    message("  No interesting-cluster subset configured for ", kinase, " -- skipped.")
  }
}

message("A0 per-kinase done -> ", dirOUT)
