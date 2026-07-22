### A1 (PER-KINASE version)
### Annotate combined_modified_peptide.tsv with per-kinase DE significance,
### tag phospho residue type (pY/pT/pS), and plot co-occurrence patterns.
###
### CHANGES vs the SRC version:
###  - DE source: DE_results_perKinase/DE_<kinase>_bpca_vsn_50_result_pep.csv
###    (per-kinase, bpca_vsn_50 only), looped over FYN and HCK.
###  - SRC had three contrast PAIRS to compare (WT vs P8E2; T338I pair;
###    T338M pair) because it had 6 mutant conditions. FYN/HCK only have
###    ONE pair each (WT vs Del), so "Comparison Set A" is the only
###    side-by-side plot generated per kinase; Sets B/C have no equivalent
###    and are dropped.
###  - Also note: FYN_Del is close to phospho-silent (see earlier DE/
###    barplot results), so its pattern-count bar for FYN_Del may be
###    near-empty -- that is a real result, not a bug.

library(tidyverse)
library(patchwork)

dir250527 <- "/media/akira/argentee/proteome/260617_proteomics_curated_prashant"
mod_peptide_file <- "combined_modified_peptide.tsv"

dir00   <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
dirDEpk <- file.path(dir00, "DE_results_perKinase")

dirCONS <- file.path(dir00, "consensus_perKinase")
if (!dir.exists(dirCONS)) dir.create(dirCONS)

# Load peptide data (shared across kinases)
peptide_df <- read_tsv(file.path(dir250527, mod_peptide_file))
colnames(peptide_df) <- gsub(" ", "_", colnames(peptide_df))

peptide_df$Gene[peptide_df$Gene == "TTC26"]   <- "IFT56"
peptide_df$Gene[peptide_df$Gene == "C5orf51"] <- "RIMOC1"

peptide_subset <- peptide_df %>%
  select(Peptide_Sequence, Modified_Sequence, Gene, Protein_ID, Protein_Description)

for (kinase in c("FYN", "HCK")) {

  message("Processing ", kinase)

  dirPAT <- file.path(dirCONS, "phospho_patterns_DE", kinase)
  if (!dir.exists(dirPAT)) dir.create(dirPAT, recursive = TRUE)

  de_file <- file.path(dirDEpk, paste0("DE_", kinase, "_bpca_vsn_50_result_pep.csv"))
  if (!file.exists(de_file)) { message("  Missing: ", de_file, " -- skipping"); next }

  de_pep <- read.csv(de_file)
  de_pep_select <- de_pep %>%
    select(Peptide_Sequence, Protein_ID, Gene, Description, ends_with("_significant"))

  peptide_tagged <- peptide_subset %>%
    left_join(de_pep_select, by = c("Peptide_Sequence", "Protein_ID", "Gene"))

  ## Tag phospho residue type
  pY_peptides <- peptide_tagged %>% filter(str_detect(Modified_Sequence, "Y\\[79\\.9663\\]"))
  pT_peptides <- peptide_tagged %>% filter(str_detect(Modified_Sequence, "T\\[79\\.9663\\]"))
  pS_peptides <- peptide_tagged %>% filter(str_detect(Modified_Sequence, "S\\[79\\.9663\\]"))

  pY_summary <- pY_peptides %>% group_by(Peptide_Sequence) %>% summarise(pTyr = any(TRUE), .groups = "drop")
  pT_summary <- pT_peptides %>% group_by(Peptide_Sequence) %>% summarise(pThr = any(TRUE), .groups = "drop")
  pS_summary <- pS_peptides %>% group_by(Peptide_Sequence) %>% summarise(pSer = any(TRUE), .groups = "drop")

  annotated_df <- de_pep_select %>%
    left_join(pY_summary, by = "Peptide_Sequence") %>%
    left_join(pT_summary, by = "Peptide_Sequence") %>%
    left_join(pS_summary, by = "Peptide_Sequence") %>%
    mutate(across(c(pTyr, pThr, pSer), ~replace_na(.x, FALSE))) %>%
    mutate(Combination = paste0(as.integer(pTyr), as.integer(pThr), as.integer(pSer)))

  write.csv(annotated_df,
            file.path(dirCONS, paste0("DE_", kinase, "_bpca_vsn_50_peptide_phosphoMAP.csv")),
            row.names = FALSE)

  #### Total phospho patterns (all significant-annotated peptides, any contrast)
  combination_counts <- annotated_df %>% count(Combination, name = "Count")
  pdf(file.path(dirPAT, "Phospho_patterns_total.pdf"))
  print(
    ggplot(combination_counts, aes(x = Combination, y = Count, fill = Combination)) +
      geom_bar(stat = "identity") +
      labs(title = paste(kinase, "- Co-occurrence Patterns of Phosphorylation Types"),
           x = "Phosphorylation Combination (pTyr, pThr, pSer)", y = "Count") +
      theme_minimal() + scale_fill_brewer(palette = "Set2")
  )
  dev.off()

  #### Comparison Set A (the ONLY set for FYN/HCK): WT vs Del, both vs GFP
  col_WT  <- paste0(kinase, "_WT_vs_GFP_significant")
  col_Del <- paste0(kinase, "_Del_vs_GFP_significant")
  if (!all(c(col_WT, col_Del) %in% names(annotated_df))) {
    message("  Missing contrast columns for ", kinase, " -- skipping pattern plots"); next
  }

  combination_counts_WT  <- annotated_df %>% filter(.data[[col_WT]]  == TRUE) %>% count(Combination, name = "Count")
  combination_counts_Del <- annotated_df %>% filter(.data[[col_Del]] == TRUE) %>% count(Combination, name = "Count")

  all_combos <- union(combination_counts_WT$Combination, combination_counts_Del$Combination)
  if (length(all_combos) == 0) {
    message("  No significant peptides for either contrast in ", kinase, " -- skipping side-by-side plot")
  } else {
    color_palette <- RColorBrewer::brewer.pal(max(3, length(all_combos)), "Set2")
    names(color_palette) <- all_combos
    y_max <- max(c(combination_counts_WT$Count, combination_counts_Del$Count), 0)

    plot_WT <- ggplot(combination_counts_WT, aes(x = Combination, y = Count, fill = Combination)) +
      geom_bar(stat = "identity") +
      labs(title = paste0(kinase, "_WT vs GFP"), x = "Phosphorylation Pattern", y = "Peptides") +
      theme_minimal() + scale_fill_manual(values = color_palette) + ylim(0, y_max)

    plot_Del <- ggplot(combination_counts_Del, aes(x = Combination, y = Count, fill = Combination)) +
      geom_bar(stat = "identity") +
      labs(title = paste0(kinase, "_Del vs GFP"), x = "Phosphorylation Pattern", y = "Peptides") +
      theme_minimal() + scale_fill_manual(values = color_palette) + ylim(0, y_max)

    pdf(file.path(dirPAT, paste0("Phospho_patterns_combined_", kinase, "_WT_Del.pdf")), width = 12, height = 6)
    print(plot_WT + plot_Del + plot_layout(ncol = 2))
    dev.off()
  }

  message("  Done: ", kinase, " -> ", dirPAT)
}

message("A1 per-kinase done.")
