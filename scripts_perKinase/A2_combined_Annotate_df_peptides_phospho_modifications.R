### A2 (mostly UNCHANGED from the SRC version; path/filename corrected)
###
### WHY UNCHANGED: this script does not filter or compare by condition
### name anywhere -- it reads the imputed peptide matrix from the
### ORIGINAL COMBINED script-1 run (all 10 samples: FYN_WT/FYN_Del/GFP/
### HCK_WT/HCK_Del together, before the per-kinase split), tags phospho
### residue type, and averages replicates by GROUP NAME DERIVED
### GENERICALLY from column headers (regex strip of
### "_[12]_MaxLFQ_Intensity"). That regex already produces the correct
### FYN/HCK condition names with zero changes.
###
### CORRECTED per script 1 (1_LFQpeptideFragPipeAnalystR_...R): the file
### is NOT "df_bpca_peptides.csv" at dir00's top level (that was a
### guess -- flagged as such last time, and it was wrong on two counts).
### Script 1 writes df_<SE name>.csv into dirSE = file.path(dir1,
### "saved_SEs"), where <SE name> is the full tag e.g.
### "bpca_vsn_50_result_pep" (see script 1 lines ~163-196: `df_bpca_list`
### names come from `names(bpca_se_list)`, and the file is
### paste0("df_", name, ".csv")). So the correct path is:
###   saved_SEs/df_bpca_vsn_50_result_pep.csv
### This also locks the imputation/filter tag to bpca_vsn_50 specifically
### (not a generic "bpca"), consistent with the bpca_vsn_50-only scope
### established from script 3a onward.
###
### The boxplot + ANOVA/Tukey at the bottom compares ALL 5 conditions
### together (a descriptive summary of abundance, not a significance test
### tied to any specific contrast), so it is unaffected by the FYN/HCK vs
### SRC distinction either way.

library(tidyverse)

dir250527 <- "/media/akira/argentee/proteome/260617_proteomics_curated_prashant"
mod_peptide_file <- "combined_modified_peptide.tsv"

dir00 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
dirSE <- file.path(dir00, "saved_SEs")   # per script 1

peptide_df <- read_tsv(file.path(dir250527, mod_peptide_file))
colnames(peptide_df) <- gsub(" ", "_", colnames(peptide_df))

peptide_df$Gene[peptide_df$Gene == "TTC26"]   <- "IFT56"
peptide_df$Gene[peptide_df$Gene == "C5orf51"] <- "RIMOC1"

peptide_subset <- peptide_df %>%
  select(Peptide_Sequence, Modified_Sequence, Gene, Protein_ID, Protein_Description)

df_peptide_csv <- "df_bpca_vsn_50_result_pep.csv"
df_pep_path <- file.path(dirSE, df_peptide_csv)
if (!file.exists(df_pep_path)) {
  stop("Expected combined imputed peptide matrix not found at: ", df_pep_path,
       "\nThis should have been written by script 1 into saved_SEs/. If the",
       "\nfilename or SE-list naming changed, check `names(bpca_se_list)` there.")
}
df_pep <- read.csv(df_pep_path)

pY_peptides <- peptide_subset %>% filter(str_detect(Modified_Sequence, "Y\\[79\\.9663\\]"))
pT_peptides <- peptide_subset %>% filter(str_detect(Modified_Sequence, "T\\[79\\.9663\\]"))
pS_peptides <- peptide_subset %>% filter(str_detect(Modified_Sequence, "S\\[79\\.9663\\]"))

pY_summary <- pY_peptides %>% group_by(Peptide_Sequence) %>% summarise(pTyr = any(TRUE), .groups = "drop")
pT_summary <- pT_peptides %>% group_by(Peptide_Sequence) %>% summarise(pThr = any(TRUE), .groups = "drop")
pS_summary <- pS_peptides %>% group_by(Peptide_Sequence) %>% summarise(pSer = any(TRUE), .groups = "drop")

annotated_df <- df_pep %>%
  left_join(pY_summary, by = "Peptide_Sequence") %>%
  left_join(pT_summary, by = "Peptide_Sequence") %>%
  left_join(pS_summary, by = "Peptide_Sequence") %>%
  mutate(across(c(pTyr, pThr, pSer), ~replace_na(.x, FALSE))) %>%
  mutate(Combination = paste0(as.integer(pTyr), as.integer(pThr), as.integer(pSer)))

## Average replicates -- generic, derives group names (FYN_Del, FYN_WT,
## GFP, HCK_Del, HCK_WT) automatically from column headers.
intensity_cols <- grep("_MaxLFQ_Intensity$", names(annotated_df), value = TRUE)
group_names <- unique(gsub("_[12]_MaxLFQ_Intensity$", "", intensity_cols))
message("Detected groups: ", paste(group_names, collapse = ", "))

for (group in group_names) {
  rep1 <- paste0(group, "_1_MaxLFQ_Intensity")
  rep2 <- paste0(group, "_2_MaxLFQ_Intensity")
  avg_col <- paste0(group, "_Avg_MaxLFQ_Intensity")
  annotated_df[[avg_col]] <- rowMeans(annotated_df[, c(rep1, rep2)], na.rm = TRUE)
}

dirCONS <- file.path(dir00, "consensus_perKinase")
if (!dir.exists(dirCONS)) dir.create(dirCONS, recursive = TRUE)
write.csv(annotated_df, file.path(dirCONS, "df_bpca_vsn_50_peptide_phosphoMAP.csv"), row.names = FALSE)

########## Box Plots and ANOVA (all 5 conditions together; unchanged logic) ----

prepare_log2_data <- function(df, filter_condition = NULL) {
  if (!is.null(filter_condition)) {
    df <- df %>% filter(!!rlang::parse_expr(filter_condition))
    if (nrow(df) == 0) return(NULL)
  }
  avg_cols <- grep("_Avg_MaxLFQ_Intensity$", names(df), value = TRUE)
  df[avg_cols] <- lapply(df[avg_cols], function(x) ifelse(x == 0, NA, x))
  log2_df <- log2(df[avg_cols])
  log2_long <- pivot_longer(log2_df, cols = everything(), names_to = "Group", values_to = "Log2_Intensity")
  log2_long$Group <- gsub("_Avg_MaxLFQ_Intensity", "", log2_long$Group)
  return(na.omit(log2_long))
}

plot_log2_boxplot <- function(log2_long, output_file, plot_title) {
  if (is.null(log2_long)) { message("No data to plot."); return() }
  pdf(output_file)
  print(
    ggplot(log2_long, aes(x = Group, y = Log2_Intensity, fill = Group)) +
      geom_boxplot(color = "black") +
      scale_fill_brewer(palette = "Set3") +
      theme_minimal() +
      labs(title = plot_title, x = "Experimental Group", y = "Log2 Avg_MaxLFQ_Intensity") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  )
  dev.off()
}

run_anova_tukey <- function(log2_long, output_csv) {
  if (is.null(log2_long)) { message("No data for statistical analysis."); return() }
  anova_result <- aov(Log2_Intensity ~ Group, data = log2_long)
  print(summary(anova_result))
  tukey_result <- TukeyHSD(anova_result)
  print(tukey_result)
  write.csv(as.data.frame(tukey_result$Group), file = output_csv)
}

output_dir <- dirCONS

log2_all <- prepare_log2_data(annotated_df)
plot_log2_boxplot(log2_all, file.path(output_dir, "boxplot_avg_maxLFQ_all.pdf"),
                  "Box Plot: Log2 Avg MaxLFQ Intensity for all peptides (FYN/HCK/GFP, all conditions)")
run_anova_tukey(log2_all, file.path(output_dir, "anova_tukey_all.csv"))

log2_pY <- prepare_log2_data(annotated_df, "Combination == '100'")
plot_log2_boxplot(log2_pY, file.path(output_dir, "boxplot_avg_maxLFQ_pY_notpT_notpS.pdf"),
                  "Box Plot: Log2 Avg MaxLFQ Intensity for the Phospho Pattern pY-notpT-notpS")
run_anova_tukey(log2_pY, file.path(output_dir, "anova_tukey_pY.csv"))

message("A2 done -> ", output_dir)
