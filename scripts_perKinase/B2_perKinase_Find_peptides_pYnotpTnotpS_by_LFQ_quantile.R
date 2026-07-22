### B2 (SRC group list fixed to FYN/HCK conditions)
###
### CHANGE vs the SRC version: the only SRC-specific thing in this script
### was the hardcoded `groups` vector passed to
### prepare_log2_filtered_peptides() -- c("P8E2", "P8E2_T338I",
### "P8E2_T338M", "WT", "WT_T338I", "WT_T338M"). Everything else (the
### quantile-filter logic, the FASTA writer) is generic and unchanged.
###
### Rather than hardcode the FYN/HCK equivalent list by hand (risk of
### typos / staleness), `groups` is now derived directly from the data:
### every "_Avg_MaxLFQ_Intensity" column present, minus GFP (GFP is the
### control, not a kinase condition of interest for this quantile-based
### FASTA export). This will automatically resolve to
### c("FYN_Del","FYN_WT","HCK_Del","HCK_WT").
###
### Input: df_bpca_vsn_50_peptide_phosphoMAP.csv, from the converted A2
### (the
### COMBINED 10-sample matrix -- see A2's header note). If A2 has not
### been re-run since the per-kinase split, re-run it first so this file
### reflects current data.

library(tidyverse)

dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
dirCONS <- file.path(dir0, "consensus_perKinase")
dirFA   <- file.path(dirCONS, "FASTA_LFQ_quantiles")
if (!dir.exists(dirFA)) dir.create(dirFA, recursive = TRUE)

df_file <- file.path(dirCONS, "df_bpca_vsn_50_peptide_phosphoMAP.csv")
if (!file.exists(df_file)) {
  stop("Missing: ", df_file, " -- run the converted A2 first.")
}
df <- read.csv(df_file)

## Phospho co-occurrence pattern pY-notpT-notpS (see A2's bar plots to confirm
## this is still the pattern of interest for FYN/HCK)
df_100 <- df %>% filter(Combination == "100")

prepare_log2_filtered_peptides <- function(df, filter_condition = NULL, groups = NULL,
                                           quantile_range = c(0, 1)) {
  if (!is.null(filter_condition)) {
    df <- df %>% filter(!!rlang::parse_expr(filter_condition))
    if (nrow(df) == 0) return(NULL)
  }
  avg_cols <- grep("_Avg_MaxLFQ_Intensity$", names(df), value = TRUE)
  df[avg_cols] <- lapply(df[avg_cols], function(x) ifelse(x == 0, NA, x))
  log2_df <- log2(df[avg_cols])
  log2_df$Peptide_Sequence <- df$Peptide_Sequence
  log2_long <- pivot_longer(log2_df, cols = -Peptide_Sequence, names_to = "Group", values_to = "Log2_Intensity")
  log2_long$Group <- gsub("_Avg_MaxLFQ_Intensity", "", log2_long$Group)
  if (!is.null(groups)) log2_long <- log2_long %>% filter(Group %in% groups)
  q_low  <- quantile(log2_long$Log2_Intensity, probs = quantile_range[1], na.rm = TRUE)
  q_high <- quantile(log2_long$Log2_Intensity, probs = quantile_range[2], na.rm = TRUE)
  log2_long <- log2_long %>% filter(Log2_Intensity >= q_low, Log2_Intensity <= q_high)
  return(na.omit(log2_long))
}

## Derive the FYN/HCK condition groups directly from the data (excludes GFP,
## the shared control) instead of hardcoding SRC's six mutant names.
all_avg_cols <- grep("_Avg_MaxLFQ_Intensity$", names(df), value = TRUE)
all_groups   <- unique(gsub("_Avg_MaxLFQ_Intensity$", "", all_avg_cols))
kinase_groups <- setdiff(all_groups, "GFP")
message("Using groups: ", paste(kinase_groups, collapse = ", "))

p100peptide_0.05_1 <- prepare_log2_filtered_peptides(
  df = df_100,
  groups = kinase_groups,
  quantile_range = c(0.05, 1)
)

write_fasta <- function(df, file_name) {
  lines <- apply(df, 1, function(row) {
    header <- paste0(">", row["Protein_ID"], " | ", row["Gene"], " | ", row["Description"])
    sequence <- row["Peptide_Sequence"]
    c(header, sequence)
  })
  writeLines(unlist(lines), con = file_name)
}

if (is.null(p100peptide_0.05_1)) {
  message("No peptides passed the pY-notpT-notpS + quantile filter.")
} else {
  groups_present <- unique(p100peptide_0.05_1$Group)
  for (grp in groups_present) {
    group_peptides <- p100peptide_0.05_1 %>% filter(Group == grp) %>% pull(Peptide_Sequence) %>% unique()
    fasta_input <- df %>%
      filter(Peptide_Sequence %in% group_peptides) %>%
      select(Protein_ID, Gene, Description, Peptide_Sequence) %>%
      distinct()
    file_name <- paste0("pYnotpTnotpS_peptide_", grp, ".fasta")
    write_fasta(fasta_input, file.path(dirFA, file_name))
    message("Wrote ", file_name, " (", nrow(fasta_input), " sequences)")
  }
}

message("B2 done -> ", dirFA)
