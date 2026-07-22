### B1 (PER-KINASE version)
### Find pY-containing peptides that are DE in WT-vs-GFP, Del-vs-GFP, or
### uniquely one and not the other, and write each set to FASTA.
###
### CHANGES vs the SRC version:
###  - Reads DE_<kinase>_bpca_vsn_50_peptide_phosphoMAP.csv (per-kinase,
###    from the converted A1), looped over FYN and HCK.
###  - SRC's GFP_vs_WT / GFP_vs_P8E2 become <kinase>_WT_vs_GFP /
###    <kinase>_Del_vs_GFP.
###  - Added the reverse set (DelNotWT) for completeness -- for HCK this
###    is worth checking (Del showed cluster-specific, non-trivial
###    activity, unlike FYN); for FYN it will likely be empty or tiny,
###    which is itself consistent with Del being close to phospho-silent.

library(tidyverse)

dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
dirCONS <- file.path(dir0, "consensus_perKinase")

write_fasta <- function(df, file_name) {
  if (nrow(df) == 0) { message("  (empty set, writing 0-sequence FASTA) ", file_name) }
  lines <- apply(df, 1, function(row) {
    header <- paste0(">", row["Protein_ID"], " | ", row["Gene"], " | ", row["Description"])
    sequence <- row["Peptide_Sequence"]
    c(header, sequence)
  })
  writeLines(unlist(lines), con = file_name)
}

for (kinase in c("FYN", "HCK")) {

  message("Processing ", kinase)

  dirFA <- file.path(dirCONS, "FASTA_DE", kinase)
  dir.create(dirFA, showWarnings = FALSE, recursive = TRUE)

  phosphoMAPfile <- file.path(dirCONS, paste0("DE_", kinase, "_bpca_vsn_50_peptide_phosphoMAP.csv"))
  if (!file.exists(phosphoMAPfile)) {
    message("  Missing: ", phosphoMAPfile, " -- run the converted A1 first. Skipping."); next
  }
  df_DE <- read.csv(phosphoMAPfile)

  col_WT  <- paste0(kinase, "_WT_vs_GFP_significant")
  col_Del <- paste0(kinase, "_Del_vs_GFP_significant")
  if (!all(c(col_WT, col_Del) %in% names(df_DE))) {
    message("  Missing contrast columns for ", kinase, " -- skipping."); next
  }

  df_ALLpY <- df_DE %>% filter(pTyr == TRUE)

  df_ALLpYWT  <- df_ALLpY %>% filter(.data[[col_WT]]  == TRUE)
  df_ALLpYDel <- df_ALLpY %>% filter(.data[[col_Del]] == TRUE)

  df_ALLpYWTnotDel <- dplyr::setdiff(df_ALLpYWT, df_ALLpYDel)
  df_ALLpYDelnotWT <- dplyr::setdiff(df_ALLpYDel, df_ALLpYWT)

  pY_sets_selected <- list(
    ALLpYWT           = df_ALLpYWT,
    ALLpYDel          = df_ALLpYDel,
    ALLpYWTnotDel     = df_ALLpYWTnotDel,
    ALLpYDelnotWT     = df_ALLpYDelnotWT
  )

  for (nm in names(pY_sets_selected)) {
    df <- pY_sets_selected[[nm]]
    out_file <- file.path(dirFA, paste0(kinase, "_", nm, ".fasta"))
    write_fasta(df, out_file)
    n_seq <- sum(!is.na(df$Peptide_Sequence) & df$Peptide_Sequence != "")
    message("  Wrote ", out_file, " (", n_seq, " sequences)")
  }
}

message("B1 per-kinase done.")
