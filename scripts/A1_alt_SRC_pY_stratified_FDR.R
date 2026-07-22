### A1-alt (SRC version) -- pY-STRATIFIED FDR sensitivity analysis
###
### SRC counterpart of scripts_perkinase/A1_alt_perKinase_pY_stratified_FDR.R
### (Option B). Reuses the EXACT global limma fit from the SRC DE run (same raw
### p, same log2FC, same vsn + bpca upstream) and only re-applies Benjamini-
### Hochberg WITHIN the pTyr stratum -- no refit / renorm / reimpute. Independent-
### filtering trick: pTyr membership is an a-priori, null-independent property,
### so BH restricted to that stratum stays valid.
###
### Significance rule (verified from result_pep): p_adj < ALPHA AND |log2FC| > LFC.
### Contrasts: the six GFP-vs contrasts (WT, P8E2, and the four gatekeeper
### backgrounds), paralleling the WT_vs_GFP / Del_vs_GFP structure of the
### per-kinase version. NOTE direction is control-first here (GFP_vs_*), which
### flips the sign of _diff but not |diff| or the p-values -- results unaffected.

library(tidyverse)

ALPHA <- 0.05
LFC   <- 1

dir250527 <- "/media/akira/argentee/proteome/250527_FragPipeAnalystR_1.0.5_MaxLFQ_Proteome_Prashant_Reorganized/20250527"
mod_peptide_file <- "combined_modified_peptide.tsv"

dir00   <- "/media/akira/argentee/proteome/251014_FragPipeAnalystR_1.1.0_MaxLFQ_250527"
dirDE   <- file.path(dir00, "DE_results")
dirCONS <- file.path(dir00, "consensus")
dirPAT  <- file.path(dirCONS, "phospho_patterns_DE")
if (!dir.exists(dirPAT)) dir.create(dirPAT, recursive = TRUE)

# ---- pY tagging source (identical logic to SRC A1) -----------------------
peptide_df <- read_tsv(file.path(dir250527, mod_peptide_file))
colnames(peptide_df) <- gsub(" ", "_", colnames(peptide_df))
peptide_df$Gene[peptide_df$Gene == "TTC26"]   <- "IFT56"
peptide_df$Gene[peptide_df$Gene == "C5orf51"] <- "RIMOC1"

pY_by_peptide <- peptide_df %>%
  filter(str_detect(Modified_Sequence, "Y\\[79\\.9663\\]")) %>%
  distinct(Peptide_Sequence) %>%
  mutate(pTyr = TRUE)

# ---- DE peptide table ----------------------------------------------------
de_pep <- read.csv(file.path(dirDE, "DE_bpca_vsn_50_result_pep.csv")) %>%
  left_join(pY_by_peptide, by = "Peptide_Sequence") %>%
  mutate(pTyr = replace_na(pTyr, FALSE))

contrasts <- c("GFP_vs_WT", "GFP_vs_P8E2",
               "GFP_vs_WT_T338I", "GFP_vs_WT_T338M",
               "GFP_vs_P8E2_T338I", "GFP_vs_P8E2_T338M")

summary_rows <- list()
py_tab <- de_pep %>% filter(pTyr) %>%
  select(Peptide_Sequence, Protein_ID, Gene, Description)

for (ct in contrasts) {
  pcol <- paste0(ct, "_p_val"); acol <- paste0(ct, "_p_adj"); dcol <- paste0(ct, "_diff")
  if (!all(c(pcol, acol, dcol) %in% names(de_pep))) {
    message("  Missing columns for ", ct, " -- skipping"); next
  }

  pval <- de_pep[[pcol]]; diff <- de_pep[[dcol]]; isPY <- de_pep$pTyr
  global_padj <- de_pep[[acol]]
  global_sig  <- (global_padj < ALPHA) & (abs(diff) > LFC); global_sig[is.na(global_sig)] <- FALSE

  strat_padj <- rep(NA_real_, nrow(de_pep))
  strat_padj[isPY] <- p.adjust(pval[isPY], method = "BH")
  strat_sig <- (strat_padj < ALPHA) & (abs(diff) > LFC); strat_sig[is.na(strat_sig)] <- FALSE

  summary_rows[[ct]] <- tibble(
    contrast = ct,
    pY_tested        = sum(isPY & !is.na(pval)),
    pY_sig_globalFDR = sum(isPY & global_sig),
    pY_sig_stratFDR  = sum(isPY & strat_sig),
    gained_by_strat  = sum(isPY & strat_sig & !global_sig),
    lost_by_strat    = sum(isPY & !strat_sig & global_sig)
  )

  add <- de_pep %>% filter(pTyr) %>%
    transmute(Peptide_Sequence,
              !!paste0(ct, "_diff")         := diff[isPY],
              !!paste0(ct, "_p_val")        := pval[isPY],
              !!paste0(ct, "_padj_global")  := global_padj[isPY],
              !!paste0(ct, "_padj_stratPY") := strat_padj[isPY],
              !!paste0(ct, "_sig_global")   := global_sig[isPY],
              !!paste0(ct, "_sig_stratPY")  := strat_sig[isPY])
  py_tab <- py_tab %>% left_join(add, by = "Peptide_Sequence")

  message(sprintf("  %s: pY tested=%d | sig global=%d -> strat=%d (gained %d)",
                  ct, summary_rows[[ct]]$pY_tested, summary_rows[[ct]]$pY_sig_globalFDR,
                  summary_rows[[ct]]$pY_sig_stratFDR, summary_rows[[ct]]$gained_by_strat))
}

write.csv(py_tab, file.path(dirPAT, "pY_stratifiedFDR_SRC_peptides.csv"), row.names = FALSE)
summary_tbl <- bind_rows(summary_rows)
write.csv(summary_tbl, file.path(dirPAT, "pY_stratifiedFDR_SRC_summary.csv"), row.names = FALSE)

cat("\n================ SRC pY-stratified FDR summary ================\n")
print(as.data.frame(summary_tbl), row.names = FALSE)
message("\nA1-alt (SRC) done.")
