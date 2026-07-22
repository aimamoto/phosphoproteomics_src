### A1-alt (PER-KINASE version) -- pY-STRATIFIED FDR sensitivity analysis
###
### Motivation (Option B):
###   The main script A1 annotates phospho residue type (pY/pT/pS) AFTER a
###   global DE analysis, in which BH FDR is applied over ALL tested peptides
###   (~14k). Because pTyr peptides are a small minority, that global multiple-
###   testing burden penalizes them heavily.
###
###   A1-alt does NOT refit the model, renormalize, or re-impute. It reuses the
###   EXACT SAME global limma fit (same raw p-values, same log2FC, same vsn +
###   bpca upstream) and only re-applies Benjamini-Hochberg WITHIN the pTyr
###   stratum. This is the classic "independent filtering / stratified FDR"
###   trick: presence of a pTyr modification is an a-priori, fixed property of
###   the peptide (independent of the test statistic under the null), so BH
###   restricted to that stratum remains valid.
###
###   Output is a SENSITIVITY LAYER meant to sit alongside the global numbers,
###   not replace them. Nothing downstream (substrate heatmap, phosphoMAP CSVs)
###   is modified.
###
### Significance rule (matches FragPipeAnalystR global calls, verified from the
### result_pep tables): p_adj < ALPHA AND |log2FC| > LFC.

library(tidyverse)

ALPHA <- 0.05   # adjusted-p cutoff (same as global)
LFC   <- 1      # |log2FC| cutoff (same as global)

dir250527 <- "/media/akira/argentee/proteome/260617_proteomics_curated_prashant"
mod_peptide_file <- "combined_modified_peptide.tsv"

dir00   <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
dirDEpk <- file.path(dir00, "DE_results_perKinase")
dirCONS <- file.path(dir00, "consensus_perKinase")

# ---- pY tagging source (identical logic to A1) ---------------------------
peptide_df <- read_tsv(file.path(dir250527, mod_peptide_file))
colnames(peptide_df) <- gsub(" ", "_", colnames(peptide_df))
peptide_df$Gene[peptide_df$Gene == "TTC26"]   <- "IFT56"
peptide_df$Gene[peptide_df$Gene == "C5orf51"] <- "RIMOC1"

pY_by_peptide <- peptide_df %>%
  filter(str_detect(Modified_Sequence, "Y\\[79\\.9663\\]")) %>%
  distinct(Peptide_Sequence) %>%
  mutate(pTyr = TRUE)

summary_rows <- list()

for (kinase in c("FYN", "HCK")) {

  message("Processing ", kinase)

  dirPAT <- file.path(dirCONS, "phospho_patterns_DE", kinase)
  if (!dir.exists(dirPAT)) dir.create(dirPAT, recursive = TRUE)

  de_file <- file.path(dirDEpk, paste0("DE_", kinase, "_bpca_vsn_50_result_pep.csv"))
  if (!file.exists(de_file)) { message("  Missing: ", de_file, " -- skipping"); next }

  de_pep <- read.csv(de_file) %>%
    left_join(pY_by_peptide, by = "Peptide_Sequence") %>%
    mutate(pTyr = replace_na(pTyr, FALSE))

  contrasts <- c(paste0(kinase, "_WT_vs_GFP"),
                 paste0(kinase, "_Del_vs_GFP"))

  # per-peptide pY output table (accumulated across contrasts)
  py_tab <- de_pep %>% filter(pTyr) %>%
    select(Peptide_Sequence, Protein_ID, Gene, Description)

  for (ct in contrasts) {
    pcol <- paste0(ct, "_p_val")
    acol <- paste0(ct, "_p_adj")
    dcol <- paste0(ct, "_diff")
    if (!all(c(pcol, acol, dcol) %in% names(de_pep))) {
      message("  Missing columns for ", ct, " -- skipping"); next
    }

    pval  <- de_pep[[pcol]]
    diff  <- de_pep[[dcol]]
    isPY  <- de_pep$pTyr

    # global significance (as shipped)
    global_padj <- de_pep[[acol]]
    global_sig  <- (global_padj < ALPHA) & (abs(diff) > LFC)
    global_sig[is.na(global_sig)] <- FALSE

    # pY-stratified BH: re-adjust ONLY the pY subset's raw p-values
    strat_padj <- rep(NA_real_, nrow(de_pep))
    strat_padj[isPY] <- p.adjust(pval[isPY], method = "BH")
    strat_sig <- (strat_padj < ALPHA) & (abs(diff) > LFC)
    strat_sig[is.na(strat_sig)] <- FALSE

    n_py_tested <- sum(isPY & !is.na(pval))
    n_global    <- sum(isPY & global_sig)
    n_strat     <- sum(isPY & strat_sig)
    n_rescued   <- sum(isPY & strat_sig & !global_sig)   # gained under stratified
    n_lost      <- sum(isPY & !strat_sig & global_sig)   # should be 0 (BH only relaxes)

    summary_rows[[paste(kinase, ct)]] <- tibble(
      kinase = kinase, contrast = ct,
      pY_tested = n_py_tested,
      pY_sig_globalFDR = n_global,
      pY_sig_stratFDR  = n_strat,
      gained_by_strat  = n_rescued,
      lost_by_strat    = n_lost
    )

    # attach this contrast's columns to the per-peptide pY table
    add <- de_pep %>% filter(pTyr) %>%
      transmute(Peptide_Sequence,
                !!paste0(ct, "_diff")            := diff[isPY],
                !!paste0(ct, "_p_val")           := pval[isPY],
                !!paste0(ct, "_padj_global")     := global_padj[isPY],
                !!paste0(ct, "_padj_stratPY")    := strat_padj[isPY],
                !!paste0(ct, "_sig_global")      := global_sig[isPY],
                !!paste0(ct, "_sig_stratPY")     := strat_sig[isPY])
    py_tab <- py_tab %>% left_join(add, by = "Peptide_Sequence")

    message(sprintf("  %s: pY tested=%d | sig global=%d -> strat=%d (gained %d)",
                    ct, n_py_tested, n_global, n_strat, n_rescued))
  }

  write.csv(py_tab,
            file.path(dirPAT, paste0("pY_stratifiedFDR_", kinase, "_peptides.csv")),
            row.names = FALSE)
}

summary_tbl <- bind_rows(summary_rows)
write.csv(summary_tbl,
          file.path(dirCONS, "phospho_patterns_DE", "pY_stratifiedFDR_summary.csv"),
          row.names = FALSE)

cat("\n================ pY-stratified FDR summary ================\n")
print(as.data.frame(summary_tbl), row.names = FALSE)
message("\nA1-alt done.")
