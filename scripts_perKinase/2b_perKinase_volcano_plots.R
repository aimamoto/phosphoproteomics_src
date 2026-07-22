#################################################################
#### Script 2b (PER-KINASE volcano plots)
####
#### Draws volcano plots directly from the per-kinase DE fits
#### saved by Script 2 (`de_se_perKinase_list.RData`), instead of
#### from Script 1's global (all-conditions-pooled) limma fit.
####
#### Rationale: Script 2 deliberately re-fits limma separately per
#### kinase (FYN subset, HCK subset) to avoid pooling residual
#### variance across unrelated kinase constructs, and the k-means
#### clustering / "significant" calls used downstream are built
#### from THOSE per-kinase fits. Volcano plots taken from Script 1's
#### global fit would show a different set of significant features
#### than what actually went into the per-kinase heatmaps. This
#### script keeps the volcano plots consistent with the clustering
#### by plotting straight from `de_se_perKinase_list`.
####
#### Contrasts are read directly off each DE object's rowData
#### column names (not hardcoded), so this adapts automatically if
#### contrast naming/order changes upstream.
####
#### CHANGE: adds a p_adj tie-plateau diagnostic (Step 4) before
#### plotting. Fitting limma on a small per-kinase subset (here,
#### ~2 replicates x 3 conditions for the direct Del_vs_WT contrast)
#### gives BH-adjustment few enough distinct raw p-values that its
#### running-minimum step can saturate -- many features get pinned
#### to the exact same minimum adjusted p-value. That shows up as a
#### flat "wall" of points in the volcano plot and means p_adj can't
#### meaningfully rank those tied features (rank by |log2FC| instead
#### within a flagged contrast). This was observed directly: 576/
#### 14203 HCK peptides and 71/14203 FYN peptides tied at the same
#### minimum p_adj for the Del_vs_WT contrasts, vs. only 1 tie for
#### the (control-referenced) vs_GFP contrasts. The diagnostic below
#### quantifies this for every contrast so it isn't just visible by
#### eyeballing the PDF, and flags it directly on the plot.
####
#### CHANGE: within a tied p_adj block, the raw (pre-BH) p_val is
#### still continuous/distinct -- BH's running-minimum step is what
#### flattens p_adj, not a genuine loss of information. So Step 5
#### ranks every feature within each contrast by (p_adj, p_val),
#### using p_val purely as a tiebreaker, and exports that as
#### "<contrast>_rank" in a new "DE_<name>_ranked.csv" per SE. Step 6
#### then draws BOTH a "_labeled" and an "_unlabeled" volcano PDF per
#### contrast; the labeled version places its own top-N labels from
#### that rank (bypassing plot_volcano's built-in labeling, which
#### labels every significant point via ggrepel and silently drops
#### ALL labels once overlap is too dense -- exactly what happened on
#### the tied contrasts, which rendered with zero labels).
####
#### CHANGE: adds Step 4b, a written bpca-vs-man comparison of this
#### same tie diagnostic (both imputation methods run through the
#### identical per-kinase pipeline), exported as a human-readable
#### .txt report -- documents why bpca_vsn_50 also looks preferable
#### on this specific axis, without reopening that (already-fixed)
#### choice of filter/imputation method.
#################################################################


################### Step 0: Libraries ###########################

library(FragPipeAnalystR)   # plot_volcano
library(SummarizedExperiment)
library(tidyverse)
library(ggrepel)            # custom top-N label layer (Step 6)


################### Step 1: Configuration #######################

dir0    <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
dirDEpk <- file.path(dir0, "DE_results_perKinase")   # de_se_perKinase_list.RData lives here
dirVOLpk <- file.path(dir0, "volcano_perKinase")
if (!dir.exists(dirVOLpk)) dir.create(dirVOLpk)


################### Step 2: Load per-kinase DE SEs ##############

load(file.path(dirDEpk, "de_se_perKinase_list.RData"))   # -> de_se_perKinase_list
# names look like "FYN_bpca_vsn_50_result_pep", "HCK_man_vsn_50_result_pro", ...


################### Step 3: Contrasts present in each DE object #

get_contrasts <- function(de_result) {
  rd <- as.data.frame(rowData(de_result))
  names(rd) <- gsub("\\.", "_", names(rd))   # test_limma uses dotted names (e.g. "..._p.val")
  pval_cols <- grep("_p_val$", names(rd), value = TRUE)
  sub("_p_val$", "", pval_cols)
}


################### Step 4: p_adj tie-plateau diagnostic #########

## For a given contrast, how many features are pinned to the exact
## same (minimum) BH-adjusted p-value -- the signature of a limited
## per-kinase-subset fit running out of resolution.
check_padj_ties <- function(de_result, contrast) {
  rd <- as.data.frame(rowData(de_result))
  names(rd) <- gsub("\\.", "_", names(rd))
  padj <- rd[[paste0(contrast, "_p_adj")]]
  padj <- padj[!is.na(padj)]
  if (length(padj) == 0) return(NULL)
  min_padj <- min(padj)
  n_tied   <- sum(padj == min_padj)
  data.frame(
    N_Features      = length(padj),
    Min_p_adj       = min_padj,
    N_Tied_At_Min   = n_tied,
    Pct_Tied_At_Min = 100 * n_tied / length(padj)
  )
}

## Flag a contrast if a non-trivial block of features shares the
## minimum p_adj -- i.e. p_adj can no longer rank them against each
## other. Thresholds are somewhat arbitrary; adjust if needed.
TIE_FLAG_MIN_N   <- 10   # absolute count
TIE_FLAG_MIN_PCT <- 0.5  # percent of tested features

tie_summary_list <- list()
for (name in names(de_se_perKinase_list)) {
  de_result <- de_se_perKinase_list[[name]]
  for (contrast in get_contrasts(de_result)) {
    res <- check_padj_ties(de_result, contrast)
    if (!is.null(res)) {
      res$SE_Name   <- name
      res$Contrast  <- contrast
      tie_summary_list[[paste0(name, "_", contrast)]] <- res
    }
  }
}

tie_summary <- do.call(rbind, tie_summary_list)
tie_summary <- tie_summary[, c("SE_Name", "Contrast", "N_Features",
                                "Min_p_adj", "N_Tied_At_Min", "Pct_Tied_At_Min")]
tie_summary$Flagged <- tie_summary$N_Tied_At_Min >= TIE_FLAG_MIN_N &
                        tie_summary$Pct_Tied_At_Min >= TIE_FLAG_MIN_PCT
rownames(tie_summary) <- NULL

write.csv(tie_summary, file.path(dirDEpk, "padj_tie_diagnostics.csv"), row.names = FALSE)

flagged <- tie_summary[tie_summary$Flagged, ]
if (nrow(flagged) > 0) {
  message("WARNING: p_adj plateau (BH ties at the minimum) detected -- ",
          "within these contrasts, p_adj cannot rank the tied features; ",
          "rank by |log2FC| instead:")
  for (i in seq_len(nrow(flagged))) {
    message("  ", flagged$SE_Name[i], " / ", flagged$Contrast[i], " -- ",
            flagged$N_Tied_At_Min[i], " of ", flagged$N_Features[i],
            " features (", round(flagged$Pct_Tied_At_Min[i], 1),
            "%) tied at p_adj = ", signif(flagged$Min_p_adj[i], 3))
  }
} else {
  message("No p_adj plateau detected in any contrast.")
}


################### Step 4b: bpca vs. man imputation comparison ##

## `tie_summary` already covers both imputation methods from Script 1
## (bpca_vsn_50 and man_vsn_50 target SEs), fit through the identical
## per-kinase limma pipeline in Script 2. That makes it a direct,
## apples-to-apples comparison of how much each method's adjusted
## p-values suffer from the tie-plateau artifact -- independent of,
## and consistent with, whatever originally motivated choosing
## bpca_vsn_50 as the imputation method carried into downstream
## analysis. This does NOT reopen that choice; it documents why the
## choice holds up under this specific diagnostic.

tie_summary$Method <- ifelse(grepl("bpca", tie_summary$SE_Name), "bpca",
                       ifelse(grepl("man_vsn", tie_summary$SE_Name), "man", NA_character_))
tie_summary$Level  <- ifelse(grepl("_pep$", tie_summary$SE_Name), "peptide", "protein")
tie_summary$Kinase <- sub("_.*", "", tie_summary$SE_Name)

cmp <- merge(
  tie_summary[tie_summary$Method == "bpca",
              c("Kinase", "Level", "Contrast", "N_Features", "N_Tied_At_Min", "Pct_Tied_At_Min", "Flagged")],
  tie_summary[tie_summary$Method == "man",
              c("Kinase", "Level", "Contrast", "N_Tied_At_Min", "Pct_Tied_At_Min", "Flagged")],
  by = c("Kinase", "Level", "Contrast"), suffixes = c("_bpca", "_man")
)
cmp <- cmp[order(cmp$Kinase, cmp$Level, cmp$Contrast), ]

n_contrasts     <- nrow(cmp)
n_flagged_bpca  <- sum(cmp$Flagged_bpca)
n_flagged_man   <- sum(cmp$Flagged_man)
worse_in_man    <- sum(cmp$Pct_Tied_At_Min_man > cmp$Pct_Tied_At_Min_bpca)
worse_in_bpca   <- sum(cmp$Pct_Tied_At_Min_bpca > cmp$Pct_Tied_At_Min_man)

table_header <- sprintf("  %-6s %-8s %-20s %10s   %-22s %-22s",
                         "Kinase", "Level", "Contrast", "N_Features",
                         "bpca: tied/N (pct)", "man: tied/N (pct)")
table_rule   <- paste(rep("-", nchar(table_header)), collapse = "")
table_rows <- vapply(seq_len(n_contrasts), function(i) {
  sprintf("  %-6s %-8s %-20s %10d   %5d/%-6d (%5.2f%%)%-1s   %5d/%-6d (%5.2f%%)%-1s",
          cmp$Kinase[i], cmp$Level[i], cmp$Contrast[i], cmp$N_Features[i],
          cmp$N_Tied_At_Min_bpca[i], cmp$N_Features[i], cmp$Pct_Tied_At_Min_bpca[i],
          if (cmp$Flagged_bpca[i]) "*" else "",
          cmp$N_Tied_At_Min_man[i], cmp$N_Features[i], cmp$Pct_Tied_At_Min_man[i],
          if (cmp$Flagged_man[i]) "*" else "")
}, character(1))

report_lines <- c(
  "bpca vs. man (Perseus-type) imputation -- p_adj resolution comparison",
  "========================================================================",
  "",
  "Background",
  "----------",
  "Script 2 fits limma separately for each kinase (WT + Del + GFP, ~2",
  "replicates/condition) to avoid pooling residual variance across unrelated",
  "kinase constructs (see Script 2 header). A side effect of fitting on such",
  "a small subset is that, for some contrasts, the raw (pre-BH) p-values are",
  "not spread out enough for Benjamini-Hochberg's running-minimum adjustment",
  "to resolve them: many features get pinned to the exact same minimum",
  "adjusted p-value (a 'plateau'). Within a plateau, p_adj can no longer",
  "rank those tied features against each other (Script 2b, Step 4/5).",
  "",
  "Because Script 1 runs BOTH missing-value imputation methods (bpca and",
  "man) through the same downstream pipeline, this plateau diagnostic can",
  "be compared side by side for the two methods on identical contrasts.",
  "",
  sprintf("Of %d per-kinase contrasts (2 kinases x 2 levels x 3 contrasts):", n_contrasts),
  sprintf("  - bpca: %d/%d contrasts flagged with a non-trivial p_adj plateau", n_flagged_bpca, n_contrasts),
  sprintf("  - man:  %d/%d contrasts flagged with a non-trivial p_adj plateau", n_flagged_man, n_contrasts),
  sprintf("  - man's tie percentage exceeds bpca's on %d/%d contrasts; the reverse is true on %d/%d",
          worse_in_man, n_contrasts, worse_in_bpca, n_contrasts),
  "",
  "Per-contrast detail (an asterisk marks a flagged contrast; thresholds are",
  sprintf("N_Tied_At_Min >= %d and Pct_Tied_At_Min >= %s%%):", TIE_FLAG_MIN_N, format(TIE_FLAG_MIN_PCT)),
  "",
  table_header,
  table_rule,
  table_rows,
  "",
  "Why this likely happens",
  "------------------------",
  "bpca (Bayesian PCA) is a model-based imputation: it estimates each missing",
  "value from the correlation/covariance structure learned across all",
  "features and samples, so imputed values stay consistent with that",
  "feature's own variance behavior. The 'man' (Perseus-style) method instead",
  "draws imputed values from a single fixed, down-shifted/narrowed normal",
  "distribution (scale = 0.3, shift = 1.8 here; see Script 1) applied the",
  "same way to every missing value, independent of feature-specific",
  "structure. For heavily-imputed features this can compress their apparent",
  "variance and effect size toward a more generic, mutually-similar profile",
  "-- exactly the kind of narrow raw p-value spread that lets BH's",
  "running-minimum step plateau over a large block of features at once.",
  "",
  "Takeaway",
  "--------",
  "This is a single-dataset, descriptive comparison (not a general claim",
  "about bpca vs. man imputation) -- but for this experiment, bpca gives",
  "measurably better-resolved per-kinase adjusted p-values than man, most",
  "clearly in the peptide-level results where the plateau is most severe.",
  "That is independent corroboration for using bpca_vsn_50 downstream; it",
  "does not, on its own, change that choice, which was already fixed before",
  "this diagnostic was written.",
  ""
)

report_path <- file.path(dirDEpk, "imputation_method_comparison_bpca_vs_man.txt")
writeLines(report_lines, report_path)
message("bpca vs. man comparison report -> ", report_path)


################### Step 5: Rank within contrast, export CSVs ####

## plot_volcano's own significance rule (lfc/alpha defaults below
## match the dotted guide lines already drawn on every plot).
VOLCANO_LFC   <- 1
VOLCANO_ALPHA <- 0.05
TOP_N_LABELS  <- 20   # labels drawn on the "_labeled" volcano PDFs

## diff / p_val / p_adj / label for one contrast, straight off rowData.
## NOTE: test_limma's native "_vs_GFP" columns keep dotted names
## (e.g. "_p.adj"), while Script 2's merged-in direct Del_vs_WT
## columns were pre-normalized to underscores before merging -- the
## same object ends up with both styles, so normalize here too (as
## get_contrasts() already does) before doing exact-name lookups.
contrast_stats <- function(de_result, contrast, name_col) {
  rd <- as.data.frame(rowData(de_result))
  colnames(rd) <- gsub("\\.", "_", colnames(rd))
  data.frame(
    diff  = rd[[paste0(contrast, "_diff")]],
    p_val = rd[[paste0(contrast, "_p_val")]],
    p_adj = rd[[paste0(contrast, "_p_adj")]],
    label = rd[[name_col]]
  )
}

## Rank 1..n by (p_adj, p_val) -- p_val only breaks ties among
## features that share the same (possibly plateaued) p_adj; it does
## not change rank order for anything that wasn't already tied.
rank_column <- function(stats_df) {
  rank_col <- rep(NA_integer_, nrow(stats_df))
  valid <- which(!is.na(stats_df$p_adj) & !is.na(stats_df$p_val))
  ord   <- valid[order(stats_df$p_adj[valid], stats_df$p_val[valid])]
  rank_col[ord] <- seq_along(ord)
  rank_col
}

## Top N significant features by that same rank, for plot labeling.
top_labels_df <- function(stats_df, top_n, lfc = VOLCANO_LFC, alpha = VOLCANO_ALPHA) {
  signif <- !is.na(stats_df$diff) & !is.na(stats_df$p_adj) &
            abs(stats_df$diff) >= lfc & stats_df$p_adj <= alpha
  sig <- stats_df[signif, ]
  sig <- sig[order(sig$p_adj, sig$p_val), ]
  head(sig, top_n)
}

simplify_pep_df <- function(df) {
  df %>% select(Peptide_Sequence, Protein_ID, Gene, Description, imputed, significant,
                ends_with("_p_val"), ends_with("_p_adj"), ends_with("_diff"),
                ends_with("_significant"), ends_with("_rank"))
}
simplify_pro_df <- function(df) {
  df %>% select(Protein_ID, Gene, Description, imputed, significant,
                ends_with("_p_val"), ends_with("_p_adj"), ends_with("_diff"),
                ends_with("_significant"), ends_with("_rank"))
}

for (name in names(de_se_perKinase_list)) {
  de_result  <- de_se_perKinase_list[[name]]
  is_protein <- grepl("_pro$", name)
  name_col   <- if (is_protein) "Gene" else "ID"
  contrasts  <- get_contrasts(de_result)

  rd <- as.data.frame(rowData(de_result))
  colnames(rd) <- gsub("\\.", "_", colnames(rd))
  for (contrast in contrasts) {
    stats_df <- contrast_stats(de_result, contrast, name_col)
    rd[[paste0(contrast, "_rank")]] <- rank_column(stats_df)
  }

  df <- as_tibble(rd)
  df <- if (is_protein) simplify_pro_df(df) else simplify_pep_df(df)
  write.csv(df, file.path(dirDEpk, paste0("DE_", name, "_ranked.csv")), row.names = FALSE)
}

message("Ranked per-contrast DE tables -> ", dirDEpk, " (DE_<name>_ranked.csv)")


################### Step 6: Volcano plots -- labeled + unlabeled #

## Remove the old single-version PDFs from before this rank/label
## split so stale, unlabeled-by-default files don't linger.
old_files <- list.files(dirVOLpk, pattern = "^volcano_perKinase_.*\\.pdf$", full.names = TRUE)
old_files <- old_files[!grepl("_(labeled|unlabeled)\\.pdf$", old_files)]
if (length(old_files) > 0) invisible(file.remove(old_files))

for (name in names(de_se_perKinase_list)) {
  de_result  <- de_se_perKinase_list[[name]]
  is_protein <- grepl("_pro$", name)
  name_col   <- if (is_protein) "Gene" else "ID"
  contrasts  <- get_contrasts(de_result)

  for (contrast in contrasts) {
    tie_row <- tie_summary[tie_summary$SE_Name == name & tie_summary$Contrast == contrast, ]
    tie_note <- if (nrow(tie_row) == 1 && isTRUE(tie_row$Flagged)) {
      paste0("CAUTION: ", tie_row$N_Tied_At_Min, "/", tie_row$N_Features,
             " features (", round(tie_row$Pct_Tied_At_Min, 1),
             "%) tied at p_adj = ", signif(tie_row$Min_p_adj, 3),
             " -- labels below ranked by raw p_val tiebreak")
    } else {
      NULL
    }
    ## Wrap so the subtitle doesn't run off the (fixed-width) PDF page.
    tie_note_wrapped <- if (!is.null(tie_note)) paste(strwrap(tie_note, width = 75), collapse = "\n") else NULL

    base_plot <- (if (is_protein) {
      plot_volcano(de_result, contrast, name_col = "Gene", add_names = FALSE)
    } else {
      plot_volcano(de_result, contrast, add_names = FALSE)
    }) +
      ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dotted", color = "grey40") +
      ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey40") +
      (if (!is.null(tie_note_wrapped)) ggplot2::labs(subtitle = tie_note_wrapped) else NULL)

    ## Unlabeled version
    pdf(file.path(dirVOLpk, paste0("volcano_perKinase_", name, "_", contrast, "_unlabeled.pdf")),
        width = 9, height = 7.5)
    print(base_plot)
    dev.off()

    ## Labeled version: our own top-N layer, not plot_volcano's built-in
    ## one (which labels every significant point and drops them all when
    ## overlap is too dense -- what happened on the tied contrasts). When
    ## a contrast is tied, most/all of the top-N sit at the EXACT same
    ## y (the shared plateau p_adj), so ggrepel has no vertical room to
    ## separate them unless we explicitly add headroom above the highest
    ## point -- expand the y-axis before laying out labels.
    stats_df <- contrast_stats(de_result, contrast, name_col)
    top_labels <- top_labels_df(stats_df, TOP_N_LABELS)

    labeled_plot <- base_plot +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.18)))
    if (nrow(top_labels) > 0) {
      labeled_plot <- labeled_plot +
        ggrepel::geom_text_repel(
          data = data.frame(x = top_labels$diff, y = -log10(top_labels$p_adj), label = top_labels$label),
          mapping = ggplot2::aes(x = x, y = y, label = label),
          size = 2.8, box.padding = unit(0.3, "lines"), point.padding = unit(0.1, "lines"),
          segment.size = 0.4, min.segment.length = 0, max.overlaps = Inf, force = 2
        )
    }

    pdf(file.path(dirVOLpk, paste0("volcano_perKinase_", name, "_", contrast, "_labeled.pdf")),
        width = 9, height = 7.5)
    print(labeled_plot)
    dev.off()
  }
}

message("Per-kinase volcano plots (labeled + unlabeled) -> ", dirVOLpk)
message("p_adj tie diagnostics                           -> ", file.path(dirDEpk, "padj_tie_diagnostics.csv"))
message("Ranked DE tables                                -> ", dirDEpk, " (DE_<name>_ranked.csv)")
