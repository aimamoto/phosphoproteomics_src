#################################################################
#### Per-cluster substrate OVERLAP: WT-significant vs Del-significant
####
#### Complements the 4b redistribution stats (which ask "what fraction
#### of each variant's total DE budget lands in this cluster?") with a
#### more direct question: "within this cluster, are WT and Del hitting
#### the SAME proteins/peptides, or different ones?"
####
#### For each kinase x level x cluster:
####   n_WT, n_Del        = significant counts (vs GFP) in this cluster
####   n_shared           = |WT_sig  Del_sig| (same feature significant
####                        in both contrasts)
####   n_WT_only, n_Del_only
####   jaccard            = n_shared / |WT_sig U Del_sig|
####   frac_WT_shared      = n_shared / n_WT   (how much of WT's set is
####                        also hit by Del -- "does Del replicate WT?")
####   frac_Del_shared     = n_shared / n_Del  (how much of Del's set is
####                        also hit by WT -- "is Del's activity a
####                        subset of WT's, or does it do something new?")
####
#### Interpretation guide:
####   high frac_WT_shared & high frac_Del_shared  -> shared/co-regulated
####      cluster (expect a flat direct Del_vs_WT volcano here)
####   high frac_WT_shared & low  frac_Del_shared   -> WT-exclusive cluster
####      (Del fails to replicate WT here; expect a WIDE, significant
####      direct Del_vs_WT volcano for these proteins, e.g. HCK protein K5)
####   low  frac_WT_shared & high frac_Del_shared    -> Del does something
####      WT does not (true gain of novel targets -- check this carefully,
####      it is the strongest "altered specificity" claim if it holds up)
#################################################################

library(dplyr)
library(tidyr)

dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
clustering_distance <- "pearson"
dirK <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))

kinases    <- c("FYN", "HCK")
result_tag <- "bpca_vsn_50"     # matches the 3a output tag "..._Kclust_{pep,pro}"
## SCOPE: bpca_vsn_50 ONLY, by design (see 3a/3b) -- man_vsn_50 is not
## analyzed downstream of clustering.
levels_    <- c(pep = "Peptide_Sequence", pro = "Protein_ID")

out_dir <- file.path(dirK, "substrate_overlap")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

all_summaries <- list()

for (kinase in kinases) {

  col_WT  <- paste0(kinase, "_WT_vs_GFP_significant")
  col_Del <- paste0(kinase, "_Del_vs_GFP_significant")

  for (lvl in names(levels_)) {
    id_col <- levels_[[lvl]]

    de_file <- file.path(dirK, "DE_by_Kclusters", kinase,
                         paste0("DE_", kinase, "_", result_tag, "_Kclust_", lvl, ".csv"))
    if (!file.exists(de_file)) {
      message("Missing: ", de_file, " -- skipping ", kinase, " ", lvl); next
    }

    df <- read.csv(de_file)
    if (!all(c(col_WT, col_Del, "Cluster", id_col) %in% names(df))) {
      message("  Missing expected columns in ", basename(de_file),
              " -- skipping ", kinase, " ", lvl); next
    }

    # Coerce to a clean logical vector regardless of how TRUE/FALSE/NA were
    # stored on read (e.g. "TRUE"/"FALSE" strings, NA). %in% TRUE is
    # vectorized and NA-safe (NA %in% TRUE is FALSE), unlike isTRUE().
    df[[col_WT]]  <- df[[col_WT]]  %in% TRUE
    df[[col_Del]] <- df[[col_Del]] %in% TRUE

    result <- df %>%
      group_by(Cluster) %>%
      summarise(
        n_WT       = sum(.data[[col_WT]],  na.rm = TRUE),
        n_Del      = sum(.data[[col_Del]], na.rm = TRUE),
        n_shared   = sum(.data[[col_WT]] & .data[[col_Del]], na.rm = TRUE),
        n_WT_only  = sum(.data[[col_WT]]  & !.data[[col_Del]], na.rm = TRUE),
        n_Del_only = sum(.data[[col_Del]] & !.data[[col_WT]], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        n_union         = n_WT_only + n_Del_only + n_shared,
        jaccard         = ifelse(n_union > 0, n_shared / n_union, NA_real_),
        frac_WT_shared  = ifelse(n_WT  > 0, n_shared / n_WT,  NA_real_),
        frac_Del_shared = ifelse(n_Del > 0, n_shared / n_Del, NA_real_),
        Kinase = kinase,
        Level  = lvl
      ) %>%
      relocate(Kinase, Level, .before = Cluster)

    write.csv(result, file.path(out_dir, paste0(kinase, "_", lvl, "_cluster_overlap.csv")),
              row.names = FALSE)
    all_summaries[[paste(kinase, lvl)]] <- result

    message(kinase, " ", lvl, ": ", nrow(result), " clusters summarized")
  }
}

combined <- bind_rows(all_summaries)
write.csv(combined, file.path(out_dir, "all_cluster_overlap_summary.csv"), row.names = FALSE)
print(combined)
message("Substrate overlap tables written -> ", out_dir)
