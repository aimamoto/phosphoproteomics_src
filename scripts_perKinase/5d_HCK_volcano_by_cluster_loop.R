#################################################################
#### Volcano plots for HCK, looped over EVERY cluster, both levels
#### (replaces the single-cluster 5d1_proK4 / 5d2_pepK5 scripts)
####
#### Why a loop instead of one target cluster: for SRC, the variant's
#### (P8E2) DE proteins were concentrated in essentially one cluster,
#### so a single hand-picked cluster (K4) was a reasonable summary.
#### For HCK, Del's DE features are spread across several clusters at
#### both levels (see HCK_proteins/peptides_percluster_enrichment.csv:
#### proteins K1/K3/K4 all carry substantial Del counts; peptides K2
#### and K5 both do). Picking one cluster would under-represent HCK's
#### redistribution pattern, so this script plots all of them and lets
#### you see the full picture; the per-cluster stats CSV tells you
#### which ones are Del-enriched / WT-enriched / shared so you know
#### which plots matter most for the figure.
####
#### NOTE ON CONTRASTS: script 2 (route B) now also computes the direct
#### HCK_Del_vs_HCK_WT contrast from the same 6-sample per-kinase fit used
#### for the two GFP-referenced contrasts, so all three volcano panels per
#### cluster share one consistent variance estimate.
####
#### SCOPE: bpca_vsn_50 ONLY. Per the manuscript's established criterion
#### (bpca chosen as the most stringent imputation/filter combination by
#### DE protein/peptide counts, as already stated for the SRC analysis),
#### every downstream script from 3a onward analyzes bpca_vsn_50
#### exclusively. man_vsn_50 clustering/heatmaps are still generated in
#### script 2 as an imputation-method sensitivity check, but are not
#### carried into stats, enrichment, or these volcano plots.
#### de_se_perKinase_list.RData contains BOTH bpca_vsn_50 and man_vsn_50
#### entries (script 2 runs both) -- the name filter below explicitly
#### requires "bpca_vsn_50" so man entries are never picked up here, even
#### though they share the same "_pro"/"_pep" suffix.
#################################################################

library(FragPipeAnalystR)
library(SummarizedExperiment)
library(tidyverse)
library(ggplot2)

# 2. Directories
dir0    <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
clustering_distance <- "pearson"
dirDEpk <- file.path(dir0, "DE_results_perKinase")
dirK    <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))
dirVOL  <- file.path(dir0, "volcano_HCK_by_cluster")
if (!dir.exists(dirVOL)) dir.create(dirVOL)

# 3. Load the per-kinase DE SummarizedExperiments (from script 2)
load(file.path(dirDEpk, "de_se_perKinase_list.RData"))   # -> de_se_perKinase_list

# 4. Target parameters
kinase        <- "HCK"
contrast_set1 <- c(paste0(kinase, "_WT_vs_GFP"),
                   paste0(kinase, "_Del_vs_GFP"),
                   paste0(kinase, "_Del_vs_", kinase, "_WT"))   # now available (script 2, route B):
                                                                # same 6-sample per-kinase fit as the
                                                                # two GFP-referenced contrasts above

## Skip clusters with too few features for a meaningful volcano
## (e.g. protein K5 has only 2 Del features; peptide K6 has 0).
## This does not hide biology -- those clusters are already flagged in
## the percluster_enrichment CSVs and are better read as a bar/count,
## not a volcano.
min_features <- 5

# 5. Process and plot -- both protein and peptide HCK entries, all clusters
for (name in names(de_se_perKinase_list)) {

  # SCOPE FIX: require "bpca_vsn_50" explicitly. The previous wildcard
  # ("^HCK_.*_(pro|pep)$") also matched "HCK_man_vsn_50_result_pro/pep",
  # silently generating man_vsn_50 volcano plots too -- not the intended
  # scope (see header note).
  is_hck_level <- grepl(paste0("^", kinase, "_bpca_vsn_50_result_(pro|pep)$"), name)
  if (!is_hck_level) next

  level <- ifelse(grepl("_pro$", name), "protein", "peptide")
  message("Processing ", level, " DE results: ", name)

  cluster_file <- file.path(dirK, paste0("clusters_", name, ".csv"))
  if (!file.exists(cluster_file)) {
    message("  -> Cluster file not found. Skipping: ", cluster_file); next
  }

  cluster_df <- readr::read_csv(cluster_file, show_col_types = FALSE)
  se_obj     <- de_se_perKinase_list[[name]]

  clusters_present <- sort(unique(cluster_df$Cluster))

  for (target_cluster in clusters_present) {

    target_features <- cluster_df %>%
      dplyr::filter(Cluster == target_cluster) %>%
      dplyr::pull(Feature)

    if (length(target_features) < min_features) {
      message("  -> Cluster ", target_cluster, ": only ", length(target_features),
              " feature(s), skipping (min_features = ", min_features, ")")
      next
    }

    se_sub <- se_obj[rownames(se_obj) %in% target_features, ]

    out_dir <- file.path(dirVOL, level, paste0("Cluster", target_cluster))
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

    message("  -> Cluster ", target_cluster, ": ", nrow(se_sub), " ", level, "s")

    for (contrast in contrast_set1) {
      filename <- paste0("volcano_", name, "_Cluster", target_cluster, "_", contrast, ".pdf")
      filepath <- file.path(out_dir, filename)

      tryCatch({
        pdf(filepath)
        p <- plot_volcano(se_sub, contrast, name_col = "Gene") +
          ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dotted", color = "grey40") +
          ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey40") +
          ggplot2::labs(title = paste(name, "| Cluster", target_cluster, "|", contrast)) +
          ggplot2::theme_bw(base_size = 14) +
          ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 12),
            panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank(),
            legend.position = "none"
          )
        print(p)
        dev.off()
      }, error = function(e) {
        message("    -> Error plotting ", contrast, ": ", e$message)
        dev.off()
      })
    }
  }
}

message("HCK per-cluster volcano plot generation complete. Output -> ", dirVOL)
