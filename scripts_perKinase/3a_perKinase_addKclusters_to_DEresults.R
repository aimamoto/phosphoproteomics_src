#################
# Script 3a (PER-KINASE version)
# Annotate each kinase's significant DE features with their K-means
# cluster number, and split the DE table by cluster.
#
# Reads the per-kinase outputs from the per-kinase script 2:
#   DE tables : DE_results_perKinase/DE_<kinase>_bpca_vsn_50_result_{pep,pro}.csv
#   clusters  : Kclust_perKinase/clusters_<kinase>_bpca_vsn_50_result_{pep,pro}.csv
# Writes per-kinase, cluster-annotated and cluster-split tables.
#################

dir0    <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"

## Must match script 2's clustering_distance (selects the right output folder)
clustering_distance <- "pearson"
dirDEpk <- file.path(dir0, "DE_results_perKinase")                       # per-kinase DE tables (from script 2)
dirK    <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))  # per-kinase cluster CSVs (from script 2)

kinases    <- c("FYN", "HCK")
result_tag <- "bpca_vsn_50_result"     # which SE result to use
                                       # SCOPE: bpca_vsn_50 ONLY, by design. Per the
                                       # manuscript's established criterion (bpca chosen
                                       # as the most stringent imputation/filter
                                       # combination by DE protein/peptide counts, as
                                       # already stated for the SRC analysis), every
                                       # script from 3a onward uses bpca_vsn_50
                                       # exclusively. man_vsn_50 clustering/heatmaps are
                                       # still produced by script 2 as an imputation-
                                       # method sensitivity check, but are not carried
                                       # any further.
k_max      <- 7                         # upper bound on cluster index to scan;
                                        # safe even when a kinase has fewer (empty ones are skipped)

for (kinase in kinases) {

  ## ---- File names for this kinase ----
  DE_files <- c(
    file.path(dirDEpk, paste0("DE_", kinase, "_", result_tag, "_pep.csv")),
    file.path(dirDEpk, paste0("DE_", kinase, "_", result_tag, "_pro.csv"))
  )
  Kclust_files <- c(
    file.path(dirK, paste0("clusters_", kinase, "_", result_tag, "_pep.csv")),
    file.path(dirK, paste0("clusters_", kinase, "_", result_tag, "_pro.csv"))
  )

  ## ---- Read DE, drop p_val columns, keep significant rows ----
  dfDE_list <- lapply(DE_files, read.csv)
  dfDE_list <- lapply(dfDE_list, function(df) df[ , !grepl("_p_val$", names(df))])
  dfDE_list_sig <- lapply(dfDE_list, function(df) df[df$significant == TRUE, ])

  ## ---- Read clusters ----
  dfKclust_list <- lapply(Kclust_files, read.csv)

  # Peptide Feature is "ProteinID_SEQUENCE"; strip the leading ProteinID_
  dfKclust_list[[1]]$Feature <- gsub(".*?_", "", dfKclust_list[[1]]$Feature)

  ## ---- Merge cluster numbers onto significant DE rows ----
  # Peptides: match on Peptide_Sequence
  dfDE_list_sig[[1]] <- merge(
    dfDE_list_sig[[1]],
    dfKclust_list[[1]][, c("Feature", "Cluster")],
    by.x = "Peptide_Sequence", by.y = "Feature", all.x = TRUE
  )
  # Proteins: match on Protein_ID
  dfDE_list_sig[[2]] <- merge(
    dfDE_list_sig[[2]],
    dfKclust_list[[2]][, c("Feature", "Cluster")],
    by.x = "Protein_ID", by.y = "Feature", all.x = TRUE
  )

  names(dfDE_list_sig) <- c(
    paste0("DE_", kinase, "_bpca_vsn_50_Kclust_pep"),
    paste0("DE_", kinase, "_bpca_vsn_50_Kclust_pro")
  )

  ## ---- Split each DE table by cluster ----
  cluster_split_list <- list()
  for (name in names(dfDE_list_sig)) {
    df <- dfDE_list_sig[[name]]
    prefix <- if (grepl("pep", name)) paste0(kinase, "_pepK") else paste0(kinase, "_proK")
    for (k in 1:k_max) {
      df_k <- df[df$Cluster == k, ]
      if (nrow(df_k) > 0) cluster_split_list[[paste0(prefix, k)]] <- df_k
    }
  }

  ## ---- Output (per-kinase subfolder) ----
  dirOUT <- file.path(dirK, "DE_by_Kclusters", kinase)
  if (!dir.exists(dirOUT)) dir.create(dirOUT, recursive = TRUE)

  Map(function(df, name) {
    write.csv(df, file.path(dirOUT, paste0(name, ".csv")), row.names = FALSE)
  }, dfDE_list_sig, names(dfDE_list_sig))

  Map(function(df, name) {
    write.csv(df, file.path(dirOUT, paste0(name, ".csv")), row.names = FALSE)
  }, cluster_split_list, names(cluster_split_list))

  message("3a done for ", kinase, " -> ", dirOUT)
}
