### Expand ENTREZ geneIDs in the HCK simplified-GO enrichment tables to
### gene SYMBOL + GENENAME (adapted from SRC script 5b).
###
### SCOPE: bpca_vsn_50 ONLY, inherited from 5a2's protein-level (bpca)
### enrichment output -- man_vsn_50 was never enriched, so nothing to
### expand here for it.

library(org.Hs.eg.db)
library(AnnotationDbi)

dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
clustering_distance <- "pearson"
kinase <- "HCK"

dirK    <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))
dirIN   <- file.path(dirK, paste0("enrich_by_kClusters_", kinase, "_WTvsDel"))
dirOUT  <- file.path(dirK, paste0("GO_geneSymbols_", kinase, "_WTvsDel"))
if (!dir.exists(dirOUT)) dir.create(dirOUT)

# Simplified GO tables (BP/CC/MF), for both WT and Del sides
file_pattern <- "compareCluster_simpleGO_(BP|CC|MF)_(WT|Del)\\.csv$"
target_files <- list.files(dirIN, pattern = file_pattern, full.names = TRUE)

extract_gene_info <- function(df, geneID_col, cluster_col, description_col) {
  results <- list()
  for (i in seq_len(nrow(df))) {
    gene_ids     <- unlist(strsplit(df[i, geneID_col], "/"))
    gene_symbols <- mapIds(org.Hs.eg.db, keys = gene_ids, column = "SYMBOL",
                           keytype = "ENTREZID", multiVals = "first")
    gene_names   <- mapIds(org.Hs.eg.db, keys = gene_ids, column = "GENENAME",
                           keytype = "ENTREZID", multiVals = "first")
    results[[i]] <- data.frame(
      Cluster     = df[i, cluster_col],
      Description = df[i, description_col],
      geneID      = gene_ids,
      geneSymbol  = gene_symbols,
      geneName    = gene_names
    )
  }
  do.call(rbind, results)
}

for (file in target_files) {
  df <- read.csv(file)
  if (nrow(df) == 0) { message("empty: ", basename(file)); next }
  new_df <- extract_gene_info(df, "geneID", "Cluster", "Description")
  out_file <- file.path(dirOUT, sub("\\.csv$", "_by_Symbol.csv", basename(file)))
  write.csv(new_df, out_file, row.names = FALSE)
}

message("Gene-symbol tables written -> ", dirOUT)
