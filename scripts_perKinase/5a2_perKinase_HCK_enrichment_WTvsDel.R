# =======================
# Per-cluster enrichment for HCK, split by contrast (WT vs Del)
# Adapted from the SRC script 5a2 (GFP_vs_P8E2 / GFP_vs_WT).
#
# For HCK the two GFP-referenced contrasts are:
#   HCK_WT_vs_GFP   (WT substrates)
#   HCK_Del_vs_GFP  (variant substrates)
# We enrich each cluster's WT-significant and Del-significant gene sets
# separately, so the dotplots show whether WT- and Del-targeted substrates
# serve different functions.
#
# NOTE: protein level only (GO/pathway enrichment is gene-based).
# NOTE: FYN is intentionally not run here -- FYN_Del is phospho-silent, so
#       its Del side has nothing to enrich. (You could run the WT side alone
#       by setting kinase <- "FYN" and ignoring the Del outputs.)
# =======================

library(clusterProfiler)
library(msigdbr)
library(org.Hs.eg.db)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(enrichplot)

########### Config ----
dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
clustering_distance <- "pearson"

kinase     <- "HCK"
result_tag <- "bpca_vsn_50_result_pro"          # protein level
## SCOPE: bpca_vsn_50 ONLY, by design (see 3a/3b) -- man_vsn_50 is not
## analyzed downstream of clustering.

dirK    <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))
dirDEpk <- file.path(dir0, "DE_results_perKinase")

clust_file <- file.path(dirK,    paste0("clusters_", kinase, "_", result_tag, ".csv"))
de_file    <- file.path(dirDEpk, paste0("DE_",       kinase, "_", result_tag, ".csv"))

dirOUT <- file.path(dirK, paste0("enrich_by_kClusters_", kinase, "_WTvsDel"))
if (!dir.exists(dirOUT)) dir.create(dirOUT)

## Contrast columns (GFP as control -> "<variant>_vs_GFP_significant")
col_WT  <- paste0(kinase, "_WT_vs_GFP_significant")
col_Del <- paste0(kinase, "_Del_vs_GFP_significant")

## Background universe: TRUE = detected proteins (recommended for proteomics);
## FALSE = clusterProfiler default (whole genome), matching the SRC run.
use_detected_universe <- TRUE
min_genes_per_cluster <- 10
pcut <- 0.05

########### Read + map ----
dfclust <- read.csv(clust_file)
dfDE    <- read.csv(de_file)

dfclust_mapped <- dfclust %>%
  mutate(
    ENTREZID = mapIds(org.Hs.eg.db, keys = Feature, column = "ENTREZID",
                      keytype = "UNIPROT", multiVals = "first"),
    SYMBOL   = mapIds(org.Hs.eg.db, keys = Feature, column = "SYMBOL",
                      keytype = "UNIPROT", multiVals = "first")
  )

# Detected-protein background (all tested Protein_IDs -> Entrez)
universe_entrez <- NULL
if (use_detected_universe) {
  universe_entrez <- mapIds(org.Hs.eg.db, keys = unique(dfDE$Protein_ID),
                            column = "ENTREZID", keytype = "UNIPROT",
                            multiVals = "first")
  universe_entrez <- unique(na.omit(as.character(universe_entrez)))
  message("Universe = ", length(universe_entrez), " detected proteins")
}

# Attach the per-contrast significance flags to the cluster table
signif_cols    <- grep("_significant", names(dfDE), value = TRUE)
dfDE_sig       <- dfDE[dfDE$significant == TRUE, ]
dfDE_subset    <- dfDE_sig[, c("Protein_ID", signif_cols)]
dfclust_merged <- merge(dfclust_mapped, dfDE_subset,
                        by.x = "Feature", by.y = "Protein_ID", all.x = TRUE)

########### Build per-cluster gene lists for each contrast ----
make_gene_list <- function(df, sig_col) {
  if (!sig_col %in% names(df)) { message("Missing column: ", sig_col); return(list()) }
  gl <- df %>%
    filter(.data[[sig_col]] == TRUE, !is.na(ENTREZID)) %>%
    group_by(Cluster) %>%
    summarise(genes = list(unique(ENTREZID)), .groups = "drop") %>%
    deframe()
  gl[sapply(gl, length) >= min_genes_per_cluster]
}

gene_list_WT  <- make_gene_list(dfclust_merged, col_WT)
gene_list_Del <- make_gene_list(dfclust_merged, col_Del)

########### Enrichment helper ----
# Returns a named list of compareCluster results (NULL where none / error)
run_enrichments <- function(gene_list, universe) {
  if (length(gene_list) == 0) return(NULL)
  msig_h    <- msigdbr(species = "Homo sapiens", collection = "H")
  msig_wiki <- msigdbr(species = "Homo sapiens", collection = "C2",
                       subcollection = "CP:WIKIPATHWAYS")

  safe_simplify <- function(cc) if (!is.null(cc)) tryCatch(simplify(cc), error = function(e) cc) else NULL
  cc <- function(...) tryCatch(compareCluster(geneCluster = gene_list, ...),
                               error = function(e) { message(conditionMessage(e)); NULL })

  list(
    go_bp    = safe_simplify(cc(fun = "enrichGO", OrgDb = org.Hs.eg.db, ont = "BP",
                                pvalueCutoff = pcut, universe = universe)),
    go_mf    = safe_simplify(cc(fun = "enrichGO", OrgDb = org.Hs.eg.db, ont = "MF",
                                pvalueCutoff = pcut, universe = universe)),
    go_cc    = safe_simplify(cc(fun = "enrichGO", OrgDb = org.Hs.eg.db, ont = "CC",
                                pvalueCutoff = pcut, universe = universe)),
    kegg     = cc(fun = "enrichKEGG", organism = "hsa", pvalueCutoff = pcut,
                  universe = universe),
    hallmark = cc(fun = "enricher", TERM2GENE = msig_h %>% select(gs_name, ncbi_gene),
                  pvalueCutoff = pcut, universe = universe),
    wiki     = cc(fun = "enricher", TERM2GENE = msig_wiki %>% select(gs_name, ncbi_gene),
                  pvalueCutoff = pcut, universe = universe)
  )
}

res_WT  <- run_enrichments(gene_list_WT,  universe_entrez)
res_Del <- run_enrichments(gene_list_Del, universe_entrez)

########### Save dotplots + tables ----
save_one <- function(obj, title, base, side) {     # side = "WT" or "Del"
  if (is.null(obj) || nrow(as.data.frame(obj)) == 0) {
    message("  no enrichment: ", base, "_", side); return(invisible())
  }
  pdf(file.path(dirOUT, paste0(base, "_", side, ".pdf")), width = 10, height = 12)
  print(dotplot(obj, showCategory = 8) +
          ggtitle(title) +
          theme(axis.text.y = element_text(size = 13),
                axis.text.x = element_text(size = 13),
                plot.title  = element_text(size = 15, face = "bold")))
  dev.off()
  write.csv(as.data.frame(obj), file.path(dirOUT, paste0(base, "_", side, ".csv")),
            row.names = FALSE)
}

save_set <- function(res, side) {
  if (is.null(res)) { message("No results for ", side); return(invisible()) }
  save_one(res$go_bp,    paste0("Simplified GO-BP by cluster (", kinase, " ", side, ")"), "compareCluster_simpleGO_BP", side)
  save_one(res$go_mf,    paste0("Simplified GO-MF by cluster (", kinase, " ", side, ")"), "compareCluster_simpleGO_MF", side)
  save_one(res$go_cc,    paste0("Simplified GO-CC by cluster (", kinase, " ", side, ")"), "compareCluster_simpleGO_CC", side)
  save_one(res$kegg,     paste0("KEGG by cluster (", kinase, " ", side, ")"),             "compareCluster_KEGG",        side)
  save_one(res$hallmark, paste0("Hallmark by cluster (", kinase, " ", side, ")"),         "compareCluster_Hallmark",    side)
  save_one(res$wiki,     paste0("WikiPathways by cluster (", kinase, " ", side, ")"),     "compareCluster_WikiPathways",side)
}

save_set(res_WT,  "WT")
save_set(res_Del, "Del")

message("Enrichment written -> ", dirOUT)
