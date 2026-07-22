#################################################################
#### Script 2 (PER-KINASE version) -- selectable clustering distance
####
#### Re-runs differential expression SEPARATELY for each kinase
#### (kinase WT + kinase Del + GFP), then K-means clusters each
#### kinase's significant features in its own cluster space.
####
#### CHANGE vs the previous per-kinase version:
####   `clustering_distance` now governs BOTH the k-means partition
####   AND the heatmap dendrograms. base stats::kmeans() is Euclidean-
####   only, so for correlation metrics we use amap::Kmeans(method=...),
####   which is genuine k-means iterated on 1 - correlation. This makes
####   the cluster membership match the Pearson dendrograms (and the
####   config's stated intent), instead of being silently Euclidean.
####
####   - clustering_distance = "euclidean" -> stats::kmeans (as before)
####   - clustering_distance = "pearson"/"spearman"/"correlation"/...
####                                       -> amap::Kmeans(method = ...)
####
#### Outputs are written to a distance-tagged folder
####   (Kclust_perKinase_<distance>) so a Pearson run does NOT overwrite
####   a Euclidean run -- you can compare the two directly.
#################################################################


################### Step 0: Libraries ###########################

library(FragPipeAnalystR)   # test_limma, add_rejections
library(ComplexHeatmap)
library(RColorBrewer)
library(matrixStats)
library(SummarizedExperiment)
library(tidyverse)
library(magick)
library(amap)               # Kmeans() with correlation distances
                            # install.packages("amap") if needed


################### Step 1: Configuration #######################

dir0  <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"
dirSE <- file.path(dir0, "saved_SEs")    # bpca_se_list.RData / man_se_list.RData

## Conditions per kinase (must match colData(se)$condition exactly)
kinase_groups <- list(
  FYN = c("FYN_WT", "FYN_Del"),
  HCK = c("HCK_WT", "HCK_Del")
)
control_condition <- "GFP"

## Which SEs to process (downstream scripts 3a/3b/4 use the bpca_vsn_50 ones)
target_ses <- c(
  "bpca_vsn_50_result_pep",
  "bpca_vsn_50_result_pro",
  "man_vsn_50_result_pep",
  "man_vsn_50_result_pro"
)

## Heatmap / clustering parameters
normalization_type   <- "row_avg_centered"  # "row_avg_centered" | "row_median_centered" | "z_score_standardized"
scale_before_kmeans  <- FALSE
use_kmeans           <- TRUE
## Per-kinase number of clusters. k is scaled to experimental-design
## complexity: SRC has 7 groups (k=7), FYN/HCK have 3 (WT, Del, GFP).
## FYN's structure is shallower still (Del is phospho-silent -> close to a
## binary WT-up/WT-down axis), so it warrants fewer clusters than HCK. The
## k-diagnostic silhouette is consistent with these smaller values.
k_clusters_per_kinase <- c(FYN = 4, HCK = 6)
col_limit            <- 4
clustering_distance  <- "pearson"            # "euclidean" | "pearson" | "spearman" | "correlation" | "manhattan"
clustering_method    <- "complete"           # heatmap dendrogram linkage

## Derived, distance-tagged output dirs (so euclidean vs pearson runs coexist)
dirK    <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))
dirDEpk <- file.path(dir0, "DE_results_perKinase")   # DE is identical regardless of distance
if (!dir.exists(dirK))    dir.create(dirK)
if (!dir.exists(dirDEpk)) dir.create(dirDEpk)


################### Step 2: Load imputed (pre-DE) SE lists ######

load(file.path(dirSE, "bpca_se_list.RData"))   # -> bpca_se_list
load(file.path(dirSE, "man_se_list.RData"))    # -> man_se_list

all_se_lists <- list(bpca = bpca_se_list, man = man_se_list)


################### Step 3: Subset an SE to one kinase + GFP ####

subset_se_to_kinase <- function(se, kinase_conditions, control_condition) {
  keep_conditions <- c(kinase_conditions, control_condition)
  cond <- as.character(colData(se)$condition)
  keep_cols <- cond %in% keep_conditions
  if (sum(keep_cols) == 0)
    stop("No samples matched conditions: ", paste(keep_conditions, collapse = ", "))
  se_sub <- se[, keep_cols]
  colData(se_sub)$condition <- droplevels(factor(as.character(colData(se_sub)$condition)))
  se_sub
}


################### Step 4: Per-kinase DE + export DE table #####

simplify_pep_df <- function(df) {
  df %>% select(
    "Peptide_Sequence", "Protein_ID", "Gene", "Description", "imputed", "significant",
    ends_with("_p_val"), ends_with("_p_adj"), ends_with("_diff"), ends_with("_significant")
  )
}
simplify_pro_df <- function(df) {
  df %>% select(
    "Protein_ID", "Gene", "Description", "imputed", "significant",
    ends_with("_p_val"), ends_with("_p_adj"), ends_with("_diff"), ends_with("_significant")
  )
}

run_de_for_kinase <- function(se_imputed, se_name, kinase, kinase_conditions,
                              control_condition, is_peptide, out_dir) {
  se_sub <- subset_se_to_kinase(se_imputed, kinase_conditions, control_condition)

  ## (1) GFP-referenced contrasts, consistently named "<variant>_vs_GFP".
  ## This is what clustering (custom_cluster_heatmap) is built on and what
  ## 3a/3b/4a already expect -- unchanged from the earlier version, and its
  ## `significant` column must NOT be touched below (clusters were already
  ## built from it and reviewed).
  de <- test_limma(se_sub, type = "control", control = control_condition)
  de <- add_rejections(de)

  ## (2) Direct kinase_Del vs kinase_WT contrast, estimated from the SAME
  ## 6-sample per-kinase fit -- this is the point of separating FYN/HCK in
  ## the first place (no cross-kinase variance pooling). type = "all" on
  ## this 3-condition subset returns all pairwise contrasts; we keep only
  ## the one that does NOT involve GFP, and merge just those columns onto
  ## the object above so every downstream consumer (CSV export, cluster
  ## CSVs, volcano scripts) sees one consistent DE table per kinase.
  de_all <- test_limma(se_sub, type = "all")
  de_all <- add_rejections(de_all)

  rd_all <- as.data.frame(rowData(de_all))
  names(rd_all) <- gsub("\\.", "_", names(rd_all))   # test_limma uses dotted names
                                                     # (e.g. "..._p.val"); normalize
                                                     # before pattern-matching, same
                                                     # as the final CSV export does.
  pval_cols    <- grep("_p_val$", names(rd_all), value = TRUE)
  contrast_tag <- sub("_p_val$", "", pval_cols)
  direct_tag   <- contrast_tag[!grepl(control_condition, contrast_tag, fixed = TRUE)]

  if (length(direct_tag) != 1) {
    warning("Expected exactly one direct (non-", control_condition, ") contrast for ",
            kinase, " ", se_name, " -- found ", length(direct_tag), ": ",
            paste(direct_tag, collapse = ", "), ". Skipping direct-contrast merge.")
  } else {
    stopifnot(nrow(rd_all) == nrow(rowData(de)))   # same se_sub -> same row order
    direct_cols <- grep(paste0("^", direct_tag, "_"), names(rd_all), value = TRUE)
    for (col in direct_cols) rowData(de)[[col]] <- rd_all[[col]]
    message("  Added direct contrast '", direct_tag, "' (", length(direct_cols),
            " columns) for ", kinase, " ", se_name)
  }

  df <- as_tibble(rowData(de))
  colnames(df) <- gsub("\\.", "_", colnames(df))
  df <- if (is_peptide) simplify_pep_df(df) else simplify_pro_df(df)
  write.csv(df, file.path(out_dir, paste0("DE_", kinase, "_", se_name, ".csv")), row.names = FALSE)

  de
}


################### Step 5: K-means engine (distance-aware) #####

# Returns a list with $cluster and $tot_withinss regardless of engine.
run_kmeans <- function(mat, k, distance, iter_max = 100) {
  if (distance == "euclidean") {
    km <- stats::kmeans(mat, centers = k, iter.max = iter_max)
    list(cluster = km$cluster,
         tot_withinss = km$tot.withinss,
         betweenss = km$betweenss,
         iter = km$iter)
  } else {
    # amap::Kmeans iterates true k-means on the chosen distance
    # (methods include "pearson", "correlation", "spearman", "manhattan", ...)
    km <- amap::Kmeans(mat, centers = k, iter.max = iter_max, method = distance)
    list(cluster = km$cluster,
         tot_withinss = sum(km$withinss),          # amap returns per-cluster withinss only
         betweenss = NA_real_,
         iter = if (!is.null(km$iter)) km$iter else NA_integer_)
  }
}


################### Step 6: Heatmap / clustering function #######

custom_cluster_heatmap <- function(se, name, out_dir,
                                   normalization_type,
                                   use_kmeans,
                                   k_clusters,
                                   col_limit,
                                   clustering_distance,
                                   clustering_method,
                                   row_km_repeats = 100,
                                   export_matrix = TRUE,
                                   scale_before_kmeans = FALSE) {
  expr     <- assay(se)
  row_data <- rowData(se)
  col_data <- colData(se)

  if (!"significant" %in% names(row_data)) {
    message(" Skipping ", name, ": 'significant' column not found."); return(NULL)
  }
  sig_rows <- which(row_data$significant == TRUE)
  if (length(sig_rows) == 0) {
    message(" Skipping ", name, ": no significant features."); return(NULL)
  }

  mat <- expr[sig_rows, , drop = FALSE]

  # Normalization
  if (normalization_type == "row_avg_centered") {
    mat <- sweep(mat, 1, rowMeans(mat, na.rm = TRUE))
  } else if (normalization_type == "row_median_centered") {
    mat <- sweep(mat, 1, matrixStats::rowMedians(mat, na.rm = TRUE))
  } else if (normalization_type == "z_score_standardized") {
    mat <- sweep(mat, 1, rowMeans(mat, na.rm = TRUE))
    mat <- sweep(mat, 1, matrixStats::rowSds(mat, na.rm = TRUE), "/")
  }

  if (export_matrix)
    write.csv(mat, file.path(out_dir, paste0("normalized_matrix_", name, ".csv")))

  # Optional pre-scaling (left intact; off by default since data are centered)
  if (use_kmeans && nrow(mat) >= k_clusters &&
      scale_before_kmeans &&
      !(normalization_type == "z_score_standardized") &&
      clustering_distance %in% c("euclidean", "spearman")) {
    message(" Scaling data for K-means: ", name)
    mat <- t(scale(t(mat)))
  }

  # K-means clustering (robust: best of row_km_repeats restarts), using the
  # SAME distance as the heatmap dendrograms.
  cluster_annotation <- NULL
  row_ha <- NULL
  if (use_kmeans && nrow(mat) >= k_clusters) {
    message(" Running robust K-means (", clustering_distance, ") for ", name)
    best_km <- NULL
    best_tot <- Inf
    for (i in 1:row_km_repeats) {
      set.seed(997 + i)
      km_try <- tryCatch(run_kmeans(mat, k_clusters, clustering_distance),
                         error = function(e) NULL)
      if (!is.null(km_try) && is.finite(km_try$tot_withinss) &&
          km_try$tot_withinss < best_tot) {
        best_km <- km_try
        best_tot <- km_try$tot_withinss
      }
    }

    if (!is.null(best_km)) {
      km <- best_km
      mat <- mat[order(km$cluster), ]
      cluster_annotation <- km$cluster[order(km$cluster)]

      write.csv(data.frame(Feature = rownames(mat), Cluster = cluster_annotation),
                file.path(out_dir, paste0("clusters_", name, ".csv")), row.names = FALSE)

      write.csv(data.frame(
        Distance      = clustering_distance,
        TotalWithinSS = km$tot_withinss,
        Betweenss     = km$betweenss,
        Iterations    = km$iter
      ), file.path(out_dir, paste0("kmeans_metrics_", name, ".csv")), row.names = FALSE)

      cluster_colors <- RColorBrewer::brewer.pal(max(3, length(unique(cluster_annotation))), "Set3")
      names(cluster_colors) <- as.character(sort(unique(cluster_annotation)))
      row_ha <- rowAnnotation(
        Cluster = factor(cluster_annotation),
        col = list(Cluster = cluster_colors),
        show_annotation_name = TRUE,
        annotation_name_gp = gpar(fontsize = 12, fontface = "bold"),
        gp = gpar(fontsize = 14)
      )
    } else {
      message(" K-means failed for ", name, ": no valid clustering result.")
    }
  } else {
    message(" Skipping K-means for ", name, ": insufficient rows or disabled.")
  }

  # Column annotation
  sample_groups <- col_data$condition
  group_colors <- RColorBrewer::brewer.pal(max(3, length(unique(sample_groups))), "Set1")
  group_colors <- group_colors[seq_along(unique(sample_groups))]
  names(group_colors) <- unique(sample_groups)
  col_ha <- HeatmapAnnotation(
    Condition = sample_groups,
    col = list(Condition = group_colors),
    annotation_legend_param = list(
      Condition = list(title = "Condition", at = unique(sample_groups), labels = unique(sample_groups))
    )
  )

  title_text  <- paste("K-means based clustering (", normalization_type, ", ", clustering_distance, ")", sep = "")
  value_label <- if (normalization_type == "z_score_standardized") "Z-score" else "Log2 LFQ"

  heatmap_obj <- Heatmap(
    mat,
    name = value_label,
    column_title = title_text,
    column_title_gp = gpar(fontsize = 16, fontface = "bold", col = "darkblue"),
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 14),
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    clustering_distance_columns = clustering_distance,
    clustering_method_columns = clustering_method,
    clustering_distance_rows = clustering_distance,
    clustering_method_rows = clustering_method,
    row_split = if (!is.null(cluster_annotation)) factor(cluster_annotation) else NULL,
    top_annotation = col_ha,
    left_annotation = row_ha,
    heatmap_legend_param = list(
      legend_height = unit(4, "cm"),
      title_gp = gpar(fontsize = 12, fontface = "bold"),
      labels_gp = gpar(fontsize = 12)
    ),
    col = circlize::colorRamp2(c(-col_limit, 0, col_limit), c("midnightblue", "white", "firebrick"))
  )

  pdf(file.path(out_dir, paste0("heatmap_", name, "_", normalization_type, ".pdf")),
      width = 8, height = 10)
  draw(heatmap_obj, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()
}


################### Step 7: Run per kinase #####################

de_se_perKinase_list <- list()   # name -> DE SummarizedExperiment (for volcano plots etc.)

for (list_name in names(all_se_lists)) {
  current_list <- all_se_lists[[list_name]]
  for (se_name in names(current_list)) {
    if (!se_name %in% target_ses) next
    se_imputed <- current_list[[se_name]]
    is_peptide <- grepl("_pep$", se_name)

    for (kinase in names(kinase_groups)) {
      message("Processing: ", kinase, " - ", se_name)

      de_k <- run_de_for_kinase(
        se_imputed = se_imputed, se_name = se_name, kinase = kinase,
        kinase_conditions = kinase_groups[[kinase]],
        control_condition = control_condition, is_peptide = is_peptide,
        out_dir = dirDEpk
      )

      # Keep the DE SE (limma stats live in rowData) so scripts like the
      # per-kinase volcano plots don't need to re-run DE from scratch.
      de_se_perKinase_list[[paste0(kinase, "_", se_name)]] <- de_k

      custom_cluster_heatmap(
        se = de_k, name = paste0(kinase, "_", se_name), out_dir = dirK,
        normalization_type = normalization_type, use_kmeans = use_kmeans,
        k_clusters = k_clusters_per_kinase[[kinase]], col_limit = col_limit,
        clustering_distance = clustering_distance, clustering_method = clustering_method,
        row_km_repeats = 100, export_matrix = TRUE,
        scale_before_kmeans = scale_before_kmeans
      )
    }
  }
}

save(de_se_perKinase_list, file = file.path(dirDEpk, "de_se_perKinase_list.RData"))
message("Per-kinase DE SummarizedExperiments saved -> ",
        file.path(dirDEpk, "de_se_perKinase_list.RData"))

message("Done. clustering_distance = ", clustering_distance)
message("       Per-kinase DE tables       -> ", dirDEpk)
message("       Per-kinase clusters/heatmaps -> ", dirK)
