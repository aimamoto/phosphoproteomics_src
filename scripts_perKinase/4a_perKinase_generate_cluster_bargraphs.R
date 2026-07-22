###################################################################
#### Script 4a (PER-KINASE version)
#### One barplot per kinase: DE peptide/protein counts per K-cluster,
#### split by GFP-referenced contrast (WT_vs_GFP, Del_vs_GFP).
####
#### BUG FIX: the original filter "^GFP_vs_" only matched contrasts
#### where GFP sorted first alphabetically (HCK), silently dropping
#### FYN ("FYN_*_vs_GFP"). Now that script 2 re-ran DE with GFP as the
#### control, every contrast is "<...>_vs_GFP", so we match "_vs_GFP".
####
#### SCOPE: bpca_vsn_50 ONLY (implicitly -- dirDATA below reads from
#### significant_csv/<kinase>/, which 3b populates from bpca_vsn_50 only;
#### see the SCOPE note in 3b for the full rationale). man_vsn_50 is not
#### referenced anywhere in this script.
###################################################################

library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)

dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"

## Must match script 2's clustering_distance
clustering_distance <- "pearson"
dirK <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))

kinases        <- c("FYN", "HCK")
base_font_size <- 16

for (kinase in kinases) {

  dirDATA    <- file.path(dirK, "significant_csv", kinase)
  output_dir <- file.path(dirK, "kCluster_bargraph", kinase)
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  # FIX: match GFP-referenced contrasts regardless of which side GFP is on.
  # With per-kinase DE (type = "control"), all files are "*_vs_GFP_significant_*".
  csv_files <- list.files(dirDATA, pattern = "_vs_GFP_significant_.*\\.csv$", full.names = TRUE)

  if (length(csv_files) == 0) {
    message("No matching significant CSVs for ", kinase, " in ", dirDATA, " -- skipping.")
    next
  }

  ## ---- Count features per cluster, per contrast ----
  all_counts <- list()
  for (csv_file in csv_files) {
    df <- read.csv(csv_file)

    group_name <- basename(csv_file) %>%
      sub("_significant_peptides\\.csv$", "", .) %>%
      sub("_significant_proteins\\.csv$", "", .)

    type <- ifelse(grepl("proteins", csv_file, ignore.case = TRUE), "proteins", "peptides")

    if (nrow(df) < 1 || !"Cluster" %in% colnames(df)) {
      cluster_counts <- data.frame(Cluster = "NoData", Count = 1, Group = group_name, Type = type)
    } else {
      cluster_counts <- as.data.frame(table(df$Cluster))
      colnames(cluster_counts) <- c("Cluster", "Count")
      cluster_counts$Group <- group_name
      cluster_counts$Type  <- type
    }
    all_counts[[length(all_counts) + 1]] <- cluster_counts
  }

  combined_counts <- bind_rows(all_counts)

  ## ---- Relabel clusters to K1..Kn (positional) ----
  unique_clusters <- sort(as.numeric(as.character(
    unique(combined_counts$Cluster[combined_counts$Cluster != "NoData"]))))
  cluster_map <- setNames(paste0("K", seq_along(unique_clusters)), unique_clusters)
  combined_counts$Cluster <- recode(combined_counts$Cluster, !!!cluster_map)

  cluster_levels <- c(paste0("K", seq_along(unique_clusters)), "NoData")
  combined_counts$Cluster <- factor(combined_counts$Cluster, levels = cluster_levels)

  ## ---- Full grid so every cluster x group x type combo exists (0-filled) ----
  full_grid <- expand.grid(
    Cluster = cluster_levels,
    Group   = unique(combined_counts$Group),
    Type    = unique(combined_counts$Type),
    stringsAsFactors = FALSE
  )
  complete_counts <- full_grid %>%
    left_join(combined_counts, by = c("Cluster", "Group", "Type")) %>%
    mutate(Count = ifelse(is.na(Count), 0, Count),
           FillGroup = ifelse(Cluster == "NoData", "NoData", Group))

  ## ---- Colors ----
  group_levels <- unique(complete_counts$FillGroup)
  n_groups <- length(setdiff(group_levels, "NoData"))
  dark_colors <- RColorBrewer::brewer.pal(n = max(3, min(8, n_groups)), name = "Set2")
  group_colors <- setNames(c(dark_colors[1:n_groups], "gray30"),
                           c(setdiff(group_levels, "NoData"), "NoData"))

  ## ---- Plot ----
  plot_cluster_counts <- function(data, type_label, output_file, base_size = base_font_size) {
    plot_data <- filter(data, Type == type_label & Cluster != "NoData")
    plot_groups <- unique(plot_data$FillGroup)
    plot_colors <- group_colors[plot_groups]

    p <- ggplot(plot_data, aes(x = Cluster, y = Count, fill = FillGroup)) +
      geom_bar(stat = "identity", position = position_dodge(preserve = "single")) +
      scale_fill_manual(values = plot_colors) +
      theme_minimal(base_size = base_size) +
      theme(
        plot.title       = element_text(size = base_size * 1.1, face = "bold"),
        axis.title       = element_text(size = base_size),
        axis.text        = element_text(size = base_size * 0.9),
        legend.title     = element_text(size = base_size * 0.95),
        legend.text      = element_text(size = base_size * 0.9),
        panel.grid.major = element_line(size = 0.5),
        panel.grid.minor = element_line(size = 0.25)
      ) +
      labs(title = paste0(kinase, " - Count - DE ", type_label),
           x = "Cluster", y = "Count", fill = "Group")

    ggsave(file.path(output_dir, output_file), plot = p, width = 10, height = 6)
  }

  plot_cluster_counts(complete_counts, "proteins", paste0(kinase, "_Proteins_kCluster_Barplot.pdf"))
  plot_cluster_counts(complete_counts, "peptides", paste0(kinase, "_Peptides_kCluster_Barplot.pdf"))

  write.csv(complete_counts,
            file.path(output_dir, paste0(kinase, "_Final_kCluster_Counts.csv")),
            row.names = FALSE)

  message("4a done for ", kinase, " -> ", output_dir)
}
