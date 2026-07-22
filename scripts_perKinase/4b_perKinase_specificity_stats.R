#################################################################
#### Script 4b (PER-KINASE version) -- specificity statistics
####
#### Tests, per kinase x level, whether the variant (Del) redistributes
#### its DE features across clusters relative to WT.
####
#### Three outputs per kinase x type:
####  1. Overall test: chi-square + Fisher (both simulated) on the
####     2 x k table (WT_vs_GFP, Del_vs_GFP) x cluster. Asks "do the
####     cluster DISTRIBUTIONS differ between WT and Del?"
####  2. Within-group proportions + per-cluster 2x2 enrichment
####     (in-cluster vs rest) x (WT vs Del), Fisher + BH. This isolates
####     redistribution (which clusters Del over/under-uses) from sheer
####     activity, and is the cleaner specificity measure.
####  3. A magnitude guard: if either group has too few total features
####     (e.g. FYN_Del, which is ~silent), the overall test mostly
####     reflects activity loss, not specificity -- it is flagged and
####     the redistribution test is treated as uninterpretable.
####
#### Consistency note: the overall chi-square/Fisher (with simulated p)
#### matches the test family used for the SRC dataset; the proportion /
#### 2x2 enrichment is an added, more specificity-specific analysis.
####
#### SCOPE: bpca_vsn_50 ONLY (implicitly -- reads the per-kinase Final_
#### kCluster_Counts.csv from 4a, which is bpca-only; see 3b/5d for the
#### full rationale). man_vsn_50 is not referenced anywhere here.
#################################################################

dir0 <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617"

## Must match script 2's clustering_distance
clustering_distance <- "pearson"
dirK <- file.path(dir0, paste0("Kclust_perKinase_", clustering_distance))

kinases   <- c("FYN", "HCK")
types     <- c("peptides", "proteins")
min_total <- 50        # per-group total below which the variant is treated as
                       # ~inactive (specificity test uninterpretable)
B_sim     <- 10000     # Monte Carlo replicates for simulated p-values
eps       <- 0.5       # pseudocount for proportion ratios

overall_summary <- list()

for (kinase in kinases) {

  counts_file <- file.path(dirK, "kCluster_bargraph", kinase,
                           paste0(kinase, "_Final_kCluster_Counts.csv"))
  if (!file.exists(counts_file)) {
    message("Missing counts file for ", kinase, ": ", counts_file, " -- skipping."); next
  }

  df <- read.csv(counts_file)
  df <- df[df$Cluster != "NoData", ]

  out_dir <- file.path(dirK, "kCluster_bargraph", kinase, "stats")
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  for (type_name in types) {

    sub <- subset(df, Type == type_name)
    if (nrow(sub) == 0) next

    # Identify the WT and Del groups generically
    grp_wt  <- unique(sub$Group[grepl("_WT_",  sub$Group)])
    grp_del <- unique(sub$Group[grepl("_Del_", sub$Group)])
    if (length(grp_wt) != 1 || length(grp_del) != 1) {
      message("  Could not resolve WT/Del groups for ", kinase, " ", type_name); next
    }

    # 2 x k contingency table: rows = group, cols = cluster
    tab <- xtabs(Count ~ Group + Cluster, data = sub)
    tab <- tab[c(grp_wt, grp_del), , drop = FALSE]   # fix row order: WT, Del

    n_wt  <- sum(tab[grp_wt, ])
    n_del <- sum(tab[grp_del, ])
    low_count <- min(n_wt, n_del) < min_total

    ## ---- 1. Overall tests ----
    chisq_p <- tryCatch(
      chisq.test(tab, simulate.p.value = TRUE, B = B_sim)$p.value,
      error = function(e) NA_real_)
    fisher_p <- tryCatch(
      fisher.test(tab, simulate.p.value = TRUE, B = B_sim)$p.value,
      error = function(e) NA_real_)

    overall_summary[[paste(kinase, type_name)]] <- data.frame(
      Kinase = kinase, Type = type_name,
      n_WT = n_wt, n_Del = n_del,
      chisq_sim_p = chisq_p, fisher_sim_p = fisher_p,
      low_count_flag = low_count,
      note = if (low_count)
        "Variant near-inactive: overall test reflects activity loss, NOT redistribution"
      else "Overall distributions comparable in size; test reflects redistribution"
    )

    ## ---- 2. Within-group proportions + per-cluster 2x2 enrichment ----
    clusters <- colnames(tab)
    per_cluster <- lapply(clusters, function(cl) {
      a <- tab[grp_wt,  cl]; b <- n_wt  - a    # WT in / out
      c2 <- tab[grp_del, cl]; d <- n_del - c2  # Del in / out
      m <- matrix(c(a, b, c2, d), nrow = 2, byrow = TRUE)  # rows WT,Del ; cols in,out
      ft <- tryCatch(fisher.test(m), error = function(e) NULL)
      prop_wt  <- a  / n_wt
      prop_del <- c2 / n_del
      data.frame(
        Cluster        = cl,
        n_WT_in        = a,
        n_Del_in       = c2,
        prop_WT        = prop_wt,
        prop_Del       = prop_del,
        prop_diff      = prop_del - prop_wt,                 # +ve = Del-biased
        log2_ratio     = log2((prop_del + eps/n_del) / (prop_wt + eps/n_wt)),
        fisher_p       = if (!is.null(ft)) ft$p.value else NA_real_,
        odds_ratio     = if (!is.null(ft)) unname(ft$estimate) else NA_real_
      )
    })
    per_cluster_df <- do.call(rbind, per_cluster)
    per_cluster_df$fisher_p_BH <- p.adjust(per_cluster_df$fisher_p, method = "BH")
    per_cluster_df$interpretable <- !low_count   # FYN-type cases: not interpretable as specificity

    ## Plain-English classification so readers don't need to cross-reference
    ## prop_diff sign and p-value simultaneously.
    ##
    ## IMPORTANT: the Fisher test compares PROPORTIONS, not raw counts.
    ##   e.g. equal raw counts (n_WT_in == n_Del_in) can still yield a
    ##   very significant p-value if the two groups have very different
    ##   totals -- the cluster then represents a far larger *fraction* of
    ##   the smaller group's budget.  Always read cluster_bias together
    ##   with prop_WT, prop_Del, and the group totals n_WT / n_Del (in
    ##   the overall summary CSV) to gauge the magnitude of the shift,
    ##   not just its direction.
    per_cluster_df$cluster_bias <- dplyr::case_when(
      !per_cluster_df$interpretable        ~ "not_interpretable (low Del count)",
      per_cluster_df$fisher_p_BH >= 0.05  ~ "shared (no significant redistribution)",
      per_cluster_df$prop_diff   >  0     ~ "Del-enriched (higher proportion in Del than WT)",
      per_cluster_df$prop_diff   <  0     ~ "WT-enriched (higher proportion in WT than Del)",
      TRUE                                ~ "shared (no significant redistribution)"
    )

    write.csv(per_cluster_df,
              file.path(out_dir, paste0(kinase, "_", type_name, "_percluster_enrichment.csv")),
              row.names = FALSE)

    msg_tag <- if (low_count) " [LOW-COUNT: activity loss, not redistribution]" else ""
    message("  ", kinase, " ", type_name,
            ": chisq_p=", signif(chisq_p, 3),
            " fisher_p=", signif(fisher_p, 3),
            " (n_WT=", n_wt, ", n_Del=", n_del, ")", msg_tag)
  }
}

## ---- Save overall summary ----
overall_df <- do.call(rbind, overall_summary)
out_summary <- file.path(dirK, "kCluster_bargraph", "perKinase_overall_specificity_tests.csv")
write.csv(overall_df, out_summary, row.names = FALSE)
print(overall_df)
message("Specificity stats written under ", file.path(dirK, "kCluster_bargraph"))
