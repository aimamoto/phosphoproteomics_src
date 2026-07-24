#################################################################
#### Script 4b3 (SRC) -- proportion / redistribution statistics
####
#### PURPOSE
#### The original SRC per-cluster / per-group tests (4b1_1, 4b1_2,
#### 4b2_1, 4b2_2) compared RAW cluster counts between groups using
####   chisq.test(c(count_group1, count_group2))
#### i.e. a goodness-of-fit test against a 50:50 null on two raw
#### numbers. That is invalid whenever the two groups have very
#### different total DE burdens (here P8E2 base = 45 DE proteins vs
#### WT base = 524; gatekeeper mutants up to 1333). A cluster's raw
#### count can rise simply because the group is globally more active,
#### even as the cluster's SHARE of that group's DE budget falls.
####
#### This script replaces the cross-group RAW comparison with the same
#### method already used for HCK/FYN (scripts_perkinase/4b_perKinase_
#### specificity_stats.R):
####   1. Overall test per group-pair: chi-square + Fisher (simulated p)
####      on the 2 x k table -> "do the cluster DISTRIBUTIONS differ?"
####   2. Per-cluster 2x2 Fisher (in-cluster vs rest) x (g1 vs g2) on
####      PROPORTIONS, BH-adjusted across clusters within each pair.
####      prop = cluster_count / group_total. This isolates
####      redistribution from sheer activity.
#### For direct comparison it also reports the OLD raw-count chisq p so
#### every legend claim can be checked old-vs-new in one table.
####
#### NOTE ON WITHIN-GROUP CLUSTER CLAIMS (e.g. "WT greatest in K5"):
#### those compare clusters within ONE group (shared denominator), so
#### the original per-group raw-count test is valid there and is NOT
#### the target of this correction. This script targets the CROSS-GROUP
#### per-cluster comparisons only.
#################################################################

library(dplyr)

## ---- Data ----
dirDATA <- "/media/akira/argentee/proteome/251014_FragPipeAnalystR_1.1.0_MaxLFQ_250527/Kclust_all/kCluster_bargraph"
df <- read.csv(file.path(dirDATA, "Final_kCluster_Counts.csv"))
df <- df[df$Cluster != "NoData", ]

out_dir <- file.path(dirDATA, "proportion_redistribution_stats")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

B_sim <- 20000   # Monte Carlo replicates for simulated p-values
types <- c("proteins", "peptides")

## Biologically relevant group pairs (all reference GFP).
## g1 is treated as the baseline / reference of the pair.
pairs <- list(
  c("GFP_vs_WT",        "GFP_vs_WT_T338I"),    # gatekeeper T338I on WT
  c("GFP_vs_WT",        "GFP_vs_WT_T338M"),    # gatekeeper T338M on WT
  c("GFP_vs_P8E2",      "GFP_vs_P8E2_T338I"),  # gatekeeper T338I on P8E2
  c("GFP_vs_P8E2",      "GFP_vs_P8E2_T338M"),  # gatekeeper T338M on P8E2
  c("GFP_vs_WT_T338I",  "GFP_vs_WT_T338M"),    # T338I vs T338M, WT backbone
  c("GFP_vs_P8E2_T338I","GFP_vs_P8E2_T338M"),  # T338I vs T338M, P8E2 backbone
  c("GFP_vs_WT",        "GFP_vs_P8E2")         # base WT vs base P8E2
)

overall_rows    <- list()
percluster_rows <- list()

for (type_name in types) {
  sub_all <- subset(df, Type == type_name)
  clusters <- sort(unique(as.character(sub_all$Cluster)))
  ## keep K1..Kn numeric-ish order
  clusters <- clusters[order(as.integer(gsub("K", "", clusters)))]

  cnt <- function(grp, cl) {
    v <- sub_all$Count[sub_all$Group == grp & sub_all$Cluster == cl]
    if (length(v) == 0) 0L else as.integer(v[1])
  }
  tot <- function(grp) sum(sub_all$Count[sub_all$Group == grp])

  for (pr in pairs) {
    g1 <- pr[1]; g2 <- pr[2]
    n1 <- tot(g1); n2 <- tot(g2)
    if (n1 == 0 || n2 == 0) next

    ## 2 x k table for the overall distribution test
    tab <- rbind(sapply(clusters, function(cl) cnt(g1, cl)),
                 sapply(clusters, function(cl) cnt(g2, cl)))
    rownames(tab) <- c(g1, g2); colnames(tab) <- clusters

    chisq_p  <- tryCatch(chisq.test(tab, simulate.p.value = TRUE, B = B_sim)$p.value,
                         error = function(e) NA_real_)
    fisher_p <- tryCatch(fisher.test(tab, simulate.p.value = TRUE, B = B_sim)$p.value,
                         error = function(e) NA_real_)
    overall_rows[[length(overall_rows) + 1]] <- data.frame(
      Type = type_name, Group1 = g1, Group2 = g2,
      n1 = n1, n2 = n2,
      overall_chisq_sim_p = chisq_p, overall_fisher_sim_p = fisher_p
    )

    ## Per-cluster: proportion 2x2 Fisher + OLD raw-count chisq for comparison
    rows <- lapply(clusters, function(cl) {
      a <- cnt(g1, cl); b <- n1 - a      # g1 in / out
      c2 <- cnt(g2, cl); d <- n2 - c2    # g2 in / out
      pf <- tryCatch(fisher.test(matrix(c(a, b, c2, d), 2, byrow = TRUE)),
                     error = function(e) NULL)
      ## OLD reported method: raw counts vs 50:50
      raw_p <- tryCatch(
        if ((a + c2) > 0) chisq.test(c(a, c2))$p.value else NA_real_,
        error = function(e) NA_real_)
      data.frame(
        Type = type_name, Group1 = g1, Group2 = g2, Cluster = cl,
        n1_in = a, n2_in = c2, n1_tot = n1, n2_tot = n2,
        prop1 = a / n1, prop2 = c2 / n2,
        prop_diff = c2 / n2 - a / n1,               # +ve = higher share in g2
        OLD_rawcount_chisq_p = raw_p,
        NEW_proportion_fisher_p = if (!is.null(pf)) pf$p.value else NA_real_,
        odds_ratio = if (!is.null(pf)) unname(pf$estimate) else NA_real_
      )
    })
    pcdf <- do.call(rbind, rows)
    ## BH across clusters within this pair (matches original per-cluster BH structure)
    pcdf$OLD_rawcount_chisq_BH    <- p.adjust(pcdf$OLD_rawcount_chisq_p,    method = "BH")
    pcdf$NEW_proportion_fisher_BH <- p.adjust(pcdf$NEW_proportion_fisher_p, method = "BH")
    pcdf$share_direction <- dplyr::case_when(
      pcdf$NEW_proportion_fisher_BH >= 0.05 ~ "no significant redistribution",
      pcdf$prop_diff > 0 ~ "share HIGHER in Group2",
      pcdf$prop_diff < 0 ~ "share LOWER in Group2",
      TRUE ~ "no significant redistribution"
    )
    percluster_rows[[length(percluster_rows) + 1]] <- pcdf
  }
}

overall_df    <- do.call(rbind, overall_rows)
percluster_df <- do.call(rbind, percluster_rows)

write.csv(overall_df,    file.path(out_dir, "SRC_overall_distribution_tests.csv"),        row.names = FALSE)
write.csv(percluster_df, file.path(out_dir, "SRC_percluster_proportion_vs_rawcount.csv"), row.names = FALSE)

cat("\n==== OVERALL DISTRIBUTION TESTS (proteins) ====\n")
print(subset(overall_df, Type == "proteins"), row.names = FALSE)

cat("\n==== PER-CLUSTER, PROTEINS: OLD raw-count vs NEW proportion (BH) ====\n")
show <- subset(percluster_df, Type == "proteins",
               select = c(Group1, Group2, Cluster, n1_in, n2_in,
                          prop1, prop2, OLD_rawcount_chisq_BH,
                          NEW_proportion_fisher_BH, share_direction))
show$prop1 <- round(100 * show$prop1, 1)
show$prop2 <- round(100 * show$prop2, 1)
show$OLD_rawcount_chisq_BH    <- signif(show$OLD_rawcount_chisq_BH, 2)
show$NEW_proportion_fisher_BH <- signif(show$NEW_proportion_fisher_BH, 2)
print(show, row.names = FALSE)

cat("\nOutputs written to: ", out_dir, "\n")
