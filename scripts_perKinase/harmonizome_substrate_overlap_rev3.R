# =============================================================================
# harmonizome_substrate_overlap_rev3.R
#
# Downloads a kinase's curated substrate gene set from Harmonizome
# (PhosphoSitePlus "Substrates of Kinases" dataset) and computes overlap
# with a DE peptide/protein table (e.g. GFP vs WT, GFP vs Del/P8E2).
#
# rev2: adds compare_experiments() to cross-compare substrate DE hits between
#       two experiments (e.g. SRC DE vs HCK DE, both screened on SRC substrates).
#       Includes CSV export and heatmap / Venn diagram plots.
#
# rev3: folds in the peptide-level pTyr check (see
#       harmonizome_substrate_pTyr_peptide_check.R) directly into the
#       substrate-hit heatmap. Each substrate-overlap DE protein hit is now
#       further resolved into whether it is backed by an actual pTyr-modified
#       peptide that is itself DE in the same contrast, using the SAME color
#       scheme (dark blue = confirmed) established in that follow-up script,
#       instead of a flat "Hit" / "Not significant" binary fill.
#
# Requires: httr, jsonlite, dplyr, readr, tidyr, ggplot2, ggVennDiagram
# install.packages(c("httr", "jsonlite", "dplyr", "readr", "tidyr", "ggplot2", "ggVennDiagram"))
# =============================================================================

library(httr)
library(jsonlite)
library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(ggVennDiagram)

# -----------------------------------------------------------------------------
# 1. Download a kinase's curated substrate list from Harmonizome
# -----------------------------------------------------------------------------
# Harmonizome API v1.0 gene_set endpoint. `kinase_symbol` should be the
# official HGNC symbol of the KINASE (not the substrate), e.g. "SRC" or "HCK".
# Returns a character vector of substrate gene symbols.

get_harmonizome_substrates <- function(kinase_symbol,
                                        dataset = "PhosphoSitePlus Substrates of Kinases") {

  base_url <- "https://maayanlab.cloud/Harmonizome/api/1.0/gene_set"
  url <- paste(base_url, URLencode(kinase_symbol), URLencode(dataset), sep = "/")

  resp <- httr::GET(url, httr::add_headers(`User-Agent` = "Mozilla/5.0"))

  if (httr::status_code(resp) == 404) {
    warning(sprintf(
      "No gene set found for kinase '%s' in dataset '%s' (404). ",
      kinase_symbol, dataset
    ))
    return(character(0))
  }
  httr::stop_for_status(resp)

  parsed <- jsonlite::fromJSON(httr::content(resp, as = "text", encoding = "UTF-8"),
                                simplifyVector = FALSE)

  if (is.null(parsed$associations) || length(parsed$associations) == 0) {
    warning(sprintf("Gene set for '%s' returned zero associations.", kinase_symbol))
    return(character(0))
  }

  genes <- vapply(
    parsed$associations,
    function(a) a$gene$symbol,
    character(1)
  )

  message(sprintf("Retrieved %d curated substrates for %s from Harmonizome.",
                   length(genes), kinase_symbol))
  unique(genes)
}

# -----------------------------------------------------------------------------
# 2. Alias map for outdated/deprecated HGNC symbols
# -----------------------------------------------------------------------------
# PhosphoSitePlus-derived lists sometimes retain older gene symbols. Add to
# this map as needed if you notice a known substrate silently failing to
# match your DE data's current symbol.

HGNC_ALIAS_MAP <- c(
  "ADRBK1"   = "GRK2",
  "GNB2L1"   = "RACK1",
  "PVRL2"    = "NECTIN2"
)

expand_with_aliases <- function(genes, alias_map = HGNC_ALIAS_MAP) {
  aliased <- unname(alias_map[genes])
  aliased <- aliased[!is.na(aliased)]
  unique(c(genes, aliased))
}

# -----------------------------------------------------------------------------
# 3. Match substrates against a DE table
# -----------------------------------------------------------------------------
# de_df       : data frame with at least a `Gene` column and one or more
#               logical/boolean "significant" columns.
# sig_cols    : named character vector mapping a friendly label to the
#               actual column name, e.g.
#               c(WT = "GFP_vs_WT_significant", Del = "GFP_vs_P8E2_significant")
# substrates  : character vector of substrate gene symbols (already
#               alias-expanded via expand_with_aliases())
#
# Returns a list with: background overlap, per-contrast overlap counts/genes,
# and set comparisons across contrasts within the same experiment.

match_substrates <- function(de_df, gene_col = "Gene", sig_cols, substrates) {

  genes_in_data <- unique(de_df[[gene_col]])
  background_overlap <- intersect(substrates, genes_in_data)

  message(sprintf(
    "Background: %d unique genes in table; %d known substrates present.",
    length(genes_in_data), length(background_overlap)
  ))

  per_contrast <- lapply(names(sig_cols), function(label) {
    col <- sig_cols[[label]]
    stopifnot(col %in% colnames(de_df))
    # use which() so NA values in the significance column are not treated as
    # TRUE and do not inflate sig_genes or n_DE_total
    sig_genes <- unique(de_df[[gene_col]][which(de_df[[col]])])
    overlap <- intersect(substrates, sig_genes)
    list(
      label        = label,
      n_DE_total   = length(sig_genes),
      n_substrates = length(overlap),
      genes        = sort(overlap)
    )
  })
  names(per_contrast) <- names(sig_cols)

  # pairwise comparisons within the same experiment
  set_comparisons <- NULL
  if (length(per_contrast) >= 2) {
    all_pairs <- combn(names(per_contrast), 2, simplify = FALSE)
    set_comparisons <- lapply(all_pairs, function(pair) {
      a <- per_contrast[[pair[1]]]$genes
      b <- per_contrast[[pair[2]]]$genes
      list(
        pair        = paste(pair, collapse = " vs "),
        shared      = sort(intersect(a, b)),
        unique_to_a = sort(setdiff(a, b)),
        unique_to_b = sort(setdiff(b, a))
      )
    })
  }

  list(
    n_background_genes   = length(genes_in_data),
    n_background_overlap = length(background_overlap),
    background_overlap   = sort(background_overlap),
    per_contrast         = per_contrast,
    set_comparisons      = set_comparisons
  )
}

# -----------------------------------------------------------------------------
# 4. Cross-experiment comparison of substrate DE hits
# -----------------------------------------------------------------------------
# Compares substrate hit gene lists between every pair of contrasts across two
# experiments (e.g. SRC DE vs HCK DE, both screened with the same substrate
# list). All pairwise combinations of contrasts from experiment A and B are
# evaluated.
#
# result_a, result_b : outputs of match_substrates()
# label_a, label_b   : short experiment names used in output labels
#                      (e.g. "SRC_exp", "HCK_exp")
#
# Returns a list of comparison entries, one per A-contrast × B-contrast pair.

compare_experiments <- function(result_a, result_b,
                                 label_a = "ExpA", label_b = "ExpB") {

  contrasts_a <- names(result_a$per_contrast)
  contrasts_b <- names(result_b$per_contrast)

  comparisons <- list()
  for (ca in contrasts_a) {
    for (cb in contrasts_b) {
      genes_a <- result_a$per_contrast[[ca]]$genes
      genes_b <- result_b$per_contrast[[cb]]$genes
      key <- sprintf("%s[%s] vs %s[%s]", label_a, ca, label_b, cb)
      comparisons[[key]] <- list(
        label_a     = sprintf("%s[%s]", label_a, ca),
        label_b     = sprintf("%s[%s]", label_b, cb),
        n_a         = length(genes_a),
        n_b         = length(genes_b),
        shared      = sort(intersect(genes_a, genes_b)),
        unique_to_a = sort(setdiff(genes_a, genes_b)),
        unique_to_b = sort(setdiff(genes_b, genes_a))
      )
    }
  }
  comparisons
}

# -----------------------------------------------------------------------------
# 5. Pretty-print functions
# -----------------------------------------------------------------------------

print_substrate_summary <- function(result) {
  cat("== Background ==\n")
  cat(sprintf("%d known substrates present among %d quantified genes\n\n",
              result$n_background_overlap, result$n_background_genes))

  for (label in names(result$per_contrast)) {
    pc <- result$per_contrast[[label]]
    cat(sprintf("== %s ==\n", label))
    cat(sprintf("%d DE genes total | %d known substrates: %s\n\n",
                pc$n_DE_total, pc$n_substrates, paste(pc$genes, collapse = ", ")))
  }

  if (!is.null(result$set_comparisons)) {
    for (sc in result$set_comparisons) {
      cat(sprintf("== within-experiment: %s ==\n", sc$pair))
      cat(sprintf("Shared: %s\n", paste(sc$shared, collapse = ", ")))
      cat(sprintf("Unique to first:  %s\n", paste(sc$unique_to_a, collapse = ", ")))
      cat(sprintf("Unique to second: %s\n\n", paste(sc$unique_to_b, collapse = ", ")))
    }
  }
}

print_cross_comparison <- function(cross) {
  for (key in names(cross)) {
    cc <- cross[[key]]
    cat(sprintf("== %s ==\n", key))
    cat(sprintf("%s: %d hits | %s: %d hits\n",
                cc$label_a, cc$n_a, cc$label_b, cc$n_b))
    cat(sprintf("Shared (%d):           %s\n",
                length(cc$shared), paste(cc$shared, collapse = ", ")))
    cat(sprintf("Unique to %-20s (%d): %s\n",
                paste0(cc$label_a, ":"), length(cc$unique_to_a),
                paste(cc$unique_to_a, collapse = ", ")))
    cat(sprintf("Unique to %-20s (%d): %s\n\n",
                paste0(cc$label_b, ":"), length(cc$unique_to_b),
                paste(cc$unique_to_b, collapse = ", ")))
  }
}

# =============================================================================
# ANALYSIS: SRC substrates screened on both SRC and HCK DE, then compared
# =============================================================================

out_dir <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617/scripts_perkinase"

# --- SRC substrate list ---
src_substrates <- get_harmonizome_substrates("SRC")
src_substrates <- expand_with_aliases(src_substrates)

# --- SRC experiment ---
src_de_pro <- read_csv(
  "/media/akira/argentee/proteome/251014_FragPipeAnalystR_1.1.0_MaxLFQ_250527/DE_results/DE_bpca_vsn_50_result_pro.csv",
  show_col_types = FALSE
)
src_result <- match_substrates(
  de_df      = src_de_pro,
  sig_cols   = c(WT = "GFP_vs_WT_significant", P8E2 = "GFP_vs_P8E2_significant"),
  substrates = src_substrates
)
cat("\n=== SRC experiment ===\n\n")
print_substrate_summary(src_result)

# --- HCK experiment (screened on SRC substrates) ---
# NOTE on method: Harmonizome/PhosphoSitePlus contains only 9 curated HCK
# substrates, of which 6 are detected in this dataset. Screening HCK DE
# proteins against the native HCK substrate list therefore yields almost no
# hits (1 in WT vs GFP, 0 in Del vs GFP) and is not informative. Because SRC
# and HCK are closely related Src-family kinases sharing a large substrate
# overlap, we instead screen the HCK DE table against the SRC substrate list
# (229 curated substrates, 103 detected here). This recovers 34 and 10 hits in
# the two HCK contrasts, providing sufficient signal for cross-experiment
# comparison while remaining biologically justified by the kinase family
# relationship.
hck_de_pro <- read_csv(
  "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617/DE_results_perKinase/DE_HCK_bpca_vsn_50_result_pro.csv",
  show_col_types = FALSE
)
hck_on_src_result <- match_substrates(
  de_df      = hck_de_pro,
  sig_cols   = c(WT = "HCK_WT_vs_GFP_significant", Del = "HCK_Del_vs_GFP_significant"),
  substrates = src_substrates
)
cat("\n=== HCK experiment (SRC substrates) ===\n\n")
print_substrate_summary(hck_on_src_result)

# --- Cross-experiment comparison ---
cross <- compare_experiments(src_result, hck_on_src_result,
                              label_a = "SRC_exp", label_b = "HCK_exp")
cat("\n=== Cross-experiment comparison ===\n\n")
print_cross_comparison(cross)

# =============================================================================
# EXPORT TO CSV
# =============================================================================

# helper: flatten one match_substrates result to tidy rows
result_to_df <- function(result, experiment) {
  rows <- list()
  for (label in names(result$per_contrast)) {
    pc <- result$per_contrast[[label]]
    rows[[length(rows) + 1]] <- data.frame(
      experiment   = experiment,
      contrast     = label,
      n_DE_total   = pc$n_DE_total,
      n_substrates = pc$n_substrates,
      gene         = if (length(pc$genes) > 0) pc$genes else NA_character_,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

# 1. per-experiment substrate hits
hits_df <- rbind(
  result_to_df(src_result,        "SRC_exp"),
  result_to_df(hck_on_src_result, "HCK_exp_on_SRC_substrates")
)
write.csv(hits_df,
          file.path(out_dir, "harmonizome_substrate_hits.csv"),
          row.names = FALSE)
message("Wrote harmonizome_substrate_hits.csv")

# 2. background overlap
bg_df <- rbind(
  data.frame(experiment           = "SRC_exp",
             n_background_genes   = src_result$n_background_genes,
             n_background_overlap = src_result$n_background_overlap,
             gene                 = src_result$background_overlap,
             stringsAsFactors = FALSE),
  data.frame(experiment           = "HCK_exp_on_SRC_substrates",
             n_background_genes   = hck_on_src_result$n_background_genes,
             n_background_overlap = hck_on_src_result$n_background_overlap,
             gene                 = hck_on_src_result$background_overlap,
             stringsAsFactors = FALSE)
)
write.csv(bg_df,
          file.path(out_dir, "harmonizome_background_overlap.csv"),
          row.names = FALSE)
message("Wrote harmonizome_background_overlap.csv")

# 3. cross-experiment comparison
cross_rows <- list()
for (key in names(cross)) {
  cc <- cross[[key]]
  make_rows <- function(genes, category) {
    data.frame(
      comparison = key,
      label_a    = cc$label_a, n_a = cc$n_a,
      label_b    = cc$label_b, n_b = cc$n_b,
      gene       = if (length(genes) > 0) genes else NA_character_,
      category   = category,
      stringsAsFactors = FALSE
    )
  }
  cross_rows[[length(cross_rows) + 1]] <- make_rows(cc$shared,      "shared")
  cross_rows[[length(cross_rows) + 1]] <- make_rows(cc$unique_to_a, "unique_to_a")
  cross_rows[[length(cross_rows) + 1]] <- make_rows(cc$unique_to_b, "unique_to_b")
}
cross_df <- do.call(rbind, cross_rows)
write.csv(cross_df,
          file.path(out_dir, "harmonizome_cross_experiment.csv"),
          row.names = FALSE)
message("Wrote harmonizome_cross_experiment.csv")

# =============================================================================
# PEPTIDE-LEVEL pTyr CHECK
# =============================================================================
# For every substrate-overlap DE protein hit in hits_df, resolve whether that
# gene has a pTyr-modified peptide, and whether that peptide is itself
# significantly DE in the SAME contrast -- i.e. whether the protein-level DE
# signal is actually backed by pTyr evidence, or could be driven by
# unmodified peptide abundance / pThr / pSer sites instead.
#
# Peptide-level phospho maps (Gene, pTyr flag, per-contrast "_significant"
# columns) come from the A1 scripts:
#   - SRC: scripts_updated/A1_Annotate_DE_peptides_w_phospho_modifications.R
#   - HCK: A1_perKinase_Annotate_DE_peptides_phospho_patterns.R

src_pep <- read_csv(
  "/media/akira/argentee/proteome/251014_FragPipeAnalystR_1.1.0_MaxLFQ_250527/consensus/DE_bpca_vsn_50_peptide_phosphoMAP.csv",
  show_col_types = FALSE
)

hck_pep <- read_csv(
  "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617/consensus_perKinase/DE_HCK_bpca_vsn_50_peptide_phosphoMAP.csv",
  show_col_types = FALSE
)

pep_tables <- list(
  SRC_exp                   = src_pep,
  HCK_exp_on_SRC_substrates = hck_pep
)

sig_col_map <- list(
  SRC_exp                   = c(WT = "GFP_vs_WT_significant",     P8E2 = "GFP_vs_P8E2_significant"),
  HCK_exp_on_SRC_substrates = c(WT = "HCK_WT_vs_GFP_significant", Del  = "HCK_Del_vs_GFP_significant")
)

check_gene_pTyr <- function(experiment, contrast, gene) {
  pep_df  <- pep_tables[[experiment]]
  sig_col <- sig_col_map[[experiment]][[contrast]]

  gene_peptides    <- pep_df %>% filter(Gene == gene)
  pTyr_peptides    <- gene_peptides %>% filter(pTyr == TRUE)
  pTyr_DE_peptides <- pTyr_peptides %>% filter(.data[[sig_col]] == TRUE)

  tibble(
    experiment          = experiment,
    contrast            = contrast,
    gene                = gene,
    n_pTyr_peptides     = nrow(pTyr_peptides),
    pTyr_peptide_seqs   = paste(pTyr_peptides$Peptide_Sequence, collapse = "; "),
    n_pTyr_DE_peptides  = nrow(pTyr_DE_peptides),
    has_pTyr_DE_peptide = nrow(pTyr_DE_peptides) > 0,
    pTyr_DE_peptide_seqs = paste(pTyr_DE_peptides$Peptide_Sequence, collapse = "; ")
  )
}

pTyr_status_df <- hits_df %>%
  filter(!is.na(gene)) %>%
  rowwise() %>%
  reframe(check_gene_pTyr(experiment, contrast, gene)) %>%
  ungroup() %>%
  mutate(status = case_when(
    has_pTyr_DE_peptide ~ "pTyr DE peptide confirmed",
    n_pTyr_peptides > 0  ~ "pTyr peptide detected, not DE",
    TRUE                 ~ "No pTyr peptide detected"
  ))

write.csv(pTyr_status_df,
          file.path(out_dir, "harmonizome_substrate_pTyr_status.csv"),
          row.names = FALSE)
message("Wrote harmonizome_substrate_pTyr_status.csv")

pTyr_summary_df <- pTyr_status_df %>%
  group_by(experiment, contrast) %>%
  summarise(
    n_substrate_DE_genes     = n(),
    n_with_pTyr_DE_peptide   = sum(has_pTyr_DE_peptide),
    pct_with_pTyr_DE_peptide = round(100 * n_with_pTyr_DE_peptide / n_substrate_DE_genes, 1),
    .groups = "drop"
  )
cat("\n=== Substrate-overlap DE proteins confirmed by pTyr DE peptides ===\n\n")
print(pTyr_summary_df)

# =============================================================================
# PLOTS
# =============================================================================

contrast_order <- c("SRC\nGFP vs WT", "SRC\nGFP vs P8E2",
                    "HCK\nWT vs GFP", "HCK\nDel vs GFP")

# prepare hits table with display labels, plus the pTyr confirmation status
# resolved above (join adds `status`; genes/contrasts without a hit stay NA
# here and are set to "Not significant" once expanded onto the full grid)
hits_plot <- hits_df %>%
  filter(!is.na(gene)) %>%
  mutate(contrast_label = case_when(
    experiment == "SRC_exp"                   & contrast == "WT"   ~ "SRC\nGFP vs WT",
    experiment == "SRC_exp"                   & contrast == "P8E2" ~ "SRC\nGFP vs P8E2",
    experiment == "HCK_exp_on_SRC_substrates" & contrast == "WT"   ~ "HCK\nWT vs GFP",
    experiment == "HCK_exp_on_SRC_substrates" & contrast == "Del"  ~ "HCK\nDel vs GFP"
  )) %>%
  left_join(pTyr_status_df %>% select(experiment, contrast, gene, status),
            by = c("experiment", "contrast", "gene"))

# --- Heatmap ---

status_levels <- c("Not significant", "No pTyr peptide detected",
                    "pTyr peptide detected, not DE", "pTyr DE peptide confirmed")

all_genes     <- sort(unique(hits_plot$gene))
all_contrasts <- contrast_order

heatmap_df <- expand.grid(gene = all_genes, contrast_label = all_contrasts,
                           stringsAsFactors = FALSE) %>%
  left_join(hits_plot %>% select(gene, contrast_label, status),
            by = c("gene", "contrast_label")) %>%
  mutate(
    status = ifelse(is.na(status), "Not significant", status),
    hit    = status != "Not significant"
  )

gene_order <- heatmap_df %>%
  select(gene, contrast_label, hit) %>%
  pivot_wider(names_from = contrast_label, values_from = hit,
              values_fill = FALSE) %>%
  arrange(desc(.data[[contrast_order[1]]]),
          desc(.data[[contrast_order[3]]]),
          desc(.data[[contrast_order[2]]]),
          desc(.data[[contrast_order[4]]]),
          gene) %>%
  pull(gene)

heatmap_df <- heatmap_df %>%
  mutate(
    gene           = factor(gene, levels = rev(gene_order)),
    contrast_label = factor(contrast_label, levels = contrast_order),
    status         = factor(status, levels = status_levels),
    exp_group      = factor(
      ifelse(grepl("^SRC", contrast_label),
             "SRC experiment\n(SRC substrates)",
             "HCK experiment\n(SRC substrates)"),
      levels = c("SRC experiment\n(SRC substrates)", "HCK experiment\n(SRC substrates)")
    ),
    contrast_short = factor(
      case_when(
        contrast_label == "SRC\nGFP vs WT"   ~ "GFP vs WT",
        contrast_label == "SRC\nGFP vs P8E2" ~ "GFP vs P8E2",
        contrast_label == "HCK\nWT vs GFP"   ~ "WT vs GFP",
        contrast_label == "HCK\nDel vs GFP"  ~ "Del vs GFP"
      ),
      levels = c("GFP vs WT", "GFP vs P8E2", "WT vs GFP", "Del vs GFP")
    )
  )

# Same color scheme as harmonizome_substrate_pTyr_peptide_check.R's bar chart:
# dark blue = confirmed hit (formerly the flat "Hit" color), light blue =
# pTyr peptide seen but not itself DE, grey = no pTyr peptide evidence at all,
# near-white = not a substrate-overlap DE hit in this contrast.
p_heat <- ggplot(heatmap_df, aes(x = contrast_short, y = gene, fill = status)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_manual(values = c(
    "Not significant"                = "#F7F7F7",
    "No pTyr peptide detected"       = "#D9D9D9",
    "pTyr peptide detected, not DE"  = "#92C5DE",
    "pTyr DE peptide confirmed"      = "#2166AC"
  ), name = NULL, drop = FALSE) +
  facet_grid(cols = vars(exp_group), scales = "free_x", space = "free_x") +
  labs(
    title    = "SRC-family substrate hits across contrasts",
    subtitle = "PhosphoSitePlus SRC substrates (Harmonizome); HCK screened on SRC substrate list.\nFill resolves each protein-level hit by peptide-level pTyr DE evidence.",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(size = 9, face = "bold"),
    axis.text.y      = element_text(size = 9),
    panel.grid       = element_blank(),
    legend.position  = "bottom",
    legend.direction = "vertical",
    plot.title       = element_text(face = "bold"),
    plot.subtitle    = element_text(size = 9, color = "grey40"),
    strip.text       = element_text(size = 10, face = "bold"),
    strip.background = element_rect(fill = "grey92", color = NA),
    panel.spacing    = unit(0.6, "lines")
  )

ggsave(file.path(out_dir, "harmonizome_heatmap_substrate_hits.pdf"),
       p_heat, width = 6.5, height = 11)
ggsave(file.path(out_dir, "harmonizome_heatmap_substrate_hits.png"),
       p_heat, width = 6.5, height = 11, dpi = 300)
message("Saved harmonizome_heatmap_substrate_hits.pdf / .png")

# --- Venn diagram: SRC WT vs HCK WT (primary comparison) ---
# 
# src_wt_genes <- hits_plot %>%
#   filter(experiment == "SRC_exp", contrast == "WT") %>%
#   pull(gene)
# 
# hck_wt_genes <- hits_plot %>%
#   filter(experiment == "HCK_exp_on_SRC_substrates", contrast == "WT") %>%
#   pull(gene)
# 
# venn_list <- list(
#   "SRC  GFP vs WT\n(15 hits)" = src_wt_genes,
#   "HCK  WT vs GFP\n(34 hits)" = hck_wt_genes
# )
# 
# p_venn <- ggVennDiagram(
#   venn_list,
#   label_alpha = 0,
#   set_color   = c("#D6604D", "#4393C3"),
#   edge_size   = 1
# ) +
#   scale_fill_gradient(low = "#F7F7F7", high = "#92C5DE") +
#   scale_color_manual(values = c("#D6604D", "#4393C3")) +
#   labs(
#     title    = "SRC substrate overlap: SRC WT vs HCK WT",
#     subtitle = "Genes from SRC-family substrate list (Harmonizome/PhosphoSitePlus)"
#   ) +
#   theme(
#     legend.position = "none",
#     plot.title      = element_text(face = "bold", size = 12),
#     plot.subtitle   = element_text(size = 9, color = "grey40")
#   )
# 
# ggsave(file.path(out_dir, "harmonizome_venn_SRCwt_vs_HCKwt.pdf"),
#        p_venn, width = 6, height = 5)
# ggsave(file.path(out_dir, "harmonizome_venn_SRCwt_vs_HCKwt.png"),
#        p_venn, width = 6, height = 5, dpi = 300)
# message("Saved harmonizome_venn_SRCwt_vs_HCKwt.pdf / .png")
