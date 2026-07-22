# =============================================================================
# harmonizome_substrate_pTyr_peptide_check.R
#
# Follow-up to A1_perKinase_Annotate_DE_peptides_phospho_patterns.R and
# harmonizome_substrate_overlap_rev2.R.
#
# Question: the SRC-substrate-database DE proteins identified by
# harmonizome_substrate_overlap_rev2.R (genes that are both (a) significantly
# DE at the PROTEIN level in a given contrast and (b) curated SRC substrates)
# -- do those same genes actually show up as pTyr-modified DE PEPTIDES in the
# matching contrast? Protein-level DE could be driven entirely by non-pTyr
# peptides (pThr/pSer, or unmodified), so this checks the peptide-level
# evidence directly.
#
# Inputs:
#   - harmonizome_substrate_hits.csv   (written by harmonizome_substrate_overlap_rev2.R;
#                                        re-run that script first if this is stale)
#   - consensus/DE_bpca_vsn_50_peptide_phosphoMAP.csv                  (SRC, from
#                                        scripts_updated/A1_Annotate_DE_peptides_w_phospho_modifications.R)
#   - consensus_perKinase/DE_HCK_bpca_vsn_50_peptide_phosphoMAP.csv    (HCK, from
#                                        A1_perKinase_Annotate_DE_peptides_phospho_patterns.R)
#
# Requires: dplyr, readr, tidyr, ggplot2
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)

out_dir <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617/scripts_perkinase"

# -----------------------------------------------------------------------------
# 1. Load the substrate-overlap DE protein hits (one row per gene per contrast)
# -----------------------------------------------------------------------------

hits_df <- read_csv(file.path(out_dir, "harmonizome_substrate_hits.csv"), show_col_types = FALSE) %>%
  filter(!is.na(gene))

# -----------------------------------------------------------------------------
# 2. Load peptide-level phospho DE maps (SRC + HCK) and the significance
#    column that corresponds to each (experiment, contrast) pair in hits_df.
# -----------------------------------------------------------------------------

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
  SRC_exp                   = c(WT = "GFP_vs_WT_significant",   P8E2 = "GFP_vs_P8E2_significant"),
  HCK_exp_on_SRC_substrates = c(WT = "HCK_WT_vs_GFP_significant", Del = "HCK_Del_vs_GFP_significant")
)

# -----------------------------------------------------------------------------
# 3. For every (experiment, contrast, gene) hit, pull that gene's peptides
#    from the matching phosphoMAP table and check for pTyr / pTyr+DE evidence.
# -----------------------------------------------------------------------------

check_gene <- function(experiment, contrast, gene) {
  pep_df  <- pep_tables[[experiment]]
  sig_col <- sig_col_map[[experiment]][[contrast]]

  gene_peptides <- pep_df %>% filter(Gene == gene)
  pTyr_peptides <- gene_peptides %>% filter(pTyr == TRUE)
  pTyr_DE_peptides <- pTyr_peptides %>% filter(.data[[sig_col]] == TRUE)

  tibble(
    experiment           = experiment,
    contrast              = contrast,
    gene                  = gene,
    n_peptides_total      = nrow(gene_peptides),
    n_pTyr_peptides       = nrow(pTyr_peptides),
    pTyr_peptide_seqs     = paste(pTyr_peptides$Peptide_Sequence, collapse = "; "),
    n_pTyr_DE_peptides    = nrow(pTyr_DE_peptides),
    has_pTyr_DE_peptide   = nrow(pTyr_DE_peptides) > 0,
    pTyr_DE_peptide_seqs  = paste(pTyr_DE_peptides$Peptide_Sequence, collapse = "; ")
  )
}

detail_df <- hits_df %>%
  rowwise() %>%
  reframe(check_gene(experiment, contrast, gene)) %>%
  ungroup()

write_csv(detail_df, file.path(out_dir, "substrate_pTyr_peptide_detail.csv"))
message("Wrote substrate_pTyr_peptide_detail.csv (", nrow(detail_df), " gene x contrast rows)")

# -----------------------------------------------------------------------------
# 4. Summarize: what fraction of substrate-overlap DE proteins are confirmed
#    by a pTyr peptide that is itself DE in the same contrast?
# -----------------------------------------------------------------------------

summary_df <- detail_df %>%
  group_by(experiment, contrast) %>%
  summarise(
    n_substrate_DE_genes    = n(),
    n_with_any_pTyr_peptide = sum(n_pTyr_peptides > 0),
    n_with_pTyr_DE_peptide  = sum(has_pTyr_DE_peptide),
    pct_with_pTyr_DE_peptide = round(100 * n_with_pTyr_DE_peptide / n_substrate_DE_genes, 1),
    .groups = "drop"
  )

write_csv(summary_df, file.path(out_dir, "substrate_pTyr_peptide_summary.csv"))
message("Wrote substrate_pTyr_peptide_summary.csv")

cat("\n=== SRC-substrate DE proteins confirmed by pTyr DE peptides ===\n\n")
print(summary_df)

cat("\n=== Confirmed genes (pTyr DE peptide present) ===\n\n")
detail_df %>%
  filter(has_pTyr_DE_peptide) %>%
  select(experiment, contrast, gene, n_pTyr_DE_peptides, pTyr_DE_peptide_seqs) %>%
  print(n = Inf)

cat("\n=== Substrate-overlap genes with NO pTyr DE peptide (protein-level hit only) ===\n\n")
detail_df %>%
  filter(!has_pTyr_DE_peptide) %>%
  select(experiment, contrast, gene, n_pTyr_peptides, n_peptides_total) %>%
  print(n = Inf)

# -----------------------------------------------------------------------------
# 5. Plot: stacked bar of confirmed vs. protein-only substrate hits, per contrast
# -----------------------------------------------------------------------------

contrast_label_map <- c(
  "SRC_exp.WT"                     = "SRC\nGFP vs WT",
  "SRC_exp.P8E2"                   = "SRC\nGFP vs P8E2",
  "HCK_exp_on_SRC_substrates.WT"   = "HCK\nWT vs GFP",
  "HCK_exp_on_SRC_substrates.Del"  = "HCK\nDel vs GFP"
)

plot_df <- detail_df %>%
  mutate(
    key    = paste(experiment, contrast, sep = "."),
    status = case_when(
      has_pTyr_DE_peptide  ~ "pTyr DE peptide confirmed",
      n_pTyr_peptides > 0  ~ "pTyr peptide detected, not DE",
      TRUE                 ~ "No pTyr peptide detected"
    ),
    contrast_label = factor(contrast_label_map[key], levels = contrast_label_map)
  ) %>%
  count(contrast_label, status, name = "n_genes") %>%
  mutate(status = factor(status, levels = c(
    "pTyr DE peptide confirmed", "pTyr peptide detected, not DE", "No pTyr peptide detected"
  )))

p_bar <- ggplot(plot_df, aes(x = contrast_label, y = n_genes, fill = status)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c(
    "pTyr DE peptide confirmed"      = "#2166AC",
    "pTyr peptide detected, not DE"  = "#92C5DE",
    "No pTyr peptide detected"       = "#D9D9D9"
  ), name = NULL) +
  labs(
    title    = "SRC-substrate DE proteins: peptide-level pTyr confirmation",
    subtitle = "Each bar = substrate-overlap DE proteins from harmonizome_substrate_overlap_rev2.R",
    x = NULL, y = "Number of substrate-overlap DE genes"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.title      = element_text(face = "bold"),
    plot.subtitle   = element_text(size = 9, color = "grey40")
  )

ggsave(file.path(out_dir, "substrate_pTyr_peptide_confirmation.pdf"), p_bar, width = 7, height = 6)
ggsave(file.path(out_dir, "substrate_pTyr_peptide_confirmation.png"), p_bar, width = 7, height = 6, dpi = 300)
message("Saved substrate_pTyr_peptide_confirmation.pdf / .png")
