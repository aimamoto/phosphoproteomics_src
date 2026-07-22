# =============================================================================
# harmonizome_plot_results.R
#
# Produces two visualizations from harmonizome substrate overlap results:
#   1. Heatmap  -- all substrate hit genes x 4 contrasts (presence/absence)
#   2. Venn     -- SRC WT vs HCK WT gene-set overlap (primary comparison)
#
# Requires: ggplot2, dplyr, readr, tidyr, ggVennDiagram
# install.packages(c("ggplot2", "dplyr", "readr", "tidyr", "ggVennDiagram"))
# =============================================================================

library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)
library(ggVennDiagram)

data_dir <- "/media/akira/argentee/proteome/260618_FragpipeAnalystR_260617/scripts_perkinase"
out_dir  <- data_dir

hits <- read_csv(file.path(data_dir, "harmonizome_substrate_hits.csv"),
                 show_col_types = FALSE)

# clean contrast labels for display
hits <- hits %>%
  mutate(contrast_label = case_when(
    experiment == "SRC_exp"                   & contrast == "WT"   ~ "SRC\nGFP vs WT",
    experiment == "SRC_exp"                   & contrast == "P8E2" ~ "SRC\nGFP vs P8E2",
    experiment == "HCK_exp_on_SRC_substrates" & contrast == "WT"   ~ "HCK\nWT vs GFP",
    experiment == "HCK_exp_on_SRC_substrates" & contrast == "Del"  ~ "HCK\nDel vs GFP"
  )) %>%
  filter(!is.na(gene))   # drop NA placeholder rows (contrasts with 0 hits)

contrast_order <- c("SRC\nGFP vs WT", "SRC\nGFP vs P8E2",
                    "HCK\nWT vs GFP", "HCK\nDel vs GFP")

# =============================================================================
# 1. HEATMAP
# =============================================================================

all_genes     <- sort(unique(hits$gene))
all_contrasts <- contrast_order

heatmap_df <- expand.grid(gene = all_genes, contrast_label = all_contrasts,
                           stringsAsFactors = FALSE) %>%
  left_join(hits %>% select(gene, contrast_label) %>% mutate(hit = TRUE),
            by = c("gene", "contrast_label")) %>%
  mutate(hit = ifelse(is.na(hit), FALSE, hit))

# order genes: shared-first, then by column order, then alphabetically
gene_order <- heatmap_df %>%
  pivot_wider(names_from = contrast_label, values_from = hit,
              values_fill = FALSE) %>%
  arrange(desc(.data[[contrast_order[1]]]),
          desc(.data[[contrast_order[3]]]),
          desc(.data[[contrast_order[2]]]),
          desc(.data[[contrast_order[4]]]),
          gene) %>%
  pull(gene)

# add experiment group for facet brackets and short x-axis labels
heatmap_df <- heatmap_df %>%
  mutate(
    gene           = factor(gene, levels = rev(gene_order)),
    contrast_label = factor(contrast_label, levels = contrast_order),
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

p_heat <- ggplot(heatmap_df, aes(x = contrast_short, y = gene, fill = hit)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_manual(values = c("TRUE" = "#2166AC", "FALSE" = "#F7F7F7"),
                    labels = c("TRUE" = "Hit", "FALSE" = "Not significant"),
                    name = NULL) +
  facet_grid(cols = vars(exp_group), scales = "free_x", space = "free_x") +
  labs(
    title    = "SRC-family substrate hits across contrasts",
    subtitle = "PhosphoSitePlus SRC substrates (Harmonizome); HCK screened on SRC substrate list",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x        = element_text(size = 9, face = "bold"),
    axis.text.y        = element_text(size = 9),
    panel.grid         = element_blank(),
    legend.position    = "bottom",
    plot.title         = element_text(face = "bold"),
    plot.subtitle      = element_text(size = 9, color = "grey40"),
    strip.text         = element_text(size = 10, face = "bold"),
    strip.background   = element_rect(fill = "grey92", color = NA),
    panel.spacing      = unit(0.6, "lines")
  )

ggsave(file.path(out_dir, "harmonizome_heatmap_substrate_hits.pdf"),
       p_heat, width = 6.5, height = 11)
ggsave(file.path(out_dir, "harmonizome_heatmap_substrate_hits.png"),
       p_heat, width = 6.5, height = 11, dpi = 300)
message("Saved harmonizome_heatmap_substrate_hits.pdf / .png")

# =============================================================================
# 2. VENN DIAGRAM  --  SRC WT vs HCK WT (primary comparison)
# =============================================================================

src_wt_genes <- hits %>%
  filter(experiment == "SRC_exp", contrast == "WT") %>%
  pull(gene)

hck_wt_genes <- hits %>%
  filter(experiment == "HCK_exp_on_SRC_substrates", contrast == "WT") %>%
  pull(gene)

venn_list <- list(
  "SRC  GFP vs WT\n(15 hits)"  = src_wt_genes,
  "HCK  WT vs GFP\n(34 hits)"  = hck_wt_genes
)

p_venn <- ggVennDiagram(
  venn_list,
  label_alpha = 0,
  set_color   = c("#D6604D", "#4393C3"),
  edge_size   = 1
) +
  scale_fill_gradient(low = "#F7F7F7", high = "#92C5DE") +
  scale_color_manual(values = c("#D6604D", "#4393C3")) +
  labs(
    title    = "SRC substrate overlap: SRC WT vs HCK WT",
    subtitle = "Genes from SRC-family substrate list (Harmonizome/PhosphoSitePlus)"
  ) +
  theme(
    legend.position = "none",
    plot.title      = element_text(face = "bold", size = 12),
    plot.subtitle   = element_text(size = 9, color = "grey40")
  )

ggsave(file.path(out_dir, "harmonizome_venn_SRCwt_vs_HCKwt.pdf"),
       p_venn, width = 6, height = 5)
ggsave(file.path(out_dir, "harmonizome_venn_SRCwt_vs_HCKwt.png"),
       p_venn, width = 6, height = 5, dpi = 300)
message("Saved harmonizome_venn_SRCwt_vs_HCKwt.pdf / .png")
