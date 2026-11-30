# Liver RNA-seq - GSEA-informed (mito) genes x plasma metabolomics
# Anna Giannakogeorgou

# Packages
library(tidyverse)
library(phyloseq)
library(ComplexHeatmap)
library(circlize)
library(MetBrewer)
library(grid)
source("scripts/assets/functions.R")

# Avoid Bioconductor masking dplyr verbs
select <- dplyr::select
rename <- dplyr::rename
count <- dplyr::count
filter <- dplyr::filter
slice <- dplyr::slice

# Theme
renoir_15 <- met.brewer("Renoir", n = 15)

# Output directories
gsea_dir <- "results/tables/RNAseq/liver/gsea"
table_dir <- "results/tables/RNAseq/liver/LE_metabolite_correlations"
plot_dir <- "results/graphs/RNAseq/liver/LE_metabolite_correlations"
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Data
pathway_gene_membership <- readRDS(file.path(gsea_dir, "liver_selected_pathway_gene_membership.rds"))
selected_gene_annot <- readRDS(file.path(gsea_dir, "liver_selected_gene_annotations.rds"))
expr_selected_bc <- readRDS(file.path(gsea_dir, "liver_selected_genes_vst_batchcorrected.rds"))
coldata_grp <- readRDS(file.path(gsea_dir, "liver_selected_genes_coldata.rds"))
metab <- readRDS("data/processed_data/BARIA_metabolon_clean.RDS")

#### Baseline metabolomics ####
# Metabolites already filtered, log10-transformed and standardized
metab_mat <- as(otu_table(metab), "matrix")

if (taxa_are_rows(metab)) {
  metab_mat <- t(metab_mat)
}

metab_v0 <- metab_mat |>
  as.data.frame() |>
  rownames_to_column("sample") |>
  as_tibble() |>
  filter(str_detect(sample, "_v0$")) |>
  mutate(
    id = sample |>
      str_remove("^BARIA_") |>
      str_remove("_v0$")
  ) |>
  select(-sample) |>
  relocate(id)

# Restrict to participants with liver RNA-seq
metab_liver_v0 <- metab_v0 |>
  filter(id %in% coldata_grp$id)

# Metabolite QC
metab_qc <- metab_liver_v0 |>
  pivot_longer(-id, names_to = "feature", values_to = "level") |>
  group_by(feature) |>
  summarize(
    perc_missing = 100 * mean(!is.finite(level)),
    sd = sd(level[is.finite(level)]),
    .groups = "drop"
  )

# Retain metabolites with complete observations and nonzero variance
metabolites_all <- metab_qc |>
  filter(perc_missing == 0, is.finite(sd), sd > 0) |>
  pull(feature)

metab_liver_v0 <- metab_liver_v0 |>
  select(id, all_of(metabolites_all))

#### Metabolite pathway annotations ####
metab_annot <- as(tax_table(metab), "matrix") |>
  as.data.frame() |>
  rownames_to_column("feature") |>
  as_tibble() |>
  filter(feature %in% metabolites_all) |>
  mutate(
    metabolite_name = metabolite_label(feature),
    pct_imputed = as.numeric(pct_imputed)
  )

# Metabolites per super-pathway
metab_super_counts <- metab_annot |>
  count(SUPER_PATHWAY, sort = TRUE)

# Metabolites per sub-pathway
metab_sub_counts <- metab_annot |>
  count(SUPER_PATHWAY, SUB_PATHWAY) |>
  arrange(SUPER_PATHWAY, desc(n))

#### Liver gene expression ####
# Batch-corrected VST expression
liver_vst_bc <- expr_selected_bc |>
  t() |>
  as.data.frame() |>
  rownames_to_column("id") |>
  as_tibble()

#### LE genes per database ####
# Unique main-model LE genes per biological process and database
LE_database_membership <- pathway_gene_membership |>
  filter(in_le_main) |>
  distinct(collection_label, process, ensgene, gene_label)

LE_database_counts <- LE_database_membership |>
  count(collection_label, process, name = "n_LE")

# Descriptive overlap across databases within each biological process
LE_database_overlap <- LE_database_membership |>
  group_by(process, ensgene, gene_label) |>
  summarize(
    Hallmark = any(collection_label == "Hallmark"),
    Reactome = any(collection_label == "Reactome"),
    MitoPathways = any(collection_label == "MitoPathways"),
    n_databases = n_distinct(collection_label),
    .groups = "drop"
  )

LE_database_overlap_counts <- LE_database_overlap |>
  count(process, n_databases, name = "n_LE")

#### MitoPathways LE genes ####
# Unique main-model LE genes from selected mitochondrial pathways
LE_mito_membership <- pathway_gene_membership |>
  filter(collection_label == "MitoPathways", in_le_main) |>
  group_by(ensgene) |>
  summarize(
    LE_mito_oxphos = any(process == "OXPHOS"),
    LE_mito_lipid = any(process == "Lipid metabolism"),
    n_mito_pathways = n_distinct(pathway_id),
    mito_pathways = paste(sort(unique(pathway_name)), collapse = "; "),
    .groups = "drop"
  ) |>
  mutate(
    mito_process = case_when(
      LE_mito_oxphos & LE_mito_lipid ~ "Both",
      LE_mito_oxphos ~ "OXPHOS",
      LE_mito_lipid ~ "Lipid metabolism"
    )
  )

LE_mito_ids <- LE_mito_membership$ensgene

#### Spearman correlations ####
# Match participants and calculate correlations for unique feature pairs
cor_matrix <- function(gene_df, omics_df, gene_cols, omics_cols) {

  shared_ids <- intersect(gene_df$id, omics_df$id)

  gene_mat <- gene_df |>
    slice(match(shared_ids, id)) |>
    select(all_of(gene_cols)) |>
    as.matrix()

  omics_mat <- omics_df |>
    slice(match(shared_ids, id)) |>
    select(all_of(omics_cols)) |>
    as.matrix()

  n <- length(shared_ids)

  stopifnot(
    !anyDuplicated(gene_df$id),
    !anyDuplicated(omics_df$id),
    n > 2,
    all(is.finite(gene_mat)),
    all(is.finite(omics_mat)),
    all(apply(gene_mat, 2, sd) > 0),
    all(apply(omics_mat, 2, sd) > 0)
  )

  # Spearman correlation coefficients
  rho_mat <- cor(gene_mat, omics_mat, method = "spearman")

  # Approximate two-sided p-values
  t_mat <- rho_mat * sqrt((n - 2) / pmax(1 - rho_mat^2, 0))
  p_mat <- 2 * pt(-abs(t_mat), df = n - 2)

  # BH correction across all tested feature pairs
  tibble(
    ensgene = rep(rownames(rho_mat), times = ncol(rho_mat)),
    feature = rep(colnames(rho_mat), each = nrow(rho_mat)),
    n = n,
    rho = as.vector(rho_mat),
    pvalue = as.vector(p_mat)
  ) |>
    mutate(padj = p.adjust(pvalue, method = "BH")) |>
    arrange(padj, pvalue)
}

#### MitoPathways LE genes x plasma metabolome ####
# Exploratory correlations using batch-corrected VST expression
cor_LE_metab_mito <- cor_matrix(
  gene_df = liver_vst_bc,
  omics_df = metab_liver_v0,
  gene_cols = LE_mito_ids,
  omics_cols = metabolites_all
) |>
  left_join(LE_mito_membership, by = "ensgene") |>
  left_join(
    selected_gene_annot |>
      select(ensgene, gene_label, symbol, description, mito_localization, mito_function),
    by = "ensgene"
  ) |>
  left_join(
    metab_annot |>
      select(feature, metabolite_name, SUPER_PATHWAY, SUB_PATHWAY, pct_imputed),
    by = "feature"
  ) |>
  mutate(
    sig = padj < 0.05,
    direction = case_when(
      rho > 0 ~ "Positive",
      rho < 0 ~ "Negative",
      TRUE ~ "Zero"
    )
  )

cor_LE_metab_mito_sig <- cor_LE_metab_mito |>
  filter(sig)

#### Summary of gene-metabolite associations ####
cor_LE_metab_summary <- cor_LE_metab_mito |>
  summarize(
    n_participants = dplyr::first(n),
    n_genes = n_distinct(ensgene),
    n_metabolites = n_distinct(feature),
    n_tests = n(),
    n_sig = sum(sig),
    n_genes_sig = n_distinct(ensgene[sig]),
    n_metabolites_sig = n_distinct(feature[sig])
  )

# Significant associations per mitochondrial process
cor_LE_metab_process <- cor_LE_metab_mito_sig |>
  group_by(mito_process) |>
  summarize(
    n_associations = n(),
    n_genes = n_distinct(ensgene),
    n_metabolites = n_distinct(feature),
    n_positive = sum(rho > 0),
    n_negative = sum(rho < 0),
    .groups = "drop"
  )

# Significant associations per metabolite pathway
cor_LE_metab_pathways <- cor_LE_metab_mito_sig |>
  count(SUPER_PATHWAY, SUB_PATHWAY, sort = TRUE, name = "n_associations")

#### Metabolites selected for downstream integration ####
# At least one significant association with a MitoPathways LE gene
metabolites_LE_hits <- unique(cor_LE_metab_mito_sig$feature)

metab_LE_annot <- metab_annot |>
  filter(feature %in% metabolites_LE_hits)

# Summarize gene associations per selected metabolite
metab_LE_summary <- cor_LE_metab_mito_sig |>
  group_by(feature) |>
  summarize(
    n_genes = n_distinct(ensgene),
    n_OXPHOS = n_distinct(ensgene[LE_mito_oxphos]),
    n_lipid = n_distinct(ensgene[LE_mito_lipid]),
    n_positive = sum(rho > 0),
    n_negative = sum(rho < 0),
    associated_genes = paste(sort(unique(gene_label)), collapse = "; "),
    max_abs_rho = max(abs(rho)),
    min_padj = min(padj),
    .groups = "drop"
  ) |>
  left_join(metab_LE_annot, by = "feature") |>
  arrange(desc(n_genes), min_padj)

# Save results
saveRDS(cor_LE_metab_mito, file.path(table_dir, "liver_LE_metab_mito.RDS"))
saveRDS(cor_LE_metab_mito_sig, file.path(table_dir, "liver_LE_metab_mito_sig.RDS"))
saveRDS(metab_liver_v0, file.path(table_dir, "liver_metabolites_v0.RDS"))
saveRDS(metab_annot, file.path(table_dir, "liver_metabolite_annotations.RDS"))
saveRDS(metab_LE_summary, file.path(table_dir, "liver_LE_metabolite_summary.RDS"))

#### ComplexHeatmap: MitoPathways LE genes x metabolites ####
# Retain genes and metabolites with at least one significant association
genes_keep <- unique(cor_LE_metab_mito_sig$ensgene)
metabs_keep <- unique(cor_LE_metab_mito_sig$feature)

heatmap_df <- cor_LE_metab_mito |>
  filter(ensgene %in% genes_keep, feature %in% metabs_keep)

# Correlation and adjusted p-value matrices
rho_mat <- heatmap_df |>
  select(feature, ensgene, rho) |>
  pivot_wider(names_from = ensgene, values_from = rho) |>
  column_to_rownames("feature") |>
  as.matrix()

fdr_mat <- heatmap_df |>
  select(feature, ensgene, padj) |>
  pivot_wider(names_from = ensgene, values_from = padj) |>
  column_to_rownames("feature") |>
  as.matrix()

rho_mat <- rho_mat[metabs_keep, genes_keep, drop = FALSE]
fdr_mat <- fdr_mat[metabs_keep, genes_keep, drop = FALSE]

# Correlation colours
rho_max <- max(abs(rho_mat), na.rm = TRUE)
col_fun <- colorRamp2(c(-rho_max, 0, rho_max), c(renoir_15[14], "white", renoir_15[6]))

# Metabolite super-pathway colours
pathway_colors <- c(
  "Amino Acid"                        = "#3C9189",
  "Carbohydrate"                      = "#765135",
  "Cofactors and Vitamins"            = "#385C7E",
  "Energy"                            = "#3E6330",
  "Lipid"                             = "#CCA38D",
  "Nucleotide"                        = "#8EAFCF",
  "Peptide"                           = "#96B485",
  "Xenobiotics"                       = "#814956",
  "Partially Characterized Molecules" = "#6A4F7E",
  "Unknown"                           = "#BBBBBB"
)

# Mitochondrial process colours
mito_colors <- c(
  "OXPHOS"           = "#385C7E",
  "Lipid metabolism" = "#CCA38D",
  "Both"             = "#6A4F7E"
)

# Significance legend
lgd_sig <- Legend(
  labels = c("q < 0.05", "q < 0.01", "q < 0.001"),
  title = "Significance",
  type = "points",
  pch = c("*", "**", "***"),
  legend_gp = gpar(col = "black")
)

# Heatmap function
plot_mito_heatmap <- function(rho, fdr, title) {

  fdr <- fdr[rownames(rho), colnames(rho), drop = FALSE]

  # Metabolite annotations
  pathway_anno <- metab_annot$SUPER_PATHWAY[match(rownames(rho), metab_annot$feature)]
  pathway_anno[is.na(pathway_anno)] <- "Unknown"

  side_anno <- rowAnnotation(
    `Super pathway` = pathway_anno,
    col = list(`Super pathway` = pathway_colors),
    show_annotation_name = TRUE,
    annotation_name_gp = gpar(fontsize = 8),
    annotation_name_side = "bottom",
    annotation_name_rot = 45
  )

  # Mitochondrial process annotation
  mito_anno <- LE_mito_membership$mito_process[match(colnames(rho), LE_mito_membership$ensgene)]

  top_anno <- HeatmapAnnotation(
    `Mitochondrial process` = mito_anno,
    col = list(`Mitochondrial process` = mito_colors),
    annotation_name_gp = gpar(fontsize = 8),
    annotation_name_side = "left"
  )

  # Readable labels
  gene_labels <- selected_gene_annot$gene_label[match(colnames(rho), selected_gene_annot$ensgene)]
  metab_labels <- metab_annot$metabolite_name[match(rownames(rho), metab_annot$feature)]

  Heatmap(
    rho,
    name = "Spearman rho",
    col = col_fun,
    left_annotation = side_anno,
    top_annotation = top_anno,
    rect_gp = gpar(col = "white", lwd = 0.7),
    cell_fun = function(j, i, x, y, width, height, fill) {
      p <- fdr[i, j]
      stars <- if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
      if (stars != "") grid.text(stars, x, y, gp = gpar(fontsize = 10, col = "black"))
    },
    column_labels = gene_labels,
    row_labels = metab_labels,
    column_names_gp = gpar(fontsize = 9, fontface = "italic"),
    column_names_rot = 45,
    row_names_gp = gpar(fontsize = 9),
    row_names_side = "left",
    row_names_max_width = unit(14, "cm"),
    cluster_rows = nrow(rho) > 1,
    cluster_columns = ncol(rho) > 1,
    show_column_dend = FALSE,
    show_row_dend = FALSE,
    column_title = title
  )
}

#### Full heatmap ####
ht_mito <- plot_mito_heatmap(
  rho_mat,
  fdr_mat,
  title = "MitoPathways LE genes x plasma metabolites"
)

pdf(file.path(plot_dir, "mito_LE_metabolite_heatmap.pdf"), width = 15, height = 12)
draw(
  ht_mito,
  heatmap_legend_side = "right", annotation_legend_side = "right",
  annotation_legend_list = list(lgd_sig),
  padding = unit(c(20, 10, 4, 4), "mm")
)
dev.off()

draw(
  ht_mito,
  heatmap_legend_side = "right", annotation_legend_side = "right",
  annotation_legend_list = list(lgd_sig)
)

#### Compact heatmap ####
# Retain genes with at least two significant metabolite associations
gene_sig_counts <- cor_LE_metab_mito_sig |>
  count(ensgene, gene_label, mito_process, name = "n_sig", sort = TRUE)

genes_compact <- gene_sig_counts |>
  filter(n_sig >= 2) |>
  pull(ensgene)

# Retain metabolites significantly associated with the selected genes
metabs_compact <- cor_LE_metab_mito_sig |>
  filter(ensgene %in% genes_compact) |>
  distinct(feature) |>
  pull(feature)

rho_compact <- rho_mat[metabs_compact, genes_compact, drop = FALSE]
fdr_compact <- fdr_mat[metabs_compact, genes_compact, drop = FALSE]

ht_mito_compact <- plot_mito_heatmap(
  rho_compact,
  fdr_compact,
  title = "MitoPathways LE genes with multiple metabolite associations"
)

pdf(file.path(plot_dir, "mito_LE_metabolite_heatmap_compact.pdf"), width = 12, height = 10)
draw(
  ht_mito_compact,
  heatmap_legend_side = "right", annotation_legend_side = "right",
  annotation_legend_list = list(lgd_sig),
  padding = unit(c(20, 10, 4, 4), "mm")
)
dev.off()

draw(
  ht_mito_compact,
  heatmap_legend_side = "right", annotation_legend_side = "right",
  annotation_legend_list = list(lgd_sig)
)

#### Scatter plots: significant gene-metabolite associations ####
scatter_dir <- file.path(plot_dir, "scatter")
dir.create(scatter_dir, recursive = TRUE, showWarnings = FALSE)

# Format adjusted p-values for plot annotations
format_fdr <- function(p) if_else(p < 0.001, "q < 0.001", sprintf("q = %.3f", p))

# One panel per gene
for (gene_id in genes_keep) {

  sig_gene <- cor_LE_metab_mito_sig |>
    filter(ensgene == gene_id) |>
    arrange(padj)

  sig_metabs <- sig_gene$feature
  gene_label <- unique(sig_gene$gene_label)

  ncol_used <- min(4, length(sig_metabs))
  nrow_used <- ceiling(length(sig_metabs) / ncol_used)

  # Match gene expression and metabolite abundances
  df <- liver_vst_bc |>
    select(id, expression = all_of(gene_id)) |>
    inner_join(
      metab_liver_v0 |>
        select(id, all_of(sig_metabs)) |>
        pivot_longer(-id, names_to = "feature", values_to = "level"),
      by = "id"
    ) |>
    left_join(
      sig_gene |>
        select(feature, metabolite_name, rho, padj),
      by = "feature"
    ) |>
    mutate(feature = factor(feature, levels = sig_metabs))

  # Facet labels
  facet_labels <- setNames(
    str_wrap(sig_gene$metabolite_name, 25),
    sig_gene$feature
  )

  # Correlation annotations
  ann <- df |>
    distinct(feature, rho, padj) |>
    mutate(label = sprintf("rho = %.2f\n%s", rho, format_fdr(padj)))

  p <- ggplot(df, aes(expression, level)) +
    geom_point(alpha = 0.5, size = 1, color = renoir_15[14]) +
    geom_smooth(method = "lm", se = FALSE, color = renoir_15[6], linewidth = 0.6) +
    geom_text(
      data = ann, aes(label = label),
      x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3,
      inherit.aes = FALSE, size = 2.5
    ) +
    facet_wrap(
      ~ feature, scales = "free_y", ncol = ncol_used,
      labeller = as_labeller(facet_labels)
    ) +
    labs(
      title = gene_label,
      subtitle = unique(sig_gene$mito_process),
      x = "Batch-corrected VST expression",
      y = "Metabolite level (z-scored log10)"
    ) +
    theme_minimal_custom() +
    theme(
      strip.text = element_text(size = 8),
      plot.title = element_text(size = 10, face = "italic")
    )
  ggsave(
    file.path(scatter_dir, paste0("correlation_scatter_", gene_label |> str_replace_all("[^A-Za-z0-9]+", "_"), "_", gene_id, ".pdf")),
    p, width = 2.8 * ncol_used + 0.5, height = 2.8 * nrow_used + 0.6
  )
}