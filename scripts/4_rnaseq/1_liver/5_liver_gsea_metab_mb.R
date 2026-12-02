# Liver RNA-seq - MitoPathways LE genes, plasma metabolites and gut microbial species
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
renoir_cols_20 <- met.brewer("Renoir", n = 20)
group_cols <- c("high" = renoir_cols_20[18], "modest/low" = renoir_cols_20[5])
gene_group_cols <- c("modest/low" = renoir_15[6], "high" = renoir_15[11])

# Output directories
gsea_dir <- "results/tables/RNAseq/liver/gsea"
table_dir <- "results/tables/RNAseq/liver/LE_metabolite_correlations"
plot_dir <- "results/graphs/RNAseq/liver/LE_metabolite_correlations"

scatter_dir <- file.path(plot_dir, "scatter")
scatter_individual_dir <- file.path(scatter_dir, "individual")
boxplot_dir <- file.path(plot_dir, "boxplots")
boxplot_individual_dir <- file.path(boxplot_dir, "individual")
gene_boxplot_dir <- file.path(plot_dir, "gene_boxplots")

species_table_dir <- file.path(table_dir, "species_correlations")
species_plot_dir <- file.path(plot_dir, "species_correlations")
species_scatter_dir <- file.path(species_plot_dir, "scatter")
species_scatter_individual_dir <- file.path(species_scatter_dir, "individual")
species_boxplot_dir <- file.path(species_plot_dir, "boxplots")
species_boxplot_individual_dir <- file.path(species_boxplot_dir, "individual")

walk(
  c(
    table_dir, plot_dir, scatter_individual_dir,
    boxplot_individual_dir, gene_boxplot_dir,
    species_table_dir, species_scatter_individual_dir,
    species_boxplot_individual_dir
  ),
  ~ dir.create(.x, recursive = TRUE, showWarnings = FALSE)
)

# Data
pathway_gene_membership <- readRDS(file.path(gsea_dir, "liver_selected_pathway_gene_membership.rds"))
selected_gene_annot <- readRDS(file.path(gsea_dir, "liver_selected_gene_annotations.rds"))
expr_selected_bc <- readRDS(file.path(gsea_dir, "liver_selected_genes_vst_batchcorrected.rds"))
coldata_grp <- readRDS(file.path(gsea_dir, "liver_selected_genes_coldata.rds"))
metab <- readRDS("data/processed_data/BARIA_metabolon_clean.RDS")
baria_mb_v0 <- readRDS("data/processed_data/BARIA_mb_baseline.RDS")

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

metab_super_counts <- metab_annot |>
  count(SUPER_PATHWAY, sort = TRUE)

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
# Descriptive comparison only; not used for correlation feature selection
LE_database_membership <- pathway_gene_membership |>
  filter(in_le_main) |>
  distinct(collection_label, process, ensgene, gene_label)

LE_database_counts <- LE_database_membership |>
  count(collection_label, process, name = "n_LE")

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
# Exclusive gene selection for downstream correlations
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

#### Spearman correlation function ####
# Match participants and calculate correlations for unique feature pairs
cor_matrix <- function(x_df, y_df, x_cols, y_cols) {

  shared_ids <- intersect(x_df$id, y_df$id)

  x_mat <- x_df |>
    slice(match(shared_ids, id)) |>
    select(all_of(x_cols)) |>
    as.matrix()

  y_mat <- y_df |>
    slice(match(shared_ids, id)) |>
    select(all_of(y_cols)) |>
    as.matrix()

  n <- length(shared_ids)

  stopifnot(
    !anyDuplicated(x_df$id),
    !anyDuplicated(y_df$id),
    n > 2,
    all(is.finite(x_mat)),
    all(is.finite(y_mat)),
    all(apply(x_mat, 2, sd) > 0),
    all(apply(y_mat, 2, sd) > 0)
  )

  rho_mat <- cor(x_mat, y_mat, method = "spearman")

  # Approximate two-sided p-values
  t_mat <- rho_mat * sqrt((n - 2) / pmax(1 - rho_mat^2, 0))
  p_mat <- 2 * pt(-abs(t_mat), df = n - 2)

  # BH correction across all tested feature pairs
  tibble(
    feature_x = rep(rownames(rho_mat), times = ncol(rho_mat)),
    feature = rep(colnames(rho_mat), each = nrow(rho_mat)),
    n = n,
    rho = as.vector(rho_mat),
    pvalue = as.vector(p_mat)
  ) |>
    mutate(
      padj = p.adjust(pvalue, method = "BH"),
      sig = padj < 0.05,
      direction = case_when(
        rho > 0 ~ "Positive",
        rho < 0 ~ "Negative",
        TRUE ~ "Zero"
      )
    ) |>
    arrange(padj, pvalue)
}

#### MitoPathways LE genes x plasma metabolome ####
# Exploratory correlations using batch-corrected VST expression
cor_LE_metab_mito <- cor_matrix(
  x_df = liver_vst_bc,
  y_df = metab_liver_v0,
  x_cols = LE_mito_ids,
  y_cols = metabolites_all
) |>
  rename(ensgene = feature_x) |>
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
  )
saveRDS(cor_LE_metab_mito, file.path(table_dir, "liver_LE_metab_mito.RDS"))

cor_LE_metab_mito_sig <- cor_LE_metab_mito |>
  filter(sig)
saveRDS(cor_LE_metab_mito_sig, file.path(table_dir, "liver_LE_metab_mito_sig.RDS"))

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

cor_LE_metab_pathways <- cor_LE_metab_mito_sig |>
  count(SUPER_PATHWAY, SUB_PATHWAY, sort = TRUE, name = "n_associations")

#### Metabolites selected for species correlations ####
# At least one significant association with a MitoPathways LE gene
metabolites_LE_hits <- unique(cor_LE_metab_mito_sig$feature)

metab_LE_annot <- metab_annot |>
  filter(feature %in% metabolites_LE_hits)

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
saveRDS(metab_LE_summary, file.path(table_dir, "liver_LE_metabolite_summary.RDS"))

saveRDS(metab_liver_v0, file.path(table_dir, "liver_metabolites_v0.RDS"))
saveRDS(metab_annot, file.path(table_dir, "liver_metabolite_annotations.RDS"))

#### Plotting helpers ####
format_fdr <- function(p) {
  case_when(
    is.na(p) ~ "q = NA",
    p < 0.001 ~ "q < 0.001",
    TRUE ~ sprintf("q = %.3f", p)
  )
}

file_stub <- function(x) {
  x |>
    str_replace_all("[^A-Za-z0-9]+", "_") |>
    str_remove_all("^_|_$")
}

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
  "OXPHOS" = "#385C7E",
  "Lipid metabolism" = "#CCA38D",
  "Both" = "#6A4F7E"
)

# Significance legend
lgd_sig <- Legend(
  labels = c("q < 0.05", "q < 0.01", "q < 0.001"),
  title = "Significance",
  graphics = lapply(c("*", "**", "***"), function(s) {
    force(s)
    function(x, y, w, h) {
      grid.text(s, x, y, gp = gpar(col = "black", fontsize = 10))
    }
  })
)

#### Shared correlation heatmap function ####
plot_cor_heatmap <- function(rho, fdr, column_labels, title, col_fun, top_anno = NULL) {

  fdr <- fdr[rownames(rho), colnames(rho), drop = FALSE]

  pathway_anno <- metab_annot$SUPER_PATHWAY[match(rownames(rho), metab_annot$feature)]
  pathway_anno[is.na(pathway_anno)] <- "Unknown"

  side_anno <- rowAnnotation(
    `Super pathway` = pathway_anno,
    col = list(`Super pathway` = pathway_colors),
    show_annotation_name = FALSE,
    simple_anno_size = unit(3, "mm")
  )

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
      if (stars != "") {
        grid.text(stars, x, y, gp = gpar(fontsize = 10, col = "black"))
      }
    },
    column_labels = column_labels,
    row_labels = metab_labels,
    column_names_gp = gpar(fontsize = 9, fontface = "italic"),
    column_names_rot = 45,
    row_names_gp = gpar(fontsize = 9),
    row_names_side = "left",
    row_names_max_width = unit(14, "cm"),
    cluster_rows = nrow(rho) > 1,
    cluster_columns = ncol(rho) > 1,
    clustering_distance_rows = "euclidean",
    clustering_distance_columns = "euclidean",
    clustering_method_rows = "complete",
    clustering_method_columns = "complete",
    show_column_dend = FALSE,
    show_row_dend = FALSE,
    column_title = title
  )
}

save_cor_heatmap <- function(ht, filename, width, height) {
  pdf(filename, width = width, height = height)
  draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    annotation_legend_list = list(lgd_sig),
    padding = unit(c(10, 10, 4, 4), "mm")
  )
  dev.off()
}

make_cor_matrices <- function(df, column_id, row_ids, column_ids) {

  rho <- df |>
    select(feature, all_of(column_id), rho) |>
    pivot_wider(names_from = all_of(column_id), values_from = rho) |>
    column_to_rownames("feature") |>
    as.matrix()

  fdr <- df |>
    select(feature, all_of(column_id), padj) |>
    pivot_wider(names_from = all_of(column_id), values_from = padj) |>
    column_to_rownames("feature") |>
    as.matrix()

  list(
    rho = rho[row_ids, column_ids, drop = FALSE],
    fdr = fdr[row_ids, column_ids, drop = FALSE]
  )
}

#### MitoPathways LE gene-metabolite heatmaps ####
genes_keep <- unique(cor_LE_metab_mito_sig$ensgene)
metabs_keep <- metabolites_LE_hits

gene_sig_counts <- cor_LE_metab_mito_sig |>
  count(ensgene, gene_label, mito_process, name = "n_sig", sort = TRUE)

# Compact selection: genes with at least two significant metabolite associations
genes_compact <- gene_sig_counts |>
  filter(n_sig >= 2) |>
  pull(ensgene)

metabs_compact <- cor_LE_metab_mito_sig |>
  filter(ensgene %in% genes_compact) |>
  distinct(feature) |>
  pull(feature)

if (length(genes_keep) > 0) {

  heatmap_df <- cor_LE_metab_mito |>
    filter(ensgene %in% genes_keep, feature %in% metabs_keep)

  mito_matrices <- make_cor_matrices(
    heatmap_df, "ensgene", metabs_keep, genes_keep
  )

  rho_mat <- mito_matrices$rho
  fdr_mat <- mito_matrices$fdr

  # Shared colour scale for full and compact gene-metabolite heatmaps
  rho_max <- max(abs(rho_mat))
  col_fun <- colorRamp2(c(-rho_max, 0, rho_max), c(renoir_15[14], "white", renoir_15[6]))

  plot_mito_heatmap <- function(rho, fdr, title) {

    mito_anno <- LE_mito_membership$mito_process[match(colnames(rho), LE_mito_membership$ensgene)]

    top_anno <- HeatmapAnnotation(
      `Mitochondrial process` = mito_anno,
      col = list(`Mitochondrial process` = mito_colors),
      show_annotation_name = FALSE,
      simple_anno_size = unit(3, "mm")
    )

    gene_labels <- selected_gene_annot$gene_label[match(colnames(rho), selected_gene_annot$ensgene)]

    plot_cor_heatmap(
      rho, fdr,
      column_labels = gene_labels,
      title = title,
      col_fun = col_fun,
      top_anno = top_anno
    )
  }

  # Full heatmap
  ht_mito <- plot_mito_heatmap(
    rho_mat, fdr_mat,
    title = "MitoPathways LE genes x plasma metabolites"
  )
  save_cor_heatmap(
    ht_mito,
    file.path(plot_dir, "mito_LE_metabolite_heatmap.pdf"),
    width = 15, height = 12
  )

  # Compact heatmap
  if (length(genes_compact) > 0) {

    rho_compact <- rho_mat[metabs_compact, genes_compact, drop = FALSE]
    fdr_compact <- fdr_mat[metabs_compact, genes_compact, drop = FALSE]

    ht_mito_compact <- plot_mito_heatmap(
      rho_compact, fdr_compact,
      title = "MitoPathways LE genes with multiple metabolite associations"
    )
    save_cor_heatmap(
      ht_mito_compact,
      file.path(plot_dir, "mito_LE_metabolite_heatmap_compact.pdf"),
      width = 12, height = 10
    )
  }
}

#### Shared scatterplot function ####
plot_cor_scatter <- function(df, xlab, point_size = 1) {
  ggplot(df, aes(value_x, level)) +
    geom_point(alpha = 0.5, size = point_size, colour = renoir_15[14]) +
    geom_smooth(
      method = "lm", se = FALSE,
      colour = renoir_15[6], linewidth = 0.7
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(
      x = xlab,
      y = "Metabolite level (z-scored log10)"
    ) +
    theme_minimal_custom()
}

#### Gene-metabolite scatterplot panels ####
# One panel per gene
for (gene_id in genes_keep) {

  sig_gene <- cor_LE_metab_mito_sig |>
    filter(ensgene == gene_id) |>
    arrange(padj)

  sig_metabs <- sig_gene$feature
  gene_label <- unique(sig_gene$gene_label)
  ncol_used <- min(4, length(sig_metabs))
  nrow_used <- ceiling(length(sig_metabs) / ncol_used)

  df <- liver_vst_bc |>
    select(id, value_x = all_of(gene_id)) |>
    inner_join(
      metab_liver_v0 |>
        select(id, all_of(sig_metabs)) |>
        pivot_longer(-id, names_to = "feature", values_to = "level"),
      by = "id"
    ) |>
    mutate(feature = factor(feature, levels = sig_metabs))

  ann <- sig_gene |>
    mutate(
      feature = factor(feature, levels = sig_metabs),
      label = sprintf("rho = %.2f\n%s", rho, format_fdr(padj))
    )

  facet_labels <- setNames(
    str_wrap(sig_gene$metabolite_name, 25),
    sig_gene$feature
  )

  p <- plot_cor_scatter(df, "VST-normalized expression") +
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
      subtitle = unique(sig_gene$mito_process)
    ) +
    theme(
      strip.text = element_text(size = 8),
      plot.title = element_text(size = 10, face = "italic")
    )
  ggsave(
    file.path(scatter_dir, paste0("correlation_scatter_", file_stub(gene_label), "_", gene_id, ".pdf")),
    p, width = 2.8 * ncol_used + 0.5, height = 2.8 * nrow_used + 0.6
  )
}

#### Individual gene-metabolite scatterplots ####
for (i in seq_len(nrow(cor_LE_metab_mito_sig))) {

  stats <- cor_LE_metab_mito_sig[i, ]
  gene_id <- stats$ensgene
  metab_id <- stats$feature

  df <- liver_vst_bc |>
    select(id, value_x = all_of(gene_id)) |>
    inner_join(
      metab_liver_v0 |>
        select(id, level = all_of(metab_id)),
      by = "id"
    )

  p <- plot_cor_scatter(
    df,
    xlab = paste0(stats$gene_label, " (VST-normalized expression)"),
    point_size = 1.5
  ) +
    annotate(
      "text", x = -Inf, y = Inf,
      label = sprintf("rho = %.2f\n%s", stats$rho, format_fdr(stats$padj)),
      hjust = -0.05, vjust = 1.3, size = 3.5
    ) +
    labs(
      title = str_wrap(stats$metabolite_name, 35),
      subtitle = stats$mito_process
    )
  ggsave(
    file.path(
      scatter_individual_dir,
      paste0(
        "scatter_", file_stub(stats$gene_label), "_",
        file_stub(stats$metabolite_name), "_",
        gene_id, "_", file_stub(metab_id), ".pdf"
      )
    ),
    p, width = 5, height = 4.8
  )
}

#### FFMI loss groups ####
# Groups defined by percentage FFMI loss at 1 year
group_data <- coldata_grp |>
  transmute(
    id = as.character(id),
    ffmi_group = as.character(ffmi_group)
  ) |>
  mutate(
    ffmi_group = str_replace_all(ffmi_group, fixed("modest_low"), "modest/low"),
    ffmi_group = factor(ffmi_group, levels = c("modest/low", "high"))
  ) |>
  filter(!is.na(ffmi_group))

make_group_labels <- function(df) {

  group_n <- df |>
    distinct(id, ffmi_group) |>
    pull(ffmi_group) |>
    table()

  c(
    "modest/low" = paste0("Modest/low\n(n = ", group_n[["modest/low"]], ")"),
    "high" = paste0("High\n(n = ", group_n[["high"]], ")")
  )
}

#### Shared group comparison function ####
# Exploratory Wilcoxon rank-sum tests
# BH correction across all features in the respective analysis
compare_groups <- function(df) {
  df |>
    group_by(feature) |>
    summarize(
      n_modest_low = sum(ffmi_group == "modest/low"),
      n_high = sum(ffmi_group == "high"),
      median_modest_low = median(level[ffmi_group == "modest/low"]),
      median_high = median(level[ffmi_group == "high"]),
      delta_median = median_high - median_modest_low,
      pvalue = wilcox.test(level ~ ffmi_group, exact = FALSE)$p.value,
      .groups = "drop"
    ) |>
    mutate(
      padj = p.adjust(pvalue, method = "BH"),
      sig = padj < 0.05,
      direction = case_when(
        delta_median > 0 ~ "Higher in high loss",
        delta_median < 0 ~ "Higher in modest/low loss",
        TRUE ~ "No median difference"
      )
    ) |>
    arrange(padj, pvalue)
}

#### Shared boxplot functions ####
plot_group_boxplot <- function(df, labels, ylab, cols = group_cols, point_size = 0.8) {
  ggplot(df, aes(ffmi_group, level)) +
    geom_boxplot(
      aes(fill = ffmi_group),
      colour = "black",
      width = 0.55, outlier.shape = NA,
      alpha = 0.3, linewidth = 0.4
    ) +
    geom_point(
      aes(colour = ffmi_group),
      position = position_jitter(width = 0.14, height = 0, seed = 13),
      size = point_size, alpha = 0.65
    ) +
    scale_fill_manual(values = cols) +
    scale_colour_manual(values = cols) +
    scale_x_discrete(labels = labels) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(x = NULL, y = ylab) +
    theme_minimal_custom() +
    theme(legend.position = "none")
}

plot_group_panel <- function(
  df, labels, facet_labels, ylab, title,
  ncol_used = 4, ann = NULL,
  cols = group_cols, italic_labels = FALSE
) {

  p <- plot_group_boxplot(df, labels, ylab, cols = cols) +
    facet_wrap(
      ~ feature, scales = "free_y", ncol = ncol_used,
      labeller = as_labeller(facet_labels)
    ) +
    labs(title = title) +
    theme(
      strip.text = element_text(
        size = 9,
        face = if (italic_labels) "italic" else "plain"
      ),
      axis.text.x = element_text(size = 8)
    )

  if (!is.null(ann)) {

    ann <- ann |>
      left_join(
        df |>
          group_by(feature) |>
          summarize(
            y_pos = max(level) + 0.06 * diff(range(level)),
            .groups = "drop"
          ),
        by = "feature"
      )

    p <- p +
      geom_text(
        data = ann,
        aes(x = 2.4, y = y_pos, label = label),
        inherit.aes = FALSE,
        hjust = 1, size = 3, colour = "black"
      )
  }

  p
}

#### LE-associated metabolites by FFMI loss group ####
# Full liver-metabolomics population
metab_group_long <- metab_liver_v0 |>
  select(id, all_of(metabolites_LE_hits)) |>
  inner_join(group_data, by = "id") |>
  pivot_longer(
    -c(id, ffmi_group),
    names_to = "feature", values_to = "level"
  ) |>
  left_join(
    metab_LE_annot |>
      select(feature, metabolite_name, SUPER_PATHWAY, SUB_PATHWAY),
    by = "feature"
  )

group_labels <- make_group_labels(metab_group_long)

#### Metabolite group comparisons ####
# BH correction across all selected LE-associated metabolites
metab_group_results <- compare_groups(metab_group_long) |>
  left_join(
    metab_LE_annot |>
      select(feature, metabolite_name, SUPER_PATHWAY, SUB_PATHWAY),
    by = "feature"
  )
saveRDS(metab_group_results, file.path(table_dir, "liver_LE_metabolites_FFMI_group.RDS"))

metab_group_results_annot <- metab_group_results |>
  left_join(
    metab_LE_summary |>
      select(
        feature, associated_genes, n_genes,
        n_OXPHOS, n_lipid, max_abs_rho, min_padj
      ) |>
      rename(min_padj_gene_cor = min_padj),
    by = "feature"
  )
saveRDS(metab_group_results_annot, file.path(table_dir, "liver_LE_metabolites_FFMI_group_annot.RDS"))

#### Prepare metabolite boxplots ####
metab_order <- metab_group_results |>
  arrange(SUPER_PATHWAY, SUB_PATHWAY, padj) |>
  pull(feature)

metab_group_long <- metab_group_long |>
  mutate(feature = factor(feature, levels = metab_order))

metab_facet_labels <- setNames(
  str_wrap(metab_LE_annot$metabolite_name, 25),
  metab_LE_annot$feature
)

metab_group_ann <- metab_group_results |>
  mutate(
    feature = factor(feature, levels = metab_order),
    label = format_fdr(padj)
  )

#### Boxplot panel: all LE-associated metabolites ####
p_metab_all <- plot_group_panel(
  metab_group_long,
  labels = group_labels,
  facet_labels = metab_facet_labels,
  ylab = "Metabolite level (z-scored log10)",
  title = "Baseline LE-associated metabolites by 1-year FFMI loss",
  ncol_used = 5,
  ann = metab_group_ann
)
ggsave(
  file.path(boxplot_dir, "LE_metabolites_FFMI_group_all.pdf"),
  p_metab_all, width = 14, height = 3 * ceiling(length(metab_order) / 5)
)

#### Boxplot panels per metabolite super-pathway ####
for (pathway in unique(na.omit(metab_group_long$SUPER_PATHWAY))) {

  df <- metab_group_long |>
    filter(SUPER_PATHWAY == pathway)

  ann <- metab_group_ann |>
    filter(feature %in% df$feature)

  n_features <- n_distinct(df$feature)
  ncol_used <- min(4, n_features)
  nrow_used <- ceiling(n_features / ncol_used)

  p <- plot_group_panel(
    df,
    labels = group_labels,
    facet_labels = metab_facet_labels,
    ylab = "Metabolite level (z-scored log10)",
    title = pathway,
    ncol_used = ncol_used,
    ann = ann
  )
  ggsave(
    file.path(boxplot_dir, paste0("LE_metabolites_FFMI_group_", file_stub(pathway), ".pdf")),
    p, width = 3 * ncol_used, height = 3.2 * nrow_used
  )
}

#### Boxplot panel: significant metabolite group differences ####
metabs_group_sig <- metab_group_results |>
  filter(sig) |>
  pull(feature)

if (length(metabs_group_sig) > 0) {

  ncol_used <- min(4, length(metabs_group_sig))

  p_metab_group_sig <- plot_group_panel(
    metab_group_long |> filter(feature %in% metabs_group_sig),
    labels = group_labels,
    facet_labels = metab_facet_labels,
    ylab = "Metabolite level (z-scored log10)",
    title = "LE-associated metabolites differing by 1-year FFMI loss group",
    ncol_used = ncol_used,
    ann = metab_group_ann |> filter(feature %in% metabs_group_sig)
  )
  ggsave(
    file.path(boxplot_dir, "LE_metabolites_FFMI_group_significant.pdf"),
    p_metab_group_sig,
    width = 3.2 * ncol_used,
    height = 3.2 * ceiling(length(metabs_group_sig) / ncol_used)
  )
}

#### Individual metabolite boxplots ####
for (metab_id in metab_order) {

  stats <- metab_group_results |>
    filter(feature == metab_id)

  p <- plot_group_boxplot(
    metab_group_long |> filter(feature == metab_id),
    labels = group_labels,
    ylab = "Metabolite level (z-scored log10)",
    point_size = 1.1
  ) +
    annotate(
      "text", x = 1.5, y = Inf,
      label = format_fdr(stats$padj),
      vjust = 1.3, size = 3.5
  ) +
    labs(
      title = str_wrap(stats$metabolite_name, 35),
      subtitle = stats$SUPER_PATHWAY
    )
  ggsave(
    file.path(
      boxplot_individual_dir,
      paste0("boxplot_", file_stub(stats$metabolite_name), "_", file_stub(metab_id), ".pdf")
    ),
    p, width = 4.5, height = 4.8
  )
}

#### Expression of metabolite-associated MitoPathways LE genes ####
# Full liver RNA-seq population
# Descriptive boxplots without additional gene-level group testing
gene_group_long <- liver_vst_bc |>
  select(id, all_of(genes_keep)) |>
  inner_join(group_data, by = "id") |>
  pivot_longer(
    -c(id, ffmi_group),
    names_to = "feature", values_to = "level"
  ) |>
  left_join(
    gene_sig_counts |>
      rename(feature = ensgene),
    by = "feature"
  )

gene_group_labels <- make_group_labels(gene_group_long)

gene_order <- gene_sig_counts |>
  arrange(mito_process, desc(n_sig), gene_label) |>
  pull(ensgene)

gene_group_long <- gene_group_long |>
  mutate(feature = factor(feature, levels = gene_order))

gene_facet_labels <- setNames(
  gene_sig_counts$gene_label,
  gene_sig_counts$ensgene
)

plot_gene_panel <- function(gene_ids, title, filename, ncol_used = 4) {

  ncol_used <- min(ncol_used, length(gene_ids))

  p <- plot_group_panel(
    gene_group_long |> filter(feature %in% gene_ids),
    labels = gene_group_labels,
    facet_labels = gene_facet_labels,
    ylab = "VST-normalized expression",
    title = title,
    ncol_used = ncol_used,
    cols = gene_group_cols,
    italic_labels = TRUE
  )
  ggsave(
    file.path(gene_boxplot_dir, filename),
    p, width = 3 * ncol_used,
    height = 3.2 * ceiling(length(gene_ids) / ncol_used)
  )

  p
}

# All metabolite-associated LE genes
if (length(genes_keep) > 0) {
  p_genes_all <- plot_gene_panel(
    genes_keep,
    "Metabolite-associated MitoPathways LE genes",
    "mito_LE_metabolite_associated_genes.pdf",
    ncol_used = 5
  )
}

# Genes with multiple significant metabolite associations
if (length(genes_compact) > 0) {
  p_genes_compact <- plot_gene_panel(
    genes_compact,
    "MitoPathways LE genes with multiple metabolite associations",
    "mito_LE_metabolite_associated_genes_compact.pdf"
  )
}

#### Baseline microbiome ####
species_mat <- as(otu_table(baria_mb_v0), "matrix")

if (taxa_are_rows(baria_mb_v0)) {
  species_mat <- t(species_mat)
}

species_v0 <- species_mat |>
  as.data.frame() |>
  rownames_to_column("sample") |>
  as_tibble() |>
  mutate(
    id = sample |>
      str_remove("^BARIA_") |>
      str_remove("_v0$")
  ) |>
  select(-sample) |>
  relocate(id)

#### Species annotations ####
species_annot <- as(tax_table(baria_mb_v0), "matrix") |>
  as.data.frame() |>
  rownames_to_column("species") |>
  as_tibble() |>
  transmute(
    species,
    species_label = Tax
  ) |>
  mutate(
    species_label = if_else(
      is.na(species_label) | species_label == "",
      species,
      species_label
    )
  ) |>
  add_count(species_label, name = "n_label") |>
  mutate(
    species_label = if_else(
      n_label > 1,
      paste0(species_label, " (", species, ")"),
      species_label
    )
  ) |>
  select(-n_label)

#### Species filtering ####
# MetaPhlAn relative abundances expressed as percentages
# Filtering across the full baseline microbiome population
species_qc <- tibble(
  species = colnames(species_mat),
  prevalence = colMeans(species_mat > 0),
  mean_abundance = colMeans(species_mat)
) |>
  left_join(species_annot, by = "species")

# Prevalence >=20% and mean relative abundance >=0.01%
species_keep <- species_qc |>
  filter(prevalence >= 0.20, mean_abundance >= 0.01) |>
  pull(species)

species_v0 <- species_v0 |>
  select(id, all_of(species_keep))

#### Log10 transformation of species abundances ####
# Species-specific pseudocount: half the minimum nonzero relative abundance
# Calculated across the full baseline microbiome population
species_pseudocounts <- species_v0 |>
  select(-id) |>
  summarize(
    across(
      everything(),
      ~ min(.x[.x > 0]) / 2
    )
  ) |>
  pivot_longer(
    everything(),
    names_to = "species", values_to = "pseudocount"
  )
saveRDS(species_pseudocounts, file.path(species_table_dir, "species_pseudocounts.RDS"))

species_log10 <- species_v0 |>
  mutate(
    across(
      -id,
      ~ {
        pseudo <- min(.x[.x > 0]) / 2
        log10(.x + pseudo)
      }
    )
  )

#### Match microbiome and metabolomics participants ####
# Retain metabolites associated with MitoPathways LE genes
metab_LE_v0 <- metab_liver_v0 |>
  select(id, all_of(metabolites_LE_hits))

species_shared_ids <- intersect(species_log10$id, metab_LE_v0$id)

species_matched <- species_log10 |>
  filter(id %in% species_shared_ids)

metab_species_matched <- metab_LE_v0 |>
  filter(id %in% species_shared_ids)

# Retain finite and variable features in the matched population
species_testable <- species_matched |>
  select(-id) |>
  select(where(~ all(is.finite(.x)) && n_distinct(.x) > 1)) |>
  names()

metabolites_testable <- metab_species_matched |>
  select(-id) |>
  select(where(~ all(is.finite(.x)) && n_distinct(.x) > 1)) |>
  names()

species_matched <- species_matched |>
  select(id, all_of(species_testable))

metab_species_matched <- metab_species_matched |>
  select(id, all_of(metabolites_testable))

# Raw relative abundances for descriptive statistics
species_raw_matched <- species_v0 |>
  filter(id %in% species_shared_ids) |>
  select(all_of(species_testable)) |>
  as.matrix()

species_qc_matched <- tibble(
  species = colnames(species_raw_matched),
  prevalence_matched = colMeans(species_raw_matched > 0),
  mean_abundance_matched = colMeans(species_raw_matched)
) |>
  left_join(species_qc, by = "species") |>
  left_join(species_pseudocounts, by = "species")

#### LE-associated metabolites x gut microbial species ####
# Spearman correlations using log10-transformed relative abundances
# BH correction across all tested species-metabolite pairs
cor_species_metab <- cor_matrix(
  x_df = species_matched,
  y_df = metab_species_matched,
  x_cols = species_testable,
  y_cols = metabolites_testable
) |>
  rename(species = feature_x) |>
  left_join(species_qc_matched, by = "species") |>
  left_join(
    metab_LE_annot |>
      select(feature, metabolite_name, SUPER_PATHWAY, SUB_PATHWAY, pct_imputed),
    by = "feature"
  )
saveRDS(cor_species_metab, file.path(species_table_dir, "LE_metabolite_species_correlations.RDS"))

cor_species_metab_sig <- cor_species_metab |>
  filter(sig)
saveRDS(cor_species_metab_sig, file.path(species_table_dir, "LE_metabolite_species_correlations_sig.RDS"))

#### Summary of species-metabolite associations ####
cor_species_metab_summary <- cor_species_metab |>
  summarize(
    n_participants = dplyr::first(n),
    n_species = n_distinct(species),
    n_metabolites = n_distinct(feature),
    n_tests = n(),
    n_sig = sum(sig),
    n_species_sig = n_distinct(species[sig]),
    n_metabolites_sig = n_distinct(feature[sig])
  )

species_sig <- unique(cor_species_metab_sig$species)
metabs_species_sig <- unique(cor_species_metab_sig$feature)

species_sig_summary <- cor_species_metab_sig |>
  group_by(species, species_label) |>
  summarize(
    n_associations = n(),
    n_positive = sum(rho > 0),
    n_negative = sum(rho < 0),
    associated_metabolites = paste(sort(unique(metabolite_name)), collapse = "; "),
    .groups = "drop"
  ) |>
  arrange(desc(n_associations))

cor_species_metab_pathways <- cor_species_metab_sig |>
  count(SUPER_PATHWAY, SUB_PATHWAY, sort = TRUE, name = "n_associations")

#### Gene-metabolite-species associations ####
# Connect significant pairwise correlations through shared metabolites
LE_metab_species <- cor_LE_metab_mito_sig |>
  select(
    ensgene, gene_label, mito_process, feature,
    metabolite_name, SUPER_PATHWAY, SUB_PATHWAY,
    rho_gene = rho, padj_gene = padj,
    n_gene_metab = n
  ) |>
  inner_join(
    cor_species_metab_sig |>
      select(
        feature, species, species_label,
        rho_species = rho, padj_species = padj,
        n_species_metab = n
      ),
    by = "feature",
    relationship = "many-to-many"
  ) |>
  arrange(SUPER_PATHWAY, metabolite_name, padj_gene, padj_species)
saveRDS(LE_metab_species, file.path(species_table_dir, "LE_gene_metabolite_species_associations.RDS"))

#### Species-metabolite correlation heatmap ####
if (length(species_sig) > 0) {

  species_heatmap_df <- cor_species_metab |>
    filter(species %in% species_sig, feature %in% metabs_species_sig)

  species_matrices <- make_cor_matrices(
    species_heatmap_df, "species", metabs_species_sig, species_sig
  )

  rho_species_mat <- species_matrices$rho
  fdr_species_mat <- species_matrices$fdr

  rho_species_max <- max(abs(rho_species_mat))
  col_fun_species <- colorRamp2(
    c(-rho_species_max, 0, rho_species_max),
    c(renoir_15[14], "white", renoir_15[6])
  )

  species_labels <- species_annot$species_label[match(
    colnames(rho_species_mat), species_annot$species
  )]

  ht_species <- plot_cor_heatmap(
    rho_species_mat, fdr_species_mat,
    column_labels = species_labels,
    title = "LE-associated metabolites x gut microbial species",
    col_fun = col_fun_species
  )
  save_cor_heatmap(
    ht_species,
    file.path(species_plot_dir, "LE_metabolite_species_heatmap.pdf"),
    width = 11, height = 7
  )
}

#### Species-metabolite scatterplot panels ####
# One panel per species
for (species_id in species_sig) {

  sig_species <- cor_species_metab_sig |>
    filter(species == species_id) |>
    arrange(padj)

  sig_metabs <- sig_species$feature
  species_label <- unique(sig_species$species_label)
  ncol_used <- min(4, length(sig_metabs))
  nrow_used <- ceiling(length(sig_metabs) / ncol_used)

  df <- species_matched |>
    select(id, value_x = all_of(species_id)) |>
    inner_join(
      metab_species_matched |>
        select(id, all_of(sig_metabs)) |>
        pivot_longer(-id, names_to = "feature", values_to = "level"),
      by = "id"
    ) |>
    mutate(feature = factor(feature, levels = sig_metabs))

  ann <- sig_species |>
    mutate(
      feature = factor(feature, levels = sig_metabs),
      label = sprintf("rho = %.2f\n%s", rho, format_fdr(padj))
    )

  facet_labels <- setNames(
    str_wrap(sig_species$metabolite_name, 25),
    sig_species$feature
  )

  p <- plot_cor_scatter(df, "Log10 relative abundance") +
    geom_text(
      data = ann, aes(label = label),
      x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3,
      inherit.aes = FALSE, size = 2.8
    ) +
    facet_wrap(
      ~ feature, scales = "free_y", ncol = ncol_used,
      labeller = as_labeller(facet_labels)
    ) +
    labs(title = species_label) +
    theme(
      strip.text = element_text(size = 9),
      plot.title = element_text(face = "italic")
    )
  ggsave(
    file.path(
      species_scatter_dir,
      paste0("scatter_", file_stub(species_label), "_", file_stub(species_id), ".pdf")
    ),
    p, width = 3.2 * ncol_used + 0.5, height = 3.2 * nrow_used + 0.6
  )
}

#### Individual species-metabolite scatterplots ####
for (i in seq_len(nrow(cor_species_metab_sig))) {

  stats <- cor_species_metab_sig[i, ]
  species_id <- stats$species
  metab_id <- stats$feature

  df <- species_matched |>
    select(id, value_x = all_of(species_id)) |>
    inner_join(
      metab_species_matched |>
        select(id, level = all_of(metab_id)),
      by = "id"
    )

  p <- plot_cor_scatter(
    df,
    xlab = paste0(str_wrap(stats$species_label, 35), "\n(log10 relative abundance)"),
    point_size = 1.5
  ) +
    annotate(
      "text", x = -Inf, y = Inf,
      label = sprintf("rho = %.2f\n%s", stats$rho, format_fdr(stats$padj)),
      hjust = -0.05, vjust = 1.3, size = 3.5
    ) +
    labs(title = str_wrap(stats$metabolite_name, 35))
  ggsave(
    file.path(
      species_scatter_individual_dir,
      paste0(
        "scatter_", file_stub(stats$species_label), "_",
        file_stub(stats$metabolite_name), "_",
        file_stub(species_id), "_", file_stub(metab_id), ".pdf"
      )
    ),
    p, width = 5, height = 4.8
  )
}

#### Species by FFMI loss group ####
# Same population as the species-metabolite correlations
if (length(species_sig) > 0) {

  species_group_long <- species_matched |>
    select(id, all_of(species_sig)) |>
    inner_join(group_data, by = "id") |>
    pivot_longer(
      -c(id, ffmi_group),
      names_to = "feature", values_to = "level"
    ) |>
    left_join(
      species_annot |> rename(feature = species),
      by = "feature"
    )

  species_group_labels <- make_group_labels(species_group_long)

  #### Species group comparisons ####
  # BH correction across species with significant metabolite associations
  species_group_results <- compare_groups(species_group_long) |>
    rename(species = feature) |>
    left_join(species_annot, by = "species")
  saveRDS(species_group_results, file.path(species_table_dir, "LE_associated_species_FFMI_group.RDS"))

  #### Prepare species boxplots ####
  species_order <- species_group_results$species

  species_group_long <- species_group_long |>
    mutate(feature = factor(feature, levels = species_order))

  species_group_ann <- species_group_results |>
    rename(feature = species) |>
    mutate(
      feature = factor(feature, levels = species_order),
      label = format_fdr(padj)
    )

  species_facet_labels <- setNames(
    str_wrap(species_group_results$species_label, 25),
    species_order
  )

  #### Species boxplot panel ####
  ncol_used <- min(3, length(species_order))

  p_species_group <- plot_group_panel(
    species_group_long,
    labels = species_group_labels,
    facet_labels = species_facet_labels,
    ylab = "Log10 relative abundance",
    title = "LE-associated microbial species by 1-year FFMI loss",
    ncol_used = ncol_used,
    ann = species_group_ann,
    italic_labels = TRUE
  )
  ggsave(
    file.path(species_boxplot_dir, "LE_associated_species_FFMI_group.pdf"),
    p_species_group,
    width = 3.5 * ncol_used,
    height = 3.5 * ceiling(length(species_order) / ncol_used)
  )

  #### Individual species boxplots ####
  for (species_id in species_order) {

    stats <- species_group_results |>
      filter(species == species_id)

    p <- plot_group_boxplot(
      species_group_long |> filter(feature == species_id),
      labels = species_group_labels,
      ylab = "Log10 relative abundance",
      point_size = 1.1
    ) +
      annotate(
        "text", x = 1.5, y = Inf,
        label = format_fdr(stats$padj),
        vjust = 1.3, size = 3.5
      ) +
      labs(title = str_wrap(stats$species_label, 35)) +
      theme(plot.title = element_text(face = "italic"))
    ggsave(
      file.path(
        species_boxplot_individual_dir,
        paste0("boxplot_", file_stub(stats$species_label), "_", file_stub(species_id), ".pdf")
      ),
      p, width = 4.5, height = 4.8
    )
  }

  #### Focused metabolite boxplot panel ####
  # Reuse the original metabolite group tests and analysis population
  ncol_used <- min(4, length(metabs_species_sig))

  p_metab_species <- plot_group_panel(
    metab_group_long |> filter(feature %in% metabs_species_sig),
    labels = group_labels,
    facet_labels = metab_facet_labels,
    ylab = "Metabolite level (z-scored log10)",
    title = "LE-associated metabolites correlated with gut microbial species",
    ncol_used = ncol_used,
    ann = metab_group_ann |> filter(feature %in% metabs_species_sig)
  )
  ggsave(
    file.path(species_boxplot_dir, "LE_metabolites_species_hits_FFMI_group.pdf"),
    p_metab_species,
    width = 3.5 * ncol_used,
    height = 3.5 * ceiling(length(metabs_species_sig) / ncol_used)
  )

  #### Focused gene expression boxplot panel ####
  # Genes connected to species-associated metabolites
  genes_species <- unique(LE_metab_species$ensgene)

  p_genes_species <- plot_gene_panel(
    genes_species,
    "MitoPathways LE genes connected to species-associated metabolites",
    "mito_LE_species_connected_genes.pdf"
  )

  #### Summary of connected associations and group comparisons ####
  LE_metab_species_group <- LE_metab_species |>
    left_join(
      metab_group_results |>
        select(
          feature,
          pvalue_metab_group = pvalue,
          padj_metab_group = padj,
          direction_metab_group = direction
        ),
      by = "feature"
    ) |>
    left_join(
      species_group_results |>
        select(
          species,
          pvalue_species_group = pvalue,
          padj_species_group = padj,
          direction_species_group = direction
        ),
      by = "species"
    )
  saveRDS(
    LE_metab_species_group,
    file.path(species_table_dir, "LE_gene_metabolite_species_group_summary.RDS")
  )
}
#### Combined correlation scatterplot panels ####
# Assemble significant correlation pairs into one long-format dataset
make_cor_panel_data <- function(results, x_df, y_df, id_col, label_col) {

  map_dfr(seq_len(nrow(results)), function(i) {

    stats <- results[i, ]
    x_id <- stats[[id_col]]
    y_id <- stats$feature

    x_df |>
      select(id, value_x = all_of(x_id)) |>
      inner_join(
        y_df |>
          select(id, level = all_of(y_id)),
        by = "id"
      ) |>
      mutate(
        pair_id = paste(x_id, y_id, sep = "__"),
        label_x = stats[[label_col]],
        metabolite_name = stats$metabolite_name,
        rho = stats$rho,
        padj = stats$padj
      )
  })
}

# Shared faceted correlation plot
plot_all_correlations <- function(df, xlab, ncol_used = 4) {

  facet_info <- df |>
    distinct(pair_id, label_x, metabolite_name, rho, padj) |>
    mutate(
      facet_label = paste0(
        str_wrap(label_x, 30), "\n",
        str_wrap(metabolite_name, 30)
      ),
      label = sprintf("rho = %.2f\n%s", rho, format_fdr(padj))
    )

  facet_labels <- setNames(facet_info$facet_label, facet_info$pair_id)
  pair_order <- facet_info$pair_id

  df <- df |>
    mutate(pair_id = factor(pair_id, levels = pair_order))

  facet_info <- facet_info |>
    mutate(pair_id = factor(pair_id, levels = pair_order))

  plot_cor_scatter(df, xlab) +
    geom_text(
      data = facet_info,
      aes(label = label),
      x = -Inf, y = Inf,
      hjust = -0.05, vjust = 1.3,
      inherit.aes = FALSE, size = 2.8
    ) +
    facet_wrap(
      ~ pair_id, scales = "free", ncol = ncol_used,
      labeller = as_labeller(facet_labels)
    ) +
    theme(
      strip.text = element_text(size = 9),
      axis.text = element_text(size = 8),
      panel.spacing = unit(1, "lines")
    )
}

#### Full gene-metabolite correlation panel ####
gene_cor_panel_data <- make_cor_panel_data(
  cor_LE_metab_mito_sig |>
    arrange(mito_process, gene_label, padj),
  x_df = liver_vst_bc,
  y_df = metab_liver_v0,
  id_col = "ensgene",
  label_col = "gene_label"
)

p_gene_cor_all <- plot_all_correlations(
  gene_cor_panel_data,
  xlab = "VST-normalized expression",
  ncol_used = 5
)
ggsave(
  file.path(scatter_dir, "mito_LE_metabolite_scatter_all.pdf"),
  p_gene_cor_all,
  width = 17,
  height = 3.5 * ceiling(nrow(cor_LE_metab_mito_sig) / 5)
)

#### Compact gene-metabolite correlation panel ####
gene_cor_compact_sig <- cor_LE_metab_mito_sig |>
  filter(ensgene %in% genes_compact) |>
  arrange(mito_process, gene_label, padj)

gene_cor_compact_data <- make_cor_panel_data(
  gene_cor_compact_sig,
  x_df = liver_vst_bc,
  y_df = metab_liver_v0,
  id_col = "ensgene",
  label_col = "gene_label"
)

p_gene_cor_compact <- plot_all_correlations(
  gene_cor_compact_data,
  xlab = "VST-normalized expression",
  ncol_used = 4
)
ggsave(
  file.path(scatter_dir, "mito_LE_metabolite_scatter_compact.pdf"),
  p_gene_cor_compact,
  width = 14,
  height = 3.5 * ceiling(nrow(gene_cor_compact_sig) / 4)
)

#### Combined species-metabolite correlation panel ####
species_cor_panel_data <- make_cor_panel_data(
  cor_species_metab_sig |>
    arrange(species_label, padj),
  x_df = species_matched,
  y_df = metab_species_matched,
  id_col = "species",
  label_col = "species_label"
)

p_species_cor_all <- plot_all_correlations(
  species_cor_panel_data,
  xlab = "Log10 relative abundance",
  ncol_used = 4
)
ggsave(
  file.path(species_scatter_dir, "LE_metabolite_species_scatter_all.pdf"),
  p_species_cor_all,
  width = 14,
  height = 3.5 * ceiling(nrow(cor_species_metab_sig) / 4)
)

p_species_cor_all



# checks
species_group_results |>
  select(species_label, pvalue, padj, direction) |>
  print(n = Inf, width = Inf)

metab_group_results |>
  filter(pvalue < 0.05) |>
  select(metabolite_name, direction, pvalue, padj)

LE_metab_species |>
  summarize(
    n_connections = n(),
    n_genes = n_distinct(ensgene),
    n_metabolites = n_distinct(feature),
    n_species = n_distinct(species)
  )

p_metab_all
p_metab_species
p_species_group

p_gene_cor_compact
p_species_cor_all