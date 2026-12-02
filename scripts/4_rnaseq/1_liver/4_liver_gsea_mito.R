# Liver RNA-seq GSEA - OXPHOS and lipid metabolism
# Anna Giannakogeorgou

# Packages
library(tidyverse)
library(fgsea)
library(MetBrewer)
library(DESeq2)
library(limma)
library(ComplexHeatmap)
library(circlize)
library(patchwork)
library(ggtext)
library(phyloseq)
source("scripts/assets/functions.R")

# Avoid Bioconductor masking dplyr verbs
select <- dplyr::select
rename <- dplyr::rename
count <- dplyr::count
filter <- dplyr::filter
slice <- dplyr::slice

# Output directories
plot_dir <- "results/graphs/RNAseq/liver/gsea"
table_dir <- "results/tables/RNAseq/liver/gsea"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Theme
renoir_15 <- met.brewer("Renoir", n = 15)
group_cols <- c("modest_low" = renoir_15[6], "high" = renoir_15[11])
database_cols <- c("Hallmark" = renoir_15[2], "Reactome" = renoir_15[4], "MitoPathways" = renoir_15[7])

# Data
gsea_results <- readRDS(file.path(table_dir, "liver_gsea_results.RDS"))
dds_grp <- readRDS("data/processed_data/liver_dds_grp.RDS")

# Plotting options
make_all_gene_panels <- FALSE # all genes represented in the selected pathwayss
make_individual_LE_plots <- TRUE # main-model (FMI-unadj.) leading edge genes
make_LE_heatmaps <- FALSE

#### Import general GSEA results ####
ranks_grp <- gsea_results$ranks_grp
ranks_grp_fmi <- gsea_results$ranks_grp_fmi
gene_sets <- gsea_results$gene_sets
hallmark_sets <- gsea_results$hallmark_sets
mito_hierarchy <- gsea_results$mito_hierarchy
mito_sets <- gsea_results$mito_sets
mito_compare <- gsea_results$mito_compare
mito_robust <- gsea_results$mito_robust
hallmark_oxphos_fao <- gsea_results$hallmark_oxphos_fao
reactome_oxphos_fao <- gsea_results$reactome_oxphos_fao
LE_grp <- gsea_results$LE_grp
LE_grp_fmi <- gsea_results$LE_grp_fmi
LE_shared <- gsea_results$LE_shared
LE_overlap <- gsea_results$LE_overlap
gene_de_grp <- gsea_results$gene_de_grp

#### Plotting functions ####
# Format pathway names
pathway_label <- function(x) {
  x |>
    str_remove("^(HALLMARK_|REACTOME_)") |>
    str_replace_all("_", " ") |>
    str_to_sentence() |>
    str_replace_all(regex("\\boxphos\\b", ignore_case = TRUE), "OXPHOS") |>
    str_replace_all(regex("\\batp\\b", ignore_case = TRUE), "ATP") |>
    str_replace_all(regex("\\bnadh\\b", ignore_case = TRUE), "NADH") |>
    str_replace_all(regex("\\bmtor\\b", ignore_case = TRUE), "mTOR") |>
    str_replace_all(regex("\\bmtorc1\\b", ignore_case = TRUE), "mTORC1") |>
    str_replace_all(regex("\\bmyc\\b", ignore_case = TRUE), "MYC") |>
    str_replace_all(regex("\\bdna\\b", ignore_case = TRUE), "DNA") |>
    str_replace_all(regex("\\brna\\b", ignore_case = TRUE), "RNA") |>
    str_replace_all(regex("\\bmrna\\b", ignore_case = TRUE), "mRNA") |>
    str_replace_all(regex("\\btrna\\b", ignore_case = TRUE), "tRNA") |>
    str_replace_all(regex("\\bci\\b", ignore_case = TRUE), "CI") |>
    str_replace_all(regex("\\bcii\\b", ignore_case = TRUE), "CII") |>
    str_replace_all(regex("\\bciii\\b", ignore_case = TRUE), "CIII") |>
    str_replace_all(regex("\\bciv\\b", ignore_case = TRUE), "CIV") |>
    str_replace_all(regex("\\bcv\\b", ignore_case = TRUE), "CV") |>
    str_replace_all(regex("\\becm\\b", ignore_case = TRUE), "ECM") |>
    str_replace_all(regex("\\bpdgf\\b", ignore_case = TRUE), "PDGF") |>
    str_replace_all(regex("\\brho\\b", ignore_case = TRUE), "Rho") |>
    str_replace_all(regex("\\bgtpase\\b", ignore_case = TRUE), "GTPase") |>
    str_replace_all(regex("\\bgtpases\\b", ignore_case = TRUE), "GTPases") |>
    str_replace_all(
      c(
        "\\bComplex i\\b" = "Complex I",
        "\\bComplex ii\\b" = "Complex II",
        "\\bComplex iii\\b" = "Complex III",
        "\\bComplex iv\\b" = "Complex IV",
        "\\bComplex v\\b" = "Complex V"
      )
    )
}

# GSEA enrichment curve
plot_gsea_curve <- function(pathway, sets, ranks, title_suffix = "") {

  p <- fgsea::plotEnrichment(sets[[pathway]], ranks)

  curve_layers <- which(
    map_lgl(
      p$layers,
      ~ inherits(.x$geom, "GeomLine") ||
        inherits(.x$geom, "GeomPath") ||
        inherits(.x$geom, "GeomPoint")
    )
  )

  stopifnot(length(curve_layers) > 0)

  for (i in curve_layers) {
    p$layers[[i]]$aes_params$colour <- renoir_15[2]

    if (inherits(p$layers[[i]]$geom, "GeomLine") || inherits(p$layers[[i]]$geom, "GeomPath")) {
      p$layers[[i]]$aes_params$linewidth <- 1
    }
  }

  # Recolour enrichment extrema, preserve zero reference
  for (i in seq_along(p$layers)) {
    layer <- p$layers[[i]]

    if (inherits(layer$geom, "GeomHline") && isTRUE(layer$aes_params$linetype %in% c("dashed", 2))) {
      p$layers[[i]]$aes_params$colour <- renoir_15[9]
      p$layers[[i]]$aes_params$linewidth <- 0.5
    }
  }

  p +
    labs(
      title = str_wrap(paste0(pathway_label(pathway), title_suffix), width = 50),
      x = "Gene rank", y = "Running enrichment score"
    ) +
    theme_minimal_custom()
}

# Format file names
file_stub <- function(x) {
  x |>
    str_replace_all("[^A-Za-z0-9]+", "_") |>
    str_remove_all("^_|_$")
}

#### MitoPathways: OXPHOS and lipid metabolism ####
# Exploratory selection based on the official MitoPathways hierarchy
mito_candidates <- mito_hierarchy |>
  filter(level1 == "OXPHOS" | level2 == "Lipid metabolism") |>
  transmute(
    collection = "MitoCarta",
    pathway = pathway_gmx, level1, level2, level3,
    process = case_when(
      level1 == "OXPHOS" ~ "OXPHOS",
      level2 == "Lipid metabolism" ~ "Lipid metabolism"
    )
  ) |>
  distinct()

# Number of pathway genes present in the ranked transcriptome
mito_pathway_sizes <- tibble(
  pathway = names(mito_sets),
  n_genes_main = map_int(mito_sets, ~ length(intersect(.x, names(ranks_grp)))),
  n_genes_fmi = map_int(mito_sets, ~ length(intersect(.x, names(ranks_grp_fmi))))
)

# Eligibility and significance of candidate pathways
mito_candidates_check <- mito_candidates |>
  left_join(
    mito_compare |>
      select(collection, pathway, size, size_fmi, sig_main, sig_fmi, same_direction),
    by = c("collection", "pathway")
  ) |>
  left_join(mito_pathway_sizes, by = "pathway") |>
  mutate(
    tested_main = !is.na(size),
    tested_fmi = !is.na(size_fmi)
  )
write_csv(mito_candidates_check, file.path(table_dir, "liver_gsea_mito_candidates_check.csv"))

# Significant pathways with concordant direction in both models
mito_focus <- mito_candidates |>
  semi_join(mito_robust, by = c("collection", "pathway"))

gsea_mito_focus <- mito_robust |>
  inner_join(mito_focus, by = c("collection", "pathway"))

gsea_mito_focus |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_mito_focus.csv"))

#### Combined OXPHOS and lipid metabolism pathways ####
# Combine Hallmark, Reactome and MitoPathways
gsea_oxphos_fao <- bind_rows(hallmark_oxphos_fao, reactome_oxphos_fao, gsea_mito_focus) |>
  arrange(process, collection, padj)

gsea_oxphos_fao |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_oxphos_fao.csv"))

selected_pathways <- gsea_oxphos_fao |>
  select(collection, pathway, process) |>
  distinct()

stopifnot(
  nrow(selected_pathways) > 0,
  !anyDuplicated(selected_pathways[c("collection", "pathway")])
)

#### OXPHOS and lipid metabolism NES plot preparation ####
# Prepare NES and adjusted p-values for both models
oxphos_fao_plot_df <- gsea_oxphos_fao |>
  filter(sig_main, sig_fmi, same_direction) |>
  mutate(
    collection_label = factor(
      if_else(collection == "MitoCarta", "MitoPathways", collection),
      levels = c("Hallmark", "Reactome", "MitoPathways")
    ),
    process = factor(process, levels = c("OXPHOS", "Lipid metabolism")),
    pathway_id = paste(collection, pathway, sep = ": "),
    pathway_name = pathway_label(pathway)
  ) |>
  arrange(process, collection_label, NES, pathway) |>
  mutate(pathway_id = factor(pathway_id, levels = rev(unique(pathway_id)))) |>
  select(
    collection, collection_label, pathway, pathway_id,
    pathway_name, process, NES, NES_fmi, padj, padj_fmi
  ) |>
  rename(NES_main = NES, padj_main = padj) |>
  pivot_longer(
    c(NES_main, NES_fmi, padj_main, padj_fmi),
    names_to = c(".value", "model"),
    names_sep = "_"
  ) |>
  mutate(
    model = factor(
      if_else(model == "fmi", "Adj. FMI", "Main model"),
      levels = c("Main model", "Adj. FMI")
    )
  )
write_csv(oxphos_fao_plot_df, file.path(table_dir, "liver_gsea_oxphos_fao_plot_data.csv"))

stopifnot(
  all(is.finite(oxphos_fao_plot_df$NES)),
  all(oxphos_fao_plot_df$padj < 0.05),
  nrow(oxphos_fao_plot_df) == 2 * nrow(selected_pathways)
)

oxphos_fao_labels <- oxphos_fao_plot_df |>
  distinct(pathway_id, pathway_name) |>
  mutate(pathway_id = as.character(pathway_id))

oxphos_fao_label_map <- setNames(oxphos_fao_labels$pathway_name, oxphos_fao_labels$pathway_id)

#### MitoPathways: OXPHOS and lipid metabolism NES bar plots ####
# Restrict to significant MitoPathways
mito_nes_plot_df <- oxphos_fao_plot_df |>
  filter(collection == "MitoCarta") |>
  droplevels()

# Colours for statistical models
model_cols <- c(
  "Main model" = renoir_15[7],
  "Adj. FMI" = renoir_15[4]
)

# Common NES axis
nes_limits <- range(c(0, mito_nes_plot_df$NES))

# Plotting function
plot_mito_nes <- function(proc) {
  df <- mito_nes_plot_df |>
    filter(process == proc) |>
    droplevels()

  ggplot(df, aes(x = NES, y = pathway_id, fill = model)) +
    geom_col(
      position = position_dodge(width = 0.8, orientation = "y"),
      width = 0.7
    ) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.5) +
    scale_y_discrete(labels = oxphos_fao_label_map) +
    scale_x_continuous(limits = nes_limits) +
    scale_fill_manual(values = model_cols) +
    labs(
      title = proc,
      x = "Normalized enrichment score (NES)",
      y = NULL, fill = NULL
    ) +
    theme_minimal_custom() +
    theme(legend.position = "bottom")
}

# OXPHOS
p_mito_oxphos_nes <- plot_mito_nes("OXPHOS")
ggsave(file.path(plot_dir, "gsea_mito_oxphos_nes.pdf"), p_mito_oxphos_nes, width = 8, height = 5)

# Lipid metabolism
p_mito_lipid_nes <- plot_mito_nes("Lipid metabolism")
ggsave(file.path(plot_dir, "gsea_mito_lipid_nes.pdf"), p_mito_lipid_nes, width = 8, height = 5)

# Combined panel with separate axes
p_mito_nes_panel <-
  p_mito_oxphos_nes /
  p_mito_lipid_nes +
  plot_layout(
    guides = "collect",
    heights = c(
      n_distinct(mito_nes_plot_df$pathway_id[mito_nes_plot_df$process == "OXPHOS"]) + 2,
      n_distinct(mito_nes_plot_df$pathway_id[mito_nes_plot_df$process == "Lipid metabolism"]) + 2
    )
  ) &
  theme(legend.position = "bottom")
ggsave(file.path(plot_dir, "gsea_mito_nes_panel.pdf"), p_mito_nes_panel, width = 9, height = 10)

#### Hallmark enrichment curves ####
# Main model
p_hallmark_curves <- set_names(hallmark_oxphos_fao$pathway) |>
  map(function(pathway) {
    p <- plot_gsea_curve(pathway, hallmark_sets, ranks_grp)
    print(p)
    ggsave(file.path(plot_dir, paste0("gsea_curve_", tolower(pathway), ".pdf")), p, width = 7, height = 5)
    p
  })

# FMI-adjusted model
p_hallmark_curves_fmi <- set_names(hallmark_oxphos_fao$pathway) |>
  map(function(pathway) {
    p <- plot_gsea_curve(pathway, hallmark_sets, ranks_grp_fmi, title_suffix = " (Adj. FMI)")
    print(p)
    ggsave(file.path(plot_dir, paste0("gsea_curve_", tolower(pathway), "_fmi.pdf")), p, width = 7, height = 5)
    p
  })

#### Leading-edge genes ####
# Main model
LE_oxphos_fao <- LE_grp |>
  inner_join(selected_pathways, by = c("collection", "pathway"))
write_csv(LE_oxphos_fao, file.path(table_dir, "liver_gsea_LE_oxphos_fao_main.csv"))

# FMI-adjusted model
LE_oxphos_fao_fmi <- LE_grp_fmi |>
  inner_join(selected_pathways, by = c("collection", "pathway"))
write_csv(LE_oxphos_fao_fmi, file.path(table_dir, "liver_gsea_LE_oxphos_fao_fmi.csv"))

# Shared LE genes
LE_oxphos_fao_shared <- LE_shared |>
  inner_join(selected_pathways, by = c("collection", "pathway"))
write_csv(LE_oxphos_fao_shared, file.path(table_dir, "liver_gsea_LE_oxphos_fao_shared.csv"))

# Between-model overlap
LE_oxphos_fao_overlap <- LE_overlap |>
  inner_join(selected_pathways, by = c("collection", "pathway"))

LE_oxphos_fao_overlap |>
  mutate(shared_genes = map_chr(shared_genes, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_LE_oxphos_fao_overlap.csv"))

#### Pathway gene membership ####
# All pathway genes present in the ranked transcriptome and their LE status
LE_sets <- gsea_oxphos_fao |>
  mutate(
    pathway_id = paste(collection, pathway, sep = ": "),
    full_genes = map2(collection, pathway, ~ intersect(gene_sets[[.x]][[.y]], names(ranks_grp)))
  )

stopifnot(
  setequal(names(ranks_grp), names(ranks_grp_fmi)),
  !anyDuplicated(LE_sets$pathway_id),
  all(lengths(LE_sets$full_genes) == LE_sets$size),
  all(lengths(LE_sets$full_genes) == LE_sets$size_fmi),
  all(map2_lgl(LE_sets$leadingEdge, LE_sets$full_genes, ~ all(.x %in% .y))),
  all(map2_lgl(LE_sets$leadingEdge_fmi, LE_sets$full_genes, ~ all(.x %in% .y)))
)

# Gene membership and LE status in both models
pathway_gene_membership <- LE_sets |>
  select(pathway_id, collection, pathway, process, full_genes, leadingEdge, leadingEdge_fmi) |>
  mutate(
    gene_membership = pmap(
      list(full_genes, leadingEdge, leadingEdge_fmi),
      function(genes, le_main, le_fmi) {
        tibble(
          ensgene = genes,
          in_le_main = genes %in% le_main,
          in_le_fmi = genes %in% le_fmi
        )
      }
    )
  ) |>
  select(-full_genes, -leadingEdge, -leadingEdge_fmi) |>
  unnest(gene_membership) |>
  mutate(
    collection_label = if_else(collection == "MitoCarta", "MitoPathways", collection),
    pathway_name = pathway_label(pathway),
    in_le_both = in_le_main & in_le_fmi
  )

# Gene annotations
gene_annot <- gene_de_grp |>
  select(ensgene, symbol, description, mitocarta_gene, mito_localization, mito_function) |>
  distinct(ensgene, .keep_all = TRUE)

pathway_gene_membership <- pathway_gene_membership |>
  left_join(gene_annot, by = "ensgene") |>
  mutate(symbol = if_else(is.na(symbol) | symbol == "", ensgene, symbol))

# Disambiguate duplicate gene symbols
selected_gene_labels <- pathway_gene_membership |>
  distinct(ensgene, symbol) |>
  add_count(symbol, name = "n_symbol") |>
  mutate(gene_label = if_else(n_symbol > 1, paste0(symbol, " (", ensgene, ")"), symbol)) |>
  select(ensgene, gene_label)

pathway_gene_membership <- pathway_gene_membership |>
  left_join(selected_gene_labels, by = "ensgene")
write_csv(pathway_gene_membership, file.path(table_dir, "liver_selected_pathway_gene_membership.csv"))

stopifnot(!anyDuplicated(pathway_gene_membership[c("pathway_id", "ensgene")]))

#### Unique OXPHOS and lipid metabolism genes ####
# Unique gene identities across overlapping pathways
selected_gene_ids <- unique(pathway_gene_membership$ensgene)
le_gene_ids <- unique(pathway_gene_membership$ensgene[pathway_gene_membership$in_le_main])

# Unique gene annotations for downstream correlations
selected_gene_annot <- pathway_gene_membership |>
  group_by(ensgene, symbol, gene_label) |>
  summarize(
    OXPHOS = any(process == "OXPHOS"),
    lipid_metabolism = any(process == "Lipid metabolism"),
    in_le_main = any(in_le_main),
    in_le_fmi = any(in_le_fmi),
    in_le_both = any(in_le_both),
    n_pathways = n_distinct(pathway_id),
    n_LE_pathways = sum(in_le_main),
    pathways = paste(sort(unique(pathway_id)), collapse = "; "),
    .groups = "drop"
  ) |>
  left_join(
    gene_annot |>
      select(-symbol),
    by = "ensgene"
  )
write_csv(selected_gene_annot, file.path(table_dir, "liver_selected_gene_annotations.csv"))

stopifnot(
  !anyDuplicated(selected_gene_annot$ensgene),
  nrow(selected_gene_annot) == length(selected_gene_ids),
  all(le_gene_ids %in% selected_gene_ids)
)

# Number of genes per pathway
pathway_gene_counts <- pathway_gene_membership |>
  group_by(pathway_id, collection_label, pathway_name, process) |>
  summarize(
    n_genes = n(),
    n_LE = sum(in_le_main),
    n_LE_fmi = sum(in_le_fmi),
    n_LE_shared = sum(in_le_both),
    .groups = "drop"
  )
write_csv(pathway_gene_counts, file.path(table_dir, "liver_selected_pathway_gene_counts.csv"))

# Unique genes per biological process
process_gene_counts <- pathway_gene_membership |>
  group_by(process) |>
  summarize(
    n_unique_genes = n_distinct(ensgene),
    n_unique_LE = n_distinct(ensgene[in_le_main]),
    n_unique_LE_fmi = n_distinct(ensgene[in_le_fmi]),
    n_unique_LE_shared = n_distinct(ensgene[in_le_both]),
    .groups = "drop"
  )
write_csv(process_gene_counts, file.path(table_dir, "liver_selected_process_gene_counts.csv"))

#### Gene expression data ####
# Same filtered transcriptome and participants as the DESeq2 main model
coldata_grp <- as.data.frame(colData(dds_grp)) |>
  as_tibble() |>
  mutate(
    id = as.character(id),
    ffmi_group = factor(ffmi_group, levels = c("modest_low", "high")),
    batch = droplevels(factor(batch))
  )

# Variance-stabilizing transformation
vsd_grp <- varianceStabilizingTransformation(dds_grp, blind = FALSE)
expr_mat <- assay(vsd_grp)

# Harmonize Ensembl IDs
rownames(expr_mat) <- str_remove(rownames(expr_mat), "\\.\\d+$")

stopifnot(
  identical(colnames(expr_mat), coldata_grp$id),
  !anyDuplicated(rownames(expr_mat)),
  !anyDuplicated(coldata_grp$id),
  all(is.finite(expr_mat)),
  all(selected_gene_ids %in% rownames(expr_mat)),
  all(complete.cases(coldata_grp[c("sex", "age_v0_z", "batch", "twl_z", "ffmi_group")]))
)

#### Batch correction of VST expression ####
# Distribution of participants across sequencing batches
batch_group_counts <- coldata_grp |>
  count(batch, ffmi_group)
write_csv(batch_group_counts, file.path(table_dir, "liver_batch_group_counts.csv"))

# Check model matrix rank
full_design <- model.matrix(~ sex + age_v0_z + batch + twl_z + ffmi_group, data = coldata_grp)
stopifnot(nrow(full_design) == ncol(expr_mat), qr(full_design)$rank == ncol(full_design))

# Preserve biological associations while removing estimated batch effects
design_preserve <- model.matrix(~ sex + age_v0_z + twl_z + ffmi_group, data = coldata_grp) 
expr_mat_bc <- limma::removeBatchEffect(
  expr_mat,
  batch = coldata_grp$batch,
  design = design_preserve
)

stopifnot(identical(dimnames(expr_mat_bc), dimnames(expr_mat)), all(is.finite(expr_mat_bc)))

#### Selected OXPHOS and lipid metabolism gene expression ####
# Genes in rows, participants in columns
expr_selected <- expr_mat[selected_gene_ids, , drop = FALSE]
expr_selected_bc <- expr_mat_bc[selected_gene_ids, , drop = FALSE]

stopifnot(
  identical(dimnames(expr_selected), dimnames(expr_selected_bc)),
  identical(colnames(expr_selected), coldata_grp$id),
  nrow(expr_selected) == length(selected_gene_ids),
  all(is.finite(expr_selected)),
  all(is.finite(expr_selected_bc))
)

saveRDS(expr_selected, file.path(table_dir, "liver_selected_genes_vst.RDS"))
saveRDS(expr_selected_bc, file.path(table_dir, "liver_selected_genes_vst_batchcorrected.RDS"))
saveRDS(coldata_grp, file.path(table_dir, "liver_selected_genes_coldata.RDS"))
saveRDS(pathway_gene_membership, file.path(table_dir, "liver_selected_pathway_gene_membership.RDS"))
saveRDS(selected_gene_annot, file.path(table_dir, "liver_selected_gene_annotations.RDS"))

#### Prepare expression data for plotting ####
# Unique gene-participant expression table
expr_long_bc <- as.data.frame(expr_selected_bc) |>
  rownames_to_column("ensgene") |>
  pivot_longer(-ensgene, names_to = "id", values_to = "expr_vst_bc") |>
  left_join(
    coldata_grp |>
      select(id, ffmi_group, batch),
    by = "id"
  )

# Pathway-specific expression
all_selected_gene_expr <- pathway_gene_membership |>
  inner_join(expr_long_bc, by = "ensgene", relationship = "many-to-many")

stopifnot(
  !anyDuplicated(all_selected_gene_expr[c("pathway_id", "ensgene", "id")]),
  nrow(all_selected_gene_expr) == nrow(pathway_gene_membership) * ncol(expr_mat),
  !anyNA(all_selected_gene_expr$ffmi_group),
  !anyNA(all_selected_gene_expr$expr_vst_bc)
)

#### Expression violin plot functions ####
group_n <- table(coldata_grp$ffmi_group)
group_labels <- c(
  modest_low = paste0("Modest/low\n(n = ", group_n[["modest_low"]], ")"),
  high = paste0("High\n(n = ", group_n[["high"]], ")")
)

# General violin plot function
plot_expression <- function(df, y_var, y_label) {
  ggplot(df, aes(ffmi_group, .data[[y_var]])) +
    geom_violin(aes(fill = ffmi_group), trim = FALSE) +
    geom_boxplot(fill = "white", width = 0.1, outlier.shape = NA) +
    scale_fill_manual(values = group_cols) +
    scale_x_discrete(labels = group_labels) +
    labs(x = NULL, y = y_label) +
    theme_minimal_custom() +
    theme(legend.position = "none")
}

# Individual gene expression
plot_gene_expression <- function(df) {plot_expression(df, "expr_vst_bc", "Batch-corrected VST expression")}

#### All pathway genes: violin plot panels ####
# One multipage PDF per pathway
if (make_all_gene_panels) {

  all_genes_dir <- file.path(plot_dir, "violinplots", "all_gene_panels")
  dir.create(all_genes_dir, recursive = TRUE, showWarnings = FALSE)

  for (pid in unique(pathway_gene_membership$pathway_id)) {

    df <- all_selected_gene_expr |> filter(pathway_id == pid)

    info <- df |>
      distinct(ensgene, gene_label, in_le_main) |>
      arrange(desc(in_le_main), gene_label)

    pages <- split(info$ensgene, ceiling(seq_len(nrow(info)) / 24))

    pdf(
      file.path(all_genes_dir, paste0("expr_", file_stub(pid), "_all_genes.pdf")),
      width = 14, height = 12, onefile = TRUE
    )

    for (k in seq_along(pages)) {

      ids <- pages[[k]]

      label_df <- info |>
        filter(ensgene %in% ids) |>
        mutate(
          label = str_replace_all(gene_label, fixed("&"), "&amp;"),
          label = str_replace_all(label, fixed("<"), "&lt;"),
          label = str_replace_all(label, fixed(">"), "&gt;"),
          label = if_else(in_le_main, paste0("<b>", label, "</b>"), label)
        )

      label_map <- setNames(label_df$label, label_df$ensgene)

      page_df <- df |>
        filter(ensgene %in% ids) |>
        mutate(ensgene = factor(ensgene, levels = ids))

      p_all_genes <- plot_gene_expression(page_df) +
        facet_wrap(
          ~ ensgene, scales = "free_y", ncol = 4,
          labeller = as_labeller(label_map)
        ) +
        labs(
          title = paste(unique(df$collection_label), unique(df$pathway_name), sep = ": "),
          subtitle = paste0("Page ", k, "/", length(pages), " | Bold = leading edge") # main model LE genes in bold
        ) +
        theme(
          strip.text = ggtext::element_markdown(size = 9),
          axis.text.x = element_text(size = 8)
        )

      print(p_all_genes)
    }

    dev.off()
  }
}

#### Individual main-model LE gene violin plots ####
# One plot per unique LE gene within each biological process
if (make_individual_LE_plots) {

  for (proc in unique(pathway_gene_membership$process)) {

    individual_dir <- file.path(plot_dir, "violinplots", "individual", tolower(file_stub(proc)))
    dir.create(individual_dir, recursive = TRUE, showWarnings = FALSE)

    LE_info <- pathway_gene_membership |>
      filter(process == proc, in_le_main) |>
      distinct(ensgene, gene_label)

    for (gid in LE_info$ensgene) {

      info <- LE_info |> filter(ensgene == gid)

      df <- expr_long_bc |> filter(ensgene == gid)

      p_le_gene <- plot_gene_expression(df) +
        labs(
          title = info$gene_label,
          subtitle = paste("Leading edge:", proc)
        ) +
        theme(plot.title = element_text(face = "bold.italic"))

      ggsave(
        file.path(individual_dir, paste0("expr_LE_", file_stub(info$gene_label), "_", gid, ".pdf")),
        p_le_gene, width = 4.5, height = 4.8
      )
    }
  }
}

#### Combined MitoPathway z-scores ####
# All genes of selected MitoPathways present in the ranked transcriptome
# Combined z-score = sum of gene-wise z-scores / sqrt(number of genes)
mito_gene_ids <- pathway_gene_membership |>
  filter(collection == "MitoCarta") |>
  pull(ensgene) |>
  unique()
mito_expr_bc <- expr_selected_bc[mito_gene_ids, , drop = FALSE]

# Exclude genes with zero or non-finite variance
mito_gene_sd <- apply(mito_expr_bc, 1, sd)
mito_expr_bc <- mito_expr_bc[is.finite(mito_gene_sd) & mito_gene_sd > 0, , drop = FALSE]

# Gene-wise standardization across all participants
mito_expr_z <- t(scale(t(mito_expr_bc)))

stopifnot(
  nrow(mito_expr_z) > 0,
  all(is.finite(mito_expr_z)),
  identical(colnames(mito_expr_z), coldata_grp$id)
)

# Gene-level z-scores in long format
mito_expr_z_long <- as.data.frame(mito_expr_z) |>
  rownames_to_column("ensgene") |>
  pivot_longer(-ensgene, names_to = "id", values_to = "gene_z")

# Combined z-score per participant and pathway
mito_pathway_z <- pathway_gene_membership |>
  filter(collection == "MitoCarta") |>
  inner_join(mito_expr_z_long, by = "ensgene", relationship = "many-to-many") |>
  group_by(pathway_id, pathway, pathway_name, process, id) |>
  summarize(
    n_genes = n_distinct(ensgene),
    pathway_z = sum(gene_z) / sqrt(n_genes),
    .groups = "drop"
  ) |>
  left_join(
    coldata_grp |>
      select(id, ffmi_group, batch),
    by = "id"
  ) |>
  left_join(
    gsea_mito_focus |>
      select(pathway, NES, padj, size),
    by = "pathway"
  )

stopifnot(
  !anyDuplicated(mito_pathway_z[c("pathway_id", "id")]),
  all(is.finite(mito_pathway_z$pathway_z)),
  !anyNA(mito_pathway_z$ffmi_group),
  !anyNA(mito_pathway_z$padj),
  nrow(mito_pathway_z) == nrow(gsea_mito_focus) * nrow(coldata_grp)
)

# Check number of genes contributing to pathway scores
mito_z_gene_counts <- mito_pathway_z |>
  distinct(pathway_id, pathway_name, process, n_genes, size) |>
  mutate(n_excluded = size - n_genes)

mito_z_gene_counts

# Save participant-level pathway scores for downstream correlations
saveRDS(mito_pathway_z, file.path(table_dir, "liver_mitopathway_z_scores.RDS"))

#### Individual MitoPathway z-score violin plots ####
# GSEA q = main-model BH-adjusted GSEA p-value
for (proc in unique(mito_pathway_z$process)) {

  pathway_dir <- file.path(
    plot_dir, "violinplots", "pathways", tolower(file_stub(proc))
  )
  dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)

  pathway_ids <- mito_pathway_z |>
    filter(process == proc) |>
    pull(pathway_id) |>
    unique()

  for (pid in pathway_ids) {

    df <- mito_pathway_z |>
      filter(pathway_id == pid)

    q_label <- paste0("GSEA q = ", signif(unique(df$padj), 2))

    p_mito_pathway <- plot_expression(
      df, "pathway_z", "Combined pathway z-score"
    ) +
      labs(
        title = str_wrap(unique(df$pathway_name), width = 35),
        subtitle = q_label
      ) +
      theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(hjust = 0.5)
      )
    ggsave(
      file.path(pathway_dir, paste0("expr_", file_stub(pid), "_z_score.pdf")),
      p_mito_pathway, width = 4.5, height = 4.8
    )
  }
}

#### LE gene expression heatmaps ####
# Main-model LE genes, separately for OXPHOS and lipid metabolism
if (make_LE_heatmaps) {

  le_expr_cols <- circlize::colorRamp2(
    c(-2, 0, 2),
    c(renoir_15[11], "white", renoir_15[6])
  )

  batch_levels <- levels(coldata_grp$batch)
  batch_cols <- setNames(
    grDevices::hcl.colors(length(batch_levels), palette = "Dark 3"),
    batch_levels
  )

  for (proc in unique(pathway_gene_membership$process)) {

    ids <- pathway_gene_membership |>
      filter(process == proc, in_le_main) |>
      pull(ensgene) |>
      unique()

    mat <- expr_selected_bc[ids, , drop = FALSE]

    # Exclude genes with zero or non-finite variance
    gene_sd <- apply(mat, 1, sd)
    mat <- mat[is.finite(gene_sd) & gene_sd > 0, , drop = FALSE]

    if (nrow(mat) == 0) next

    # Gene-wise standardization
    mat_z <- t(scale(t(mat)))

    # Order participants by FFMI loss group and batch
    ord <- order(coldata_grp$ffmi_group, coldata_grp$batch, coldata_grp$id)
    meta <- coldata_grp[ord, ]
    mat_z <- mat_z[, ord, drop = FALSE]

    stopifnot(
      identical(colnames(mat_z), meta$id),
      all(is.finite(mat_z))
    )

    ha <- HeatmapAnnotation(
      Group = meta$ffmi_group,
      Batch = meta$batch,
      col = list(Group = group_cols, Batch = batch_cols)
    )

    ht_LE_expr <- Heatmap(
      mat_z, name = "VST z-score", col = le_expr_cols,
      top_annotation = ha,
      column_split = meta$ffmi_group,
      cluster_column_slices = FALSE,
      cluster_columns = FALSE,
      cluster_rows = nrow(mat_z) > 1,
      show_column_names = FALSE,
      row_labels = selected_gene_labels$gene_label[match(rownames(mat_z), selected_gene_labels$ensgene)],
      show_row_names = nrow(mat_z) <= 80,
      row_names_gp = grid::gpar(fontsize = 7),
      column_title = paste(proc, "- main-model leading edge")
    )

    pdf(
      file.path(plot_dir, paste0("heatmap_", file_stub(proc), "_LE_expression.pdf")),
      width = 12, height = min(25, max(7, nrow(mat_z) * 0.12 + 3))
    )

    ComplexHeatmap::draw(ht_LE_expr)
    dev.off()
  }
}