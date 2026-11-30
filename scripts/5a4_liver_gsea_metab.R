# Liver RNA-seq - GSEA-informed (mito) genes x plasma metabolomics
# Anna Giannakogeorgou

# Packages
library(tidyverse)
library(phyloseq)
source("scripts/assets/functions.R")

# Avoid Bioconductor masking dplyr verbs
select <- dplyr::select
rename <- dplyr::rename
count <- dplyr::count
filter <- dplyr::filter
slice <- dplyr::slice

# Output directories
gsea_dir <- "results/tables/RNAseq/liver/gsea"
table_dir <- "results/tables/RNAseq/liver/integration"
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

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

#### Save results for downstream integration ####
liver_metabolites_results <- list(
  LE_database_membership = LE_database_membership,
  LE_database_counts = LE_database_counts,
  LE_database_overlap = LE_database_overlap,
  LE_database_overlap_counts = LE_database_overlap_counts,
  LE_mito_membership = LE_mito_membership,
  metabolites_all = metabolites_all,
  metab_qc = metab_qc,
  metab_annot = metab_annot,
  metab_liver_v0 = metab_liver_v0,
  metab_super_counts = metab_super_counts,
  metab_sub_counts = metab_sub_counts,
  cor_LE_metab_mito = cor_LE_metab_mito,
  cor_LE_metab_mito_sig = cor_LE_metab_mito_sig,
  cor_LE_metab_summary = cor_LE_metab_summary,
  cor_LE_metab_process = cor_LE_metab_process,
  cor_LE_metab_pathways = cor_LE_metab_pathways,
  metabolites_LE_hits = metabolites_LE_hits,
  metab_LE_annot = metab_LE_annot,
  metab_LE_summary = metab_LE_summary
)
saveRDS(liver_metabolites_results, file.path(table_dir, "liver_LE_metabolites_results.rds"))