# Liver RNA-seq DE high vs. modest/low %FFMI loss at 1y
# Anna Giannakogeorgou

# Packages
library(tidyverse)
library(MetBrewer)
library(DESeq2)
library(apeglm)
library(ggrepel)
source("scripts/assets/functions.R")

# Output directories
dir.create("results/graphs/RNAseq", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Theme
renoir_15 <- met.brewer("Renoir", n = 15)
renoir_cols_20 <- met.brewer("Renoir", n = 20)
de_cols <- c(
  "Higher in high loss" = renoir_cols_20[18],
  "Higher in modest/low loss" = renoir_cols_20[5],
  "not significant" = "grey80"
)

# Data
liver_rnaseq <- readRDS("data/processed_data/BARIA_Liver_RNAseq.RDS")
baria_muscle_wide <- readRDS("data/processed_data/BARIA_muscle_wide.RDS")

# Gene annotations
gene_ids <- tibble(
  ensembl_gene_id = liver_rnaseq |>
    dplyr::select(starts_with("ENSG")) |>
    colnames()
) |>
  mutate(ensgene = str_remove(ensembl_gene_id, "\\.\\d+$"))

gene_annotations <- get_gene_annotations() |>
  dplyr::filter(ensgene %in% gene_ids$ensgene) |>
  dplyr::select(ensgene, symbol, description) |>
  distinct(ensgene, .keep_all = TRUE)

#### DE: high vs modest/low %FFMI loss (1y) ####
# Prep data
coldata_grp_pre <- baria_muscle_wide |>
  mutate(id = as.numeric(as.character(id))) |>
  inner_join(liver_rnaseq |> dplyr::filter(!qc_exclude) |> dplyr::select(id, batch), by = "id") |>
  dplyr::filter(!is.na(perc_change_ffmi_v4_group))

# Complete cases: main and FMI-adjusted models use the same samples
coldata_grp <- coldata_grp_pre |>
  dplyr::filter(!is.na(age_v0), !is.na(fmi_v0), !is.na(perc_change_weight_kg_v4)) |>
  mutate(
    ffmi_group = factor(
      if_else(perc_change_ffmi_v4_group == "high", "high", "modest_low"),
      levels = c("modest_low", "high")
    ),
    age_v0_z = as.numeric(scale(age_v0)),
    fmi_v0_z = as.numeric(scale(fmi_v0)),
    twl_z = as.numeric(scale(perc_change_weight_kg_v4)),
    batch = droplevels(batch)
  ) |>
  arrange(id) |>
  dplyr::select(id, sex, age_v0_z, fmi_v0_z, batch, ffmi_group, twl_z)

nrow(coldata_grp_pre)
nrow(coldata_grp)
dplyr::count(coldata_grp, batch, ffmi_group)

# Count matrix
count_data_grp <- liver_rnaseq |>
  dplyr::filter(!qc_exclude, id %in% coldata_grp$id) |>
  arrange(id) |>
  column_to_rownames(var = "id") |>
  dplyr::select(starts_with("ENSG")) |>
  as.matrix() |>
  t() |>
  round()

#### Main model ####
dds_grp <- DESeqDataSetFromMatrix(
  count_data_grp,
  coldata_grp,
  design = ~ sex + age_v0_z + batch + twl_z + ffmi_group
)

dds_grp <- estimateSizeFactors(dds_grp)
dds_grp <- dds_grp[rowMeans(counts(dds_grp, normalized = TRUE) >= 10) >= 0.5, ]
nrow(dds_grp)

dds_grp <- DESeq(dds_grp)
resultsNames(dds_grp)
saveRDS(dds_grp, "data/processed_data/liver_dds_grp.rds")

# Positive log2FC = higher expression in high FFMI loss group
res_grp <- results(dds_grp, name = "ffmi_group_high_vs_modest_low", alpha = 0.05)

# Use Cook's distance-replaced counts for LFC shrinkage
dds_grp_shr <- dds_grp

if ("replaceCounts" %in% assayNames(dds_grp_shr)) {
  counts(dds_grp_shr) <- counts(dds_grp, replaced = TRUE)
}

res_grp_shr <- lfcShrink(
  dds_grp_shr,
  coef = "ffmi_group_high_vs_modest_low",
  type = "apeglm",
  res = res_grp
)

# Export original Wald statistics for GSEA
tibble(
  ensembl_gene_id = rownames(res_grp),
  stat = res_grp$stat
) |>
  write_csv("results/tables/liver_de_grp_wald_stats.csv")

# DE results (BH across genome-wide tests)
de_grp <- as.data.frame(res_grp) |>
  rownames_to_column("ensembl_gene_id") |>
  dplyr::select(
    ensembl_gene_id, baseMean, log2FC_mle = log2FoldChange,
    lfcSE_mle = lfcSE, stat, pvalue, padj
  ) |>
  left_join(
    as.data.frame(res_grp_shr) |>
      rownames_to_column("ensembl_gene_id") |>
      dplyr::select(ensembl_gene_id, log2FC_shr = log2FoldChange, lfcSE_shr = lfcSE),
    by = "ensembl_gene_id"
  ) |>
  mutate(ensgene = str_remove(ensembl_gene_id, "\\.\\d+$")) |>
  left_join(gene_annotations, by = "ensgene") |>
  mutate(symbol = if_else(is.na(symbol) | symbol == "", ensgene, symbol)) |>
  relocate(ensgene, symbol, description, .after = ensembl_gene_id) |>
  arrange(pvalue)
write_csv(de_grp, "results/tables/liver_de_grp_all_genes.csv")

#### MA plot ####
ma_df <- bind_rows(
  DESeq2::plotMA(res_grp, returnData = TRUE) |> mutate(type = "Before shrinkage (MLE)"),
  DESeq2::plotMA(res_grp_shr, returnData = TRUE) |> mutate(type = "After shrinkage (apeglm)")
) |>
  mutate(type = factor(type, levels = c("Before shrinkage (MLE)", "After shrinkage (apeglm)")))

ma_plot_grp <- ggplot(ma_df, aes(mean, lfc, colour = isDE)) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "grey30") +
  scale_x_log10() +
  scale_colour_manual(
    values = c(`FALSE` = "grey75", `TRUE` = renoir_15[11]),
    labels = c("not significant", "q < 0.05"),
    name = NULL
  ) +
  facet_wrap(~ type) +
  labs(
    x = "Mean of normalised counts",
    y = "log2FC high vs modest/low loss"
  ) +
  theme_minimal_custom()
ggsave("results/graphs/RNAseq/liver_de_grp_MA_before_after_shrinkage.pdf", ma_plot_grp, width = 10, height = 5)

#### Volcano plot ####
volcano_df <- de_grp |>
  dplyr::filter(!is.na(padj)) |>
  mutate(
    direction = case_when(
      padj < 0.05 & log2FC_shr > 0 ~ "Higher in high loss",
      padj < 0.05 & log2FC_shr < 0 ~ "Higher in modest/low loss",
      TRUE ~ "not significant"
    )
  )

volcano_plot <- ggplot(volcano_df, aes(x = log2FC_shr, y = -log10(pvalue), colour = direction)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_text_repel(
    data = volcano_df |> dplyr::filter(padj < 0.05),
    aes(label = symbol),
    size = 2.5,
    show.legend = FALSE,
    seed = 13
  ) +
  scale_colour_manual(values = de_cols, name = NULL) +
  labs(
    title = "Differences in gene expression",
    x = "log2FC high vs modest/low loss (apeglm)",
    y = "-log10(p)"
  ) +
  theme_minimal_custom()
ggsave("results/graphs/RNAseq/liver_de_grp_volcano.pdf", volcano_plot, width = 7, height = 6)

#### Sensitivity model: additionally adjusted for baseline FMI ####
dds_grp_fmi <- DESeqDataSetFromMatrix(
  count_data_grp,
  coldata_grp,
  design = ~ sex + age_v0_z + batch + twl_z + fmi_v0_z + ffmi_group
)

dds_grp_fmi <- estimateSizeFactors(dds_grp_fmi)
dds_grp_fmi <- dds_grp_fmi[rowMeans(counts(dds_grp_fmi, normalized = TRUE) >= 10) >= 0.5, ]
dds_grp_fmi <- DESeq(dds_grp_fmi)

res_grp_fmi <- results(dds_grp_fmi, name = "ffmi_group_high_vs_modest_low", alpha = 0.05)

# Export original Wald statistics for GSEA
tibble(
  ensembl_gene_id = rownames(res_grp_fmi),
  stat = res_grp_fmi$stat
) |>
  write_csv("results/tables/liver_de_grp_fmi_wald_stats.csv")

# DE results
de_grp_fmi <- as.data.frame(res_grp_fmi) |>
  rownames_to_column("ensembl_gene_id") |>
  dplyr::select(
    ensembl_gene_id, baseMean, log2FC_mle_fmi = log2FoldChange,
    lfcSE_mle_fmi = lfcSE, stat, pvalue_fmi = pvalue, padj_fmi = padj
  ) |>
  mutate(ensgene = str_remove(ensembl_gene_id, "\\.\\d+$")) |>
  left_join(gene_annotations, by = "ensgene") |>
  mutate(symbol = if_else(is.na(symbol) | symbol == "", ensgene, symbol)) |>
  relocate(ensgene, symbol, description, .after = ensembl_gene_id) |>
  arrange(pvalue_fmi)
write_csv(de_grp_fmi, "results/tables/liver_de_grp_fmi_all_genes.csv")

#### Compare main vs FMI-adjusted DE results ####
#### Compare main vs FMI-adjusted DE results ####
de_fmi_compare <- de_grp |>
  dplyr::select(ensembl_gene_id, symbol, log2FC_mle, padj) |>
  left_join(
    de_grp_fmi |>
      dplyr::select(ensembl_gene_id, log2FC_mle_fmi, padj_fmi),
    by = "ensembl_gene_id"
  ) |>
  dplyr::filter(padj < 0.05 | padj_fmi < 0.05) |>
  mutate(
    same_direction = sign(log2FC_mle) == sign(log2FC_mle_fmi),
    significant_main = padj < 0.05,
    significant_fmi = padj_fmi < 0.05
  )

de_fmi_compare

#### Summary of DE results ####
de_summary <- tibble(
  model = c("Main", "FMI-adjusted"),
  n_participants = c(ncol(dds_grp), ncol(dds_grp_fmi)),
  n_genes = c(nrow(de_grp), nrow(de_grp_fmi)),
  n_pvalue = c(
    sum(!is.na(de_grp$pvalue)),
    sum(!is.na(de_grp_fmi$pvalue_fmi))
  ),
  n_padj = c(
    sum(!is.na(de_grp$padj)),
    sum(!is.na(de_grp_fmi$padj_fmi))
  ),
  n_sig = c(nrow(de_sig), nrow(de_sig_fmi))
)
write_csv(de_summary, "results/tables/liver_de_grp_summary.csv")

de_summary

#### Batch diagnostics ####
# LRT: full model vs reduced model without sequencing batch
dds_lrt <- DESeq(dds_grp, test = "LRT", reduced = ~ sex + age_v0_z + twl_z + ffmi_group)
res_lrt <- results(dds_lrt, alpha = 0.05)

c(
  genes_tested = sum(!is.na(res_lrt$pvalue)),
  genes_differing_by_batch = sum(res_lrt$padj < 0.05, na.rm = TRUE)
)