# Liver RNA-seq GSEA - %FFMI loss groups at 1y
# Anna Giannakogeorgou

# Packages
library(tidyverse)
library(fgsea)
library(msigdbr)
library(MetBrewer)
library(readxl)
library(ggtext)
source("scripts/assets/functions.R")

# Output directories
plot_dir <- "results/graphs/RNAseq/liver/gsea"
table_dir <- "results/tables/RNAseq/liver/gsea"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Colours
renoir_15 <- met.brewer("Renoir", n = 15)

gsea_cols <- c(
  "Higher in high loss" = renoir_15[11],
  "Higher in modest/low loss" = renoir_15[6]
)

group_cols <- c(
  "Modest/low loss" = renoir_15[6],
  "High loss" = renoir_15[11]
)

mito_cols <- c(
  "Mitochondrial central dogma" = renoir_15[2],
  "OXPHOS" = renoir_15[14],
  "Metabolism" = renoir_15[8],
  "Protein import, sorting and homeostasis" = renoir_15[6]
)

# Model labels
model_labels <- c(
  main = "Model 1: Age, sex, %TWL, batch",
  fmi = "Model 2: Additional FMI adjustment"
)

# Data
de_grp <- read_csv("results/tables/liver_de_grp_all_genes.csv")
de_grp_fmi <- read_csv("results/tables/liver_de_grp_fmi_all_genes.csv")
wald_grp <- read_csv("results/tables/liver_de_grp_wald_stats.csv")
wald_grp_fmi <- read_csv("results/tables/liver_de_grp_fmi_wald_stats.csv")
dds_grp <- readRDS("data/processed_data/liver_dds_grp.rds")

# MitoCarta3.0 genes and pathways
mito_file <- "data/raw_data/MitoCarta/Human.MitoPathways3.0.gmx"
mitocarta_file <- "data/raw_data/MitoCarta/Human.MitoCarta3.0.xls"

#### Ranked gene statistics (from DESeq2) ####
# Remove Ensembl version suffixes and retain finite Wald statistics
wald_grp <- wald_grp |>
  mutate(ensgene = str_remove(ensembl_gene_id, "\\.\\d+$")) |>
  dplyr::filter(is.finite(stat)) |>
  arrange(desc(abs(stat))) |>
  distinct(ensgene, .keep_all = TRUE)

wald_grp_fmi <- wald_grp_fmi |>
  mutate(ensgene = str_remove(ensembl_gene_id, "\\.\\d+$")) |>
  dplyr::filter(is.finite(stat)) |>
  arrange(desc(abs(stat))) |>
  distinct(ensgene, .keep_all = TRUE)

# Named vectors ranked by Wald statistic
ranks_grp <- sort(setNames(wald_grp$stat, wald_grp$ensgene), decreasing = TRUE)
ranks_grp_fmi <- sort(setNames(wald_grp_fmi$stat, wald_grp_fmi$ensgene), decreasing = TRUE)
ranked_genes <- list(main = ranks_grp, fmi = ranks_grp_fmi)

#### Hallmark gene sets ####
hallmark <- msigdbr(db_species = "HS", species = "Homo sapiens", collection = "H") |>
  dplyr::filter(!is.na(ensembl_gene), ensembl_gene != "") |>
  distinct(gs_name, ensembl_gene)

hallmark_sets <- split(hallmark$ensembl_gene, hallmark$gs_name)

#### MitoPathways3.0 gene sets ####
mito_gmx <- read.delim(
  mito_file, header = FALSE, fill = TRUE,
  check.names = FALSE, quote = ""
)

# Map gene symbols to Ensembl IDs
symbol_map <- get_gene_annotations() |>
  dplyr::select(symbol, ensgene) |>
  dplyr::filter(!is.na(symbol), symbol != "", !is.na(ensgene), ensgene != "") |>
  distinct() |>
  group_by(symbol) |>
  dplyr::filter(n() == 1) |>
  ungroup()

# Extract genes per pathway and convert to Ensembl IDs
mito_sets <- list()

for (i in seq_len(ncol(mito_gmx))) {

  pathway <- as.character(mito_gmx[1, i])
  genes <- as.character(mito_gmx[-c(1, 2), i])
  genes <- unique(genes[!is.na(genes) & genes != ""])

  ids <- symbol_map$ensgene[match(genes, symbol_map$symbol)]
  mito_sets[[pathway]] <- unique(ids[!is.na(ids)])
}

# Gene set collections for separate GSEA analyses
gene_sets <- list(
  Hallmark = hallmark_sets,
  MitoCarta = mito_sets
)

#### MitoPathways3.0 hierarchy ####
mito_hierarchy <- read_excel(
  mitocarta_file, sheet = "C MitoPathways",
  col_types = "text", na = c("", "NA")
) |>
  dplyr::select(
    pathway = MitoPathway,
    hierarchy = `MitoPathways Hierarchy`,
    genes = Genes
  ) |>
  dplyr::filter(!is.na(pathway), !is.na(hierarchy)) |>
  separate_wider_delim(
    hierarchy, delim = " > ",
    names = c("level1", "level2", "level3"),
    too_few = "align_start", cols_remove = FALSE
  ) |>
  mutate(
    pathway_gmx = pathway |>
      str_remove_all(",") |>
      str_squish() |>
      str_replace_all(" ", "_")
  )

mito_hierarchy_annot <- mito_hierarchy |>
  transmute(pathway = pathway_gmx, level1, level2, level3)

#### Preranked GSEA ####
# Model 1: age, sex, batch, %TWL
# Model 2: additionally adj. baseline FMI
gsea <- list()

for (db in names(gene_sets)) {

  db_file <- if_else(db == "MitoCarta", "mito", "hallmark")

  for (model in names(ranked_genes)) {

    set.seed(13)

    res <- fgseaMultilevel(
      pathways = gene_sets[[db]],
      stats = ranked_genes[[model]],
      minSize = 10, maxSize = 500,
      eps = 0, BPPARAM = BiocParallel::SerialParam()
    ) |>
      as_tibble() |>
      mutate(
        collection = db,
        direction = case_when(
          NES > 0 ~ "Higher in high loss",
          NES < 0 ~ "Higher in modest/low loss"
        ),
        .before = 1
      ) |>
      arrange(pval)

    gsea[[db]][[model]] <- res

    res |>
      mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
      write_csv(file.path(
        table_dir, paste0("liver_gsea_", db_file, "_", model, ".csv")
      ))
  }
}

gsea_hallmark <- gsea$Hallmark$main
gsea_hallmark_fmi <- gsea$Hallmark$fmi
gsea_mito <- gsea$MitoCarta$main
gsea_mito_fmi <- gsea$MitoCarta$fmi

#### Model 1 vs Model 2 ####
gsea_compare <- list()
gsea_robust <- list()

for (db in names(gene_sets)) {

  db_file <- if_else(db == "MitoCarta", "mito", "hallmark")

  gsea_compare[[db]] <- gsea[[db]]$main |>
    dplyr::select(collection, pathway, size, NES, pval, padj, leadingEdge) |>
    full_join(
      gsea[[db]]$fmi |>
        dplyr::select(
          collection, pathway,
          size_fmi = size, NES_fmi = NES, pval_fmi = pval,
          padj_fmi = padj, leadingEdge_fmi = leadingEdge
        ),
      by = c("collection", "pathway")
    ) |>
    mutate(
      same_direction = sign(NES) == sign(NES_fmi),
      sig_main = padj < 0.05,
      sig_fmi = padj_fmi < 0.05,
      significance = case_when(
        is.na(sig_main) | is.na(sig_fmi) ~ "Missing test result",
        sig_main & sig_fmi ~ "Both models",
        sig_main ~ "Model 1 only",
        sig_fmi ~ "Model 2 only",
        TRUE ~ "Neither model"
      )
    ) |>
    arrange(padj)

  gsea_robust[[db]] <- gsea_compare[[db]] |>
    dplyr::filter(sig_main, sig_fmi, same_direction)

  gsea_compare[[db]] |>
    mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
    write_csv(file.path(table_dir, paste0("liver_gsea_", db_file, "_compare.csv")))

  gsea_robust[[db]] |>
    mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
    write_csv(file.path(table_dir, paste0("liver_gsea_", db_file, "_robust.csv")))
}

hallmark_compare <- gsea_compare$Hallmark
hallmark_robust <- gsea_robust$Hallmark

mito_compare <- gsea_compare$MitoCarta
mito_robust <- gsea_robust$MitoCarta

#### Hallmark OXPHOS and fatty acid metabolism ####
hallmark_oxphos_fao <- hallmark_robust |>
  dplyr::filter(
    pathway %in% c(
      "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
      "HALLMARK_FATTY_ACID_METABOLISM"
    )
  ) |>
  mutate(
    process = if_else(
      pathway == "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
      "OXPHOS", "Lipid metabolism"
    )
  )

#### Format pathway labels ####
pathway_label <- function(x) {
  x |>
    str_remove("^HALLMARK_") |>
    str_replace_all("_", " ") |>
    str_to_sentence() |>
    str_replace_all(c(
      "\\boxphos\\b" = "OXPHOS",
      "\\batp\\b" = "ATP",
      "\\bnadh\\b" = "NADH",
      "\\bmtorc1\\b" = "mTORC1",
      "\\bmtor\\b" = "mTOR",
      "\\bmyc\\b" = "MYC",
      "\\bdna\\b" = "DNA",
      "\\brna\\b" = "RNA",
      "\\bmrna\\b" = "mRNA",
      "\\btrna\\b" = "tRNA",
      "\\bci\\b" = "CI",
      "\\bcii\\b" = "CII",
      "\\bciii\\b" = "CIII",
      "\\bciv\\b" = "CIV",
      "\\bcv\\b" = "CV",
      "\\becm\\b" = "ECM",
      "\\bpdgf\\b" = "PDGF",
      "\\brho\\b" = "Rho",
      "\\bgtpase\\b" = "GTPase",
      "\\bgtpases\\b" = "GTPases",
      "\\bComplex i\\b" = "Complex I",
      "\\bComplex ii\\b" = "Complex II",
      "\\bComplex iii\\b" = "Complex III",
      "\\bComplex iv\\b" = "Complex IV",
      "\\bComplex v\\b" = "Complex V"
    ))
}

#### Hallmark GSEA bar plots ####
for (model in names(ranked_genes)) {

  plot_df <- gsea$Hallmark[[model]] |>
    dplyr::filter(padj < 0.05) |>
    mutate(pathway = fct_reorder(pathway, NES))

  labels <- pathway_label(levels(plot_df$pathway)) |>
    str_replace_all(c("&" = "&amp;", "<" = "&lt;", ">" = "&gt;"))

  labels <- if_else(
    levels(plot_df$pathway) %in% hallmark_oxphos_fao$pathway,
    paste0("<b>", labels, "</b>"), labels
  )

  label_map <- setNames(labels, levels(plot_df$pathway))

  p_hallmark <- ggplot(plot_df, aes(NES, pathway, fill = direction)) +
    geom_col(width = 0.6) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
    scale_fill_manual(values = gsea_cols) +
    scale_y_discrete(labels = label_map, expand = expansion(add = 0.7)) +
    labs(
      title = "Hallmark GSEA",
      subtitle = model_labels[[model]],
      x = "Normalized enrichment score (NES)",
      y = "Hallmark pathway", fill = NULL
    ) +
    theme_minimal_custom() +
    theme(
      axis.text.y.left = ggtext::element_markdown(
        size = 9, face = "plain", hjust = 1,
        vjust = 0.5, margin = margin(r = 8)
      ),
      legend.position = "bottom",
      plot.margin = margin(12, 12, 12, 12)
    )

  filename <- if_else(model == "main", "gsea_hallmark.pdf", "gsea_hallmark_fmi.pdf")
  ggsave(
    file.path(plot_dir, filename), p_hallmark,
    width = 9, height = max(5, nrow(plot_df) * 0.4 + 2)
  )
}

#### MitoPathways GSEA bar plots ####
# Common NES axis and category order for both models
mito_plot_scale <- bind_rows(gsea_mito, gsea_mito_fmi) |>
  dplyr::filter(padj < 0.05) |>
  left_join(mito_hierarchy_annot, by = "pathway")

mito_nes_limits <- range(c(mito_plot_scale$NES, 0), finite = TRUE)

mito_level1_order <- mito_plot_scale |>
  group_by(level1) |>
  summarize(min_nes = min(NES), .groups = "drop") |>
  arrange(min_nes, level1) |>
  pull(level1)

for (model in names(ranked_genes)) {

  plot_df <- gsea$MitoCarta[[model]] |>
    dplyr::filter(padj < 0.05) |>
    left_join(mito_hierarchy_annot, by = "pathway") |>
    mutate(level1 = factor(level1, levels = mito_level1_order)) |>
    arrange(level1, NES, pathway) |>
    mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

  labels <- str_wrap(pathway_label(levels(plot_df$pathway)), width = 40)
  label_map <- setNames(labels, levels(plot_df$pathway))

  p_mito <- ggplot(plot_df, aes(NES, pathway, fill = level1)) +
    geom_col(width = 0.6) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
    facet_grid(
      level1 ~ .,
      scales = "free_y", space = "free_y",
      axes = "all_x", axis.labels = "all_x",
      labeller = labeller(
        level1 = c(
          "Mitochondrial central dogma" = "Central dogma",
          "OXPHOS" = "OXPHOS",
          "Metabolism" = "Metabolism",
          "Protein import, sorting and homeostasis" = "Protein\nhomeostasis"
        )
      )
    ) +
    scale_fill_manual(values = mito_cols) +
    scale_y_discrete(labels = label_map, expand = expansion(add = 0.7)) +
    scale_x_continuous(expand = expansion(mult = 0.015)) +
    coord_cartesian(xlim = mito_nes_limits) +
    labs(
      title = "MitoPathways GSEA",
      subtitle = model_labels[[model]],
      x = "Normalized enrichment score (NES)",
      y = "MitoPathway"
    ) +
    theme_minimal_custom() +
    theme(
      axis.text.y.left = element_text(size = 9, lineheight = 1),
      strip.background = element_blank(),
      strip.text.y.right = element_text(face = "bold", size = 11, angle = 0, hjust = 0),
      panel.spacing.y = grid::unit(0.7, "lines"),
      legend.position = "none",
      plot.margin = margin(12, 12, 12, 12)
    )

  filename <- if_else(model == "main", "gsea_mito.pdf", "gsea_mito_fmi.pdf")
  ggsave(
    file.path(plot_dir, filename), p_mito,
    width = 8, height = max(5, nrow(plot_df) * 0.35 + 3)
  )
}

#### Liver RNA-seq VST expression ####
# Participant metadata from the fitted DESeq2 main model
coldata_grp <- as.data.frame(SummarizedExperiment::colData(dds_grp)) |>
  mutate(id = as.character(id))

# VST from the fitted DESeq2 object
# No explicit batch removal; batch included in subsequent regression models
vsd_grp <- DESeq2::varianceStabilizingTransformation(dds_grp, blind = FALSE)
expr_mat <- SummarizedExperiment::assay(vsd_grp)

# Export VST expression and metadata for downstream pathway analyses
saveRDS(expr_mat, file.path(table_dir, "liver_vst_expr_mat.rds"))
saveRDS(coldata_grp, file.path(table_dir, "liver_coldata_grp.rds"))

#### Participant-level pathway scores ####
# Retain genes included in GSEA (participants x genes)
expr_grp <- t(expr_mat[wald_grp$ensembl_gene_id, coldata_grp$id, drop = FALSE])

# Exclude genes with missing expression or zero variance
expr_grp <- expr_grp[, apply(expr_grp, 2, function(x) {
  all(is.finite(x)) && sd(x) > 0
}), drop = FALSE]

# Standardise each gene across all participants
expr_z <- scale(expr_grp)

# Mean standardised expression across pathway genes
# Complete represented pathway gene sets, not restricted to LE genes
pathway_scores <- list()

for (db in names(gene_sets)) {

  db_file <- if_else(db == "MitoCarta", "mito", "hallmark")

  # Pathways tested in Model 1
  pathways <- gene_sets[[db]][gsea[[db]]$main$pathway]

  pathway_scores[[db]] <- imap_dfr(pathways, function(genes, pathway) {

    gene_ids_pathway <- wald_grp |>
      dplyr::filter(ensgene %in% genes) |>
      pull(ensembl_gene_id)

    gene_ids_pathway <- intersect(gene_ids_pathway, colnames(expr_z))

    if (length(gene_ids_pathway) < 10) return(NULL)

    tibble(
      id = coldata_grp$id,
      ffmi_group = coldata_grp$ffmi_group,
      pathway = pathway,
      n_genes = length(gene_ids_pathway),
      score = rowMeans(expr_z[, gene_ids_pathway, drop = FALSE])
    )
  })

  write_csv(
    pathway_scores[[db]],
    file.path(table_dir, paste0("liver_", db_file, "_pathway_zscores.csv"))
  )
}

hallmark_scores <- pathway_scores$Hallmark
mito_scores <- pathway_scores$MitoCarta

#### Pathway score group comparisons ####
# Descriptive, unadjusted comparisons of pathways significant in GSEA Model 1
for (db in names(gene_sets)) {

  db_file <- if_else(db == "MitoCarta", "mito", "hallmark")

  plot_df <- pathway_scores[[db]] |>
    semi_join(
      gsea[[db]]$main |> dplyr::filter(padj < 0.05),
      by = "pathway"
    ) |>
    mutate(
      ffmi_group = factor(
        ffmi_group,
        levels = c("modest_low", "high"),
        labels = c("Modest/low loss", "High loss")
      ),
      pathway = str_wrap(pathway_label(pathway), width = 30)
    )

  if (nrow(plot_df) == 0) next

  p_scores <- ggplot(plot_df, aes(ffmi_group, score, fill = ffmi_group)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_violin(trim = TRUE, alpha = 0.4) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
    geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +
    facet_wrap(~ pathway, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = group_cols) +
    labs(
      title = if_else(db == "MitoCarta", "MitoPathways", "Hallmark pathways"),
      subtitle = "Unadjusted group comparisons",
      x = NULL,
      y = "Mean standardised gene expression"
    ) +
    theme_minimal_custom() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 30, hjust = 1),
      strip.text = element_text(face = "bold")
    )

  ggsave(
    file.path(plot_dir, paste0("gsea_", db_file, "_pathway_zscores.pdf")),
    p_scores,
    width = 11,
    height = 3.5 * ceiling(n_distinct(plot_df$pathway) / 3)
  )
}

#### Hallmark OXPHOS and fatty acid metabolism scores ####
hallmark_scores_plot_df <- hallmark_scores |>
  dplyr::filter(
    pathway %in% c(
      "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
      "HALLMARK_FATTY_ACID_METABOLISM"
    )
  ) |>
  mutate(
    ffmi_group = factor(
      ffmi_group,
      levels = c("modest_low", "high"),
      labels = c("Modest/low loss", "High loss")
    ),
    pathway = factor(
      pathway,
      levels = c(
        "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
        "HALLMARK_FATTY_ACID_METABOLISM"
      ),
      labels = c("Oxidative phosphorylation", "Fatty acid metabolism")
    )
  )

p_hallmark_scores <- ggplot(hallmark_scores_plot_df, aes(ffmi_group, score, fill = ffmi_group)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_violin(trim = TRUE, alpha = 0.4) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +
  facet_wrap(~ pathway) +
  scale_fill_manual(values = group_cols) +
  labs(
    subtitle = "Unadjusted group comparisons",
    x = NULL,
    y = "Mean standardised gene expression"
  ) +
  theme_minimal_custom() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold")
  )
ggsave(
  file.path(plot_dir, "gsea_hallmark_oxphos_fao_zscores.pdf"),
  p_hallmark_scores, width = 8, height = 5
)

#### Gene-level annotations ####
# MitoCarta3.0 functional annotations
mitocarta <- read_excel(
  mitocarta_file, sheet = "A Human MitoCarta3.0",
  col_types = "text", na = c("", "NA")
)

mito_genes <- mitocarta |>
  pull(Symbol) |>
  na.omit() |>
  unique()

mito_annotations <- mitocarta |>
  dplyr::select(
    symbol = Symbol,
    mito_localization = MitoCarta3.0_SubMitoLocalization,
    mito_function = MitoCarta3.0_MitoPathways
  ) |>
  dplyr::filter(!is.na(symbol), symbol != "") |>
  distinct()

# Gene-level DESeq2 results
gene_de <- de_grp |>
  dplyr::select(
    ensembl_gene_id, symbol, description, baseMean,
    log2FC_mle, log2FC_shr, pvalue, padj_gene = padj
  ) |>
  left_join(
    de_grp_fmi |>
      dplyr::select(
        ensembl_gene_id, log2FC_mle_fmi,
        pvalue_fmi, padj_gene_fmi = padj_fmi
      ),
    by = "ensembl_gene_id"
  ) |>
  mutate(
    perc_diff = (2^log2FC_mle - 1) * 100,
    perc_diff_fmi = (2^log2FC_mle_fmi - 1) * 100,
    mitocarta_gene = case_when(
      is.na(symbol) | symbol == "" | str_detect(symbol, "^ENSG") ~ NA,
      TRUE ~ symbol %in% mito_genes
    )
  ) |>
  left_join(mito_annotations, by = "symbol")

# Match annotations to ranked genes
gene_de_grp <- wald_grp |>
  dplyr::select(ensembl_gene_id, ensgene, stat) |>
  left_join(gene_de, by = "ensembl_gene_id")

gene_de_fmi <- wald_grp_fmi |>
  dplyr::select(ensembl_gene_id, ensgene, stat) |>
  left_join(gene_de, by = "ensembl_gene_id")

#### LE genes ####
LE_grp <- list()
LE_grp_fmi <- list()
LE_overlap <- list()
LE_shared <- list()

for (db in names(gene_sets)) {

  db_file <- if_else(db == "MitoCarta", "mito", "hallmark")

  # Model 1
  LE_grp[[db]] <- gsea[[db]]$main |>
    dplyr::filter(padj < 0.05) |>
    dplyr::select(collection, pathway, size, NES, padj_pathway = padj, leadingEdge) |>
    unnest_longer(leadingEdge, values_to = "ensgene") |>
    left_join(gene_de_grp, by = "ensgene") |>
    arrange(pathway, desc(abs(stat)))
  write_csv(LE_grp[[db]], file.path(table_dir, paste0("liver_gsea_", db_file, "_LE_main.csv")))

  # Model 2
  LE_grp_fmi[[db]] <- gsea[[db]]$fmi |>
    dplyr::filter(padj < 0.05) |>
    dplyr::select(collection, pathway, size, NES, padj_pathway = padj, leadingEdge) |>
    unnest_longer(leadingEdge, values_to = "ensgene") |>
    left_join(gene_de_fmi, by = "ensgene") |>
    arrange(pathway, desc(abs(stat)))
  write_csv(LE_grp_fmi[[db]], file.path(table_dir, paste0("liver_gsea_", db_file, "_LE_fmi.csv")))

  # Shared LE genes in pathways significant in both models
  LE_overlap[[db]] <- gsea_robust[[db]] |>
    mutate(
      n_LE = lengths(leadingEdge),
      n_LE_fmi = lengths(leadingEdge_fmi),
      shared_genes = map2(leadingEdge, leadingEdge_fmi, intersect),
      n_shared = lengths(shared_genes)
    ) |>
    dplyr::select(
      collection, pathway, NES, NES_fmi, padj, padj_fmi,
      n_LE, n_LE_fmi, n_shared, shared_genes
    )

  LE_overlap[[db]] |>
    mutate(shared_genes = map_chr(shared_genes, ~ paste(.x, collapse = ";"))) |>
    write_csv(file.path(table_dir, paste0("liver_gsea_", db_file, "_LE_overlap.csv")))

  # Annotate shared LE genes
  LE_shared[[db]] <- LE_overlap[[db]] |>
    unnest_longer(shared_genes, values_to = "ensgene") |>
    left_join(gene_de_grp, by = "ensgene") |>
    mutate(same_gene_direction = sign(log2FC_mle) == sign(log2FC_mle_fmi)) |>
    arrange(pathway, desc(abs(stat)))
  write_csv(LE_shared[[db]], file.path(table_dir, paste0("liver_gsea_", db_file, "_LE_shared.csv")))
}

#### Export Hallmark GSEA results ####
hallmark_results <- list(
  ranks_grp = ranks_grp,
  ranks_grp_fmi = ranks_grp_fmi,
  hallmark_sets = hallmark_sets,
  gsea_hallmark = gsea_hallmark,
  gsea_hallmark_fmi = gsea_hallmark_fmi,
  hallmark_compare = hallmark_compare,
  hallmark_robust = hallmark_robust,
  hallmark_oxphos_fao = hallmark_oxphos_fao,
  pathway_scores = hallmark_scores,
  LE_grp = LE_grp$Hallmark,
  LE_grp_fmi = LE_grp_fmi$Hallmark,
  LE_shared = LE_shared$Hallmark,
  LE_overlap = LE_overlap$Hallmark,
  gene_de_grp = gene_de_grp
)
saveRDS(hallmark_results, file.path(table_dir, "liver_gsea_hallmark_results.RDS"))

#### Export MitoPathways GSEA results ####
mito_results <- list(
  ranks_grp = ranks_grp,
  ranks_grp_fmi = ranks_grp_fmi,
  mito_sets = mito_sets,
  mito_hierarchy = mito_hierarchy,
  gsea_mito = gsea_mito,
  gsea_mito_fmi = gsea_mito_fmi,
  mito_compare = mito_compare,
  mito_robust = mito_robust,
  pathway_scores = mito_scores,
  LE_grp = LE_grp$MitoCarta,
  LE_grp_fmi = LE_grp_fmi$MitoCarta,
  LE_shared = LE_shared$MitoCarta,
  LE_overlap = LE_overlap$MitoCarta,
  gene_de_grp = gene_de_grp
)
saveRDS(mito_results, file.path(table_dir, "liver_gsea_mito_results.RDS"))