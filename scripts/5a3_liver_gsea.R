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

# Avoid masking dplyr verbs
select <- dplyr::select
rename <- dplyr::rename
count <- dplyr::count
filter <- dplyr::filter

# Output directories
plot_dir <- "results/graphs/RNAseq/liver/gsea"
table_dir <- "results/tables/RNAseq/liver/gsea"

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Theme / colours
renoir_15 <- met.brewer("Renoir", n = 15)
gsea_cols <- c("Higher in high loss" = renoir_15[11], "Higher in modest/low loss" = renoir_15[6])
group_cols <- c("modest_low" = renoir_15[6], "high" = renoir_15[11])
database_cols <- c("Hallmark" = renoir_15[2], "Reactome" = renoir_15[4], "MitoPathways" = renoir_15[7])

# Data
de_grp <- read_csv("results/tables/liver_de_grp_all_genes.csv")
de_grp_fmi <- read_csv("results/tables/liver_de_grp_fmi_all_genes.csv")
wald_grp <- read_csv("results/tables/liver_de_grp_wald_stats.csv")
wald_grp_fmi <- read_csv("results/tables/liver_de_grp_fmi_wald_stats.csv")
mito_file <- "data/raw_data/MitoCarta/Human.MitoPathways3.0.gmx" # pathways
mitocarta_file <- "data/raw_data/MitoCarta/Human.MitoCarta3.0.xls" # MitoCarta genes

#### Ranked gene statistics ####
make_ranks <- function(df) {
  df <- df |>
    mutate(ensgene = str_remove(ensembl_gene_id, "\\.\\d+$")) |>
    filter(is.finite(stat)) |>
    arrange(desc(abs(stat))) |>
    distinct(ensgene, .keep_all = TRUE)

  ranks <- df$stat
  names(ranks) <- df$ensgene
  sort(ranks, decreasing = TRUE)
}

ranks_grp <- make_ranks(wald_grp)
ranks_grp_fmi <- make_ranks(wald_grp_fmi)

stopifnot(!anyDuplicated(names(ranks_grp)), !anyNA(ranks_grp), !anyDuplicated(names(ranks_grp_fmi)), !anyNA(ranks_grp_fmi))

#### Hallmark and Reactome gene sets ####
hallmark <- msigdbr(db_species = "HS", species = "Homo sapiens", collection = "H")
reactome <- msigdbr(db_species = "HS", species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")

make_gene_sets <- function(df) {
  df <- df |>
    filter(!is.na(ensembl_gene), ensembl_gene != "") |>
    distinct(gs_name, ensembl_gene)

  split(df$ensembl_gene, df$gs_name)
}

hallmark_sets <- make_gene_sets(hallmark)
reactome_sets <- make_gene_sets(reactome)

#### MitoPathways3.0 gene sets ####
mito_gmx <- read.delim(mito_file, header = FALSE, fill = TRUE, check.names = FALSE, quote = "")

mito_symbols <- setNames(
  lapply(seq_len(ncol(mito_gmx)), function(i) {
    genes <- as.character(mito_gmx[-c(1, 2), i])
    unique(genes[!is.na(genes) & genes != ""])
  }), as.character(mito_gmx[1, ])
)

# Map gene symbols to Ensembl IDs
symbol_map <- get_gene_annotations() |>
  select(symbol, ensgene) |>
  filter(!is.na(symbol), symbol != "", !is.na(ensgene), ensgene != "") |>
  distinct() |>
  group_by(symbol) |>
  filter(n() == 1) |>
  ungroup()

mito_sets <- lapply(mito_symbols, function(genes) {
  ids <- symbol_map$ensgene[match(genes, symbol_map$symbol)]
  unique(ids[!is.na(ids)])
})

# Combine pathway databases (i. Hallmark, ii. Reactome, iii. MitoCarta 3.o)
gene_sets <- list(Hallmark = hallmark_sets, Reactome = reactome_sets, MitoCarta = mito_sets)
all_pathways <- imap_dfr(gene_sets, ~ tibble(collection = .y, pathway = names(.x))) |>
  arrange(collection, pathway)

#### MitoCarta3.0 functional annotations ####
mitocarta <- read_excel(mitocarta_file, sheet = "A Human MitoCarta3.0", col_types = "text", na = c("", "NA"))

# MitoCarta genes
mito_genes <- mitocarta |>
  pull(Symbol) |>
  na.omit() |>
  unique()
stopifnot(length(mito_genes) == 1136)

# Gene-level functional annotations
mito_annotations <- mitocarta |>
  rename(
    symbol = Symbol, 
    mito_localization = MitoCarta3.0_SubMitoLocalization,
    mito_function = MitoCarta3.0_MitoPathways
  ) |>
  select(symbol, mito_localization, mito_function) |>
  filter(!is.na(symbol), symbol != "") |>
  distinct()
stopifnot(!anyDuplicated(mito_annotations$symbol))

#### MitoPathways3.0 hierarchy ####
mito_hierarchy <- read_excel(mitocarta_file, sheet = "C MitoPathways", col_types = "text", na = c("", "NA")) |>
  select(pathway = MitoPathway, hierarchy = `MitoPathways Hierarchy`, genes = Genes) |>
  filter(!is.na(pathway), !is.na(hierarchy)) |>
  separate_wider_delim( # split by delimiter
    hierarchy, 
    delim = " > ", 
    names = c("level1", "level2", "level3"),
    too_few = "align_start", 
    cols_remove = FALSE
  ) |>
  mutate(
    pathway_gmx = pathway |>
      str_remove_all(",") |>
      str_squish() |>
      str_replace_all(" ", "_")
  )

all_mito_pathways <- all_pathways |>
  filter(collection == "MitoCarta")

stopifnot(all(all_mito_pathways$pathway %in% mito_hierarchy$pathway_gmx), !anyDuplicated(mito_hierarchy$pathway_gmx))

mito_hierarchy_annot <- mito_hierarchy |>
  transmute(pathway = pathway_gmx, level1, level2, level3)

# MitoPathways hierarchy colours
mito_categories <- mito_hierarchy_annot |>
  filter(!is.na(level1)) |>
  distinct(level1) |>
  arrange(level1) |>
  pull(level1)

set.seed(13) # for reproducible color assignment
mito_cols <- setNames(sample(renoir_15, length(mito_categories), replace = FALSE), mito_categories)
stopifnot(!anyNA(mito_cols), !anyDuplicated(unname(mito_cols)))

#### Preranked GSEA ####
# Based on DESEq2's Wald statistic
run_gsea <- function(sets, collection, ranks) {
  set.seed(13)

  fgsea::fgseaMultilevel(
    pathways = sets, stats = ranks, 
    minSize = 10, maxSize = 500,
    eps = 0, BPPARAM = BiocParallel::SerialParam()
  ) |>
    as_tibble() |>
    mutate(
      collection = collection,
      direction = case_when(
        NES > 0 ~ "Higher in high loss",
        NES < 0 ~ "Higher in modest/low loss",
        TRUE ~ NA_character_),
        .before = 1) |>
    arrange(pval)
}

#### Model comparison function ####
compare_gsea <- function(gsea_main, gsea_fmi) {
  gsea_main |>
    select(collection, pathway, size, NES, pval, padj, leadingEdge) |>
    full_join(
      gsea_fmi |>
        select(
          collection, pathway, 
          size_fmi = size, NES_fmi = NES, pval_fmi = pval,
          padj_fmi = padj, leadingEdge_fmi = leadingEdge),
      by = c("collection", "pathway")) |>
    mutate(
      same_direction = sign(NES) == sign(NES_fmi),
      sig_main = padj < 0.05, sig_fmi = padj_fmi < 0.05,
      significance = case_when(
        is.na(sig_main) | is.na(sig_fmi) ~ "Missing test result",
        sig_main & sig_fmi ~ "Both models",
        sig_main ~ "Main model only",
        sig_fmi ~ "FMI-adjusted only",
        TRUE ~ "Neither model")) |>
    arrange(collection, padj)
}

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
      c("\\bComplex i\\b" = "Complex I", "\\bComplex ii\\b" = "Complex II",
      "\\bComplex iii\\b" = "Complex III", "\\bComplex iv\\b" = "Complex IV",
      "\\bComplex v\\b" = "Complex V")
    )
}

# Equal row heights for MitoPathways plots
label_row_height <- function(labels, wrap_width = 50) {
  n_lines <- str_count(str_wrap(labels, width = wrap_width), "\n") + 1
  max(0.32, 0.22 * max(c(1, n_lines)) + 0.12)
}

### I. Horizontal bar plots ###
plot_gsea <- function(df, title, top_n = Inf, highlight_pathways = character()) {

  plot_df <- df |>
    filter(padj < 0.05, is.finite(NES)) |>
    group_by(direction) |>
    arrange(padj, pathway, .by_group = TRUE) |>
    filter(row_number() <= top_n | pathway %in% highlight_pathways) |>
    ungroup() |>
    mutate(pathway = fct_reorder(pathway, NES))

  ggplot(plot_df, aes(NES, pathway, fill = direction)) +
    geom_col(width = 0.6) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
    scale_fill_manual(values = gsea_cols) +
    scale_y_discrete(labels = function(x) {
      
      labels <- pathway_label(x) |>
        str_replace_all(fixed("&"), "&amp;") |>
        str_replace_all(fixed("<"), "&lt;") |>
        str_replace_all(fixed(">"), "&gt;")

      if_else(x %in% highlight_pathways, paste0("<b>", labels, "</b>"), labels)

    }, expand = expansion(add = 0.7)) +
    labs(title = title, x = "Normalized enrichment score (NES)", y = NULL, fill = NULL) +
    theme_minimal_custom() +
    theme(
      axis.text.y.left = ggtext::element_markdown(
        size = 9, face = "plain", hjust = 1, vjust = 0.5, margin = margin(r = 8)),
        legend.position = "bottom", plot.caption = element_text(size = 9),
        plot.margin = margin(12, 12, 12, 12)
      )
}

### II. NES correlation between models ###
get_nes_cor <- function(df) {

  plot_df <- df |>
    filter(is.finite(NES), is.finite(NES_fmi))

  if (nrow(plot_df) < 3 || n_distinct(plot_df$NES) < 2 || n_distinct(plot_df$NES_fmi) < 2) {
    return(tibble(n_pathways = nrow(plot_df), rho = NA_real_, p_nominal = NA_real_))
  }

  cor_res <- cor.test(plot_df$NES, plot_df$NES_fmi, method = "spearman", exact = FALSE)

  tibble(n_pathways = nrow(plot_df), rho = unname(cor_res$estimate), p_nominal = cor_res$p.value)
}

plot_nes_cor <- function(df, title) {
  plot_df <- df |>
    filter(is.finite(NES), is.finite(NES_fmi))

  cor_res <- get_nes_cor(plot_df)

  p_label <- case_when(
    is.na(cor_res$p_nominal) ~ "p = NA",
    cor_res$p_nominal < 0.001 ~ "p < 0.001",
    TRUE ~ paste0("p = ", sprintf("%.3f", cor_res$p_nominal)))

  cor_label <- paste0("\u03C1 = ", sprintf("%.2f", cor_res$rho), "\n", p_label)
  nes_limits <- range(c(plot_df$NES, plot_df$NES_fmi, 0), finite = TRUE)

  ggplot(plot_df, aes(NES, NES_fmi, colour = significance)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(alpha = 0.7, size = 2) +
    annotate(
      "text", 
      x = -Inf, y = Inf, 
      label = cor_label, hjust = -0.15,
      vjust = 1.15, size = 3.1, colour = "black"
    ) +
    scale_colour_manual(
      values = c(
        "Both models" = renoir_15[6],
        "Main model only" = renoir_15[11],
        "FMI-adjusted only" = renoir_15[9],
        "Neither model" = "grey75",
        "Missing test result" = "grey40")
      ) +
    coord_equal(xlim = nes_limits, ylim = nes_limits) +
    labs(title = title, x = "NES", y = "NES (Adj. FMI)", colour = NULL) +
    theme_minimal_custom() +
    theme(legend.position = "bottom")
}

# Prep significant MitoPathways for plotting
prepare_mito_plot <- function(df, hierarchy_annot, category_order) {
  plot_df <- df |>
    filter(padj < 0.05, is.finite(NES)) |>
    left_join(hierarchy_annot, by = "pathway")

  stopifnot(!anyNA(plot_df$level1), all(plot_df$level1 %in% category_order))

  plot_df |>
    mutate(level1 = factor(level1, levels = category_order)) |>
    arrange(level1, NES, pathway) |>
    mutate(pathway = factor(pathway, levels = rev(unique(pathway))))
}

### III. Combined MitoPathways dot plot ###
plot_mito_gsea <- function(plot_df, title, nes_limits = NULL, wrap_width = 40) {
  ggplot(plot_df, aes(NES, pathway, colour = level1)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.5) +
    geom_point(size = 3.2) +
    scale_colour_manual(values = mito_cols, name = NULL, labels = function(x) str_wrap(x, width = 25)) +
    scale_y_discrete(labels = function(x) str_wrap(pathway_label(x), width = wrap_width)) +
    coord_cartesian(xlim = nes_limits) +
    labs(
      title = title, 
      x = "Normalized enrichment score (NES)", y = NULL
    ) +
    theme_minimal_custom() +
    theme(
      axis.text.y = element_text(size = 10, lineheight = 1),
      axis.text.y.left = element_text(size = 10, lineheight = 1),
      legend.position = "right", legend.text = element_text(size = 9, lineheight = 1),
      legend.key.height = grid::unit(0.9, "cm"), plot.margin = margin(10, 15, 10, 10)
    )
}

mito_plot_height <- function(plot_df, wrap_width = 40) {
  labels <- pathway_label(as.character(plot_df$pathway))
  max(4.5, nrow(plot_df) * label_row_height(labels, wrap_width) + 2.5)
}

# Individual MitoPathways functional categories
plot_mito_category <- function(plot_df, category, title_suffix = "", nes_limits = NULL, wrap_width = 40) {
  category_df <- plot_df |>
    filter(as.character(level1) == category) |>
    mutate(pathway = fct_reorder(as.character(pathway), NES, .desc = TRUE))

  ggplot(category_df, aes(NES, pathway)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.5) +
    geom_point(colour = unname(mito_cols[category]), size = 3.2) +
    scale_y_discrete(labels = function(x) str_wrap(pathway_label(x), width = wrap_width)) +
    coord_cartesian(xlim = nes_limits) +
    labs(
      title = str_wrap(paste0(category, title_suffix), width = 45),
      x = "Normalized enrichment score (NES)", y = NULL
    ) +
    theme_minimal_custom() +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.y.left = element_text(size = 10),
      plot.title = element_text(size = 12, face = "bold"), 
      legend.position = "none"
    )
}

save_mito_category_plots <- function(plot_df, model_suffix, title_suffix = "", nes_limits = NULL, wrap_width = 40) {
  categories <- unique(as.character(plot_df$level1))

  set_names(categories) |>
    map(function(category) {
      p <- plot_mito_category(plot_df, category, title_suffix, nes_limits, wrap_width)

      category_filename <- category |>
        str_to_lower() |>
        str_replace_all("[^a-z0-9]+", "_") |>
        str_remove_all("^_|_$")

      category_height <- max(
        3.5, nrow(p$data) * label_row_height(pathway_label(as.character(p$data$pathway)), wrap_width) + 2)

      ggsave(
        file.path(plot_dir, paste0("gsea_mito_", category_filename, "_", model_suffix, ".pdf")),
        p, width = 7.5, height = category_height)

      p

    })
}

#### Run GSEA and plotting functions for each database separately ####
#### Hallmark GSEA ####
# Model 1 (main): sex + age + batch + %TWL + FFMI group
gsea_hallmark <- run_gsea(hallmark_sets, "Hallmark", ranks_grp)

gsea_hallmark |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_hallmark_main.csv"))

# Model 2: Additional adj. baseline FMI
gsea_hallmark_fmi <- run_gsea(hallmark_sets, "Hallmark", ranks_grp_fmi)

gsea_hallmark_fmi |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_hallmark_fmi.csv"))

hallmark_compare <- compare_gsea(gsea_hallmark, gsea_hallmark_fmi)

hallmark_compare |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_hallmark_compare.csv"))

hallmark_robust <- hallmark_compare |>
  filter(sig_main, sig_fmi, same_direction)

hallmark_robust |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_hallmark_robust.csv"))

## Hallmark OXPHOS and FAO highlighting ##
hallmark_oxphos_fao <- hallmark_robust |>
  filter(str_detect(pathway, "OXIDATIVE_PHOSPHORYLATION|FATTY_ACID_METABOLISM")) |>
  mutate(
    process = case_when(
      str_detect(pathway, "OXIDATIVE_PHOSPHORYLATION") ~ "OXPHOS",
      str_detect(pathway, "FATTY_ACID_METABOLISM") ~ "Lipid metabolism")
    )

## Hallmark plots ##
p_hallmark <- plot_gsea(gsea_hallmark, "Hallmark GSEA", highlight_pathways = hallmark_oxphos_fao$pathway)
ggsave(file.path(plot_dir, "gsea_hallmark.pdf"), p_hallmark, width = 9, height = max(5, nrow(p_hallmark$data) * 0.4 + 2))

p_hallmark_fmi <- plot_gsea(gsea_hallmark_fmi, "Hallmark GSEA (Adj. FMI)", highlight_pathways = hallmark_oxphos_fao$pathway)
ggsave(file.path(plot_dir, "gsea_hallmark_fmi.pdf"), p_hallmark_fmi, width = 9, height = max(5, nrow(p_hallmark_fmi$data) * 0.4 + 2))

p_hallmark_cor <- plot_nes_cor(hallmark_compare, "Hallmark: NES concordance")
ggsave(file.path(plot_dir, "gsea_hallmark_nes_cor.pdf"), p_hallmark_cor, width = 7, height = 6)

#### Reactome GSEA ####
gsea_reactome <- run_gsea(reactome_sets, "Reactome", ranks_grp)

gsea_reactome |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_reactome_main.csv"))

gsea_reactome_fmi <- run_gsea(reactome_sets, "Reactome", ranks_grp_fmi)
gsea_reactome_fmi |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_reactome_fmi.csv"))

reactome_compare <- compare_gsea(gsea_reactome, gsea_reactome_fmi)

reactome_compare |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_reactome_compare.csv"))

reactome_robust <- reactome_compare |>
  filter(sig_main, sig_fmi, same_direction)

reactome_robust |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_reactome_robust.csv"))

## Reactome OXPHOS and FAO highlighting ##
reactome_oxphos_fao <- reactome_robust |>
  mutate(process = case_when(
    str_detect(pathway, "OXIDATIVE_PHOSPHORYLATION|RESPIRATORY_ELECTRON_TRANSPORT|ATP_SYNTHESIS|AEROBIC_RESPIRATION") ~ "OXPHOS",
    str_detect(pathway, "FATTY_ACID.*OXIDATION|BETA_OXIDATION") ~ "Lipid metabolism",
    TRUE ~ NA_character_)) |>
  filter(!is.na(process))

## Reactome plots ##
# Top 15 significant pathways per direction + selected metabolic pathways
p_reactome <- plot_gsea(gsea_reactome, "Reactome GSEA", top_n = 15, highlight_pathways = reactome_oxphos_fao$pathway) +
  labs(caption = "Top 15 significant pathways per direction + selected OXPHOS/FAO pathways")
ggsave(file.path(plot_dir, "gsea_reactome.pdf"), p_reactome, width = 16, height = max(14, nrow(p_reactome$data) * 0.4 + 2))

p_reactome_fmi <- plot_gsea(gsea_reactome_fmi, "Reactome GSEA (Adj. FMI)", top_n = 15, highlight_pathways = reactome_oxphos_fao$pathway) +
  labs(caption = "Top 15 significant pathways per direction + selected OXPHOS/FAO pathways")
ggsave(file.path(plot_dir, "gsea_reactome_fmi.pdf"), p_reactome_fmi, width = 16, height = max(14, nrow(p_reactome_fmi$data) * 0.4 + 2))

p_reactome_cor <- plot_nes_cor(reactome_compare, "Reactome: NES concordance")
ggsave(file.path(plot_dir, "gsea_reactome_nes_cor.pdf"), p_reactome_cor, width = 7, height = 6)

#### MitoPathways GSEA ####
gsea_mito <- run_gsea(mito_sets, "MitoCarta", ranks_grp)
gsea_mito |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_mito_main.csv"))

gsea_mito_fmi <- run_gsea(mito_sets, "MitoCarta", ranks_grp_fmi)
gsea_mito_fmi |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_mito_fmi.csv"))

mito_compare <- compare_gsea(gsea_mito, gsea_mito_fmi)
mito_compare |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_mito_compare.csv"))

mito_robust <- mito_compare |>
  filter(sig_main, sig_fmi, same_direction)
mito_robust |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_mito_robust.csv"))

## MitoPathways plot settings ##
mito_plot_scale <- bind_rows(gsea_mito, gsea_mito_fmi) |>
  filter(padj < 0.05, is.finite(NES)) |>
  left_join(mito_hierarchy_annot, by = "pathway")
stopifnot(!anyNA(mito_plot_scale$level1))

mito_nes_limits <- if (nrow(mito_plot_scale) > 0) {
  range(c(mito_plot_scale$NES, 0), finite = TRUE)
} else {NULL}

mito_level1_order <- mito_plot_scale |>
  group_by(level1) |>
  summarise(min_nes = min(NES), .groups = "drop") |>
  arrange(min_nes, level1) |>
  pull(level1)

mito_plot_main <- prepare_mito_plot(gsea_mito, mito_hierarchy_annot, mito_level1_order)
mito_plot_fmi <- prepare_mito_plot(gsea_mito_fmi, mito_hierarchy_annot, mito_level1_order)

## Combined MitoPathways plots ##
p_mito <- plot_mito_gsea(mito_plot_main, "MitoPathways GSEA", mito_nes_limits)
ggsave(file.path(plot_dir, "gsea_mito.pdf"), p_mito, width = 11, height = mito_plot_height(mito_plot_main))

p_mito_fmi <- plot_mito_gsea(mito_plot_fmi, "MitoPathways GSEA (Adj. FMI)", mito_nes_limits)
ggsave(file.path(plot_dir, "gsea_mito_fmi.pdf"), p_mito_fmi, width = 11, height = mito_plot_height(mito_plot_fmi))

## Individual MitoPathways functional categories ##
p_mito_categories <- save_mito_category_plots(mito_plot_main, model_suffix = "main", nes_limits = mito_nes_limits)
p_mito_categories_fmi <- save_mito_category_plots(mito_plot_fmi, model_suffix = "fmi", title_suffix = " (Adj. FMI)", nes_limits = mito_nes_limits)

## MitoPathways NES correlation ##
p_mito_cor <- plot_nes_cor(mito_compare, "MitoPathways: NES concordance")
ggsave(file.path(plot_dir, "gsea_mito_nes_cor.pdf"), p_mito_cor, width = 7, height = 6)

#### Combined GSEA results ####
gsea_grp <- bind_rows(gsea_hallmark, gsea_reactome, gsea_mito)
gsea_grp |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_main.csv"))

gsea_grp_fmi <- bind_rows(gsea_hallmark_fmi, gsea_reactome_fmi, gsea_mito_fmi)
gsea_grp_fmi |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_fmi.csv"))

# Significant pathways per model
# Model 1
gsea_grp_sig <- gsea_grp |>
  filter(padj < 0.05)
gsea_grp_sig |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_main_sig.csv"))

# Model 2
gsea_grp_fmi_sig <- gsea_grp_fmi |>
  filter(padj < 0.05)
gsea_grp_fmi_sig |>
  mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_fmi_sig.csv"))

## Main and FMI-adjusted model comparison ##
gsea_compare <- bind_rows(hallmark_compare, reactome_compare, mito_compare) |>
  arrange(collection, padj)
gsea_compare |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_compare.csv"))

gsea_robust <- gsea_compare |>
  filter(sig_main, sig_fmi, same_direction)
gsea_robust |>
  mutate(across(c(leadingEdge, leadingEdge_fmi), ~ map_chr(.x, ~ paste(.x, collapse = ";")))) |>
  write_csv(file.path(table_dir, "liver_gsea_robust.csv"))

# NES correlation across ALL tested pathways
nes_cor <- gsea_compare |>
  group_by(collection) |>
  group_modify(~ get_nes_cor(.x)) |>
  ungroup()
write_csv(nes_cor, file.path(table_dir, "liver_gsea_nes_cor.csv"))

#### Leading-edge (LE) genes ####
# Original DESeq2 results
gene_de <- de_grp |>
  select(
    ensembl_gene_id, symbol, description, baseMean, 
    log2FC_mle, log2FC_shr,
    pvalue, padj_gene = padj
  ) |>
  left_join(
    de_grp_fmi |>
      select(ensembl_gene_id, log2FC_mle_fmi, pvalue_fmi, padj_gene_fmi = padj_fmi),
    by = "ensembl_gene_id") |>
  mutate(
    ensgene = str_remove(ensembl_gene_id, "\\.\\d+$"),
    perc_diff = (2^log2FC_mle - 1) * 100,
    perc_diff_fmi = (2^log2FC_mle_fmi - 1) * 100,
    mitocarta_gene = case_when(
      is.na(symbol) | symbol == "" ~ NA,
      TRUE ~ symbol %in% mito_genes)) |>
  left_join(mito_annotations, by = "symbol")

# Match gene-level results to ranked statistics
make_LE_annotation <- function(wald) {
  wald |>
    mutate(ensgene = str_remove(ensembl_gene_id, "\\.\\d+$")) |>
    filter(is.finite(stat)) |>
    arrange(desc(abs(stat))) |>
    distinct(ensgene, .keep_all = TRUE) |>
    select(ensembl_gene_id, ensgene, stat) |>
    left_join(gene_de |> select(-ensgene), by = "ensembl_gene_id")
}
gene_de_grp <- make_LE_annotation(wald_grp)
gene_de_fmi <- make_LE_annotation(wald_grp_fmi)

# Extract LE genes from all significant pathways
extract_LE <- function(gsea, annotation) {
  gsea |>
    filter(padj < 0.05) |>
    select(collection, pathway, size, NES, padj_pathway = padj, leadingEdge) |>
    unnest_longer(leadingEdge, values_to = "ensgene") |>
    left_join(annotation, by = "ensgene") |>
    arrange(collection, pathway, desc(abs(stat)))
}
LE_grp <- extract_LE(gsea_grp, gene_de_grp)
write_csv(LE_grp, file.path(table_dir, "liver_gsea_LE_main.csv"))

LE_grp_fmi <- extract_LE(gsea_grp_fmi, gene_de_fmi)
write_csv(LE_grp_fmi, file.path(table_dir, "liver_gsea_LE_fmi.csv"))

#### LE overlap: main vs. FMI-adjusted model ####
jaccard <- function(a, b) {
  if (length(union(a, b)) == 0) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}

LE_overlap <- gsea_robust |>
  mutate(
    n_LE = lengths(leadingEdge),
    n_LE_fmi = lengths(leadingEdge_fmi),
    shared_genes = map2(leadingEdge, leadingEdge_fmi, intersect),
    n_shared = lengths(shared_genes),
    jaccard = map2_dbl(leadingEdge, leadingEdge_fmi, jaccard),
    perc_LE_main_shared = 100 * n_shared / n_LE,
    perc_LE_fmi_shared = 100 * n_shared / n_LE_fmi
  ) |>
  select(
    collection, pathway, NES, NES_fmi, padj, padj_fmi, n_LE, n_LE_fmi,
    n_shared, jaccard, perc_LE_main_shared, perc_LE_fmi_shared, shared_genes
  )

LE_overlap |>
  mutate(shared_genes = map_chr(shared_genes, ~ paste(.x, collapse = ";"))) |>
  write_csv(file.path(table_dir, "liver_gsea_LE_model_overlap.csv"))

LE_shared <- LE_overlap |>
  unnest_longer(shared_genes, values_to = "ensgene") |>
  left_join(gene_de_grp, by = "ensgene") |>
  arrange(collection, pathway, desc(abs(stat)))
write_csv(LE_shared, file.path(table_dir, "liver_gsea_LE_shared.csv"))

#### Export GSEA objects for mito-specific analysis ####
gsea_results <- list(
  ranks_grp = ranks_grp,
  ranks_grp_fmi = ranks_grp_fmi,
  gene_sets = gene_sets,
  hallmark_sets = hallmark_sets,
  mito_hierarchy = mito_hierarchy,
  mito_sets = mito_sets,
  mito_compare = mito_compare,
  mito_robust = mito_robust,
  hallmark_oxphos_fao = hallmark_oxphos_fao,
  reactome_oxphos_fao = reactome_oxphos_fao,
  LE_grp = LE_grp,
  LE_grp_fmi = LE_grp_fmi,
  LE_shared = LE_shared,
  LE_overlap = LE_overlap,
  gene_de_grp = gene_de_grp
)
saveRDS(gsea_results, file.path(table_dir, "liver_gsea_results.RDS"))

#### Final checks ####
unique(hallmark$db_version)
unique(reactome$db_version)

length(ranks_grp)
length(ranks_grp_fmi)
length(intersect(names(ranks_grp), names(ranks_grp_fmi)))

gsea_compare |>
  count(collection, significance) |>
  print(n = Inf)

database_cols
mito_cols

mito_plot_main |> count(level1)
mito_plot_fmi |> count(level1)

stopifnot(all(as.character(mito_plot_main$level1) %in% names(mito_cols)),
          all(as.character(mito_plot_fmi$level1) %in% names(mito_cols)))

stopifnot(inherits(p_hallmark$theme$axis.text.y.left, "element_markdown"),
          inherits(p_hallmark_fmi$theme$axis.text.y.left, "element_markdown"),
          inherits(p_reactome$theme$axis.text.y.left, "element_markdown"),
          inherits(p_reactome_fmi$theme$axis.text.y.left, "element_markdown"))

warnings()