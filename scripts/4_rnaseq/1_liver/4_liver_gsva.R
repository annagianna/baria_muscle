# Liver RNA-seq GSVA - %FFMI loss groups at 1y
# Anna Giannakogeorgou

# Packages
library(tidyverse)
library(DESeq2)
library(GSVA)
library(MetBrewer)
library(ComplexHeatmap)
library(circlize)
library(ggtext)
library(broom)
source("scripts/assets/functions.R")

# Bioconductor packages mask some dplyr verbs
select <- dplyr::select
rename <- dplyr::rename
count <- dplyr::count
filter <- dplyr::filter

# Output directories
plot_dir <- "results/graphs/RNAseq/liver/gsva"
table_dir <- "results/tables/RNAseq/liver/gsva"

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Theme
renoir_15 <- met.brewer("Renoir", n = 15)

group_cols <- c(
  "modest_low" = renoir_15[6],
  "high" = renoir_15[11]
)

database_cols <- c(
  "Hallmark" = renoir_15[2],
  "Reactome" = renoir_15[4],
  "MitoPathways" = renoir_15[7]
)

# Data
gsva_input <- readRDS("results/tables/liver_gsva_input.rds")
dds_grp <- readRDS("data/processed_data/liver_dds_grp.rds")

#### GSEA-derived pathway selection ####
# Exploratory pathway selection based on GSEA in the same cohort
# Complete curated gene sets rather than leading-edge subsets
gsva_gene_sets <- gsva_input$gene_sets
gsva_pathway_metadata <- gsva_input$metadata

# Selected pathways per database and biological process
gsva_pathway_metadata |>
  count(collection, process)

# Curated gene-set sizes
lengths(gsva_gene_sets)

stopifnot(
  identical(names(gsva_gene_sets), gsva_pathway_metadata$pathway_id),
  !anyDuplicated(names(gsva_gene_sets)),
  all(lengths(gsva_gene_sets) > 0)
)

#### Liver RNA-seq expression data ####
# Participant metadata from the DESeq2 main model
coldata_grp <- as.data.frame(colData(dds_grp)) |>
  as_tibble() |>
  mutate(id = as.character(id))

# Variance-stabilizing transformation
# No explicit batch removal; batch included in subsequent regression models
vsd_grp <- varianceStabilizingTransformation(dds_grp, blind = FALSE)
expr_mat <- assay(vsd_grp)

# Remove Ensembl version suffixes
rownames(expr_mat) <- str_remove(rownames(expr_mat), "\\.\\d+$")

# Check dimensions and participant alignment
dim(expr_mat)

stopifnot(
  !anyDuplicated(rownames(expr_mat)),
  !anyDuplicated(colnames(expr_mat)),
  !anyDuplicated(coldata_grp$id),
  identical(colnames(expr_mat), coldata_grp$id),
  all(is.finite(expr_mat))
)

# Participants per FFMI loss group
coldata_grp |>
  count(ffmi_group)

# Export VST expression and metadata for downstream integration
saveRDS(
  expr_mat,
  file.path(table_dir, "liver_vst_expr_mat.rds")
)

saveRDS(
  coldata_grp,
  file.path(table_dir, "liver_coldata_grp.rds")
)

#### Gene-set coverage ####
# Representation of complete curated gene sets in the expression matrix
gsva_coverage <- gsva_pathway_metadata |>
  select(
    pathway_id,
    collection,
    pathway,
    pathway_name,
    process,
    size,
    size_fmi
  ) |>
  mutate(
    n_curated = lengths(gsva_gene_sets[pathway_id]),
    n_represented = map_int(
      gsva_gene_sets[pathway_id],
      ~ length(intersect(.x, rownames(expr_mat)))
    ),
    perc_represented = 100 * n_represented / n_curated,
    same_size_main = n_represented == size,
    same_size_fmi = n_represented == size_fmi,
    eligible_gsva = between(n_represented, 10, 500)
  )

write_csv(
  gsva_coverage,
  file.path(table_dir, "liver_gsva_gene_set_coverage.csv")
)

# Coverage per pathway
gsva_coverage |>
  select(
    collection,
    pathway_name,
    n_curated,
    n_represented,
    perc_represented
  ) |>
  print(n = Inf, width = Inf)

# Compare gene-set representation with GSEA
gsva_coverage |>
  select(
    collection,
    pathway_name,
    n_represented,
    size,
    size_fmi,
    same_size_main,
    same_size_fmi,
    eligible_gsva
  ) |>
  print(n = Inf, width = Inf)

stopifnot(all(gsva_coverage$eligible_gsva))

#### GSVA ####
# Full filtered transcriptome as expression background
# Gaussian kernel for continuous VST expression
# Identical gene-set size thresholds as GSEA
gsva_param <- gsvaParam(
  exprData = expr_mat,
  geneSets = gsva_gene_sets,
  kcdf = "Gaussian",
  minSize = 10,
  maxSize = 500,
  tau = 1,
  maxDiff = TRUE,
  absRanking = FALSE
)

gsva_scores <- gsva(
  gsva_param,
  verbose = TRUE,
  BPPARAM = BiocParallel::SerialParam()
)

# Pathways in rows, participants in columns
dim(gsva_scores)

# Check resulting pathway scores
stopifnot(
  all(is.finite(gsva_scores)),
  identical(colnames(gsva_scores), coldata_grp$id),
  setequal(rownames(gsva_scores), names(gsva_gene_sets))
)

# Export GSVA score matrix
saveRDS(
  gsva_scores,
  file.path(table_dir, "liver_gsva_scores.rds")
)

#### GSVA scores - wide format ####
# Participants in rows, pathways in columns
# Input for downstream multi-omics integration
gsva_scores_wide <- gsva_scores |>
  t() |>
  as.data.frame() |>
  rownames_to_column("id") |>
  as_tibble()

write_csv(
  gsva_scores_wide,
  file.path(table_dir, "liver_gsva_scores_wide.csv")
)

#### GSVA scores - long format ####
# One row per participant per pathway
# Input for plotting and regression analyses
gsva_scores_long <- gsva_scores_wide |>
  pivot_longer(
    cols = -id,
    names_to = "pathway_id",
    values_to = "gsva_score"
  ) |>
  left_join(
    gsva_pathway_metadata |>
      select(
        pathway_id,
        collection,
        pathway,
        pathway_name,
        process
      ),
    by = "pathway_id"
  ) |>
  left_join(
    coldata_grp,
    by = "id"
  )

# Display name for MitoCarta pathway collection
gsva_scores_long <- gsva_scores_long |>
  mutate(
    collection_label = recode(
      collection,
      "MitoCarta" = "MitoPathways"
    ),
    collection_label = factor(
      collection_label,
      levels = c("Hallmark", "Reactome", "MitoPathways")
    ),
    ffmi_group = factor(
      ffmi_group,
      levels = c("modest_low", "high")
    )
  )

write_csv(
  gsva_scores_long,
  file.path(table_dir, "liver_gsva_scores_long.csv")
)

#### Checks ####
# Package version
packageVersion("GSVA")

# Dimensions
dim(expr_mat)
dim(gsva_scores)
dim(gsva_scores_wide)
dim(gsva_scores_long)

# Range and distribution of GSVA scores
range(gsva_scores)
summary(as.vector(gsva_scores))

# Gene-set coverage compared with GSEA
gsva_coverage |>
  count(same_size_main, same_size_fmi, eligible_gsva)

# Participants per group
gsva_scores_long |>
  distinct(id, ffmi_group) |>
  count(ffmi_group)

# Pathways per database and biological process
gsva_scores_long |>
  distinct(pathway_id, collection_label, process) |>
  count(collection_label, process)

# Descriptive statistics per pathway and group
gsva_summary <- gsva_scores_long |>
  group_by(
    collection_label,
    pathway_id,
    pathway_name,
    process,
    ffmi_group
  ) |>
  summarise(
    n = n(),
    mean = mean(gsva_score),
    sd = sd(gsva_score),
    median = median(gsva_score),
    IQR = IQR(gsva_score),
    min = min(gsva_score),
    max = max(gsva_score),
    .groups = "drop"
  )

write_csv(
  gsva_summary,
  file.path(table_dir, "liver_gsva_descriptive_statistics.csv")
)

gsva_summary |>
  print(n = Inf)

# Final consistency checks
stopifnot(
  nrow(gsva_scores) == length(gsva_gene_sets),
  ncol(gsva_scores) == nrow(coldata_grp),
  nrow(gsva_scores_wide) == nrow(coldata_grp),
  nrow(gsva_scores_long) == nrow(gsva_scores) * ncol(gsva_scores),
  !anyDuplicated(gsva_scores_long[c("id", "pathway_id")]),
  !anyNA(gsva_scores_long$ffmi_group),
  !anyNA(gsva_scores_long$collection_label),
  !anyNA(gsva_scores_long$pathway_name),
  !anyNA(gsva_scores_long$process),
  all(is.finite(gsva_scores_long$gsva_score))
)

warnings()


dim(expr_mat)
dim(gsva_scores)
range(gsva_scores)

gsva_coverage |>
  count(same_size_main, same_size_fmi, eligible_gsva)

gsva_scores_long |>
  distinct(id, ffmi_group) |>
  count(ffmi_group)

gsva_scores_long |>
  distinct(pathway_id, collection_label, process) |>
  count(collection_label, process)

warnings()
