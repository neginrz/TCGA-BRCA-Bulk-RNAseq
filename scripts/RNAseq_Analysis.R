# Exploratory Bulk RNA-seq Analysis of Breast Cancer (TCGA-GDC)
# Author: Negin Rezaee
#
# IMPORTANT STATISTICAL NOTE:
# This workflow compares one normal sample with one tumor sample.
# It performs descriptive normalized-count comparisons only.
# With one sample per condition, biological dispersion cannot be estimated
# reliably and inferential differential-expression testing is not performed.
# Treat fold changes and enrichment results as exploratory, not cohort-level evidence.

# ----------------------------- 1. Setup ---------------------------------------

required_cran <- c("ggplot2", "dplyr", "readr")
required_bioc <- c("DESeq2", "clusterProfiler", "org.Hs.eg.db", "enrichplot")

for (pkg in required_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in required_bioc) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
})

# Run this script from the repository root.
# Expected files: data/normal.tsv and data/tumor.tsv
normal_file <- file.path("data", "normal.tsv")
tumor_file  <- file.path("data", "tumor.tsv")

fig_dir <- file.path("results", "figures")
tab_dir <- file.path("results", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(normal_file) || !file.exists(tumor_file)) {
  stop(
    "Input files not found. Place the GDC STAR count files at ",
    "'data/normal.tsv' and 'data/tumor.tsv'. See data/README.md."
  )
}

# ------------------------ 2. Read GDC count files -----------------------------

read_gdc_counts <- function(path) {
  x <- read.delim(
    path,
    skip = 1,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required_cols <- c("gene_id", "gene_name", "gene_type", "unstranded")
  missing_cols <- setdiff(required_cols, colnames(x))

  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in ", path, ": ",
      paste(missing_cols, collapse = ", ")
    )
  }

  x
}

normal <- read_gdc_counts(normal_file)
tumor  <- read_gdc_counts(tumor_file)

message("Normal dimensions: ", paste(dim(normal), collapse = " x "))
message("Tumor dimensions: ", paste(dim(tumor), collapse = " x "))

# ---------------------- 3. Match and filter genes -----------------------------

normal_pc <- normal %>% filter(gene_type == "protein_coding")
tumor_pc  <- tumor  %>% filter(gene_type == "protein_coding")

if (anyDuplicated(normal_pc$gene_id) || anyDuplicated(tumor_pc$gene_id)) {
  stop("Duplicate gene_id values detected in one or both input files.")
}

count_data <- inner_join(
  normal_pc %>% select(gene_id, gene_name, Normal = unstranded),
  tumor_pc  %>% select(gene_id, gene_name, Tumor = unstranded),
  by = "gene_id",
  suffix = c("_normal", "_tumor")
)

if ("gene_name_normal" %in% names(count_data)) {
  count_data <- count_data %>%
    mutate(
      Gene_Symbol = ifelse(
        is.na(gene_name_normal) | gene_name_normal == "",
        gene_name_tumor,
        gene_name_normal
      )
    ) %>%
    select(gene_id, Gene_Symbol, Normal, Tumor)
} else {
  count_data <- count_data %>% rename(Gene_Symbol = gene_name)
}

if (nrow(count_data) == 0) {
  stop("No matching protein-coding genes were found.")
}
if (anyNA(count_data$Normal) || anyNA(count_data$Tumor)) {
  stop("Missing count values detected.")
}
if (any(count_data$Normal < 0) || any(count_data$Tumor < 0)) {
  stop("Negative raw counts detected.")
}
if (any(count_data$Normal != floor(count_data$Normal)) ||
    any(count_data$Tumor != floor(count_data$Tumor))) {
  stop("The unstranded column must contain integer raw counts.")
}

# ----------------------- 4. Count matrix and QC -------------------------------

count_matrix <- as.matrix(count_data[, c("Normal", "Tumor")])
storage.mode(count_matrix) <- "integer"
rownames(count_matrix) <- count_data$gene_id

keep <- rowSums(count_matrix) > 0
count_matrix <- count_matrix[keep, , drop = FALSE]
count_data <- count_data[keep, , drop = FALSE]

if (nrow(count_matrix) == 0) {
  stop("No genes with non-zero counts remain after filtering.")
}

# ------------------- 5. Size-factor normalization -----------------------------

col_data <- data.frame(
  condition = factor(c("Normal", "Tumor"), levels = c("Normal", "Tumor")),
  row.names = c("Normal", "Tumor")
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = col_data,
  design = ~ condition
)

# Only size-factor normalization is used; DESeq() and inferential testing
# are intentionally not run because there are no biological replicates.
dds <- estimateSizeFactors(dds)
size_factors <- sizeFactors(dds)
normalized_counts <- counts(dds, normalized = TRUE)

write.csv(
  data.frame(Sample = names(size_factors), SizeFactor = unname(size_factors)),
  file.path(tab_dir, "Size_Factors.csv"),
  row.names = FALSE
)

# ------------------- 6. Descriptive log2 fold change --------------------------

log2fc <- log2(
  (normalized_counts[, "Tumor"] + 1) /
    (normalized_counts[, "Normal"] + 1)
)

results_table <- data.frame(
  Gene_ID = rownames(normalized_counts),
  Gene_Symbol = count_data$Gene_Symbol[
    match(rownames(normalized_counts), count_data$gene_id)
  ],
  Normal = as.numeric(normalized_counts[, "Normal"]),
  Tumor = as.numeric(normalized_counts[, "Tumor"]),
  Log2FC = as.numeric(log2fc),
  stringsAsFactors = FALSE
)

results_sorted <- results_table %>% arrange(desc(Log2FC))

write.csv(
  results_sorted,
  file.path(tab_dir, "Exploratory_Gene_Expression_Comparison.csv"),
  row.names = FALSE
)

# ------------------------- 7. Top 100 bar plot -------------------------------

top50_up <- results_sorted %>%
  filter(!is.na(Gene_Symbol), Gene_Symbol != "", Log2FC > 0) %>%
  arrange(desc(Log2FC)) %>%
  slice_head(n = 50)

top50_down <- results_sorted %>%
  filter(!is.na(Gene_Symbol), Gene_Symbol != "", Log2FC < 0) %>%
  arrange(Log2FC) %>%
  slice_head(n = 50)

top100_genes <- bind_rows(top50_down, top50_up) %>%
  mutate(
    Regulation = ifelse(Log2FC > 0, "Upregulated", "Downregulated"),
    Regulation = factor(Regulation, levels = c("Downregulated", "Upregulated"))
  )

write.csv(
  top100_genes,
  file.path(tab_dir, "Top100_Expression_Changes.csv"),
  row.names = FALSE
)

if (nrow(top100_genes) > 0) {
  p_bar <- ggplot(
    top100_genes,
    aes(x = reorder(Gene_Symbol, Log2FC), y = Log2FC, fill = Regulation)
  ) +
    geom_col(width = 0.7) +
    coord_flip() +
    facet_grid(Regulation ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(
      "Upregulated" = "#D73027",
      "Downregulated" = "#4575B4"
    )) +
    labs(
      title = "Top 100 Genes with the Largest Expression Changes",
      x = "Gene Symbol",
      y = expression(Log[2] ~ "fold change")
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5))

  ggsave(
    file.path(fig_dir, "Barplot100downup.jpeg"),
    p_bar, width = 12, height = 8, dpi = 300
  )
} else {
  warning("No positive or negative genes were available for the Top 100 plot.")
}

# --------------------------- 8. Gene lists ------------------------------------

up_genes <- results_sorted %>%
  filter(!is.na(Gene_Symbol), Gene_Symbol != "", Log2FC > 1) %>%
  pull(Gene_Symbol) %>% unique()

down_genes <- results_sorted %>%
  filter(!is.na(Gene_Symbol), Gene_Symbol != "", Log2FC < -1) %>%
  pull(Gene_Symbol) %>% unique()

all_symbols <- unique(na.omit(results_sorted$Gene_Symbol))
all_symbols <- all_symbols[all_symbols != ""]

# Safe SYMBOL-to-ENTREZ mapping: avoid calling bitr() with empty vectors.
map_symbols <- function(symbols) {
  symbols <- unique(symbols[!is.na(symbols) & symbols != ""])
  if (length(symbols) == 0) {
    return(data.frame(SYMBOL = character(), ENTREZID = character()))
  }

  mapped <- tryCatch(
    suppressMessages(
      bitr(
        symbols,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db
      )
    ),
    error = function(e) {
      warning("Gene ID mapping failed: ", conditionMessage(e))
      data.frame(SYMBOL = character(), ENTREZID = character())
    }
  )

  if (is.null(mapped) || nrow(mapped) == 0) {
    return(data.frame(SYMBOL = character(), ENTREZID = character()))
  }

  mapped
}

all_id  <- map_symbols(all_symbols)
up_id   <- map_symbols(up_genes)
down_id <- map_symbols(down_genes)

universe_entrez <- unique(all_id$ENTREZID)
up_entrez <- unique(up_id$ENTREZID)
down_entrez <- unique(down_id$ENTREZID)

write.csv(
  up_id,
  file.path(tab_dir, "Upregulated_Gene_ID_Mapping.csv"),
  row.names = FALSE
)
write.csv(
  down_id,
  file.path(tab_dir, "Downregulated_Gene_ID_Mapping.csv"),
  row.names = FALSE
)

# ----------------------------- 9. GO enrichment -------------------------------

run_go <- function(gene_ids, universe_ids, label) {
  if (length(gene_ids) == 0 || length(universe_ids) == 0) {
    warning("GO enrichment skipped for ", label, ": no mapped genes.")
    return(NULL)
  }

  tryCatch(
    enrichGO(
      gene = gene_ids,
      universe = universe_ids,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "ALL",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      readable = TRUE
    ),
    error = function(e) {
      warning("GO enrichment failed for ", label, ": ", conditionMessage(e))
      NULL
    }
  )
}

ego_up <- run_go(up_entrez, universe_entrez, "upregulated genes")
ego_down <- run_go(down_entrez, universe_entrez, "downregulated genes")

save_enrichment <- function(enrichment_result, filename) {
  output <- if (is.null(enrichment_result)) {
    data.frame()
  } else {
    as.data.frame(enrichment_result)
  }
  write.csv(output, file.path(tab_dir, filename), row.names = FALSE)
}

save_enrichment(ego_up, "GO_Upregulated.csv")
save_enrichment(ego_down, "GO_Downregulated.csv")

make_enrichment_plots <- function(enrichment_result, label, bar_filename, dot_filename) {
  if (is.null(enrichment_result)) return(invisible(NULL))

  enrichment_df <- as.data.frame(enrichment_result)
  if (nrow(enrichment_df) == 0) {
    message("No significant GO terms for ", label, "; plots were not created.")
    return(invisible(NULL))
  }

  p_dot <- dotplot(enrichment_result, showCategory = 15) +
    ggtitle(paste("GO Enrichment -", label))

  p_bar <- barplot(enrichment_result, showCategory = 15) +
    ggtitle(paste("GO Enrichment -", label))

  ggsave(file.path(fig_dir, dot_filename), p_dot,
         width = 10, height = 8, dpi = 300)
  ggsave(file.path(fig_dir, bar_filename), p_bar,
         width = 10, height = 8, dpi = 300)

  invisible(NULL)
}

make_enrichment_plots(
  ego_down, "Downregulated Genes",
  "barplotGOdown.jpeg", "dotplotGOdown.jpeg"
)
make_enrichment_plots(
  ego_up, "Upregulated Genes",
  "BarplotGOUP.jpeg", "dotplotGOup.jpeg"
)

# ---------------------------- 10. KEGG enrichment ------------------------------

run_kegg <- function(gene_ids, universe_ids, label) {
  if (length(gene_ids) == 0 || length(universe_ids) == 0) {
    warning("KEGG enrichment skipped for ", label, ": no mapped genes.")
    return(NULL)
  }

  tryCatch(
    enrichKEGG(
      gene = as.character(gene_ids),
      universe = as.character(universe_ids),
      organism = "hsa",
      keyType = "ncbi-geneid",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      qvalueCutoff = 0.2
    ),
    error = function(e) {
      warning("KEGG enrichment failed for ", label, ": ", conditionMessage(e))
      NULL
    }
  )
}

kegg_up <- run_kegg(up_entrez, universe_entrez, "upregulated genes")
kegg_down <- run_kegg(down_entrez, universe_entrez, "downregulated genes")

save_enrichment(kegg_up, "KEGG_Upregulated.csv")
save_enrichment(kegg_down, "KEGG_Downregulated.csv")

make_kegg_dotplot <- function(enrichment_result, label, filename) {
  if (is.null(enrichment_result)) return(invisible(NULL))

  enrichment_df <- as.data.frame(enrichment_result)
  if (nrow(enrichment_df) == 0) {
    message("No significant KEGG pathways for ", label, "; plot was not created.")
    return(invisible(NULL))
  }

  p <- dotplot(enrichment_result, showCategory = 15) +
    ggtitle(paste("KEGG Enrichment -", label))

  ggsave(file.path(fig_dir, filename), p,
         width = 10, height = 8, dpi = 300)

  invisible(NULL)
}

make_kegg_dotplot(
  kegg_down, "Downregulated Genes", "dotplotKEGGdown.jpeg"
)
make_kegg_dotplot(
  kegg_up, "Upregulated Genes", "dotplotKEGGup.jpeg"
)

# -------------------------- 11. Cell-cycle plot -------------------------------

key_genes <- c(
  "CCNA2", "BUB1", "CCNE1", "CCNB2", "TTK", "AURKB", "PLK1", "SGO1",
  "NDC80", "ESPL1", "CDKN2A", "CDC20", "E2F2", "ORC1", "CDC7", "SMC1B",
  "MAD2L1", "CDK1", "TRIP13", "PKMYT1", "CCNB1", "CDC6", "CDCA5",
  "CDC25A", "CCNE2", "TICRR", "ESCO2", "CDC45", "MCM4", "CDC25C",
  "KNL1", "BUB1B", "MCM2", "CHEK1", "CDT1", "ORC6", "SKP2", "PTTG1",
  "DDX11", "TFDP1", "DBF4", "E2F3", "MTBP", "MCM3", "E2F1", "PRKDC",
  "HDAC2", "MCM7", "STAG1", "CDK2", "MCM6", "FBXO5", "YWHAG", "PCNA",
  "RBL1", "CCNA1", "CDKN2D", "RAD21", "CDK4", "YWHAZ", "SMC1A", "YWHAE",
  "DBF4B", "SMC3", "TP53", "CHEK2"
)

cell_cycle_all <- results_sorted %>%
  filter(Gene_Symbol %in% key_genes, !is.na(Log2FC)) %>%
  arrange(Log2FC) %>%
  mutate(Gene_Symbol = factor(Gene_Symbol, levels = unique(Gene_Symbol)))

write.csv(
  cell_cycle_all,
  file.path(tab_dir, "Cell_Cycle_Gene_Expression.csv"),
  row.names = FALSE
)

if (nrow(cell_cycle_all) > 0) {
  p_cell <- ggplot(cell_cycle_all, aes(x = Log2FC, y = Gene_Symbol)) +
    geom_segment(
      aes(x = 0, xend = Log2FC, yend = Gene_Symbol),
      color = "grey65", linewidth = 0.7
    ) +
    geom_point(aes(color = Log2FC), size = 3.5) +
    scale_color_gradient(low = "skyblue", high = "darkred") +
    labs(
      title = "Exploratory Expression Changes in Cell-Cycle Genes",
      subtitle = "KEGG pathway: hsa04110",
      x = "Log2 fold change (Tumor vs Normal)",
      y = "Gene symbol",
      color = "Log2FC"
    ) +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  ggsave(
    file.path(fig_dir, "lollipopplotcellcyclefromKEGG.jpeg"),
    p_cell, width = 10, height = 14, dpi = 300
  )
} else {
  warning("No selected cell-cycle genes were found in the expression table.")
}

message(
  "Analysis finished. Check results/figures and results/tables. ",
  "Some enrichment figures may be absent if no significant terms were detected."
)
