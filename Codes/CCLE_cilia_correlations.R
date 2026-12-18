library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(GSVA)
library(GSEABase)
library(ggplot2)

## ====================== CONFIG ======================

gmt_file <- "/home/aditya/Work/Suneel_optogenetics/SCGSv2.gmt"

output_dir <- "/home/aditya/Work/Suneel_optogenetics/Results/CCLE"

ccle_file <- "/home/aditya/Work/data/epimesscores,tissue/merged_data.csv"

wide_matrix_rds <- "/home/aditya/Work/data/ccle_wide_matrix.rds"

## ====================================================

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## Load gene set
gene_sets <- getGmt(gmt_file)
gene_sets <- GeneSetCollection(gene_sets)

## Build/load expression matrix
if (file.exists(wide_matrix_rds)) {
  
  wide_data <- readRDS(wide_matrix_rds)
  
} else {
  
  ccle_long <- read_csv(
    ccle_file,
    col_select = c(gene_name, lineage, cell_line, rna_expression),
    show_col_types = FALSE
  )
  
  ccle_wide <- ccle_long %>%
    distinct(gene_name, cell_line, .keep_all = TRUE) %>%
    pivot_wider(
      id_cols = gene_name,
      names_from = cell_line,
      values_from = rna_expression
    )
  
  wide_data <- list(
    expr = ccle_wide,
    lineage_map = ccle_long %>% distinct(cell_line, lineage)
  )
  
  saveRDS(wide_data, wide_matrix_rds)
}

expr_mat <- as.matrix(wide_data$expr[, -1])
rownames(expr_mat) <- wide_data$expr$gene_name

## Run ssGSEA per lineage
scores <- lapply(unique(wide_data$lineage_map$lineage), function(lin) {
  
  
  cells <- intersect(
    wide_data$lineage_map$cell_line[
      wide_data$lineage_map$lineage == lin
    ],
    colnames(expr_mat)
  )
  
  if (!length(cells)) return(NULL)
  
  mat <- expr_mat[, cells, drop = FALSE]
  mat <- mat[rowSums(is.na(mat)) == 0, , drop = FALSE]
  
  res <- gsva(
    ssgseaParam(mat, gene_sets)
  )
  
  data.frame(
    lineage = lin,
    cell_line = colnames(res),
    score = as.numeric(res[1, ])
  )
}) %>%
  bind_rows()

## Rename lineages
scores <- scores %>% filter(lineage != "epidermoid_carcinoma") %>% mutate( lineage = recode( lineage, central_nervous_system = "CNS", peripheral_nervous_system = "PNS", upper_aerodigestive = "UAD" ) )

## Plot, ordered by median score
scores$lineage <- reorder(
  scores$lineage,
  scores$score,
  FUN = median
)
p <- ggplot(
  scores,
  aes(x = lineage, y = score)
) +
  geom_boxplot(outlier.size = 0.5) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 6
    )
  ) +
  labs(
    title = "SCGSv2 ssGSEA across CCLE lineages",
    x = NULL,
    y = "ssGSEA score"
  )

ggsave(
  file.path(output_dir, "SCGSv2_ssgsea_CCLE_lineages.png"),
  p,
  width = 5,
  height = 3
)
