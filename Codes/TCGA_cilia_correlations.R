library(readr)
library(dplyr)
library(tidyr)
library(GSVA)
library(GSEABase)
library(ggplot2)

# get ssgsea gene sets ----------------------------------------------------

load_combined_genesets <- function(gmt_files) {
  collections <- lapply(gmt_files, getGmt)
  GeneSetCollection(unlist(lapply(collections, as.list)))
}

gmt_files <- c(
  "/home/aditya/Work/Suneel_optogenetics/SCGSv2.gmt"
)

gene_sets <- load_combined_genesets(gmt_files)

print(gene_sets)

# enter save location -----------------------------------------------------

location <- "~/Work/Suneel_optogenetics/Results/"

# resume analysis ---------------------------------------------------------

cancer_types <- c(
  "BRCA", "ACC", "BLCA", "CESC", "COAD", "DLBC", "ESCA",
  "GBM", "HNSC", "KICH", "KIRC", "KIRP", "LAML", "LGG",
  "LIHC", "LUSC", "MESO", "OV", "PCPG", "PRAD", "READ",
  "SARC", "SKCM", "STAD", "TGCT", "THCA", "THYM", "UCEC",
  "UCS", "UVM", "PAAD", "LUAD", "LUNG"
)

all_scores <- list()

for (cancer_type in cancer_types) {
  
  message("Processing ", cancer_type)
  
  file_path <- paste0(
    "/home/aditya/Work/data/TCGA_datasets/TCGA.",
    cancer_type,
    ".sampleMap_HiSeqV2.gz"
  )
  
  TCGA_data <- read_tsv(file_path)
  
  TCGA_data <- as.data.frame(TCGA_data)
  
  rownames(TCGA_data) <- TCGA_data[, 1]
  TCGA_data <- TCGA_data[, -1]
  
  expr <- as.matrix(TCGA_data)
  mode(expr) <- "numeric"
  
  param <- GSVA::ssgseaParam(expr, gene_sets)
  nesmat <- GSVA::gsva(param)
  
  scores_df <- do.call(
    rbind,
    lapply(
      rownames(nesmat),
      function(gs) {
        
        data.frame(
          GeneSet = gs,
          CancerType = cancer_type,
          Sample = colnames(nesmat),
          Score = as.numeric(nesmat[gs, ])
        )
        
      }
    )
  )
  
  all_scores[[cancer_type]] <- scores_df
}

all_scores_df <- bind_rows(all_scores)

# order cancer types by median SCGSv2 score -------------------------------

all_scores_df$CancerType <- reorder(
  all_scores_df$CancerType,
  all_scores_df$Score,
  FUN = median
)

# plot SCGSv2 -------------------------------------------------------------

for (gs in unique(all_scores_df$GeneSet)) {
  
  p <- all_scores_df %>%
    filter(GeneSet == gs) %>%
    ggplot(
      aes(
        x = reorder(CancerType, Score, median),
        y = Score
      )
    ) +
    geom_violin(
      scale = "width",
      alpha = 0.7,
      color = "black"
    ) +
    stat_summary(
      fun = median,
      geom = "point",
      shape = 23,
      size = 2.5,
      fill = "white"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(
        angle = 90,
        hjust = 1
      )
    ) +
    labs(
      title = paste(gs, "TCGA"),
      x = "Cancer Type",
      y = "ssGSEA Score"
    )
  
  ggsave(
    paste0(
      location,
      gs,
      "_TCGA_ssGSEA_violin.png"
    ),
    p,
    width = 5,
    height = 3
  )
}
