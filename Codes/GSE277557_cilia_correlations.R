###############################################################
## Load libraries
###############################################################

library(GEOquery)
library(GSEABase)
library(GSVA)
library(ggplot2)
library(ggpubr)
library(dplyr)

###############################################################
## Load expression matrix
###############################################################

source("Work/microarrayexpr.R")

expr <- get_expression_matrix_microarray("GSE277557")

###############################################################
## Load gene sets
###############################################################

syscilia_gmt <- getGmt(
  "/home/aditya/Work/Suneel_optogenetics/SCGSv2.gmt"
)

syscilia <- geneIds(syscilia_gmt)
names(syscilia) <- "SysCilia"

gene_sets <- c(
  syscilia,
  hallmark_EMT_genes[c(
    "hallmark_EMT",
    "epithelial",
    "mesenchymal"
  )]
)

###############################################################
## Run ssGSEA
###############################################################

param <- ssgseaParam(
  exprData = as.matrix(expr),
  geneSets = gene_sets
)

ssgsea_scores <- gsva(param)

###############################################################
## Sample metadata
###############################################################

metadata <- data.frame(
  Sample = colnames(ssgsea_scores),
  Group = c(
    "Cordycepin",
    "Cordycepin",
    "Cordycepin",
    "Serum",
    "Serum",
    "Serum",
    "No Serum",
    "No Serum"
  )
)

###############################################################
## Create dataframe
###############################################################

score_df <- data.frame(
  Sample = colnames(ssgsea_scores),
  SysCilia = ssgsea_scores["SysCilia", ],
  Hallmark_EMT = ssgsea_scores["hallmark_EMT", ],
  Epithelial = ssgsea_scores["epithelial", ],
  Mesenchymal = ssgsea_scores["mesenchymal", ]
)

score_df <- left_join(score_df, metadata, by = "Sample")

score_df$Group <- factor(
  score_df$Group,
  levels = c(
    "No Serum",
    "Serum",
    "Cordycepin"
  )
)

###############################################################
## Summary statistics
###############################################################

summary_df <- score_df %>%
  group_by(Group) %>%
  summarise(
    SysCilia_mean = mean(SysCilia),
    SysCilia_sd = sd(SysCilia),
    
    EMT_mean = mean(Hallmark_EMT),
    EMT_sd = sd(Hallmark_EMT),
    
    Epi_mean = mean(Epithelial),
    Epi_sd = sd(Epithelial),
    
    Mes_mean = mean(Mesenchymal),
    Mes_sd = sd(Mesenchymal)
  )

print(summary_df)

###############################################################
## Comparisons
###############################################################

comparisons <- list(
  c("No Serum","Serum"),
  c("No Serum","Cordycepin"),
  c("Serum","Cordycepin")
)

###############################################################
## Plotting function
###############################################################

plot_ssgsea <- function(df, score, title){
  
  ggplot(df,
         aes(
           x = Group,
           y = .data[[score]],
           fill = Group
         )) +
    
    stat_summary(
      fun = mean,
      geom = "bar",
      width = 0.65,
      color = "black"
    ) +
    
    stat_summary(
      fun.data = mean_sdl,
      fun.args = list(mult = 1),
      geom = "errorbar",
      width = 0.2
    ) +
    
    geom_jitter(
      width = 0.08,
      size = 3,
      color = "black"
    ) +
    
    stat_compare_means(
      comparisons = comparisons,
      method = "t.test"
    ) +
    
    theme_classic(base_size = 14) +
    
    labs(
      title = title,
      y = "ssGSEA score",
      x = NULL
    ) +
    
    theme(
      legend.position = "none"
    )
  
}

###############################################################
## Make plots
###############################################################

plot_ssgsea(score_df,
            "SysCilia",
            "SysCilia")

plot_ssgsea(score_df,
            "Hallmark_EMT",
            "Hallmark EMT")

plot_ssgsea(score_df,
            "Epithelial",
            "Epithelial")

plot_ssgsea(score_df,
            "Mesenchymal",
            "Mesenchymal")

###############################################################
## Correlations
###############################################################

cor.test(
  score_df$SysCilia,
  score_df$Hallmark_EMT,
  method = "pearson"
)

cor.test(
  score_df$SysCilia,
  score_df$Epithelial,
  method = "pearson"
)

cor.test(
  score_df$SysCilia,
  score_df$Mesenchymal,
  method = "pearson"
)

###############################################################
## Scatter plots
###############################################################

ggscatter(
  score_df,
  x = "SysCilia",
  y = "Hallmark_EMT",
  color = "Group",
  add = "reg.line",
  conf.int = TRUE,
  cor.coef = TRUE
)

ggscatter(
  score_df,
  x = "SysCilia",
  y = "Epithelial",
  color = "Group",
  add = "reg.line",
  conf.int = TRUE,
  cor.coef = TRUE
)

ggscatter(
  score_df,
  x = "SysCilia",
  y = "Mesenchymal",
  color = "Group",
  add = "reg.line",
  conf.int = TRUE,
  cor.coef = TRUE
)