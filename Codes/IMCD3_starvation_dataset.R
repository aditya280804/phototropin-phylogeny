source("Work/microarrayexpr.R")
data_imcd3 <- get_expression_matrix_microarray("GSE89584")

library(GSVA)
library(GSEABase)

gene_sets <- getGmt("/home/aditya/Work/Suneel_optogenetics/SCGSv2.gmt")
data_imcd3 <- as.matrix(data_imcd3)
param <- ssgseaParam(exprData = data_imcd3, geneSets = gene_sets)

scores <- gsva(param)

library(ggplot2)

# Extract ssGSEA scores
score <- as.numeric(scores[1, ])

plot_df <- data.frame(
  Sample = colnames(scores),
  Score = score,
  Condition = factor(
    c("Control","Starved",
      "Control","Starved",
      "Control","Starved",
      "Control","Starved"),
    levels = c("Control","Starved")
  )
)

# Student's t-test
tt <- t.test(Score ~ Condition,
             data = plot_df,
             var.equal = TRUE)

pval <- signif(tt$p.value, 3)

ggplot(plot_df, aes(Condition, Score, fill = Condition)) +
  stat_summary(fun = mean,
               geom = "bar",
               width = 0.6,
               color = "black") +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               width = 0.2) +
  geom_jitter(width = 0.08,
              size = 3) +
  annotate("text",
           x = 1.5,
           y = max(plot_df$Score)*1.05,
           label = paste0("Student's t-test\np = ", pval),
           size = 5) +
  labs(y = "ssGSEA score") +
  theme_classic(base_size = 14)



# Heatmap -----------------------------------------------------------------

library(pheatmap)

genes <- c(
  "GAPDH","HPRT1","ADCY3","GLI1","IFT88","ARL13B","MYC","CEP290","NPHP1","PLK1","CTNNB1","VHL","PRKACA","ADCY6","ADCY9","BBS4","PTCH1","BBS1","TBP"
)
# Keep only genes present
genes_present <- intersect(genes, rownames(data_imcd3))

heat <- data_imcd3[genes_present, ]

# Reorder columns
sample_order <- c(
  "GSM2384902",
  "GSM2384904",
  "GSM2384906",
  "GSM2384908",
  "GSM2384903",
  "GSM2384905",
  "GSM2384907",
  "GSM2384909"
)

heat <- heat[, sample_order]

# Z-score each gene
heat <- t(scale(t(heat)))

annotation <- data.frame(
  Condition = c(rep("Control",4),
                rep("Starved",4))
)

rownames(annotation) <- sample_order
heat <- na.omit(heat)
lim <- max(abs(heat), na.rm = TRUE)

pheatmap(
  heat,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  breaks = seq(-lim, lim, length.out = 101),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation,
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = NA,
  angle_col = 45,
  main = "Expression of Ciliogenesis-related Genes"
)


# limma table -------------------------------------------------------------

library(limma)

group <- factor(c("Control","Starved","Control","Starved",
                  "Control","Starved","Control","Starved"))

design <- model.matrix(~group)

fit <- lmFit(data_imcd3, design)
fit <- eBayes(fit)

topTable(fit, coef=2)
results <- topTable(fit,
                    coef = 2,
                    number = Inf)

results[rownames(results) %in% genes, ]




# log fc  -----------------------------------------------------------------

library(ggplot2)

plot_df <- results[rownames(results) %in% genes, ]

plot_df$Gene <- rownames(plot_df)

plot_df$Significant <- ifelse(plot_df$adj.P.Val < 0.05,
                              "FDR < 0.05",
                              "NS")

plot_df$Gene <- factor(
  plot_df$Gene,
  levels = plot_df$Gene[order(plot_df$logFC)]
)

ggplot(plot_df,
       aes(x = logFC,
           y = Gene,
           fill = Significant)) +
  
  geom_col(width = 0.75) +
  
  geom_vline(xintercept = 0,
             linetype = 2,
             colour = "black") +
  
  scale_fill_manual(values = c(
    "FDR < 0.05" = "#D55E00",
    "NS" = "grey70"
  )) +
  
  theme_classic(base_size = 14) +
  
  labs(
    x = expression(log[2]*" Fold Change"),
    y = NULL,
    title = "Selected genes for RTPCR in serum starvation"
  )

