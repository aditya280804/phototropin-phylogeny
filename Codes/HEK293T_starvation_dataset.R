library(tidyverse)
library(GEOquery)

gset <- getGEO("GSE64117", GSEMatrix = TRUE)[[1]]

annot <- fData(gset)[, c("ID", "ORF")]

colnames(annot) <- c("ProbeID", "Gene")

annot$Gene <- trimws(annot$Gene)

annot <- annot[annot$Gene != "" & !is.na(annot$Gene), ]

head(annot)
#-------------------------------------------------------------
# Location of BlueFuse files
#-------------------------------------------------------------

path <- "/home/aditya/Downloads/GSE64117_RAW"

files <- c(
  GSM1564731 = "GSM1564731_hcs15_02.txt",
  GSM1564732 = "GSM1564732_hcs15_03.txt",
  GSM1564733 = "GSM1564733_hcs15_04.txt",
  GSM1564734 = "GSM1564734_hcs15_07.txt"
)

# Dye swaps
# TRUE means multiply LOG2RATIO by -1

flip <- c(
  GSM1564731 = FALSE,
  GSM1564732 = TRUE,
  GSM1564733 = FALSE,
  GSM1564734 = TRUE
)

#-------------------------------------------------------------
# Function to read one BlueFuse file
#-------------------------------------------------------------

read_bluefuse <- function(file, flip_sign = FALSE){
  
  df <- read.delim(
    file,
    skip = grep("^ROW", readLines(file)) - 1,
    check.names = FALSE
  )
  
  # Keep good quality spots only
  df <- df %>%
    filter(
      `MAN EXCL` != "yes",
      `AUTO EXCL` != "yes"
    )
  
  # Keep only experimental probes
  df <- df[grepl("^hcs", df$ID), ]
  
  out <- data.frame(
    ProbeID = df$ID,
    logFC = df$`LOG2RATIO CH1/CH2`
  )
  
  if (flip_sign)
    out$logFC <- -out$logFC
  
  # Map ProbeID -> Gene
  out <- merge(out, annot, by = "ProbeID")
  
  # Collapse probes mapping to the same gene
  out <- out %>%
    group_by(Gene) %>%
    summarise(
      logFC = mean(logFC, na.rm = TRUE),
      .groups = "drop"
    )
}

#-------------------------------------------------------------
# Read all four arrays
#-------------------------------------------------------------

all_arrays <- list()

for(i in names(files)){
  
  message("Reading ", i)
  
  tmp <- read_bluefuse(
    file.path(path, files[i]),
    flip[i]
  )
  
  colnames(tmp)[2] <- i
  
  all_arrays[[i]] <- tmp
}








#-------------------------------------------------------------
# Merge arrays
#-------------------------------------------------------------

merged <- Reduce(function(x,y)
  full_join(x,y,by="Gene"),
  all_arrays)
merged <- as.data.frame(merged)
rownames(merged) <- merged$Gene
merged <- merged[,-1]

#-------------------------------------------------------------
# Mean logFC
#-------------------------------------------------------------

merged$MeanLogFC <- rowMeans(merged, na.rm=TRUE)
merged$SD <- apply(merged,1,sd,na.rm=TRUE)

#-------------------------------------------------------------
# Genes of interest
#-------------------------------------------------------------

genes <- c(
"VHL","HDAC6","HIF1A"
)

plot_df <- merged[rownames(merged) %in% genes,]

plot_df$Gene <- rownames(plot_df)

plot_df <- plot_df %>%
  arrange(MeanLogFC)

#-------------------------------------------------------------
# Plot
#-------------------------------------------------------------

library(ggplot2)

ggplot(plot_df,
       aes(x=MeanLogFC,
           y=reorder(Gene,MeanLogFC))) +
  
  geom_col(fill="#4477AA",
           width=0.75) +
  
  geom_errorbarh(
    aes(
      xmin=MeanLogFC-SD,
      xmax=MeanLogFC+SD
    ),
    height=0.2
  ) +
  
  geom_vline(
    xintercept=0,
    linetype=2
  ) +
  
  theme_classic(base_size=14) +
  
  labs(
    x="Mean log2(Day3 / Day0)",
    y=NULL,
    title="Serum starvation response in HEK293"
  )
