library(ggplot2)

f <- file.choose()
x <- readLines(f)
x <- x[grepl("^\\s*\\d+:",x)]
x <- sub("^\\s*\\d+:\\s*","",x)
n <- sub("\\s+.*$","",x)

m <- do.call(rbind,lapply(x,function(z) as.numeric(strsplit(trimws(sub("^[^ ]+\\s+","",z)),"\\s+")[[1]])))

short <- sub(".*\\|","",n)
short[!grepl("\\|",n)] <- n[!grepl("\\|",n)]
rownames(m) <- colnames(m) <- short
d <- as.data.frame(as.table(m))
d <- d[as.numeric(d$Var1) >= as.numeric(d$Var2), ]
d <- droplevels(d)
ggplot(d, aes(Var2, Var1, fill=Freq)) +
  geom_tile(color="white") +
  geom_text(aes(label=sprintf("%.2f",Freq)), size=4) +
  scale_fill_viridis_c(limits=c(0,100), name="Identity (%)") +
  scale_y_discrete(limits=rev(levels(d$Var1))) +
  coord_fixed() +
  labs(x=NULL,y=NULL) +
  theme_minimal(base_size=14) +
  theme(
    panel.grid=element_blank(),
    axis.text.x=element_text(
      angle=45,
      hjust=1,
      vjust=1
    ),
    axis.text.y=element_text(),
    legend.position="none"
  )
