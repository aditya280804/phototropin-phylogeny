# Compare the phototropin gene tree with the NCBI taxonomy of the same species.
# Usage: Rscript Codes/compare_taxonomy.R <treefile> <output directory>
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)

# NCBI taxonomy relationships (lineages checked 2026-12-17).
# Cr, Vc and Ds are unresolved: all three are simply in order Chlamydomonadales.
taxonomy <- read.tree(text = paste0(
  "((Cr,Vc,Ds)Chlorophyta,(Kn,(Mp,(Ac,(Pr,(At,Os)Magnoliopsida)Spermatophyta)",
  "Euphyllophyta)Embryophyta)Streptophyta)Viridiplantae;"))
species <- c(Cr = "Chlamydomonas reinhardtii", Vc = "Volvox carteri",
             Ds = "Dunaliella salina", Kn = "Klebsormidium nitens",
             Mp = "Marchantia polymorpha", Ac = "Adiantum capillus-veneris",
             Pr = "Podocarpus rubens", At = "Arabidopsis thaliana", Os = "Oryza sativa")

gene <- read.tree(args[1])
code <- function(x) sub("_.*", "", x)
stopifnot(setequal(code(gene$tip.label), names(species)))
# Root on the streptophyte side: the algae span the unrooted file's starting node,
# so passing them as the outgroup makes ape root on the Cr+Vc branch instead.
algae <- gene$tip.label[code(gene$tip.label) %in% c("Cr", "Vc", "Ds")]
gene <- root(gene, outgroup = setdiff(gene$tip.label, algae), resolve.root = TRUE)
stopifnot(is.monophyletic(gene, algae))

# A species tree has one tip per species, so test each PHOT copy separately.
single <- gene$tip.label[!grepl("PHOT[12]", gene$tip.label)]
copies <- list(PHOT1 = c("Pr_PHOT1", "At_PHOT1", "Os_PHOT1A"),
               PHOT2 = c("Pr_PHOT2", "At_PHOT2", "Os_PHOT2"))
for (copy in names(copies)) {
  pruned <- keep.tip(gene, c(single, copies[[copy]]))
  pruned$tip.label <- code(pruned$tip.label)
  cat("\n", copy, " tree vs NCBI taxonomy\n", sep = "")
  for (i in seq_len(taxonomy$Nnode)) {
    clade <- extract.clade(taxonomy, Ntip(taxonomy) + i)$tip.label
    cat(sprintf("  %-15s %-9s %s\n", taxonomy$node.label[i],
                if (is.monophyletic(pruned, clade)) "recovered" else "CONFLICT",
                paste(clade, collapse = ",")))
  }
}

# Side-by-side figure: taxonomy (left), gene tree (right), lines join each species to its genes.
draw <- function() {
  layout(matrix(1:3, 1), widths = c(4, 1.6, 4))
  tax <- taxonomy
  tax$tip.label <- unname(species[tax$tip.label])
  par(mar = c(1, 1, 3, 0))
  plot(tax, type = "cladogram", use.edge.length = FALSE, font = 3, cex = 1.1,
       align.tip.label = TRUE, y.lim = c(0.5, 9.5), yaxs = "i", main = "NCBI taxonomy")
  left <- get("last_plot.phylo", envir = .PlotPhyloEnv)$yy[1:9]
  g <- gene
  g$edge.length <- NULL
  g <- rotateConstr(g, g$tip.label[order(match(code(g$tip.label), names(species)), g$tip.label)])
  g <- read.tree(text = write.tree(g))
  par(mar = c(1, 0, 3, 0))
  plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  right <- seq_along(g$tip.label)
  for (j in right) {
    i <- match(code(g$tip.label[j]), names(species))
    i <- match(species[i], tax$tip.label)
    segments(0, (left[i] - 0.5) / 9, 1, (j - 0.5) / 13, col = "grey50")
  }
  par(mar = c(1, 0, 3, 1))
  plot(g, direction = "leftwards", use.edge.length = FALSE, font = 1, cex = 1.1,
       y.lim = c(0.5, 13.5), yaxs = "i", main = "Phototropin gene tree")
}
out <- file.path(args[2], "06_taxonomy_comparison")
svg(paste0(out, ".svg"), width = 12, height = 6); draw(); invisible(dev.off())
pdf(paste0(out, ".pdf"), width = 12, height = 6); draw(); invisible(dev.off())
write.tree(taxonomy, paste0(out, "_ncbi.nwk"))
