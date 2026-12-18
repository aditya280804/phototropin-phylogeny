# ============================================================
# Split a combined phototropin FASTA into per-region FASTA files
# (N-terminal, LOV1, Linker1, LOV2, Linker2, STK, C-terminal)
# based on Table X domain/linker lengths.
# ============================================================

# --- 0. Setup ---
if (!requireNamespace("Biostrings", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("Biostrings")
}
library(Biostrings)

# --- 1. Domain/linker LENGTHS from Table X (corrected values) ---
# Row names MUST exactly match the sequence names in your combined FASTA
# (edit these to match your PHOT_8orgs.fasta headers exactly)
boundaries_len <- data.frame(
  organism = c("Chlamy", "D_salina", "K_nitens", "At_PHOT1",
               "At_PHOT2", "Os_PHOT1A", "Os_PHOT1B", "Os_PHOT2"),
  Nterm    = c(22, 30, 58, 191, 127, 97, 97, 79),
  LOV1     = c(146, 108, 109, 122, 114, 147, 147, 131),
  Linker1  = c(38, 63, 149, 164, 150, 171, 171, 180),
  LOV2     = c(111, 111, 128, 103, 123, 100, 100, 123),
  Linker2  = c(84, 81, 83, 80, 60, 76, 76, 60),
  STK      = c(335, 315, 317, 311, 314, 309, 309, 313),
  Cterm    = c(13, 20, 27, 25, 27, 21, 21, 21),
  stringsAsFactors = FALSE
)

region_cols <- c("Nterm", "LOV1", "Linker1", "LOV2", "Linker2", "STK", "Cterm")

# --- 2. Convert lengths to cumulative start/end coordinates ---
coords_list <- lapply(seq_len(nrow(boundaries_len)), function(i) {
  lens <- as.numeric(boundaries_len[i, region_cols])
  ends <- cumsum(lens)
  starts <- ends - lens + 1
  data.frame(
    organism = boundaries_len$organism[i],
    region   = region_cols,
    start    = starts,
    end      = ends
  )
})
coords <- do.call(rbind, coords_list)

# Sanity check: end of last region should equal total length
totals <- aggregate(end ~ organism, coords, max)
print(totals)   # verify these match your known total lengths (749, 728, 871, ...)

# --- 3. Read the combined FASTA ---
combined <- readAAStringSet("Work/Suneel_optogenetics/Results/PHOT_8orgs.fasta")
names(combined) <- sub("\\s.*$", "", names(combined))
rename_map <- c(
  "tr|A0A1Y1HNG4|A0A1Y1HNG4_KLENI" = "K_nitens",
  "sp|O48963|PHOT1_ARATH"          = "At_PHOT1",
  "sp|P93025|PHOT2_ARATH"          = "At_PHOT2",
  "sp|Q2QYY8|PHT1A_ORYSJ"          = "Os_PHOT1A",
  "sp|Q2RBR1|PHT1B_ORYSJ"          = "Os_PHOT1B",
  "sp|Q8LPD9|PHOT_CHLRE"           = "Chlamy",
  "sp|Q9ST27|PHOT2_ORYSJ"          = "Os_PHOT2",
  "Phytozome|Phytozome|D.Salina"   = "D_salina"
)
names(combined) <- rename_map[names(combined)]
stopifnot(all(boundaries_len$organism %in% names(combined)))

# --- 4. Extract subsequences per region, across all organisms ---
out_dir <- "domain_fastas"
dir.create(out_dir, showWarnings = FALSE)

for (reg in region_cols) {
  reg_coords <- coords[coords$region == reg, ]
  
  seqs <- AAStringSet(
    mapply(function(org, s, e) {
      subseq(combined[[org]], start = s, end = e)
    },
    reg_coords$organism, reg_coords$start, reg_coords$end,
    SIMPLIFY = FALSE)
  )
  names(seqs) <- reg_coords$organism
  
  writeXStringSet(seqs, filepath = file.path(out_dir, paste0(reg, ".fasta")))
  cat("Wrote", file.path(out_dir, paste0(reg, ".fasta")),
      "with", length(seqs), "sequences\n")
}

# --- 5. Optional: also write one FASTA per organism containing all regions ---
out_dir2 <- "organism_region_fastas"
dir.create(out_dir2, showWarnings = FALSE)

for (org in boundaries_len$organism) {
  org_coords <- coords[coords$organism == org, ]
  seqs <- AAStringSet(
    mapply(function(s, e) subseq(combined[[org]], start = s, end = e),
           org_coords$start, org_coords$end, SIMPLIFY = FALSE)
  )
  names(seqs) <- paste(org, org_coords$region, sep = "_")
  writeXStringSet(seqs, filepath = file.path(out_dir2, paste0(org, "_regions.fasta")))
}

