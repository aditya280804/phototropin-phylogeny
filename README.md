# Suneel optogenetics: analysis code

Analysis scripts for a project on cilia signalling and optogenetics, including a
phylogeny of phototropin (PHOT) blue-light receptors across the green lineage.

> **Written by Claude Code.** All code in this repository was written by
> [Claude Code](https://claude.com/claude-code) (Anthropic's AI coding assistant).
> Aditya Agrawal chose the analyses, organisms and sequences, ran the scripts, and
> checked the results.

## Phototropin phylogeny

| Step | File |
|---|---|
| Input: UniProt accessions (one per line, with notes) | `phot_accessions.txt` |
| Input: *Dunaliella salina* PHOT (not in UniProt; from Phytozome) | `D_salina_PHOT.fasta` |
| Fetch → MAFFT L-INS-i → trimAl → IQ-TREE 3 | `Codes/phylo_pipeline.sh` |
| Compare the gene tree with NCBI taxonomy | `Codes/compare_taxonomy.R` |
| Results from the 2026-12-15 run | `Results/phylo_phot_accessions_2026-12-15/` |

```bash
conda activate phylo          # needs curl, mafft, trimal, iqtree3
Codes/phylo_pipeline.sh -a phot_accessions.txt -f D_salina_PHOT.fasta
Rscript Codes/compare_taxonomy.R \
  Results/phylo_phot_accessions_2026-12-15/05_tree_labelled.treefile \
  Results/phylo_phot_accessions_2026-12-15
```

Key outputs: `05_tree.treefile` (ML tree, SH-aLRT/UFBoot support),
`PHOT_13orgs_tree.svg/.pdf` (rooted between chlorophytes and streptophytes),
`06_taxonomy_comparison.svg/.pdf` (gene tree beside the NCBI taxonomy).

## Other scripts (`Codes/`)

- `CCLE_cilia_correlations.R`, `TCGA_cilia_correlations.R`, `GSE277557_cilia_correlations.R`:
  cilia gene-set (ssGSEA) scores in cancer cell lines, tumours and a GEO dataset
- `HEK293T_starvation_dataset.R`, `IMCD3_starvation_dataset.R`: serum-starvation expression datasets
- `qrtpcr_analysis.R`: ΔΔCt analysis of QuantStudio qPCR exports
- `full_fasta_to_domain_fastas.R`, `Clustal_heatmap.R`: phototropin domain splitting and identity heatmaps

Some scripts contain absolute paths to input files; change them before running.
