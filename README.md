# Phototropin evolutionary and structural analysis

Evolutionary and structural analysis of a project on cilia signalling and optogenetics:
the phylogeny of phototropin (PHOT) blue-light receptors across the green lineage.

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

## Domain-level analysis (`Codes/`)

- `full_fasta_to_domain_fastas.R`: splits the phototropin FASTA into N-terminal, LOV1, linker, LOV2 and kinase (STK) regions
- `Clustal_heatmap.R`: heatmap of a Clustal Omega percent-identity matrix
