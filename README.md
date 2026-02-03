# Ortholog identification between *Sinorhizobium meliloti* SM2011 and *Rhizobium favelukesii* LPU83

This repository contains a Python pipeline to identify orthologous genes between *Sinorhizobium meliloti* SM2011 and strain LPU83 using a reciprocal best hit (RBH) strategy complemented with synteny-based rescue. Used in Luchetti et al. 2026. 

## Overview of the pipeline

1. **Reciprocal BLASTP searches**
   - SM2011 → LPU83
   - LPU83 → SM2011
   - BLAST+ v2.17.0+, E-value cutoff 1e-5
   - Only the top-scoring hit per query is retained

2. **RBH identification**
   - Gene pairs that are reciprocal best hits are classified as orthologs

3. **Diagnostic classification**
   - Genes are classified as:
     - RBH_OK
     - Hit_without_RBH (hit but no reciprocal best hit)
     - Without_hit (no BLAST hit)

4. **Synteny-based rescue**
   - Genes with BLAST hits but no RBH are rescued if:
     - Their best-hit gene in LPU83 is surrounded by at least two RBH-supported neighbors
     - A sliding window of ±5 genes is used

5. **Final ortholog table**
   - RBH-derived and synteny-rescued orthologs are merged
   - Identity, coverage, E-value and bitscore are reported

## Requirements

- Python ≥ 3.9
- BLAST+ v2.17.0+
- Biopython
- pandas

## Input files

- Protein FASTA files for both genomes
- GenBank files for gene order and synteny
- FASTA file of SM2011 genes of interest

## Output files

- `RBH_SM2011_LPU83.tsv`
- `genes_rescued_by_synteny.tsv`
- `orthologs_SM2011_LPU83_FINAL.tsv`


## Citation

If you use this pipeline, please cite:
- BLAST+ (NCBI)
- This repository
