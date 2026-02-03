#!/usr/bin/env python3
"""
RBH + synteny-based ortholog identification between
Sinorhizobium meliloti SM2011 and strain LPU83.

BLAST+: v2.17.0+
"""

import os
import subprocess
import pandas as pd
from Bio import SeqIO

# =====================================================
# CONFIGURATION
# =====================================================

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# Input FASTA files
SM_ALL = os.path.join(BASE_DIR, "sm2011_proteins_locus_tag.faa")
LPU_ALL = os.path.join(BASE_DIR, "LPU83_proteins.faa")
SM_QUERY = os.path.join(BASE_DIR, "sm2011_symbioticgenes.fasta")

# GenBank files (for synteny)
GB_SM = os.path.join(BASE_DIR, "sm2011genomic.gbff")
GB_LPU = os.path.join(BASE_DIR, "LPU83-polished.gb")

# BLAST+ binaries
BLAST_BIN = r"C:\Program Files\NCBI\blast-2.17.0+\bin"
MAKEBLASTDB = os.path.join(BLAST_BIN, "makeblastdb.exe")
BLASTP = os.path.join(BLAST_BIN, "blastp.exe")

# BLAST databases
LPU_DB = os.path.join(BASE_DIR, "LPU83_DB")
SM_DB = os.path.join(BASE_DIR, "SM2011_DB")

# Output files
BLAST_SM_VS_LPU = os.path.join(BASE_DIR, "blast_SM_vs_LPU83.tsv")
BLAST_LPU_VS_SM = os.path.join(BASE_DIR, "blast_LPU83_vs_SM.tsv")
RBH_FILE = os.path.join(BASE_DIR, "RBH_SM2011_LPU83.tsv")
LPU_HITS_FASTA = os.path.join(BASE_DIR, "LPU83_hits.faa")

# Synteny parameters
WINDOW = 5
MIN_NEIGHBORS = 2

# =====================================================
# FUNCTIONS
# =====================================================

def run_blast(query, db, out_file, outfmt):
    subprocess.run(
        [
            BLASTP,
            "-query", query,
            "-db", db,
            "-max_target_seqs", "1",
            "-evalue", "1e-5",
            "-outfmt", outfmt,
            "-out", out_file
        ],
        check=True
    )


def build_blast_db(fasta, db_prefix):
    subprocess.run(
        [MAKEBLASTDB, "-in", fasta, "-dbtype", "prot", "-out", db_prefix],
        check=True
    )


def gene_order_from_genbank(gbk_file):
    order = []
    for record in SeqIO.parse(gbk_file, "genbank"):
        for feat in record.features:
            if feat.type == "CDS" and "locus_tag" in feat.qualifiers:
                order.append(feat.qualifiers["locus_tag"][0])
    return order


# =====================================================
# STEP 1 – BLAST SM2011 → LPU83
# =====================================================

print("Building BLAST database for LPU83...")
build_blast_db(LPU_ALL, LPU_DB)

print("Running BLASTP: SM2011 → LPU83...")
run_blast(
    SM_QUERY,
    LPU_DB,
    BLAST_SM_VS_LPU,
    "6 qseqid sseqid pident length qlen slen evalue bitscore"
)

df1 = pd.read_csv(
    BLAST_SM_VS_LPU, sep="\t",
    names=["SM_gene", "LPU83_gene", "pident",
           "align_len", "qlen", "slen",
           "evalue", "bitscore"]
)

# =====================================================
# STEP 2 – Extract LPU83 best hits
# =====================================================

hits_lpu = set(df1["LPU83_gene"])

records = [
    rec for rec in SeqIO.parse(LPU_ALL, "fasta")
    if rec.id in hits_lpu
]

SeqIO.write(records, LPU_HITS_FASTA, "fasta")

# =====================================================
# STEP 3 – BLAST LPU83 → SM2011
# =====================================================

print("Building BLAST database for SM2011...")
build_blast_db(SM_ALL, SM_DB)

print("Running BLASTP: LPU83 → SM2011...")
run_blast(
    LPU_HITS_FASTA,
    SM_DB,
    BLAST_LPU_VS_SM,
    "6 qseqid sseqid bitscore"
)

df2 = pd.read_csv(
    BLAST_LPU_VS_SM, sep="\t",
    names=["LPU83_gene", "SM_gene_back", "bitscore_back"]
)

# =====================================================
# STEP 4 – RBH identification
# =====================================================

df1["cov_SM_%"] = df1["align_len"] / df1["qlen"] * 100
df1["cov_LPU83_%"] = df1["align_len"] / df1["slen"] * 100

rbh = df1.merge(
    df2,
    left_on=["SM_gene", "LPU83_gene"],
    right_on=["SM_gene_back", "LPU83_gene"]
)

rbh = rbh[
    ["SM_gene", "LPU83_gene",
     "pident", "cov_SM_%", "cov_LPU83_%",
     "evalue", "bitscore"]
]

rbh.to_csv(RBH_FILE, sep="\t", index=False)

print(f"RBH orthologs identified: {rbh.shape[0]}")

# =====================================================
# STEP 5 – Diagnostic classification
# =====================================================

genes_initial = {rec.id for rec in SeqIO.parse(SM_QUERY, "fasta")}
genes_rbh = set(rbh["SM_gene"])
genes_with_hit = set(df1["SM_gene"])

diagnostic = []

for g in genes_initial:
    if g in genes_rbh:
        status = "RBH_OK"
    elif g in genes_with_hit:
        status = "Hit_without_RBH"
    else:
        status = "Without_hit"
    diagnostic.append([g, status])

diag_df = pd.DataFrame(diagnostic, columns=["SM_gene", "status"])
diag_df.to_csv(
    os.path.join(BASE_DIR, "diagnosis_genes.tsv"),
    sep="\t",
    index=False
)

# =====================================================
# STEP 6 – Synteny-based rescue
# =====================================================

order_sm = gene_order_from_genbank(GB_SM)
order_lpu = gene_order_from_genbank(GB_LPU)

best_hit = (
    df1.sort_values("bitscore", ascending=False)
       .drop_duplicates("SM_gene")
       .set_index("SM_gene")["LPU83_gene"]
       .to_dict()
)

rbh_pairs = set(zip(rbh["SM_gene"], rbh["LPU83_gene"]))

rescued = []

for sm_gene in genes_with_hit - genes_rbh:

    if sm_gene not in best_hit:
        continue

    lpu_gene = best_hit[sm_gene]

    if sm_gene not in order_sm or lpu_gene not in order_lpu:
        continue

    idx_sm = order_sm.index(sm_gene)
    idx_lpu = order_lpu.index(lpu_gene)

    neighbors_sm = (
        order_sm[max(0, idx_sm - WINDOW):idx_sm] +
        order_sm[idx_sm + 1:idx_sm + WINDOW + 1]
    )

    neighbors_lpu = (
        order_lpu[max(0, idx_lpu - WINDOW):idx_lpu] +
        order_lpu[idx_lpu + 1:idx_lpu + WINDOW + 1]
    )

    conserved = [
        (s, l)
        for s in neighbors_sm
        for l in neighbors_lpu
        if (s, l) in rbh_pairs
    ]

    if len(conserved) >= MIN_NEIGHBORS:
        rescued.append([
            sm_gene,
            lpu_gene,
            len(conserved)
        ])

rescued_df = pd.DataFrame(
    rescued,
    columns=["SM_gene", "LPU83_gene", "RBH_neighbors"]
)

rescued_df.to_csv(
    os.path.join(BASE_DIR, "genes_rescued_by_synteny.tsv"),
    sep="\t",
    index=False
)

print(f"Genes rescued by synteny: {rescued_df.shape[0]}")
print("Pipeline completed successfully.")

# =====================================================
# Final ortholog table with metrics
# =====================================================

# ---------- RBH ----------
rbh_final = rbh.copy()
rbh_final["status"] = "RBH"

# ---------- Synteny-rescued ----------
# Recover BLAST metrics for rescued genes
rescued_with_metrics = rescued_df.merge(
    df1,
    on=["SM_gene", "LPU83_gene"],
    how="left"
)

rescued_with_metrics["status"] = "RBH+synteny"

rescued_with_metrics = rescued_with_metrics[
    [
        "SM_gene",
        "LPU83_gene",
        "pident",
        "cov_SM_%",
        "cov_LPU83_%",
        "evalue",
        "bitscore",
        "status"
    ]
]

# ---------- Unify RBH format ----------
rbh_final = rbh_final[
    [
        "SM_gene",
        "LPU83_gene",
        "pident",
        "cov_SM_%",
        "cov_LPU83_%",
        "evalue",
        "bitscore",
        "status"
    ]
]

# ---------- Merge all orthologs ----------
final_orthologs = pd.concat(
    [rbh_final, rescued_with_metrics],
    ignore_index=True
)

# ---------- Write output ----------
FINAL_FILE = os.path.join(
    BASE_DIR,
    "orthologs_SM2011_LPU83.tsv"
)

final_orthologs.to_csv(
    FINAL_FILE,
    sep="\t",
    index=False
)

print("======================================")
print("FINAL ORTHOLOG TABLE GENERATED")
print(f"RBH orthologs: {rbh_final.shape[0]}")
print(f"RBH + synteny orthologs: {rescued_with_metrics.shape[0]}")
print(f"Total orthologs: {final_orthologs.shape[0]}")
print(f"Output file: {FINAL_FILE}")
print("======================================")