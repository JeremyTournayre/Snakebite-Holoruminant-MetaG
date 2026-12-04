#!/usr/bin/env python3
"""
gene_catalogue_project_tables.py
--------------------------------
Final tables of the gene catalogue read annotation for a whole project, built from
the per-sample tables of gene_catalogue_sample_tables.py.

Outputs (in --outdir):
  merged_ko_tpm.tsv       KO x samples, TPM   (KO > 0 in at least one sample, 0 elsewhere, + Unknown)
  merged_ko_count.tsv     KO x samples, raw counts (same rows)
  read_stats.tsv          one line per sample
  gene_annotation.tsv.gz  genes detected in at least one sample: length, genome, taxonomy, KO
  README.txt              description of all the files

Gene -> genome -> taxonomy comes from the database folder: catalogue/genes.tsv
(gene_id, genome_id, length, in catalogue order) and genomes.tsv (see db_bundle.py).
"""

import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from db_bundle import read_genomes, taxonomy_levels, LEVEL_NAMES  # noqa: E402
from gene_catalogue_sample_tables import read_ko_names, kofam_stream  # noqa: E402


def sample_name(path, suffix):
    name = os.path.basename(path)
    if not name.endswith(suffix):
        sys.exit(f"{path} does not end with {suffix}")
    return name[: -len(suffix)]


def merge_ko(files, suffix, symbol, definition, out_tpm, out_count):
    samples, tpm, count = [], defaultdict(dict), defaultdict(dict)
    for path in files:
        s = sample_name(path, suffix)
        samples.append(s)
        with open(path) as f:
            next(f)
            for line in f:
                ko, _, _, t, c = line.rstrip("\n").split("\t")
                tpm[ko][s] = t
                count[ko][s] = c
    kos = sorted(k for k in tpm if k != "Unknown") + (["Unknown"] if "Unknown" in tpm else [])
    for table, out in ((tpm, out_tpm), (count, out_count)):
        with open(out, "w") as o:
            o.write("KO\tsymbol\tdefinition\t" + "\t".join(samples) + "\n")
            for ko in kos:
                sym = symbol.get(ko, "")
                defi = "genes without KO" if ko == "Unknown" else definition.get(ko, "")
                o.write(f"{ko}\t{sym}\t{defi}\t" + "\t".join(table[ko].get(s, "0") for s in samples) + "\n")
    print(f"[gene_catalogue_project_tables] {len(kos)} KO rows x {len(samples)} samples")


def merge_stats(files, out):
    header = None
    with open(out, "w") as o:
        for path in files:
            with open(path) as f:
                h = f.readline()
                if header is None:
                    header = h
                    o.write(h)
                elif h != header:
                    sys.exit(f"read_stats header differs in {path}")
                for line in f:
                    o.write(line)


def detected_genes(files):
    genes = set()
    for path in files:
        with gzip.open(path, "rt") as f:
            next(f)
            for line in f:
                genes.add(line.split("\t", 1)[0])
    return genes


def write_gene_annotation(genes, catalogue_genes, kofam, genomes, symbol, definition, out):
    by_id = {g["genome_id"]: g for g in genomes}
    kof = kofam_stream(kofam)
    k_idx, k_gene, k_kos = next(kof, (None, None, None))
    n = n_cat = 0
    written = set()
    with open(catalogue_genes, newline="") as fg, gzip.open(out, "wt", compresslevel=6) as o:
        reader = csv.reader(fg, delimiter="\t")
        header = next(reader)
        if header[:3] != ["gene_id", "genome_id", "length"]:
            sys.exit(f"{catalogue_genes}: expected columns gene_id, genome_id, length, got {header[:3]}")
        o.write("gene_id\tlength\tgenome\tsource\tgenome_type\tKO\tsymbol\tdefinition\ttaxonomy\t"
                + "\t".join(LEVEL_NAMES) + "\n")
        for idx, row in enumerate(reader, start=1):
            gene, genome_id, length = row[0], row[1], row[2]
            n_cat = idx
            while k_idx is not None and k_idx < idx:
                k_idx, k_gene, k_kos = next(kof, (None, None, None))
            if gene not in genes:
                continue
            if gene in written:
                sys.exit(f"{catalogue_genes}: duplicated gene_id {gene}")
            written.add(gene)
            kos = []
            if k_idx == idx:
                if k_gene != gene:
                    sys.exit(f"kofam gene {k_gene} at index {idx} differs from catalogue gene {gene}")
                kos = k_kos
            g = by_id.get(genome_id)
            if g is None:
                sys.exit(f"genome {genome_id} of gene {gene} is absent from genomes.tsv")
            lv = taxonomy_levels(g["taxonomy"])
            o.write("\t".join([
                gene, length, genome_id, g["source"], g["domain"],
                ";".join(kos),
                ";".join(symbol.get(k, "") for k in kos),
                " | ".join(definition.get(k, "") for k in kos),
                g["taxonomy"] or "NA",
            ] + [lv[name] for name in LEVEL_NAMES]) + "\n")
            n += 1
    while k_idx is not None and k_idx <= n_cat:
        k_idx, k_gene, k_kos = next(kof, (None, None, None))
    if k_idx is not None:
        sys.exit(f"kofam index {k_idx} ({k_gene}) is beyond the {n_cat} genes of {catalogue_genes}")
    print(f"[gene_catalogue_project_tables] gene annotation: {n} genes")
    missing = genes - written
    if missing:
        sys.exit(f"{len(missing)} detected genes not found in {catalogue_genes}: "
                 + ", ".join(sorted(missing)[:5]))


README = """Gene catalogue read annotation (database: {database}) - description of the files
================================================================================

Reads (decontaminated, paired) are mapped with bwa mem on the gene catalogue of the
database (catalogue/NR95.ffn: non-redundant genes, 95 % identity, of the genomes of the
database), filtered with msamtools (alignment >= 80 bp, identity >= 95 %, >= 80 % of the
read aligned; BAM kept in bwa output order, as msamtools requires) and profiled with
msamtools profile (--multi prop). bwa keeps the best alignment of each read; an insert
whose two reads land on different genes is shared between them (fractional counts).
Genes are annotated with KofamScan (KEGG KO). Each catalogue gene belongs to one
genome of the database (the genome of the representative gene of its cluster), whose
taxonomy is given by the database (GTDB-Tk r232 for prokaryotes, source taxonomy for
eukaryotes).

Values
------
tpm    relative abundance corrected for gene length, x 1e6:
       (count / length) / sum over genes of (count / length) x 1e6.
       Sums to 1e6 over the genes, i.e. over the read pairs mapped on the catalogue
       and kept by the filter (reads not mapped are not included: see read_stats).
       Main value to describe and compare functional composition (like HUMAnN CPM).
count  raw number of read pairs of the gene (not length-corrected), for count-based
       statistical models (DESeq2, edgeR, ANCOM-BC...). Read pairs shared between
       several genes give fractional counts. Do not compare the counts of two
       different genes or KO (longer genes get more reads); comparing the same gene
       or KO between samples is fine.
KO     a gene annotated with several KO counts fully in each of them (same rule as
       humann_regroup_table), so the KO values can sum slightly above 1e6 / the
       total count. 'Unknown' = genes without any KO (functionally unannotated, not
       taxonomically unclassified).

Per sample (one file per sample, values > 0 only: a missing gene or KO = 0)
-------------------------------------------------------------------------
<sample>.gene_abundance.tsv.gz  gene_id, tpm, count
<sample>.ko_abundance.tsv       KO, symbol, definition, tpm, count (+ Unknown)
<sample>.ko_genes.tsv.gz        KO, gene_id, tpm, count: the genes behind each KO
<sample>.read_stats.tsv         read pairs: total given to the aligner, mapped and kept
                                (effective), not mapped or filtered; genes detected
<sample>.msamtools_rel.tsv.gz   raw msamtools profile (unit rel), all catalogue genes
<sample>.msamtools_count.tsv.gz raw msamtools profile (unit ab --nolen = raw counts), all catalogue genes

Project tables (final/)
-----------------------
merged_ko_tpm.tsv      KO x samples, TPM: one row per KO > 0 in at least one sample, 0 elsewhere
merged_ko_count.tsv    KO x samples, raw counts (same rows)
read_stats.tsv         read_stats of all samples
gene_annotation.tsv.gz genes detected in at least one sample: length, genome (same name as
                       Genome_name in the Sylph tables of the same database), source,
                       genome_type (prokaryote / eukaryote),
                       KO (';'-separated if several), symbol, definition (' | '-separated),
                       taxonomy (full string + one column per level)

To get KO - gene - genome/taxonomy - abundance for a sample, join
<sample>.ko_genes.tsv.gz (or gene_abundance) with gene_annotation.tsv.gz on gene_id.
R:      library(data.table)
        ab  <- fread("S1.gene_abundance.tsv.gz"); ann <- fread("final/gene_annotation.tsv.gz")
        res <- merge(ab, ann, by = "gene_id")
Python: import pandas as pd
        res = pd.read_csv("S1.gene_abundance.tsv.gz", sep="\\t").merge(
              pd.read_csv("final/gene_annotation.tsv.gz", sep="\\t"), on="gene_id")
"""


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ko-tables", nargs="+", required=True)
    p.add_argument("--gene-tables", nargs="+", required=True)
    p.add_argument("--stats", nargs="+", required=True)
    p.add_argument("--catalogue-genes", required=True, help="catalogue/genes.tsv of the database")
    p.add_argument("--genomes", required=True, help="genomes.tsv of the database")
    p.add_argument("--kofam", required=True)
    p.add_argument("--ko-list", required=True)
    p.add_argument("--kegg-list", default="")
    p.add_argument("--database", required=True, help="database name, for the README")
    p.add_argument("--outdir", required=True)
    a = p.parse_args()

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    symbol, definition = read_ko_names(a.ko_list, a.kegg_list)

    merge_ko(sorted(a.ko_tables), ".ko_abundance.tsv", symbol, definition,
             out / "merged_ko_tpm.tsv", out / "merged_ko_count.tsv")
    merge_stats(sorted(a.stats), out / "read_stats.tsv")

    genes = detected_genes(a.gene_tables)
    print(f"[gene_catalogue_project_tables] {len(genes)} genes detected in at least one sample")
    write_gene_annotation(genes, a.catalogue_genes, a.kofam, read_genomes(a.genomes),
                          symbol, definition, out / "gene_annotation.tsv.gz")

    (out / "README.txt").write_text(README.format(database=a.database))


if __name__ == "__main__":
    main()
