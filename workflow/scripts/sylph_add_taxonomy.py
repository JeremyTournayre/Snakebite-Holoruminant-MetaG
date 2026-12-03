#!/usr/bin/env python3
"""
sylph_add_taxonomy.py
---------------------
Adds the taxonomy of a reference database folder to a Sylph profile (one file per sample).
The genomes are joined on the exact file name: base name of the Sylph 'Genome_file' column
= 'file' column of the database genomes.tsv (see db_bundle.py).

Added columns: Genome_name (= genome_id of genomes.tsv, also used in the gene_catalogue
tables), Taxonomy_full, domain, phylum, class, order, family, genus, species.

Usage (Snakemake):
    python sylph_add_taxonomy.py --sylph {input.profiling} --genomes {input.genomes} --output {output}
"""

import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from db_bundle import read_genomes, taxonomy_levels, genome_file_name, LEVEL_NAMES  # noqa: E402

NEW_COLS = ["Genome_name", "Taxonomy_full"] + LEVEL_NAMES


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sylph", required=True, help="Sylph .profiling.tsv file")
    parser.add_argument("--genomes", required=True, help="genomes.tsv of the database folder")
    parser.add_argument("--output", required=True, help="Output TSV file")
    args = parser.parse_args()

    by_file = {g["file"]: g for g in read_genomes(args.genomes)}

    with open(args.sylph, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        cols = list(reader.fieldnames or [])
        if "Genome_file" not in cols:
            sys.exit(f"{args.sylph}: no Genome_file column")
        rows = list(reader)

    not_found = set()
    for row in rows:
        g = by_file.get(genome_file_name(row["Genome_file"]))
        if g is None:
            not_found.add(genome_file_name(row["Genome_file"]))
            continue
        row["Genome_name"] = g["genome_id"]
        row["Taxonomy_full"] = g["taxonomy"] or "NA"
        row.update(taxonomy_levels(g["taxonomy"]))

    if not_found:
        sys.exit(f"[sylph_add_taxonomy] {len(not_found)} Sylph genomes absent from {args.genomes} "
                 f"(wrong database folder?): " + ", ".join(sorted(not_found)[:5]))

    with open(args.output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols + [c for c in NEW_COLS if c not in cols],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"[sylph_add_taxonomy] {len(rows)} rows -> {args.output}")


if __name__ == "__main__":
    main()
