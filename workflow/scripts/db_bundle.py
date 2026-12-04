"""
db_bundle.py
------------
Reading of the files of a reference database folder ("bundle", e.g. ruminant_db_2026_12),
shared by sylph_add_taxonomy.py and gene_catalogue_project_tables.py.

genomes.tsv: one line per genome, columns (at least)
  genome_id   genome name, prefix of the gene ids of the catalogue
  file        exact file name of the genome, as reported by Sylph (Genome_file, base name)
  source      source collection of the genome
  domain      prokaryote / eukaryote
  taxonomy    'd__...;p__...;...;s__...' (GTDB-Tk r232, or source taxonomy for eukaryotes;
              GTDB-Tk unclassified genomes keep the known domain only)
"""

import csv
import os
import sys

LEVELS = [("d__", "domain"), ("p__", "phylum"), ("c__", "class"), ("o__", "order"),
          ("f__", "family"), ("g__", "genus"), ("s__", "species")]
LEVEL_NAMES = [name for _, name in LEVELS]

GENOME_COLUMNS = ("genome_id", "file", "source", "domain", "taxonomy")


def read_genomes(path):
    """genomes.tsv -> list of dicts (one per genome). Checks the columns and that
    genome_id and file are unique."""
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        missing = [c for c in GENOME_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"{path}: missing column(s) {', '.join(missing)}")
        rows = list(reader)
    for col in ("genome_id", "file"):
        seen = set()
        for r in rows:
            if r[col] in seen:
                sys.exit(f"{path}: duplicated {col} '{r[col]}'")
            seen.add(r[col])
    print(f"[db_bundle] {path}: {len(rows)} genomes")
    check_domains(rows, path)
    return rows


# genome type (genomes.tsv 'domain') -> taxonomic domains (d__) consistent with it
EXPECTED_DOMAINS = {"prokaryote": ("Bacteria", "Archaea"), "eukaryote": ("Eukaryota",)}


def check_domains(rows, path):
    """Warns (does not stop) when the genome type does not match the domain of the
    taxonomy, e.g. a eukaryote classified d__Archaea by GTDB-Tk. Genomes without a
    taxonomic domain (unclassified) are not checked."""
    bad = []
    for r in rows:
        tax_domain = taxonomy_levels(r["taxonomy"])["domain"]
        expected = EXPECTED_DOMAINS.get(r["domain"])
        if expected is None:
            bad.append(f"{r['genome_id']} (type '{r['domain']}': expected prokaryote or eukaryote)")
        elif tax_domain and tax_domain not in expected:
            bad.append(f"{r['genome_id']} ({r['domain']} but d__{tax_domain})")
    if bad:
        print(f"[db_bundle] WARNING {path}: {len(bad)} genomes whose type does not match the "
              f"taxonomy domain (check the database): " + "; ".join(bad[:5])
              + (" ..." if len(bad) > 5 else ""), file=sys.stderr)


def taxonomy_levels(taxonomy):
    """'d__X;p__Y;...' -> {domain: X, phylum: Y, ...} ('' for the missing levels)."""
    lv = dict.fromkeys(LEVEL_NAMES, "")
    for part in (taxonomy or "").split(";"):
        part = part.strip()
        for pre, name in LEVELS:
            if part.startswith(pre):
                lv[name] = part[len(pre):]
    return lv


def genome_file_name(path):
    """Base name of a genome path (Sylph Genome_file), the key of genomes.tsv 'file'."""
    return os.path.basename(path.strip())
