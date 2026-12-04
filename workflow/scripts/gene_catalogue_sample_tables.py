#!/usr/bin/env python3
"""
gene_catalogue_sample_tables.py
-------------------------------
Per-sample tables of the gene catalogue read annotation, from the msamtools profiles
of the reads mapped on the gene catalogue of a database folder (catalogue/NR95.ffn).

Inputs (all in gene catalogue order, so they are read as streams, line by line):
  --rel          msamtools profile --multi prop (unit rel, length-normalised), .tsv.gz
  --count        msamtools profile --multi prop --unit ab --nolen of the same BAM (raw counts)
  --kofam        kofam/kofam.tsv: index, gene_name, KO, thrshld, score, E-value
                 (index = 1-based position of the gene in the catalogue, sorted)
  --ko-list      kofam/ko_list.tsv, KofamScan ko_list (KO definition in column 12)
  --kegg-list    optional, KEGG REST 'list/ko' (KO <TAB> "symbols; definition")
  --n-inserts    file holding the number of read pairs given to the aligner

Values:
  TPM   = rel x 1e6: relative abundance corrected for gene length, sums to 1e6
          over the genes (reads mapped and kept by msamtools filter).
  count = raw number of inserts (read pairs) of the gene (msamtools --unit ab --nolen).
          Genes receiving shared multi-mapped inserts get fractional counts.
  A gene annotated with several KO counts fully in each of them (like
  humann_regroup_table), so the KO values can sum above 1e6 / the total count.
  'Unknown' = genes without any KO.

Outputs:
  --out-genes      gene_id, tpm, count                (genes > 0 only), .tsv.gz
  --out-ko         KO, symbol, definition, tpm, count (KO > 0 only, + Unknown)
  --out-ko-genes   KO, gene_id, tpm, count            (one line per gene x KO, > 0 only), .tsv.gz
  --out-stats      read statistics of the sample (one line + header)
"""

import argparse
import gzip
import re
import sys
from collections import defaultdict
from itertools import zip_longest


def fmt_tpm(x):
    return f"{x:.8g}"


def fmt_count(x):
    if x <= 0:
        return "0"
    s = f"{x:.3f}".rstrip("0").rstrip(".")
    return s if s != "0" else f"{x:.3g}"   # tiny shared count: keep it visible (> 0)


def read_ko_names(ko_list, kegg_list):
    """KO -> (symbol, definition). Definition from the KofamScan ko_list (same
    release as the profiles), symbol from the KEGG list when given."""
    definition, symbol = {}, {}
    with open(ko_list) as f:
        f.readline()  # header
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 12:
                definition[cols[0]] = cols[11]
    if kegg_list:
        with open(kegg_list) as f:
            for line in f:
                ko, _, text = line.rstrip("\n").partition("\t")
                ko = ko.replace("ko:", "")
                sym, sep, defi = text.partition("; ")
                if sep:
                    symbol[ko] = sym
                    definition.setdefault(ko, defi)
                else:
                    definition.setdefault(ko, text)
    return symbol, definition


def kofam_stream(path):
    """Yields (index, gene_name, [KO, ...]) grouped by gene, in catalogue order."""
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        if header[:3] != ["index", "gene_name", "KO"]:
            sys.exit(f"{path}: expected a header starting with index, gene_name, KO, got {header[:3]}")
        cur_idx, cur_gene, kos = None, None, []
        for line in f:
            cols = line.rstrip("\n").split("\t")
            idx = int(cols[0])
            if idx < 1:
                sys.exit(f"{path}: index {idx} < 1 (index = 1-based position in the catalogue)")
            if idx != cur_idx:
                if cur_idx is not None:
                    yield cur_idx, cur_gene, kos
                if cur_idx is not None and idx < cur_idx:
                    sys.exit(f"KofamScan table not sorted by index ({idx} after {cur_idx})")
                cur_idx, cur_gene, kos = idx, cols[1], []
            if cols[2] not in kos:
                kos.append(cols[2])
        if cur_idx is not None:
            yield cur_idx, cur_gene, kos


def read_counts_header(path):
    """msamtools header numbers + position of the first gene line."""
    hdr = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                break
            m = re.match(r"#\s*(-\s*)?([A-Za-z. ]+?)\s*:\s*(\d+)", line)
            if m:
                hdr[m.group(2).strip()] = int(m.group(3))
    return hdr


def skip_profile_header(f, path):
    """Moves an msamtools profile file past its comments, label line and 'Unknown'
    line; returns the label (sample name given to msamtools)."""
    label = None
    for line in f:
        if line.startswith("#"):
            continue
        if "\t" not in line:          # label line
            label = line.strip()
            continue
        if line.startswith("Unknown\t"):
            return label
        sys.exit(f"Unexpected line before the genes in {path}: {line!r}")
    sys.exit(f"No gene lines in {path}")


def gene_rows(rel_path, count_path):
    """Yields (index, gene_id, rel, count) for every catalogue gene. Checks that both
    msamtools profiles list the same genes in the same order."""
    with gzip.open(rel_path, "rt") as fr, gzip.open(count_path, "rt") as fc:
        if skip_profile_header(fr, rel_path) != skip_profile_header(fc, count_path):
            sys.exit(f"{rel_path} and {count_path} have different sample labels")
        idx = 0
        for line_r, line_c in zip_longest(fr, fc):
            idx += 1
            if line_r is None or line_c is None:
                sys.exit(f"{rel_path} and {count_path} do not have the same number of genes")
            gene, rel = line_r.rstrip("\n").split("\t")
            gene_c, count = line_c.rstrip("\n").split("\t")
            if gene != gene_c:
                sys.exit(f"Gene order differs at line {idx}: {rel_path} {gene} / {count_path} {gene_c}")
            yield idx, gene, float(rel), float(count)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rel", required=True, help="msamtools profile, unit rel")
    p.add_argument("--count", required=True, help="msamtools profile --unit ab --nolen, same BAM")
    p.add_argument("--kofam", required=True)
    p.add_argument("--ko-list", required=True)
    p.add_argument("--kegg-list", default="")
    p.add_argument("--n-inserts", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--out-genes", required=True)
    p.add_argument("--out-ko", required=True)
    p.add_argument("--out-ko-genes", required=True)
    p.add_argument("--out-stats", required=True)
    a = p.parse_args()

    hdr = read_counts_header(a.rel)
    if "Effective inserts" not in hdr:
        sys.exit(f"{a.rel}: no 'Effective inserts' in the msamtools header")
    effective = hdr["Effective inserts"]
    hdr_count = read_counts_header(a.count)
    for key in ("Mapped inserts", "Purged inserts", "Effective inserts"):
        if hdr.get(key) != hdr_count.get(key):
            sys.exit(f"{a.rel} and {a.count} do not come from the same BAM ({key} differs)")

    # outputs
    symbol, definition = read_ko_names(a.ko_list, a.kegg_list)
    ko_tpm, ko_count = defaultdict(float), defaultdict(float)
    unk_tpm = unk_count = 0.0
    tot_tpm = tot_count = 0.0
    n_detected = n_detected_ko = 0

    kofam = kofam_stream(a.kofam)
    k_idx, k_gene, k_kos = next(kofam, (None, None, None))

    with gzip.open(a.out_genes, "wt", compresslevel=6) as og, \
         gzip.open(a.out_ko_genes, "wt", compresslevel=6) as okg:
        og.write("gene_id\ttpm\tcount\n")
        okg.write("KO\tgene_id\ttpm\tcount\n")
        n_genes = 0
        for idx, gene, rel, count in gene_rows(a.rel, a.count):
            n_genes = idx
            kos = []
            while k_idx is not None and k_idx < idx:
                k_idx, k_gene, k_kos = next(kofam, (None, None, None))
            if k_idx == idx:
                if k_gene != gene:
                    sys.exit(f"KofamScan gene {k_gene} at index {idx} differs from catalogue gene {gene}")
                kos = k_kos
            if rel <= 0 and count <= 0:
                continue
            tpm = rel * 1e6
            n_detected += 1
            tot_tpm += tpm
            tot_count += count
            og.write(f"{gene}\t{fmt_tpm(tpm)}\t{fmt_count(count)}\n")
            if kos:
                n_detected_ko += 1
                for ko in kos:
                    ko_tpm[ko] += tpm
                    ko_count[ko] += count
                    okg.write(f"{ko}\t{gene}\t{fmt_tpm(tpm)}\t{fmt_count(count)}\n")
            else:
                unk_tpm += tpm
                unk_count += count
        while k_idx is not None and k_idx <= n_genes:
            k_idx, k_gene, k_kos = next(kofam, (None, None, None))
        if k_idx is not None:
            sys.exit(f"KofamScan index {k_idx} ({k_gene}) is beyond the {n_genes} catalogue genes")

    with open(a.out_ko, "w") as o:
        o.write("KO\tsymbol\tdefinition\ttpm\tcount\n")
        for ko in sorted(ko_tpm):
            o.write(f"{ko}\t{symbol.get(ko, '')}\t{definition.get(ko, '')}\t"
                    f"{fmt_tpm(ko_tpm[ko])}\t{fmt_count(ko_count[ko])}\n")
        o.write(f"Unknown\t\tgenes without KO\t{fmt_tpm(unk_tpm)}\t{fmt_count(unk_count)}\n")

    with open(a.n_inserts) as f:
        total = int(f.read().split()[0])
    cols = [
        ("sample", a.sample),
        ("total_inserts", total),
        ("mapped_inserts", hdr.get("Mapped inserts", "")),
        ("multiple_mapped", hdr.get("Multiple mapped", "")),
        ("uniquely_mapped", hdr.get("Uniquely mapped", "")),
        ("purged_inserts", hdr.get("Purged inserts", "")),
        ("effective_inserts", effective),
        ("pct_effective_of_total", f"{100 * effective / total:.2f}" if total else ""),
        ("not_mapped_or_filtered", total - effective),
        ("genes_in_catalogue", n_genes),
        ("genes_detected", n_detected),
        ("genes_detected_with_ko", n_detected_ko),
        ("pct_tpm_genes_with_ko", f"{100 * (tot_tpm - unk_tpm) / tot_tpm:.2f}" if tot_tpm else ""),
        ("sum_tpm", f"{tot_tpm:.1f}"),
        ("sum_count", fmt_count(tot_count)),
    ]
    with open(a.out_stats, "w") as o:
        o.write("\t".join(c for c, _ in cols) + "\n")
        o.write("\t".join(str(v) for _, v in cols) + "\n")

    print(f"[gene_catalogue_sample_tables] {a.sample}: {n_genes} genes, {n_detected} detected, "
          f"{n_detected_ko} with KO, {len(ko_tpm)} KO; "
          f"sum count={tot_count:.3f} (Effective inserts {effective})")
    # every effective insert is counted once (whole or shared): the sum must give it back,
    # up to the rounding of the fractional counts printed by msamtools
    tolerance = max(0.5, 1e-6 * effective)
    if abs(tot_count - effective) > tolerance:
        sys.exit(f"Sum of counts {tot_count} differs from Effective inserts {effective} "
                 f"(tolerance {tolerance:g})")


if __name__ == "__main__":
    main()
