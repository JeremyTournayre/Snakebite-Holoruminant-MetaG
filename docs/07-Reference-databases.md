# Reference database folders (sylph and gene_catalogue)

`read_annotate__sylph` and `read_annotate__gene_catalogue` can read a reference database
folder (for example `ruminant_db_2026_12/`). Declare it in `config/features.yaml`, one entry
per database (results go to `results/read_annotate/sylph/<name>/` and
`results/read_annotate/gene_catalogue/<name>/`):

```yaml
databases:
  sylph:
    ruminant_db_2026_12: resources/databases/ruminant_db_2026_12
    gtdb-r220-c200-dbv1: resources/databases/sylph/gtdb-r220-c200-dbv1.syldb   # plain .syldb: profile only
  gene_catalogue:
    ruminant_db_2026_12: resources/databases/ruminant_db_2026_12
```

## Files read by the pipeline

All tables are tab-separated, **with a header line**, column names as below
(extra columns are allowed after them).

| File | Content |
|---|---|
| `genomes.tsv` | one line per genome: `genome_id`, `file`, `source`, `domain`, `taxonomy` |
| `sylph/<any name>.syldb` | Sylph database of the genomes (exactly one `.syldb` in `sylph/`) |
| `catalogue/NR95.ffn` | non-redundant gene catalogue (nucleotides) |
| `catalogue/NR95.ffn.{amb,ann,bwt,pac,sa}` | its bwa index (`bwa index NR95.ffn`) |
| `catalogue/genes.tsv` | `gene_id`, `genome_id`, `length`: one line per gene, **in the exact order of NR95.ffn** |
| `kofam/kofam.tsv` | `index`, `gene_name`, `KO`, `thrshld`, `score`, `E-value`: KofamScan hits above threshold; `index` = 1-based position of the gene in NR95.ffn; **sorted by index**; one line per gene x KO (all KO of a gene are kept) |
| `kofam/ko_list.tsv` | KofamScan `ko_list` of the profiles used (header, KO definition in column 12) |
| `kofam/kegg_list_ko.tsv` | KEGG REST `list/ko` (`ko:K00001<TAB>symbols; definition`, no header) for the KO symbols; provided in the database folders, but optional for the pipeline (without it the `symbol` columns stay empty) |

Other files of the folder (README, MANIFEST, SOURCES, `catalogue/gene_names.tsv`...) are ignored.

Size limits of the gene catalogue:

- memory: bwa loads the whole index (about the size of the `.bwt` + `.sa` + `.pac` files,
  ~80-90 GB for ~45 million genes): give `read_annotate__gene_catalogue__map` a resource set
  with enough memory in `config/escalation.yaml`;
- BAM header: one `@SQ` line per gene, limited to 2^32 bytes by samtools
  (~ number of genes x (mean `gene_id` length + 15)); beyond, every map job stops with
  `Header too long for BAM format`. Use short `gene_id` (e.g. `g00000001`) for big catalogues.

Column meanings in `genomes.tsv`:

- `genome_id`: genome name, used in `catalogue/genes.tsv` and in the result tables (`Genome_name`, `genome`).
- `file`: exact file name (no folder) of the genome as reported by Sylph (`Genome_file`). This is
  the only key used to join Sylph results with the genomes: every genome of the `.syldb` must be listed.
- `domain`: `prokaryote` or `eukaryote`.
- `taxonomy`: `d__...;p__...;c__...;o__...;f__...;g__...;s__...`, never empty nor `NA`. Empty
  levels are kept (`;s__`); a genome classified only to its domain has e.g. `d__Bacteria` with
  empty lower levels; `Unclassified` when even the domain is unknown.

Checks done by the pipeline:

- stops if a genome of the Sylph results is not in `genomes.tsv`, or if `genome_id` or `file` is duplicated;
- stops if the two msamtools profiles of a sample (relative and counts) do not list the same genes
  in the same order, or if a `kofam.tsv` line does not name the catalogue gene at its `index`
  (every annotated gene is checked against the msamtools profiles, i.e. the order of NR95.ffn);
- stops if a detected gene is absent from `catalogue/genes.tsv` or listed twice there, or if its
  `kofam.tsv` gene name differs (only the detected genes are checked against `genes.tsv`);
- warns (does not stop) if `domain` does not match the domain of the taxonomy (a `eukaryote`
  not `d__Eukaryota`, a `prokaryote` neither `d__Bacteria` nor `d__Archaea`).

## Sylph profiles

`sylph profile` is run with `-u` (`--estimate-unknown`): `Sequence_abundance` is the share of
ALL the reads (it sums to 100 minus the share of reads explained by no database genome), not of
the classified reads only. Profiles made without `-u` (before 2026-12) are not on the same scale:
divide `Sequence_abundance` by its sum per sample before comparing them.
