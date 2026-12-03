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
| `kofam/kegg_list_ko.tsv` | optional, KEGG REST `list/ko` (`ko:K00001<TAB>symbols; definition`, no header) for the KO symbols |

Column meanings in `genomes.tsv`:

- `genome_id`: genome name, used in `catalogue/genes.tsv` and in the result tables (`Genome_name`, `genome`).
- `file`: exact file name (no folder) of the genome as reported by Sylph (`Genome_file`). This is
  the only key used to join Sylph results with the genomes: every genome of the `.syldb` must be listed.
- `domain`: `prokaryote` or `eukaryote`.
- `taxonomy`: `d__...;p__...;c__...;o__...;f__...;g__...;s__...` (empty levels allowed);
  `Unclassified` or an empty value when unknown.

The pipeline checks the order of the genes (msamtools profiles, `genes.tsv` and `kofam.tsv` must
name the same gene at the same index) and stops on any mismatch.
