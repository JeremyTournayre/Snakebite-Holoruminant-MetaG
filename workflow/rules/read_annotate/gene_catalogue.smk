# workflow/rules/read_annotate/gene_catalogue.smk
# Gene abundance on the gene catalogue of a database folder (features.yaml > databases >
# gene_catalogue), with KO annotation (KofamScan) and taxonomy of the genes.
# One output folder per database: results/read_annotate/gene_catalogue/<db>/
# Files read in the database folder:
#   catalogue/NR95.ffn (+ bwa index .amb .ann .bwt .pac .sa)
#   catalogue/genes.tsv        gene_id, genome_id, length (catalogue order)
#   genomes.tsv                genome_id, file, source, domain, taxonomy, ...
#   kofam/kofam.tsv            index, gene_name, KO, thrshld, score, E-value (sorted by index)
#   kofam/ko_list.tsv          KofamScan ko_list (KO definitions)
#   kofam/kegg_list_ko.tsv     optional, KEGG 'list/ko' (KO symbols: mcrA...)


def gc_file(*parts):
    """Input function: a file of the database folder of the {gc_db} wildcard."""
    return lambda wc: bundle_file(GENE_CATALOGUE_DBS[wc.gc_db], *parts)


def gc_kegg_list(wc):
    """Optional KEGG list: [] when the database folder has none (KEGG limits redistribution)."""
    path = bundle_file(GENE_CATALOGUE_DBS[wc.gc_db], "kofam", "kegg_list_ko.tsv")
    return [path] if os.path.exists(path) else []


wildcard_constraints:
    gc_db="[^/]+",


rule read_annotate__gene_catalogue__map:
    """Maps the reads on the gene catalogue and profiles the genes (msamtools)"""
    input:
        forwards=PRE_BOWTIE2 / "decontaminated_reads" / "{sample_id}.{library_id}_1.fq.gz",
        reverses=PRE_BOWTIE2 / "decontaminated_reads" / "{sample_id}.{library_id}_2.fq.gz",
        catalogue=gc_file("catalogue", "NR95.ffn"),
        bwt=gc_file("catalogue", "NR95.ffn.bwt"),
    output:
        rel=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.msamtools_rel.tsv.gz",
        counts=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.msamtools_count.tsv.gz",
    log:
        GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.map.log",
    container:
        docker["bwa_msamtools"]
    threads: esc("cpus", "read_annotate__gene_catalogue__map")
    resources:
        runtime=esc("runtime", "read_annotate__gene_catalogue__map"),
        mem_mb=esc("mem_mb", "read_annotate__gene_catalogue__map"),
        cpus_per_task=esc("cpus", "read_annotate__gene_catalogue__map"),
        partition=esc("partition", "read_annotate__gene_catalogue__map"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'read_annotate__gene_catalogue__map')['nvme']}",
        attempt=get_attempt,
    retries: len(get_escalation_order("read_annotate__gene_catalogue__map"))
    shell:
        """
        echo "Starting gene_catalogue map attempt {resources.attempt}" > {log}.{resources.attempt}

        OUT_REL={output.rel}
        PREFIX=${{OUT_REL%.msamtools_rel.tsv.gz}}
        BAM_BWA=$PREFIX.tmp.bwaorder.bam
        BAM_FILTERED=$PREFIX.tmp.filtered.bam
        # temporary BAMs (several GB) removed also when a command fails
        trap 'rm -f "$BAM_BWA" "$BAM_FILTERED"' EXIT

        # BAM header = one @SQ line per catalogue gene, limited to 2^32 bytes by samtools
        # (~ number of genes x (mean gene_id length + 15)): use short gene_id for big catalogues.
        # The BAM must stay in bwa output order (all alignments of an insert together):
        # msamtools filter/profile require it, a coordinate-sorted BAM inflates the insert
        # counts (+55 % in the 2026-12-02 test). -z 80 = value of the msamtools documentation.
        # -K: fixed batch size, so the result does not depend on the number of threads.
        bwa mem -t {threads} -K 100000000 {input.catalogue} {input.forwards} {input.reverses} \
            2>> {log}.{resources.attempt} \
            | samtools view -b -o $BAM_BWA - 2>> {log}.{resources.attempt}

        msamtools filter -b -l 80 -p 95 -z 80 $BAM_BWA \
            > $BAM_FILTERED 2>> {log}.{resources.attempt}
        rm $BAM_BWA

        # relative abundance, length-normalised (= TPM / 1e6)
        msamtools profile --multi prop --label {wildcards.sample_id}.{wildcards.library_id} \
            -o {output.rel} \
            $BAM_FILTERED \
            2>> {log}.{resources.attempt}
        # raw counts: '--unit ab' alone is still divided by the gene length, --nolen is needed
        msamtools profile --multi prop --unit ab --nolen --label {wildcards.sample_id}.{wildcards.library_id} \
            -o {output.counts} \
            $BAM_FILTERED \
            2>> {log}.{resources.attempt}
        rm $BAM_FILTERED

        mv {log}.{resources.attempt} {log}
        """


rule read_annotate__gene_catalogue__read_count:
    """Number of read pairs given to the aligner (decontaminated reads; same for every database)"""
    input:
        forwards=PRE_BOWTIE2 / "decontaminated_reads" / "{sample_id}.{library_id}_1.fq.gz",
    output:
        GENE_CATALOGUE / "read_count" / "{sample_id}.{library_id}.n_inserts.txt",
    log:
        GENE_CATALOGUE / "read_count" / "{sample_id}.{library_id}.n_inserts.log",
    shell:
        """
        # assignment line: a zcat failure (truncated file) stops the job (pipefail)
        n=$(zcat {input.forwards} 2> {log} | wc -l)
        echo $(( n / 4 )) > {output}
        """


rule read_annotate__gene_catalogue__sample_tables:
    """Per-sample tables: gene TPM + raw counts, KO (all KO of a gene, like HUMAnN)
    with symbol and definition, genes behind each KO, read statistics"""
    input:
        rel=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.msamtools_rel.tsv.gz",
        counts=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.msamtools_count.tsv.gz",
        n_inserts=GENE_CATALOGUE / "read_count" / "{sample_id}.{library_id}.n_inserts.txt",
        kofam=gc_file("kofam", "kofam.tsv"),
        ko_list=gc_file("kofam", "ko_list.tsv"),
        kegg_list=gc_kegg_list,
    output:
        genes=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.gene_abundance.tsv.gz",
        ko=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.ko_abundance.tsv",
        ko_genes=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.ko_genes.tsv.gz",
        stats=GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.read_stats.tsv",
    log:
        GENE_CATALOGUE / "{gc_db}" / "{sample_id}.{library_id}.sample_tables.log",
    params:
        folder=config["pipeline_folder"],
    resources:
        runtime=esc("runtime", "read_annotate__gene_catalogue__sample_tables"),
        mem_mb=esc("mem_mb", "read_annotate__gene_catalogue__sample_tables"),
        cpus_per_task=esc("cpus", "read_annotate__gene_catalogue__sample_tables"),
        partition=esc("partition", "read_annotate__gene_catalogue__sample_tables"),
        attempt=get_attempt,
    retries: len(get_escalation_order("read_annotate__gene_catalogue__sample_tables"))
    shell:
        """
        python {params.folder}/workflow/scripts/gene_catalogue_sample_tables.py \
            --rel {input.rel} \
            --count {input.counts} \
            --kofam {input.kofam} \
            --ko-list {input.ko_list} \
            --kegg-list "{input.kegg_list}" \
            --n-inserts {input.n_inserts} \
            --sample {wildcards.sample_id}.{wildcards.library_id} \
            --out-genes {output.genes} \
            --out-ko {output.ko} \
            --out-ko-genes {output.ko_genes} \
            --out-stats {output.stats} \
            > {log} 2>&1
        """


rule read_annotate__gene_catalogue__project_tables:
    """Project tables: KO x samples (TPM, counts), read statistics, annotation of the
    detected genes (genome, taxonomy, KO), README"""
    input:
        ko=[GENE_CATALOGUE / "{gc_db}" / f"{s}.{l}.ko_abundance.tsv" for s, l in SAMPLE_LIBRARY],
        genes=[GENE_CATALOGUE / "{gc_db}" / f"{s}.{l}.gene_abundance.tsv.gz" for s, l in SAMPLE_LIBRARY],
        stats=[GENE_CATALOGUE / "{gc_db}" / f"{s}.{l}.read_stats.tsv" for s, l in SAMPLE_LIBRARY],
        catalogue_genes=gc_file("catalogue", "genes.tsv"),
        genomes=gc_file("genomes.tsv"),
        kofam=gc_file("kofam", "kofam.tsv"),
        ko_list=gc_file("kofam", "ko_list.tsv"),
        kegg_list=gc_kegg_list,
    output:
        tpm=GENE_CATALOGUE / "{gc_db}" / "final" / "merged_ko_tpm.tsv",
        ko_counts=GENE_CATALOGUE / "{gc_db}" / "final" / "merged_ko_count.tsv",
        stats=GENE_CATALOGUE / "{gc_db}" / "final" / "read_stats.tsv",
        annotation=GENE_CATALOGUE / "{gc_db}" / "final" / "gene_annotation.tsv.gz",
        readme=GENE_CATALOGUE / "{gc_db}" / "final" / "README.txt",
    log:
        GENE_CATALOGUE / "{gc_db}" / "final" / "project_tables.log",
    params:
        folder=config["pipeline_folder"],
        outdir=lambda wc: GENE_CATALOGUE / wc.gc_db / "final",
    resources:
        runtime=esc("runtime", "read_annotate__gene_catalogue__project_tables"),
        mem_mb=esc("mem_mb", "read_annotate__gene_catalogue__project_tables"),
        cpus_per_task=esc("cpus", "read_annotate__gene_catalogue__project_tables"),
        partition=esc("partition", "read_annotate__gene_catalogue__project_tables"),
        attempt=get_attempt,
    retries: len(get_escalation_order("read_annotate__gene_catalogue__project_tables"))
    shell:
        """
        python {params.folder}/workflow/scripts/gene_catalogue_project_tables.py \
            --ko-tables {input.ko} \
            --gene-tables {input.genes} \
            --stats {input.stats} \
            --catalogue-genes {input.catalogue_genes} \
            --genomes {input.genomes} \
            --kofam {input.kofam} \
            --ko-list {input.ko_list} \
            --kegg-list "{input.kegg_list}" \
            --database {wildcards.gc_db} \
            --outdir {params.outdir} \
            > {log} 2>&1
        """


rule read_annotate__gene_catalogue:
    """Gene catalogue abundance + KO + taxonomy, for every database"""
    input:
        [
            GENE_CATALOGUE / db / "final" / name
            for db in GENE_CATALOGUE_DBS
            for name in ("merged_ko_tpm.tsv", "merged_ko_count.tsv", "read_stats.tsv",
                         "gene_annotation.tsv.gz", "README.txt")
        ],
        [
            GENE_CATALOGUE / db / f"{sample_id}.{library_id}.ko_genes.tsv.gz"
            for db in GENE_CATALOGUE_DBS
            for sample_id, library_id in SAMPLE_LIBRARY
        ],
