# workflow/rules/read_annotate/sylph.smk
# One output folder per database: results/read_annotate/sylph/<db>/ (features.yaml > databases > sylph).
# Plain .syldb database: profile only. Database folder (bundle): profile + taxonomy from its genomes.tsv.

rule read_annotate__sylph__profile:
    """Run Sylph profiler.

    -u (--estimate-unknown): sylph also estimates the share of reads that no database genome explains.
    Sequence_abundance is then a share of ALL reads (it sums to 100 - unknown %), instead of being
    scaled to 100 % of the classified reads; dividing by its sum gives back the scaled values.
    Tested on 2 samples (sylph 0.8.1, 2026-12-03): same genomes, same Adjusted_ANI and Taxonomic_abundance,
    renormalized Sequence_abundance equal within 0.0002; run time about the same.
    Profiles made with and without -u are not on the same scale: renormalize before comparing them.
    """
    input:
        forwards=PRE_BOWTIE2 / "decontaminated_reads" / "{sample_id}.{library_id}_1.fq.gz",
        reverses=PRE_BOWTIE2 / "decontaminated_reads" / "{sample_id}.{library_id}_2.fq.gz",
        db=sylph_database,
    output:
        PRE_SYLPH / "{sylph_db}" / "{sample_id}.{library_id}.profiling.tsv",
    log:
        PRE_SYLPH / "{sylph_db}" / "{sample_id}.{library_id}.profiling_report.log",
    wildcard_constraints:
        sylph_db="[^/]+",
    container:
        docker["sylph"]
    threads: esc("cpus", "read_annotate__sylph__profile")
    resources:
        runtime=esc("runtime", "read_annotate__sylph__profile"),
        mem_mb=esc("mem_mb", "read_annotate__sylph__profile"),
        cpus_per_task=esc("cpus", "read_annotate__sylph__profile"),
        partition=esc("partition", "read_annotate__sylph__profile"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'read_annotate__sylph__profile')['nvme']}",
        attempt=get_attempt,
    retries: len(get_escalation_order("read_annotate__sylph__profile"))
    shell:
        """
        echo "Starting Sylph rule attempt {resources.attempt}" > {log}.{resources.attempt}

        sylph profile -u {input.db} -1 {input.forwards} -2 {input.reverses} -t {threads} \
            > {output} 2>> {log}.{resources.attempt}

        mv {log}.{resources.attempt} {log}
        """


rule read_annotate__sylph__taxonomy:
    """Adds the taxonomy of the database folder (genomes.tsv) to a Sylph profile"""
    input:
        profiling=PRE_SYLPH / "{sylph_db}" / "{sample_id}.{library_id}.profiling.tsv",
        genomes=lambda wc: bundle_file(SYLPH_DBS[wc.sylph_db], "genomes.tsv"),
    output:
        PRE_SYLPH / "{sylph_db}" / "{sample_id}.{library_id}.profiling_with_taxonomy.tsv",
    log:
        PRE_SYLPH / "{sylph_db}" / "{sample_id}.{library_id}.taxonomy.log",
    wildcard_constraints:
        sylph_db="[^/]+",
    params:
        folder=config["pipeline_folder"],
    shell:
        """
        python {params.folder}/workflow/scripts/sylph_add_taxonomy.py \
            --sylph {input.profiling} \
            --genomes {input.genomes} \
            --output {output} \
            > {log} 2>&1
        """


rule read_annotate__sylph:
    """Run Sylph on every database (with taxonomy for the database folders)"""
    input:
        [
            PRE_SYLPH / db / (
                f"{sample_id}.{library_id}.profiling_with_taxonomy.tsv"
                if is_db_bundle(path) else
                f"{sample_id}.{library_id}.profiling.tsv"
            )
            for db, path in SYLPH_DBS.items()
            for sample_id, library_id in SAMPLE_LIBRARY
        ],
