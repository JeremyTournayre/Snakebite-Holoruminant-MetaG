# fastp
def _get_adapter(wildcards, end):
    """Get the adapter of the en from a file"""
    assert end in ["forward", "reverse"]
    end = "forward_adapter" if end == "forward" else "reverse_adapter"
    adapter = samples[
        (samples["sample_id"] == wildcards.sample_id)
        & (samples["library_id"] == wildcards.library_id)
    ][end].tolist()[0]
    return adapter


def get_forward_adapter(wildcards):
    """Get forward adapter for a sample and library."""
    return _get_adapter(wildcards, end="forward")


def get_reverse_adapter(wildcards):
    """Get reverse adapter for a sample and library."""
    return _get_adapter(wildcards, end="reverse")


# bowtie2
def compose_rg_id(wildcards):
    """Compose read group ID for bowtie2"""
    return f"{wildcards.sample_id}_{wildcards.library_id}"


def compose_rg_extra(wildcards):
    """Compose read group extra information for bowtie2"""
    sample_id = wildcards.sample_id
    library_id = wildcards.library_id
    lb_field = f"LB:{sample_id}_{library_id}"
    pl_field = "PL:Illumina"
    sm_field = f"SM:{sample_id}"
    return f"{lb_field}\t{pl_field}\t{sm_field}"


def _get_input_file_for_host_mapping(wildcards, end):
    """Compose the input file for host mapping"""
    assert end in ["forward", "reverse"]
    end = 1 if end == "forward" else 2
    if wildcards.genome == HOST_NAMES[0]:
        return FASTP / f"{wildcards.sample_id}.{wildcards.library_id}_{end}.fq.gz"
    genome_index = HOST_NAMES.index(wildcards.genome)
    prev_genome = HOST_NAMES[genome_index - 1]
    return (
        PRE_BOWTIE2
        / f"non{prev_genome}"
        / f"{wildcards.sample_id}.{wildcards.library_id}_{end}.fq.gz"
    )


def get_input_forward_for_host_mapping(wildcards):
    """Compose the forward input file"""
    return _get_input_file_for_host_mapping(wildcards, end="forward")


def get_input_reverse_for_host_mapping(wildcards):
    """Compose the forward input file"""
    return _get_input_file_for_host_mapping(wildcards, end="reverse")


# finals
def _get_final_file_from_pre(wildcards, end):
    """Get the last host or FASTP forward or reverse"""
    assert end in ["forward", "reverse"]
    end = 1 if end == "forward" else 2
    sample_id = wildcards.sample_id
    library_id = wildcards.library_id
    last_host = HOST_NAMES[-1]
    if len(HOST_NAMES) == 0:
        return FASTP / f"{sample_id}.{library_id}_{end}.fq.gz"
    return PRE_BOWTIE2 / f"non{last_host}" / f"{sample_id}.{library_id}_{end}.fq.gz"


def get_final_forward_from_pre(wildcards):
    """Get the last host forward file or the result from FASTP"""
    return _get_final_file_from_pre(wildcards, end="forward")


def get_final_reverse_from_pre(wildcards):
    """Get the last host reverse file or the result from FASTP"""
    return _get_final_file_from_pre(wildcards, end="reverse")


# Reference databases of sylph and gene_catalogue (features.yaml > databases).
# Given as {name: path} like kraken2; results go to <tool>/<name>/. A single path (old
# configs) is accepted, named after the file. A path ending in .syldb is a plain sylph
# database (profile only); any other path is a database folder ("bundle": genomes.tsv,
# sylph/, catalogue/, kofam/; format in docs/07-Reference-databases.md).
def _db_dict(key, strip_suffix=""):
    value = features["databases"].get(key)
    if not value:
        return {}
    if not isinstance(value, dict):
        name = Path(str(value)).name
        if strip_suffix and name.endswith(strip_suffix):
            name = name[: -len(strip_suffix)]
        value = {name: value}
    dbs = {}
    for name, path in value.items():
        name = str(name)
        if not re.fullmatch(r"[A-Za-z0-9._-]+", name):
            raise ValueError(f"databases > {key} > '{name}': only letters, digits, '.', '_' and '-' allowed")
        if not path:
            raise ValueError(f"databases > {key} > '{name}': no path given")
        if key == "gene_catalogue" and name == "read_count":
            raise ValueError("databases > gene_catalogue: 'read_count' is a reserved name")
        dbs[name] = str(path).rstrip("/")
    return dbs


SYLPH_DBS = _db_dict("sylph", ".syldb")
GENE_CATALOGUE_DBS = _db_dict("gene_catalogue")


def is_db_bundle(path):
    """A database folder (bundle), as opposed to a plain .syldb file."""
    return not str(path).endswith(".syldb")


def bundle_file(path, *parts):
    return str(Path(path).joinpath(*parts))


def sylph_database(wildcards):
    """The .syldb file of a sylph database: the file itself, or the single
    sylph/*.syldb of a database folder."""
    path = SYLPH_DBS[wildcards.sylph_db]
    if not is_db_bundle(path):
        return path
    found = sorted(Path(path, "sylph").glob("*.syldb"))
    if len(found) != 1:
        raise ValueError(f"{path}/sylph/ must hold exactly one .syldb file, found {len(found)}")
    return str(found[0])
