nextflow.enable.types = true

// Compare each hit's composition with the genome carrying it. A gene acquired recently
// from a donor of different base composition still looks like the donor. The converse
// does not hold, so this corroborates a transfer call and never makes one.
process COMPOSITION {
    tag "chunk ${id}"
    label 'process_low'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    record(id: String, bins: List<Path>)
    coordinates: Path
    genes: String

    output:
    file("composition_${id}.tsv")

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    """
    composition.py \\
        --coordinates ${coordinates} \\
        --genes ${genes} \\
        --bins ${bins.join(' ')} \\
        --out composition_${id}.tsv
    """

    stub:
    """
    touch composition_${id}.tsv
    """
}

process MERGE_COMPOSITION {
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    tables: Bag<Path>

    output:
    file('composition.tsv')

    script:
    def table_list = tables ? tables.join(' ') : ''
    """
    # With composition switched off there are no tables; a header-only file is still
    # written so the summary has something to read.
    printf "seq_name\\tgene\\tbin\\tgene_gc\\tgenome_gc\\tgc_diff\\tgene_gc3\\tgc3_baseline\\tgc3_diff\\tgc3_baseline_n\\ttetra_distance\\ttetra_percentile\\tbackground_windows\\tgene_length\\n" > composition.tsv
    for f in ${table_list}; do
        tail -n +2 "\$f" >> composition.tsv
    done
    """

    stub:
    """
    touch composition.tsv
    """
}
