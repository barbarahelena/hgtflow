nextflow.enable.types = true

// Cut every hit out of its bin, using the coordinates osmoflow annotate wrote. Runs on
// a chunk of bins so the work spreads over the cluster; the per-gene FASTAs of all
// chunks are merged afterwards.
process EXTRACT_HITS {
    tag "chunk ${id}"
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    record(id: String, bins: List<Path>)
    coordinates: Path
    genes: String

    output:
    record(
        faa: files('*.faa').toSorted { a, b -> a.name <=> b.name },
        fna: files('*.fna').toSorted { a, b -> a.name <=> b.name },
        hits: file('hits.tsv')
    )

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    """
    extract_hits.py \\
        --coordinates ${coordinates} \\
        --genes ${genes} \\
        --bins ${bins.join(' ')} \\
        --out-dir . \\
        --out-hits hits.tsv
    """

    stub:
    """
    touch hits.tsv
    for g in \$(echo ${genes} | tr ',' ' '); do touch \$g.faa \$g.fna; done
    """
}

// Merge the per-chunk FASTAs into one file per gene, and merge the hit tables. One
// task rather than one per gene: the files are small, and keeping them together lets
// COMBINE_FAMILY pick what it needs by name instead of pairing channels by hand.
process MERGE_HITS {
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    faa: Bag<Path>
    fna: Bag<Path>
    hits: Bag<Path>
    genes: String

    output:
    record(
        faa: files('*.helius.faa').toSorted { a, b -> a.name <=> b.name },
        fna: files('*.helius.fna').toSorted { a, b -> a.name <=> b.name },
        hits: file('helius_hits.tsv')
    )

    script:
    """
    for g in \$(echo ${genes} | tr ',' ' '); do
        cat \$g.faa > \$g.helius.faa
        cat \$g.fna > \$g.helius.fna
        echo "\$g: \$(grep -c '^>' \$g.helius.faa || echo 0) hits in the bins" >&2
    done

    head -1 \$(ls ${hits.join(' ')} | head -1) > helius_hits.tsv
    for f in ${hits.join(' ')}; do
        tail -n +2 "\$f" >> helius_hits.tsv
    done
    """

    stub:
    """
    touch helius_hits.tsv
    for g in \$(echo ${genes} | tr ',' ' '); do touch \$g.helius.faa \$g.helius.fna; done
    """
}
