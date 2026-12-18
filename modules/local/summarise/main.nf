nextflow.enable.types = true

process SUMMARISE {
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    genes: String
    family_metadata: Bag<Path>
    derep_summary: Bag<Path>
    species_tree_summary: Bag<Path>
    trait_summary: Bag<Path>
    autest: Bag<Path>
    events: Bag<Path>
    gtdb_hits_summary: Path
    composition: Path
    gene_prevalence: Iterable<Path>

    output:
    record(table: file('hgt_summary.tsv'))

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    def metadata_arg = family_metadata ? "--family-metadata ${family_metadata.join(' ')}" : ''
    def derep_arg = derep_summary ? "--derep-summary ${derep_summary.join(' ')}" : ''
    def place_arg = species_tree_summary ? "--species-tree-summary ${species_tree_summary.join(' ')}" : ''
    def trait_arg = trait_summary ? "--trait-summary ${trait_summary.join(' ')}" : ''
    def autest_arg = autest ? "--autest ${autest.join(' ')}" : ''
    def events_arg = events ? "--events ${events.join(' ')}" : ''
    def prevalence_arg = gene_prevalence ? "--gene-prevalence ${gene_prevalence.join(' ')}" : ''
    """
    summarise.py \\
        --genes ${genes} \\
        ${metadata_arg} \\
        ${derep_arg} \\
        ${place_arg} \\
        ${trait_arg} \\
        ${autest_arg} \\
        ${events_arg} \\
        --gtdb-hits-summary ${gtdb_hits_summary} \\
        --composition ${composition} \\
        ${prevalence_arg} \\
        --out hgt_summary.tsv
    """

    stub:
    """
    touch hgt_summary.tsv
    """
}
