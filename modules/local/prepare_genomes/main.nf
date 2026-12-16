nextflow.enable.types = true

// Build one genome table, and mark which bins pass the quality filter. Bin
// contamination is the main source of false transfer signal, so this table decides
// which bins the rest of the pipeline is allowed to use.
//
// Quality and taxonomy come from --bin_annotation when given: a curated per-bin table
// whose own pass_qc flag is then authoritative, which keeps the pipeline in step with
// the project's definition of a usable bin instead of re-deriving one. Otherwise the
// CheckM2 summaries are filtered here. GTDB-Tk is needed either way, as the only source
// of the reference accession a bin is grafted onto.
process PREPARE_GENOMES {
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    bin_annotation: Iterable<Path>
    checkm2: Iterable<Path>
    gtdbtk: Iterable<Path>
    gtdb_taxonomy: Path

    output:
    record(
        table: file('genomes.tsv'),
        pass_list: file('genomes_pass_qc.txt'),
        stats: file('genomes_qc_summary.tsv')
    )

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    def annotation_arg = bin_annotation ? "--bin-annotation ${bin_annotation.join(' ')}" : ''
    def checkm2_arg = checkm2 ? "--checkm2 ${checkm2.join(' ')}" : ''
    """
    prepare_genomes.py \\
        ${annotation_arg} \\
        ${checkm2_arg} \\
        --gtdbtk ${gtdbtk.join(' ')} \\
        --gtdb-taxonomy ${gtdb_taxonomy} \\
        --min-completeness ${params.min_completeness} \\
        --max-contamination ${params.max_contamination} \\
        --out genomes.tsv \\
        --out-pass genomes_pass_qc.txt \\
        --out-summary genomes_qc_summary.tsv
    """

    stub:
    """
    touch genomes.tsv genomes_pass_qc.txt genomes_qc_summary.tsv
    """
}
