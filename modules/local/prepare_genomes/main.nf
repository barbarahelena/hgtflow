nextflow.enable.types = true

// Merge the CheckM2 and GTDB-Tk summaries of every nf-core/mag batch into one
// genome table, and mark which bins pass the quality filter. Bin contamination
// is the main source of false transfer signal, so this table decides which bins
// the rest of the pipeline is allowed to use.
process PREPARE_GENOMES {
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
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
    """
    prepare_genomes.py \\
        --checkm2 ${checkm2.join(' ')} \\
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
