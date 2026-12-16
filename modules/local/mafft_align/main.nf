nextflow.enable.types = true

process MAFFT_ALIGN {
    tag gene
    label 'process_medium'

    container "docker://quay.io/biocontainers/mafft:7.525--h031d066_1"

    input:
    record(gene: String, faa: Path, metadata: Path, outgroup: Path, clusters: Path, summary: Path)

    output:
    record(
        gene: gene,
        alignment: file("${gene}.aln.faa"),
        metadata: metadata,
        outgroup: outgroup
    )

    topic:
    tuple(task.process, 'mafft', eval('mafft --version 2>&1 | sed "s/^v//;s/ .*//"')) >> 'versions'

    script:
    def args = task.ext.args ?: '--auto'
    """
    mafft ${args} --thread ${task.cpus} ${faa} > ${gene}.aln.faa
    """

    stub:
    """
    touch ${gene}.aln.faa
    """
}
