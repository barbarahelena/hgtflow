nextflow.enable.types = true

process CLIPKIT_TRIM {
    tag gene
    label 'process_low'

    container "docker://quay.io/biocontainers/clipkit:2.17.0--pyhdfd78af_0"

    input:
    record(gene: String, alignment: Path, metadata: Path, outgroup: Path)

    output:
    record(
        gene: gene,
        alignment: file("${gene}.trimmed.faa"),
        metadata: metadata,
        outgroup: outgroup,
        log: file("${gene}.clipkit.log")
    )

    topic:
    tuple(task.process, 'clipkit', eval('clipkit --version | sed "s/^clipkit //"')) >> 'versions'

    script:
    def args = task.ext.args ?: '-m smart-gap'
    """
    clipkit ${alignment} ${args} --log --output ${gene}.trimmed.faa
    mv ${gene}.trimmed.faa.log ${gene}.clipkit.log
    """

    stub:
    """
    touch ${gene}.trimmed.faa ${gene}.clipkit.log
    """
}
