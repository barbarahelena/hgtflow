nextflow.enable.types = true

// Maximum-likelihood gene tree: ModelFinder picks the substitution model, UFBoot and
// SH-aLRT give branch support. Support matters here more than usual, because a poorly
// supported gene tree that disagrees with the species tree is not evidence of transfer.
process IQTREE_TREE {
    tag gene
    label 'process_tree'

    container "docker://quay.io/biocontainers/iqtree:2.4.0--h503566f_0"

    input:
    record(gene: String, alignment: Path, metadata: Path, outgroup: Path, log: Path)

    output:
    record(
        gene: gene,
        treefile: file("${gene}.treefile"),
        alignment: alignment,
        metadata: metadata,
        model: file("${gene}.best_model.txt")
    )

    topic:
    tuple(task.process, 'iqtree', eval('iqtree2 --version | head -1 | sed "s/^IQ-TREE multicore version //;s/ .*//"')) >> 'versions'

    script:
    def args = task.ext.args ?: '-m MFP -B 1000'
    """
    # Root on the decoy outgroup when the family has one. -o takes a comma-separated
    # list of taxa; it is left off when no decoys were available.
    root_arg=""
    if [ -s ${outgroup} ]; then
        root_arg="-o \$(paste -sd, ${outgroup})"
    fi

    iqtree2 \\
        -s ${alignment} \\
        --prefix ${gene} \\
        -T ${task.cpus} \\
        \$root_arg \\
        ${args}

    # Record the chosen model so the constrained run can reuse it: fitting the model
    # twice would make the two likelihoods incomparable in the AU test.
    sed -n 's/^Best-fit model according to BIC: //p' ${gene}.iqtree | head -1 > ${gene}.best_model.txt
    if [ ! -s ${gene}.best_model.txt ]; then
        sed -n 's/^Model of substitution: //p' ${gene}.iqtree | head -1 > ${gene}.best_model.txt
    fi
    """

    stub:
    """
    touch ${gene}.treefile ${gene}.iqtree ${gene}.log
    echo "LG+G4" > ${gene}.best_model.txt
    """
}
