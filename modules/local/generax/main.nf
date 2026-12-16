nextflow.enable.types = true

// Reconcile the gene tree with the species tree under a duplication-transfer-loss
// model. GeneRax searches gene-tree space jointly with the reconciliation, so a weakly
// supported gene-tree branch that disagreed with the species tree only by chance gets
// corrected rather than counted as a transfer.
//
// The transfer count per family is the number this pipeline is really after.
process GENERAX {
    tag gene
    label 'process_medium'

    container "docker://quay.io/biocontainers/generax:2.1.3--hf316886_3"

    input:
    record(gene: String, species_tree: Path, gene_tree: Path, mapping: Path, constraint: Path, presence: Path, alignment: Path, model: Path, summary: Path)

    output:
    record(
        gene: gene,
        results: file("${gene}_generax")
    )

    topic:
    tuple(task.process, 'generax', eval('generax --version 2>&1 | head -1 | sed "s/.*GeneRax //;s/ .*//"')) >> 'versions'

    script:
    """
    # The alignment must hold exactly the gene tree's leaves
    cut -d: -f2 ${mapping} | tr ';' '\n' | sed '/^\$/d' | sort -u > keep.txt
    awk 'NR==FNR { keep[\$1]; next }
         /^>/    { name=substr(\$1,2); want=(name in keep) }
         want' keep.txt ${alignment} > ${gene}.generax.aln.faa

    subst_model=\$(head -1 ${model})
    [ -n "\$subst_model" ] || subst_model="LG+G4"

    cat > families.txt <<EOF
[FAMILIES]
- ${gene}
starting_gene_tree = ${gene_tree}
alignment = ${gene}.generax.aln.faa
mapping = ${mapping}
subst_model = \$subst_model
EOF

    generax \\
        --families families.txt \\
        --species-tree ${species_tree} \\
        --rec-model ${params.generax_model} \\
        --strategy SPR \\
        --per-family-rates \\
        --prefix ${gene}_generax
    """

    stub:
    """
    mkdir -p ${gene}_generax/reconciliations
    """
}

// Read the duplication, transfer and loss counts out of GeneRax's output. Kept
// separate because the GeneRax container carries only the binary.
process GENERAX_EVENTS {
    tag gene
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    record(gene: String, results: Path)

    output:
    record(
        gene: gene,
        events: file("${gene}.events.tsv"),
        per_branch: file("${gene}.events_per_branch.tsv", optional: true)
    )

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    """
    generax_events.py \\
        --gene ${gene} \\
        --generax-dir ${results} \\
        --out ${gene}.events.tsv \\
        --out-per-branch ${gene}.events_per_branch.tsv
    """

    stub:
    """
    touch ${gene}.events.tsv
    """
}
