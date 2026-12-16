nextflow.enable.types = true

// Cheap first-pass test: does the family's own topology fit the data better than a
// topology forced to follow the species tree?
//
// The ML tree and a species-tree-constrained tree are scored on the same alignment
// under the same model, and compared with the approximately-unbiased test. A
// constrained tree rejected at p < 0.05 means the data resist vertical inheritance.
// It does not say transfer: incomplete lineage sorting, paralogy and a poor alignment
// all reject the constraint too. Read it as a filter saying which families are worth
// reconciling, not as a result.
process IQTREE_AUTEST {
    tag gene
    label 'process_tree'

    container "docker://quay.io/biocontainers/iqtree:2.4.0--h503566f_0"

    input:
    record(gene: String, species_tree: Path, gene_tree: Path, mapping: Path, constraint: Path, presence: Path, alignment: Path, model: Path, summary: Path)

    output:
    record(
        gene: gene,
        report: file("${gene}.autest.iqtree"),
        trees: file("${gene}.autest.trees"),
        result: file("${gene}.autest.tsv")
    )

    topic:
    tuple(task.process, 'iqtree', eval('iqtree2 --version | head -1 | sed "s/^IQ-TREE multicore version //;s/ .*//"')) >> 'versions'

    script:
    """
    # The gene tree was pruned to the leaves that map onto the species tree, so the
    # alignment has to be pruned to the same set before the two are compared.
    cut -d: -f2 ${mapping} | tr ';' '\n' | sed '/^\$/d' | sort -u > keep.txt
    awk 'NR==FNR { keep[\$1]; next }
         /^>/    { name=substr(\$1,2); want=(name in keep) }
         want' keep.txt ${alignment} > ${gene}.pruned.aln.faa

    n_aln=\$(grep -c "^>" ${gene}.pruned.aln.faa || echo 0)
    if [ "\$n_aln" -lt 4 ]; then
        echo "only \$n_aln mapped leaves found in the alignment for ${gene}" >&2
        exit 1
    fi

    model=\$(head -1 ${model})
    [ -n "\$model" ] || model="LG+G4"

    # Fit the constrained topology under the same model as the ML tree
    iqtree2 \\
        -s ${gene}.pruned.aln.faa \\
        -g ${constraint} \\
        -m "\$model" \\
        -T ${task.cpus} \\
        --prefix ${gene}.constrained \\
        -quiet

    cat ${gene_tree} ${gene}.constrained.treefile > ${gene}.autest.trees

    iqtree2 \\
        -s ${gene}.pruned.aln.faa \\
        -z ${gene}.autest.trees \\
        -m "\$model" \\
        -n 0 \\
        -zb 10000 \\
        -au \\
        -T ${task.cpus} \\
        --prefix ${gene}.autest \\
        -quiet

    # Pull the USER TREES table out of the report. Tree 1 is the ML tree, tree 2 the
    # constrained one. The '+'/'-' markers beside each value are dropped and the
    # numbers taken in order.
    awk -v gene=${gene} '
        /USER TREES/ { inblock = 1 }
        inblock && /^ *[0-9]+ +-?[0-9]/ {
            n = 0
            for (i = 1; i <= NF; i++) {
                if (\$i == "+" || \$i == "-") continue
                v[++n] = \$i
            }
            if (n >= 10) {
                label = (v[1] == "1" ? "ml_tree" : "species_tree_constrained")
                printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n", gene, v[1], label, v[2], v[3], v[9], v[10]
            }
        }
    ' ${gene}.autest.iqtree > ${gene}.autest.body

    {
        printf "gene\ttree_id\ttree\tlogL\tdeltaL\tc_ELW\tp_AU\n"
        cat ${gene}.autest.body
    } > ${gene}.autest.tsv

    if [ ! -s ${gene}.autest.body ]; then
        echo "no USER TREES table parsed from ${gene}.autest.iqtree" >&2
        exit 1
    fi
    """

    stub:
    """
    touch ${gene}.autest.iqtree ${gene}.autest.trees ${gene}.autest.tsv
    """
}
