nextflow.enable.types = true

// Put the family on the GTDB species tree.
//
// Each sequence is mapped to a species-tree tip: a GTDB homologue to its own genome, a
// HELIUS hit to the reference genome GTDB-Tk placed its bin on. Curated references and
// decoys have no genome, so they are dropped here; they did their work in the ML tree,
// where they label and root it.
//
// The outputs feed three different consumers, which is why there are several:
//   species.newick      GTDB tree pruned to the genomes involved
//   gene.newick         gene tree pruned to the mappable leaves
//   mapping.link        gene-to-species mapping, GeneRax format
//   constraint.newick   species tree expanded into gene labels, for the AU test
//   presence.tsv        per-genome presence/absence, for the trait analyses
process SPECIES_TREE {
    tag gene
    label 'process_low'

    container "docker://quay.io/biocontainers/dendropy:5.1.3--pyhdfd78af_0"

    input:
    record(gene: String, treefile: Path, alignment: Path, metadata: Path, model: Path)
    gtdb_trees: Iterable<Path>
    gtdb_selection: Path

    output:
    record(
        gene: gene,
        species_tree: file("${gene}.species.newick"),
        gene_tree: file("${gene}.gene.newick"),
        mapping: file("${gene}.mapping.link"),
        constraint: file("${gene}.constraint.newick"),
        presence: file("${gene}.presence.tsv"),
        alignment: alignment,
        model: model,
        summary: file("${gene}.species_tree_summary.tsv")
    )

    topic:
    tuple(task.process, 'dendropy', eval('python3 -c "import dendropy; print(dendropy.__version__)"')) >> 'versions'

    script:
    """
    species_tree.py \\
        --gene ${gene} \\
        --gene-tree ${treefile} \\
        --metadata ${metadata} \\
        --gtdb-trees ${gtdb_trees.join(' ')} \\
        --gtdb-selection ${gtdb_selection} \\
        --alignment ${alignment} \\
        --out-species ${gene}.species.newick \\
        --out-gene-tree ${gene}.gene.newick \\
        --out-mapping ${gene}.mapping.link \\
        --out-constraint ${gene}.constraint.newick \\
        --out-presence ${gene}.presence.tsv \\
        --out-summary ${gene}.species_tree_summary.tsv
    """

    stub:
    """
    touch ${gene}.species.newick ${gene}.gene.newick ${gene}.mapping.link
    touch ${gene}.constraint.newick ${gene}.presence.tsv ${gene}.species_tree_summary.tsv
    """
}
