nextflow.enable.types = true

// How the trait sits on the species tree, independent of the gene tree.
//
// Two statistics, both from presence/absence across the genomes that were searched:
//
//   Fitch parsimony   the fewest gains and losses that explain the pattern. Many
//                     shallow, independent gains is the signature of a mobile or
//                     repeatedly lost gene; one deep gain is vertical inheritance.
//   consenTRAIT       tauD, the mean depth of the clades carrying the trait
//                     (Martiny et al. 2013). Deep means whole clades share it;
//                     shallow means it is scattered over the tree.
//
// Parsimony gives a lower bound on the number of events, not a rate: a gene both
// transferred and lost often has its events undercounted. Read these beside the
// reconciliation, not instead of it.
process GAINLOSS {
    tag gene
    label 'process_low'

    container "docker://quay.io/biocontainers/dendropy:5.1.3--pyhdfd78af_0"

    input:
    record(gene: String, species_tree: Path, gene_tree: Path, mapping: Path, constraint: Path, presence: Path, alignment: Path, model: Path, summary: Path)

    output:
    record(
        gene: gene,
        summary: file("${gene}.trait_summary.tsv"),
        clades: file("${gene}.trait_clades.tsv")
    )

    topic:
    tuple(task.process, 'dendropy', eval('python3 -c "import dendropy; print(dendropy.__version__)"')) >> 'versions'

    script:
    """
    trait_evolution.py \\
        --gene ${gene} \\
        --tree ${species_tree} \\
        --presence ${presence} \\
        --consentrait-threshold 0.9 \\
        --out ${gene}.trait_summary.tsv \\
        --out-clades ${gene}.trait_clades.tsv
    """

    stub:
    """
    touch ${gene}.trait_summary.tsv ${gene}.trait_clades.tsv
    """
}
