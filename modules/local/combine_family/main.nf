nextflow.enable.types = true

// Build one gene family from four sources, keeping a note of where each sequence came
// from so the tree can be read later:
//
//   helius     hits in the HELIUS bins that passed the quality filter
//   gtdb       homologues in the selected GTDB representative genomes
//   reference  osmo_refdb's curated positives, as labelled anchors
//   outgroup   osmo_refdb's decoy family, so the tree can be rooted
//
// Rooting matters: reconciliation needs an orientation, and a decoy family the profile
// was explicitly calibrated against is a better outgroup than a guess.
//
// Every gene's HELIUS and GTDB FASTAs are staged, and this task takes the two named
// after its own gene. That keeps the pairing in the filenames, where it can be checked,
// rather than in channel order.
process COMBINE_FAMILY {
    tag gene
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    gene: String
    helius_faa: List<Path>
    gtdb_faa: List<Path>
    osmo_refdb: Path
    genomes: Path
    gtdb_selection: Path

    output:
    record(
        gene: gene,
        faa: file("${gene}.family.faa"),
        metadata: file("${gene}.family_metadata.tsv"),
        outgroup: file("${gene}.outgroup.txt")
    )

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    """
    for f in ${gene}.helius.faa ${gene}.gtdb.faa; do
        [ -e "\$f" ] || { echo "expected \$f among the staged files" >&2; exit 1; }
    done

    combine_family.py \\
        --gene ${gene} \\
        --helius ${gene}.helius.faa \\
        --gtdb ${gene}.gtdb.faa \\
        --osmo-refdb ${osmo_refdb} \\
        --genomes ${genomes} \\
        --gtdb-selection ${gtdb_selection} \\
        --max-reference 150 \\
        --max-outgroup 15 \\
        --max-family-size ${params.max_family_size} \\
        --out ${gene}.family.faa \\
        --out-metadata ${gene}.family_metadata.tsv \\
        --out-outgroup ${gene}.outgroup.txt
    """

    stub:
    """
    touch ${gene}.family.faa ${gene}.family_metadata.tsv ${gene}.outgroup.txt
    """
}
