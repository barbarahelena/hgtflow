nextflow.enable.types = true

// Dereplicate a family so the tree stays tractable, and keep the cluster membership:
// the members of a cluster are evidence in themselves, since near-identical sequences
// in distantly related genomes are the signature of a recent transfer.
//
// The outgroup is protected from being clustered away: it is what roots the tree, so
// any decoy that clustering removed is added back.
process MMSEQS_DEREP {
    tag gene
    label 'process_medium'

    container "docker://quay.io/biocontainers/mmseqs2:20.ae60e--he833c27_0"

    input:
    record(gene: String, faa: Path, metadata: Path, outgroup: Path)

    output:
    record(
        gene: gene,
        faa: file("${gene}.derep.faa"),
        metadata: metadata,
        outgroup: outgroup,
        clusters: file("${gene}.clusters.tsv"),
        summary: file("${gene}.derep_summary.tsv")
    )

    topic:
    tuple(task.process, 'mmseqs2', eval('mmseqs version')) >> 'versions'

    script:
    def args = task.ext.args ?: ''
    """
    mkdir -p tmp
    mmseqs createdb ${faa} db > /dev/null
    mmseqs cluster db clu tmp --threads ${task.cpus} ${args} > /dev/null
    mmseqs createtsv db db clu ${gene}.clusters.tsv > /dev/null
    mmseqs createsubdb clu db rep > /dev/null
    mmseqs convert2fasta rep ${gene}.representatives.faa > /dev/null

    cp ${gene}.representatives.faa ${gene}.derep.faa

    # Add back any outgroup label that clustering dropped
    if [ -s ${outgroup} ]; then
        grep '^>' ${gene}.representatives.faa | sed 's/^>//' | awk '{print \$1}' > present.txt
        awk 'NR==FNR { want[\$1]; next }
             /^>/    { name=substr(\$1,2); keep=(name in want) }
             keep' ${outgroup} ${faa} > protected.faa || true
        awk 'NR==FNR { have[\$1]; next }
             /^>/    { name=substr(\$1,2); keep=!(name in have) }
             keep' present.txt protected.faa >> ${gene}.derep.faa || true
    fi

    n_in=\$(grep -c '^>' ${faa} || echo 0)
    n_out=\$(grep -c '^>' ${gene}.derep.faa || echo 0)
    n_clu=\$(cut -f1 ${gene}.clusters.tsv | sort -u | wc -l)
    {
        printf "gene\tsequences_in\tclusters\tsequences_kept\tidentity\tcoverage\n"
        printf "%s\t%s\t%s\t%s\t%s\t%s\n" "${gene}" "\$n_in" "\$n_clu" "\$n_out" "${params.derep_id}" "${params.derep_cov}"
    } > ${gene}.derep_summary.tsv

    rm -rf tmp db* clu* rep*
    """

    stub:
    """
    touch ${gene}.derep.faa ${gene}.clusters.tsv ${gene}.derep_summary.tsv
    """
}
