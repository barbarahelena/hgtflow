nextflow.enable.types = true

// hmmsearch reads one HMM file holding several profiles and reports each separately,
// so the panel is concatenated once and reused by every chunk of the search.
process CONCAT_HMMS {
    label 'process_single'

    container "docker://quay.io/biocontainers/hmmer:3.4--h7d74f8d_5"

    input:
    hmms: Iterable<Path>

    output:
    file('panel.hmm')

    topic:
    tuple(task.process, 'hmmer', eval('hmmsearch -h | grep -m1 "^# HMMER" | sed "s/^# HMMER //;s/ .*//"')) >> 'versions'

    script:
    """
    cat ${hmms.join(' ')} > panel.hmm
    grep -c '^NAME' panel.hmm >&2
    """

    stub:
    """
    touch panel.hmm
    """
}

// Choose which GTDB representative genomes to search. Searching all ~113k species
// representatives is wasteful for a pilot, so by default one representative per genus
// is taken, plus every reference a passing HELIUS bin was placed on: those tips have
// to be in the tree the family is reconciled against.
process SELECT_GTDB_REPS {
    label 'process_single'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    taxonomy: Iterable<Path>
    protein_index: Path
    genomes: Path
    rank: String

    output:
    record(
        accessions: file('gtdb_selected.tsv'),
        chunks: files('chunk_*.txt').toSorted { a, b -> a.name <=> b.name },
        summary: file('gtdb_selection_summary.tsv')
    )

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    """
    select_gtdb_reps.py \\
        --taxonomy ${taxonomy.join(' ')} \\
        --protein-index ${protein_index} \\
        --genomes ${genomes} \\
        --rank ${rank} \\
        --chunk-size 400 \\
        --out gtdb_selected.tsv \\
        --out-summary gtdb_selection_summary.tsv \\
        --chunk-prefix chunk_
    """

    stub:
    """
    touch gtdb_selected.tsv gtdb_selection_summary.tsv chunk_0001.txt
    """
}

// Search one chunk of GTDB genomes with every gene HMM at once.
//
// The thresholds come from the HMMs themselves: every osmo_refdb profile carries a GA
// line holding the calibrated cutoff from hmms/cutoff_manifest.tsv, so --cut_ga
// reproduces osmotool's own calls. --hmm_bitscore <number> overrides it for all genes.
process HMMSEARCH_GTDB {
    tag "chunk ${chunk.baseName}"
    label 'process_medium'

    container "docker://quay.io/biocontainers/hmmer:3.4--h7d74f8d_5"

    input:
    chunk: Path
    hmm: Path

    output:
    record(
        domtbl: file('*.domtbl.gz'),
        faa: file('*.chunk.faa.gz')
    )

    topic:
    tuple(task.process, 'hmmer', eval('hmmsearch -h | grep -m1 "^# HMMER" | sed "s/^# HMMER //;s/ .*//"')) >> 'versions'

    script:
    def prefix = chunk.baseName
    def threshold = params.hmm_bitscore == 'db' ? '--cut_ga' : "-T ${params.hmm_bitscore} --domT ${params.hmm_bitscore}"
    """
    # Concatenate this chunk's genomes, rewriting headers to '<accession>|<protein_id>'
    # so every hit maps back to a genome.
    : > ${prefix}.chunk.faa
    while IFS=\$'\t' read -r acc path; do
        [ -n "\$acc" ] || continue
        case "\$path" in
            *.gz) zcat "\$path" ;;
            *)    cat  "\$path" ;;
        esac | awk -v acc="\$acc" '/^>/ {sub(/^>/,""); split(\$0,a," "); print ">" acc "|" a[1]; next} {print}'
    done < ${chunk} >> ${prefix}.chunk.faa

    hmmsearch \\
        --cpu ${task.cpus} \\
        ${threshold} \\
        --domtblout ${prefix}.domtbl \\
        -o /dev/null \\
        ${hmm} \\
        ${prefix}.chunk.faa

    gzip ${prefix}.domtbl
    gzip ${prefix}.chunk.faa
    """

    stub:
    def prefix = chunk.baseName
    """
    touch ${prefix}.domtbl && gzip ${prefix}.domtbl
    touch ${prefix}.chunk.faa && gzip ${prefix}.chunk.faa
    """
}

// Keep the best hit per protein per gene and write one FASTA of GTDB homologues per
// gene. The cutoff manifest is read only to record, per gene, how well the profile
// separated positives from negatives: a family calibrated on overlapping score
// distributions is one where paralogy is the likeliest cause of apparent transfer.
process COLLECT_GTDB_HITS {
    label 'process_medium'

    container "docker://quay.io/biocontainers/python:3.9--1"

    input:
    domtbl: Bag<Path>
    faa: Bag<Path>
    cutoffs: Path
    genes: String

    output:
    record(
        faa: files('*.gtdb.faa').toSorted { a, b -> a.name <=> b.name },
        hits: file('gtdb_hits.tsv'),
        summary: file('gtdb_hits_summary.tsv')
    )

    topic:
    tuple(task.process, 'python', eval('python3 --version | sed "s/^Python //"')) >> 'versions'

    script:
    """
    collect_gtdb_hits.py \\
        --domtbl ${domtbl.join(' ')} \\
        --faa ${faa.join(' ')} \\
        --cutoffs ${cutoffs} \\
        --genes ${genes} \\
        --out-dir . \\
        --out-hits gtdb_hits.tsv \\
        --out-summary gtdb_hits_summary.tsv
    """

    stub:
    """
    touch gtdb_hits.tsv gtdb_hits_summary.tsv
    for g in \$(echo ${genes} | tr ',' ' '); do touch \$g.gtdb.faa; done
    """
}
