nextflow.enable.types = true

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PREPARE_GENOMES   } from '../modules/local/prepare_genomes'
include { EXTRACT_HITS      } from '../modules/local/extract_hits'
include { MERGE_HITS        } from '../modules/local/extract_hits'
include { CONCAT_HMMS       } from '../modules/local/hmmsearch_gtdb'
include { SELECT_GTDB_REPS  } from '../modules/local/hmmsearch_gtdb'
include { HMMSEARCH_GTDB    } from '../modules/local/hmmsearch_gtdb'
include { COLLECT_GTDB_HITS } from '../modules/local/hmmsearch_gtdb'
include { COMBINE_FAMILY    } from '../modules/local/combine_family'
include { MMSEQS_DEREP      } from '../modules/local/mmseqs_derep'
include { MAFFT_ALIGN       } from '../modules/local/mafft_align'
include { CLIPKIT_TRIM      } from '../modules/local/clipkit_trim'
include { IQTREE_TREE       } from '../modules/local/iqtree_tree'
include { SPECIES_TREE      } from '../modules/local/species_tree'
include { IQTREE_AUTEST     } from '../modules/local/iqtree_autest'
include { GENERAX           } from '../modules/local/generax'
include { GENERAX_EVENTS    } from '../modules/local/generax'
include { GAINLOSS          } from '../modules/local/gainloss'
include { COMPOSITION       } from '../modules/local/composition'
include { MERGE_COMPOSITION } from '../modules/local/composition'
include { SUMMARISE         } from '../modules/local/summarise'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELPERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Find the CheckM2 or GTDB-Tk summaries: from an explicit glob, or from the layout an
// nf-core/mag run leaves behind. Both the summaries/<batch>/ layout used here and the
// raw results_batch*/ one are tried.
def resolveSummaries(explicit: String, magResults: String, leaf: String, option: String, required: Boolean) -> List<Path> {
    if (explicit) {
        def given = files(explicit).toSorted { a, b -> a.name <=> b.name }
        if (!given) {
            error "No files matched --${option}: ${explicit}"
        }
        return given
    }
    def found = files("${magResults}/summaries/*/${leaf}").toSorted { a, b -> a.name <=> b.name }
    if (!found) {
        found = files("${magResults}/*/${leaf}").toSorted { a, b -> a.name <=> b.name }
    }
    if (!found) {
        found = files("${magResults}/**/${leaf}").toSorted { a, b -> a.name <=> b.name }
    }
    if (!found && required) {
        error "No ${leaf} found under ${magResults}; pass --checkm2 and --gtdbtk as globs instead"
    }
    return found
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow HGTFLOW {

    take:
    coordinates: Path
    bins_dir: Path
    osmo_refdb: Path
    gtdb_dir: Path

    main:

    def genes = params.genes as String
    def gene_list = genes.tokenize(',').collect { g -> g.trim() }.findAll { g -> !g.isEmpty() }
    if (!gene_list) {
        error "--genes is empty"
    }

    //
    // Reference files that scripts/download_gtdb.sh put in place
    //
    def gtdb_trees = files("${gtdb_dir}/trees/*.tree").toSorted { a, b -> a.name <=> b.name }
    if (!gtdb_trees) {
        error "No GTDB trees under ${gtdb_dir}/trees - run scripts/download_gtdb.sh first"
    }
    def gtdb_taxonomy = files("${gtdb_dir}/taxonomy/*_taxonomy_*.tsv").toSorted { a, b -> a.name <=> b.name }
    if (!gtdb_taxonomy) {
        error "No GTDB taxonomy under ${gtdb_dir}/taxonomy - run scripts/download_gtdb.sh first"
    }
    def protein_index = file("${gtdb_dir}/proteins_aa/protein_index.tsv", checkIfExists: true)

    // The gene HMMs, and the manifest recording how each cutoff was calibrated
    def hmm_files = gene_list.collect { gene ->
        file("${osmo_refdb}/hmms/${gene}.hmm", checkIfExists: true)
    }
    def cutoff_manifest = file("${osmo_refdb}/hmms/cutoff_manifest.tsv", checkIfExists: true)

    //
    // MODULE: one genome table saying which bins may be used, and what they are.
    // Everything downstream consults it.
    //
    // With --bin_annotation the curated table decides; CheckM2 is then only a fallback
    // for bins it does not cover, so its summaries need not be present.
    //
    def mag_results = params.mag_results ? "${params.mag_results}" : ''
    def bin_annotation = params.bin_annotation
        ? [file(params.bin_annotation, checkIfExists: true)]
        : []
    // Carried straight to the summary: the detector's own verdict on whether its
    // prevalence can be read as an upper bound, a lower bound, or neither.
    def gene_prevalence = params.gene_prevalence
        ? [file(params.gene_prevalence, checkIfExists: true)]
        : []
    def ch_genomes = PREPARE_GENOMES(
        bin_annotation,
        resolveSummaries(params.checkm2 as String, mag_results, 'checkm2_summary.tsv', 'checkm2', !bin_annotation),
        resolveSummaries(params.gtdbtk as String, mag_results, 'gtdbtk_summary.tsv', 'gtdbtk', true),
        gtdb_taxonomy[0],
    )
    def ch_genome_table = ch_genomes.map { r -> r.table }

    //
    // Extract every hit from the bins, in chunks so the work spreads out. The bins are
    // collated before the channel is made, and each chunk is named after its first bin,
    // so the chunks are identical across resumed runs.
    //
    def bin_files = files("${bins_dir}/*.{fa,fna,fasta}").toSorted { a, b -> a.name <=> b.name }
    if (!bin_files) {
        error "No bin FASTAs under ${bins_dir}"
    }
    def ch_chunks = channel.fromList(
        bin_files.collate(250).collect { chunk ->
            record(id: chunk[0].baseName, bins: chunk)
        }
    )

    def ch_hits = EXTRACT_HITS(ch_chunks, coordinates, genes)

    // One file per gene, concatenated over the chunks. The per-gene files are kept
    // together rather than split into a channel: COMBINE_FAMILY is driven by the gene
    // list and picks the file it needs by name, which avoids pairing files by hand.
    def ch_merged = MERGE_HITS(
        ch_hits.flatMap { r -> r.faa }.collect(),
        ch_hits.flatMap { r -> r.fna }.collect(),
        ch_hits.map { r -> r.hits }.collect(),
        genes,
    )

    //
    // Search the selected GTDB representatives with every gene HMM at once
    //
    def ch_selection = SELECT_GTDB_REPS(
        gtdb_taxonomy,
        protein_index,
        ch_genome_table,
        params.gtdb_rank as String,
    )

    def ch_panel = CONCAT_HMMS(hmm_files)

    def ch_search = HMMSEARCH_GTDB(
        ch_selection.flatMap { r -> r.chunks },
        ch_panel,
    )

    def ch_gtdb = COLLECT_GTDB_HITS(
        ch_search.map { r -> r.domtbl }.collect(),
        ch_search.map { r -> r.faa }.collect(),
        cutoff_manifest,
        genes,
    )

    //
    // Build one family per gene: HELIUS hits, GTDB homologues, curated anchors, decoys
    //
    def ch_family = COMBINE_FAMILY(
        channel.fromList(gene_list),
        ch_merged.map { r -> r.faa },
        ch_gtdb.map { r -> r.faa },
        osmo_refdb,
        ch_genome_table,
        ch_selection.map { r -> r.accessions },
    )

    //
    // Dereplicate, align, trim, infer the gene tree
    //
    def ch_derep = MMSEQS_DEREP(ch_family)
    def ch_aligned = MAFFT_ALIGN(ch_derep)
    def ch_trimmed = CLIPKIT_TRIM(ch_aligned)
    def ch_tree = IQTREE_TREE(ch_trimmed)

    //
    // Place each family on the GTDB species tree
    //
    def ch_placed = SPECIES_TREE(
        ch_tree,
        gtdb_trees,
        ch_selection.map { r -> r.accessions },
    )

    //
    // Topology test, reconciliation, trait evolution. Each is optional, and an empty
    // list is passed to the summary when one is off, so the summary still runs.
    //
    def ch_autest = channel.empty().collect()
    if (params.run_autest) {
        ch_autest = IQTREE_AUTEST(ch_placed).map { r -> r.result }.collect()
    }

    def ch_events = channel.empty().collect()
    if (params.run_generax) {
        def ch_generax = GENERAX(ch_placed)
        ch_events = GENERAX_EVENTS(ch_generax).map { r -> r.events }.collect()
    }

    def ch_trait = channel.empty().collect()
    if (params.run_gainloss) {
        ch_trait = GAINLOSS(ch_placed).map { r -> r.summary }.collect()
    }

    //
    // Independent evidence: each hit's composition against its own genome
    //
    // When composition is off, COMPOSITION gets an empty channel and runs no tasks;
    // MERGE_COMPOSITION still writes a header-only table, so the summary has one file
    // to read either way and needs no special case.
    def ch_comp_chunks = params.run_composition ? ch_chunks : channel.empty()
    def ch_composition = MERGE_COMPOSITION(
        COMPOSITION(ch_comp_chunks, coordinates, genes).collect()
    )

    //
    // One row per gene, every line of evidence side by side
    //
    SUMMARISE(
        genes,
        ch_family.map { r -> r.metadata }.collect(),
        ch_derep.map { r -> r.summary }.collect(),
        ch_placed.map { r -> r.summary }.collect(),
        ch_trait,
        ch_autest,
        ch_events,
        ch_gtdb.map { r -> r.summary },
        ch_composition,
        gene_prevalence,
    )
}
