#!/usr/bin/env nextflow

nextflow.enable.types = true
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    barbarahelena/hgtflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Horizontal gene transfer of osmoadaptation genes: gene trees against the GTDB
    species tree, reconciliation, and independent evidence (mobile elements,
    composition, synteny).

    Github : https://github.com/barbarahelena/hgtflow
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { HGTFLOW } from './workflows/hgtflow'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMETERS
    Typed: command-line values are converted to these types at launch, and a wrong type
    or an undeclared (misspelled) parameter stops the run before it starts.
    Infrastructure params read by config files (outdir, publish_dir_mode, config_profile_*)
    are defined in nextflow.config. Keep defaults in sync with nextflow_schema.json.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

params {
    // --- Input: what osmoflow annotate produced -----------------------------
    coordinates: Path?            = null   // merged_gene_coordinates.tsv from osmoflow annotate
    bins: Path?                   = null   // directory of bin FASTAs the coordinates refer to
    mag_results: Path?            = null   // directory holding results_batch*/ (CheckM2 + GTDB-Tk), or use the two below
    checkm2: String?              = null   // glob of checkm2_summary.tsv files, overrides --mag_results
    gtdbtk: String?               = null   // glob of gtdbtk_summary.tsv files, overrides --mag_results
    // A curated per-bin table (bin_id;completeness;contamination;...;pass_qc). Given one,
    // its pass_qc decides which bins are used, instead of the thresholds below, and
    // participant_id is carried through. GTDB-Tk is still read, for the reference
    // accession each bin is grafted onto.
    bin_annotation: Path?         = null   // e.g. data/bin_annotation_merged.csv
    // The project's gene_prevalence table. Only reported, never used to filter: its
    // detector_class/prevalence_bias say whether a gene's prevalence is interpretable,
    // which gates how the transfer counts may be read.
    gene_prevalence: Path?        = null   // e.g. data/gene_prevalence.csv

    // --- Reference data -----------------------------------------------------
    osmo_db: Path?                = null   // unpacked osmo_refdb release (v11+): hmms/, alignments/, refs/
    gtdb: Path?                   = null   // GTDB reference directory from scripts/download_gtdb.sh

    // --- Which gene families to test ----------------------------------------
    // Comma-separated. The default is the pilot: four patchy candidates and four
    // broad controls, chosen on the detector classes in gene_prevalence. Note that
    // mrpG and mscL have 91- and 111-position profiles, so their gene trees are
    // weakly resolved whatever their size (see docs/usage.md). Every name must match
    // an HMM in <osmo_db>/hmms.
    genes: String                 = 'kdpA,mrpG,opuCB,betL,murB,trkA,mscL,mazG'

    // --- Genome quality filter (MIMAG-style; bin contamination fakes transfer) ---
    min_completeness: Float       = 90.0f
    max_contamination: Float      = 5.0f
    // Analyses that need genomic context (mobile elements, synteny) are restricted
    // further: the hit must sit far enough from a contig end to see its neighbourhood.
    min_contig_margin: Integer     = 5000   // bp of contig required on each side of a hit

    // --- Family construction ------------------------------------------------
    // One GTDB genome per taxon at this rank forms the backbone that is searched.
    // r226 has 2,164 orders, 5,932 families, 29,405 genera: the rank sets both the
    // search cost and how finely a transfer can be located. 'order' is the pilot
    // setting; go finer once a gene looks worth the time.
    gtdb_rank: String             = 'order'  // domain|phylum|class|order|family|genus|species
    derep_id: Float               = 0.95f     // MMseqs2 clustering identity for the family
    derep_cov: Float              = 0.80f     // MMseqs2 coverage
    // Tree inference is superlinear in the number of tips, so this is what keeps the
    // run finite. 0 removes the cap. The curated anchors and outgroup are reserved
    // first; the rest is split between the HELIUS hits and the GTDB homologues, each
    // subsampled across phyla so breadth survives the cut.
    max_family_size: Integer      = 1500
    hmm_bitscore: String          = 'db'     // 'db' = per-gene cutoff from osmo_refdb, or a number applied to all genes

    // --- Phylogenetics ------------------------------------------------------
    iqtree_model: String?         = null     // fixed model; default lets ModelFinder choose
    iqtree_bootstrap: Integer     = 1000     // UFBoot replicates
    run_autest: Boolean           = true     // constrained vs unconstrained topology test
    run_generax: Boolean          = true     // DTL reconciliation
    generax_model: String         = 'UndatedDTL'
    run_gainloss: Boolean         = true     // PastML gain/loss on presence-absence
    run_consentrait: Boolean      = true     // phylogenetic signal of the trait

    // --- Independent evidence ----------------------------------------------
    run_mobile: Boolean           = false    // geNomad + ISEScan on hit-bearing contigs
    genomad_db: Path?             = null     // required when --run_mobile
    run_composition: Boolean      = true     // GC, GC3, tetranucleotide of gene vs host genome
    synteny_window: Integer       = 5        // genes each side of a hit for the neighbourhood comparison

    // --- Output -----------------------------------------------------------
    // Email notification is deliberately absent: nothing in this pipeline sends one,
    // and declaring the parameter would suggest otherwise.
    outdir: String?               = null
    publish_dir_mode: String      = 'copy'
    monochrome_logs: Boolean      = false
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ENTRY
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    main:

    // Required inputs, checked before anything is scheduled
    def missing = [
        params.coordinates ? '' : '--coordinates',
        params.bins        ? '' : '--bins',
        params.osmo_db     ? '' : '--osmo_db',
        params.gtdb        ? '' : '--gtdb',
        params.outdir      ? '' : '--outdir',
    ].findAll { option -> option != '' }
    if (missing) {
        error "Missing required parameter(s): ${missing.join(', ')}"
    }
    if (!params.checkm2 && !params.gtdbtk && !params.mag_results) {
        error "Give --mag_results (a directory with results_batch*/), or both --checkm2 and --gtdbtk as globs"
    }
    if (params.bin_annotation && !params.bin_annotation.exists()) {
        error "--bin_annotation does not exist: ${params.bin_annotation}"
    }
    if (params.gene_prevalence && !params.gene_prevalence.exists()) {
        error "--gene_prevalence does not exist: ${params.gene_prevalence}"
    }
    if (params.run_mobile && !params.genomad_db) {
        error "--run_mobile needs --genomad_db (geNomad database directory)"
    }

    // The params are already typed as Path, so they are passed straight through;
    // each is checked here so a wrong path fails at launch rather than mid-run.
    def required = [
        '--coordinates': params.coordinates,
        '--bins'       : params.bins,
        '--osmo_db'    : params.osmo_db,
        '--gtdb'       : params.gtdb,
    ]
    required.each { option, path ->
        if (!path.exists()) {
            error "${option} does not exist: ${path}"
        }
    }

    HGTFLOW(
        params.coordinates,
        params.bins,
        params.osmo_db,
        params.gtdb,
    )
}
