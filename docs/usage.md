# barbarahelena/hgtflow: usage

## Before you start

hgtflow needs two things that take a while to prepare, and neither is downloaded for you
during a run.

### 1. osmoflow annotate output

The pipeline reads `merged_gene_coordinates.tsv` from an osmoflow `annotate` run, and the
bin FASTAs those coordinates refer to. It re-cuts each hit out of its bin rather than
calling genes again, so the coordinates and the FASTAs have to match: the `sample` column
must equal the bin FASTA's name without its extension.

### 2. GTDB

```bash
sbatch scripts/download_gtdb.sh
```

About 95 GB, mostly the protein representatives. The job runs on Snellius's `staging`
partition because compute nodes have no outbound internet. It is safe to resubmit: parts
already fetched are skipped, and partial downloads resume.

It fetches **r226**, which is the release GTDB-Tk used for the HELIUS bins
(`mag_results/summaries/batch*/nf_core_mag_software_mqc_versions.yml` records
`gtdb_db: r226`). Use a different release only if the bins were classified with it;
otherwise `closest_genome_reference` will name genomes that are not tips of the tree,
and the bins cannot be placed.

Set `WITH_NT=1` to also fetch the nucleotide representatives (another 133 GB). Nothing in
version 0.1.0 uses them; they are there for the identity analysis that is still to come.

## Running it

```bash
nextflow run barbarahelena/hgtflow \
    --coordinates .../annotate/merged_gene_coordinates.tsv \
    --bins        .../data/bins \
    --mag_results .../mag_results \
    --osmo_db     /projects/0/prjs1784/data/osmo_refdb/releases/v11 \
    --gtdb        /projects/0/prjs1784/data/gtdb/r226 \
    --outdir      results_hgtflow \
    -profile      snellius
```

On Snellius, launch it from a `sbatch` job like osmoflow's, so the head process survives
a disconnect. It submits its own tasks to SLURM.

### Checking the plumbing first

```bash
nextflow run barbarahelena/hgtflow -stub -profile apptainer,test \
    --coordinates ... --bins ... --mag_results ... --osmo_db ... --gtdb ... \
    --outdir results_stub
```

`-stub` runs every process with a placeholder command, so it checks that the inputs
resolve and the steps connect without doing any real work.

A container engine is still needed, even for `-stub`: each process reports its tool's
version, which means running the tool. On Snellius that rules out a stub run on a login
node, where user namespaces are disabled (`/proc/sys/user/max_user_namespaces` is 0) and
Apptainer cannot start. Submit it as a job, as with a real run.

## Parameters

### Input

| Parameter | Default | Description |
| --- | --- | --- |
| `--coordinates` | required | `merged_gene_coordinates.tsv` from osmoflow annotate |
| `--bins` | required | directory of bin FASTAs (`.fa`, `.fna`, `.fasta`) |
| `--mag_results` | — | directory holding the nf-core/mag batches; CheckM2 and GTDB-Tk summaries are found under it |
| `--checkm2` | — | glob of `checkm2_summary.tsv` files, instead of `--mag_results` |
| `--gtdbtk` | — | glob of `gtdbtk_summary.tsv` files, instead of `--mag_results` |
| `--osmo_db` | required | unpacked osmo_refdb release, v11 or later |
| `--gtdb` | required | the directory `scripts/download_gtdb.sh` built |

Either `--mag_results`, or both `--checkm2` and `--gtdbtk`.

### Which genes

| Parameter | Default | Description |
| --- | --- | --- |
| `--genes` | `kdpA,opuCB,opuAA,betL,trkA,gor` | comma-separated; each needs an HMM in `<osmo_db>/hmms` |

The default is a pilot: four patchy candidates and two broad controls. Controls matter —
without a gene you expect to be vertical, there is nothing to judge a transfer count
against. Across the HELIUS bins, `trkA` is in 8,749 bins and `mscL` in 9,239, so either
makes a good broad control; `gor` is in only 234, which makes it a weaker one than its
prevalence in osmo_refdb's reference panel suggests.

### Genome quality

| Parameter | Default | Description |
| --- | --- | --- |
| `--min_completeness` | `90.0` | CheckM2 completeness, per cent |
| `--max_contamination` | `5.0` | CheckM2 contamination, per cent |
| `--min_contig_margin` | `5000` | bp of contig needed each side of a hit for genomic-context analyses |

Loosening these admits more genomes and more false transfers; contamination in a bin is
indistinguishable from a gene in an unexpected lineage.

### Family construction

| Parameter | Default | Description |
| --- | --- | --- |
| `--gtdb_rank` | `genus` | GTDB backbone: one representative per `genus`, `family`, or all with `species` |
| `--derep_id` | `0.95` | MMseqs2 clustering identity |
| `--derep_cov` | `0.80` | MMseqs2 coverage |
| `--max_family_size` | `1500` | advisory cap on family size |
| `--hmm_bitscore` | `db` | `db` uses each profile's own GA cutoff; a number overrides it for all genes |

Leave `--hmm_bitscore` at `db` unless you are deliberately testing sensitivity. The GA
lines match `hmms/cutoff_manifest.tsv` exactly, so `db` reproduces osmotool's calls.

### Phylogenetics

| Parameter | Default | Description |
| --- | --- | --- |
| `--iqtree_model` | — | fixed model; by default ModelFinder chooses |
| `--iqtree_bootstrap` | `1000` | UFBoot replicates |
| `--run_autest` | `true` | species-tree topology test |
| `--run_generax` | `true` | DTL reconciliation |
| `--generax_model` | `UndatedDTL` | GeneRax reconciliation model |
| `--run_gainloss` | `true` | parsimony gains/losses and consenTRAIT |

### Independent evidence

| Parameter | Default | Description |
| --- | --- | --- |
| `--run_composition` | `true` | GC, GC3 and tetranucleotide of each hit against its genome |
| `--synteny_window` | `5` | genes each side of a hit; reserved for the synteny step |
| `--run_mobile` | `false` | reserved for geNomad and ISEScan, not implemented in 0.1.0 |

## Resources

The expensive steps are the HMM search over the GTDB representatives and tree inference.
The search is split into chunks of 400 genomes; with `--gtdb_rank genus` that is roughly
a dozen tasks. Tree inference scales with family size, not with the number of families,
so a single broad family such as `trkA` sets the wall clock. It carries the
`process_tree` label (8 CPUs, 24 h); raise it in a custom config if a family is very
large, or lower `--derep_id` to shrink the family first.

## Troubleshooting

**`No GTDB trees under .../trees`** — the download has not finished, or `--gtdb` points
somewhere other than the release directory the script wrote.

**`none of the family's genomes are tips of the GTDB trees given`** — the GTDB release
does not match the one GTDB-Tk used. Check `gtdb_db` in the mag run's versions file.

**`only N leaves ... map onto the pruned species tree`** — too few of the family's
sequences come from genomes on the tree. Usually a gene with very few hits, or a GTDB
backbone too sparse; try `--gtdb_rank family` or `species`.

**A family looks like transfer but `calibration_status` is not a clean separation** —
believe the warning before the result. Check `multi_profile_hits` and the family's
`*_metadata.tsv`, and curate the family before drawing a conclusion.
