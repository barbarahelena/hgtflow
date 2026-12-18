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

About 95 GB, mostly the protein representatives, unpacking to roughly 300 GB more. The job
runs on Snellius's `staging` partition because compute nodes have no outbound internet. It
is safe to resubmit: parts already fetched are skipped, and partial downloads resume.

The two halves cost very differently, so `STAGE` splits them:

| `STAGE` | What | Cost |
| --- | --- | --- |
| `small` | trees, taxonomy, metadata, marker MSA | ~0.6 GB, minutes |
| `proteins` | protein reps: fetch, md5-verify, unpack, index | ~94 GB, hours |
| `all` | both, in that order | the default |

```bash
STAGE=small    sbatch scripts/download_gtdb.sh   # enough to start building families
STAGE=proteins sbatch scripts/download_gtdb.sh   # the long one
```

Before the protein stage the script checks there are ~420 GB free at the destination,
because finding that out after six hours of downloading is the expensive way to find it
out.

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
| `--bin_annotation` | — | a curated per-bin table whose `pass_qc` decides which bins are used |
| `--gene_prevalence` | — | the project's `gene_prevalence.csv`; reported in the summary, never used to filter |
| `--osmo_db` | required | unpacked osmo_refdb release, v11 or later |
| `--gtdb` | required | the directory `scripts/download_gtdb.sh` built |

Either `--mag_results`, or both `--checkm2` and `--gtdbtk`. GTDB-Tk is needed in every
case: it is the only source of the reference accession a bin is grafted onto, without
which the bin cannot be placed on the species tree.

### Which genes

| Parameter | Default | Description |
| --- | --- | --- |
| `--genes` | `kdpA,mrpG,opuCB,betL,murB,trkA,mscL,mazG` | comma-separated; each needs an HMM in `<osmo_db>/hmms` |

The default is a pilot: four patchy candidates and four broad controls. Controls matter —
without genes you expect to be vertical, there is nothing to judge a transfer count
against, and more than one is worth having, because any single control may turn out to
have been transferred itself.

Breadth is the obvious way to pick candidates and the wrong way to pick them alone,
because a detector that cannot tell a gene from its paralogs produces breadth by itself.
`gene_prevalence.csv` grades each detector, and that grade decides how far a row in the
summary can be read:

| class | what it means for a transfer count |
| --- | --- |
| `clean` | prevalence is unbiased; the count is about the gene |
| `absence_safe` | prevalence is an upper bound, paralogs inflate it; a scattered pattern may be paralogy |
| `presence_safe` | prevalence is a lower bound, true carriers are missed; absences are not evidence of loss |
| `specificity_untested` | recall is known, specificity is not; false positives are unquantified |
| `neither` | neither bound holds; the count describes the detected set, not the gene |

Over the 5,496 bins that pass QC:

`sites` below is the HMM's profile length, which bounds how many alignment columns the
gene tree can be inferred from — see the note after the table.

| gene | bins | of 5,496 | species | sites | class | role in the pilot |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| `murB` | 5,175 | 94.2% | 691 | 257 | `clean` | the control: near-universal, unbiased detector |
| `mscL` | 4,422 | 80.5% | 532 | **111** | `neither` | broad control; too short to resolve a tree |
| `trkA` | 3,908 | 71.1% | 461 | 432 | `neither` | broad control, well-sized alignment |
| `mazG` | 3,882 | 70.6% | 471 | 245 | `neither` | broad control |
| `kdpA` | 908 | 16.5% | 131 | 540 | `specificity_untested` | broad but patchy — headline candidate |
| `mrpG` | 485 | 8.8% | 39 | **91** | `clean` | cleanest detector, shortest alignment |
| `opuCB` | 426 | 7.8% | — | 209 | (in `opu_permease`) | patchy; interpretable only as part of the group |
| `betL` | 65 | 1.2% | 21 | 480 | `absence_safe` | patchy, and ~31% of hits may be paralogs |

**A short alignment is its own failure mode, separate from the detector.** A protein tree
built from ~100 columns is weakly resolved however many tips it has: branch support stays
low, and the AU test fails to reject anything because the likelihood surface is flat. Read
a non-significant `p_AU` there as *no signal either way*, not as evidence of vertical
inheritance. `SUMMARISE` reports `alignment_sites` and warns below 150 columns.

That cuts both ways in this set. `mrpG` has the cleanest detector of any patchy gene, which
is why it is here — but at 91 positions its gene tree will be the least resolved of the
eight, so the reconciliation will carry more weight than the topology test. `mscL` has the
same problem as a control. `trkA` (432) and `mazG` (245) are the controls whose trees can
actually be resolved, and `kdpA` (540) is the candidate best placed to give a clear answer.

Three further notes on this set:

- **`murB` replaced `gor` as the control.** `gor` is in 125 bins (2.3%) and is `neither` —
  too rare and too uncertain to show what a vertical gene looks like. `murB` is in 94.2% of
  bins and 96% of species with an unbiased detector.
- **`mscL` and `mazG` are extra controls, not clean ones.** Both are graded `neither` and
  both were calibrated on overlapping score distributions, so paralogy could inflate their
  families and hence their apparent transfers. For a control that is the tolerable
  direction of error: a vertical gene that *looks* slightly mobile sets a conservative bar
  for the candidates.
- **`opuAA` was dropped and `opuCB` demoted.** The current `gene_prevalence.csv` folds
  `opuAB`, `opuBB` and `opuCB` into one `opu_permease` group (717 bins, 13.0%), because
  the individual subunit models cannot be told apart. `opuCB` stays in the pilot as a
  family to build a tree from, but its own prevalence is not a separate fact.

`ktrB`, `ktrD`, `trkH`, `mrpC` and `mrpD` are absent from the current prevalence table
altogether. Running them is possible — the HMMs exist — but nothing says what their
counts mean.

### Genome quality

| Parameter | Default | Description |
| --- | --- | --- |
| `--min_completeness` | `90.0` | completeness, per cent |
| `--max_contamination` | `5.0` | contamination, per cent |
| `--min_contig_margin` | `5000` | bp of contig needed each side of a hit for genomic-context analyses |

Loosening these admits more genomes and more false transfers; contamination in a bin is
indistinguishable from a gene in an unexpected lineage.

#### `--bin_annotation`, and what it overrides

Projects usually already have a per-bin table with their own definition of a usable bin.
Pass it with `--bin_annotation` and its `pass_qc` column is used verbatim instead of the
thresholds above, so the pipeline and the rest of the project cannot drift apart. The
table is read as a TSV or as a semicolon-separated CSV with decimal commas, as R's
`write.csv2` writes one. Columns used: `bin_id`, `completeness`, `contamination`,
`genome_size`, `gc_content`, `n_contigs`, the seven ranks, `batch`, `participant_id`,
`pass_qc`.

The thresholds are still applied, and reported in `genomes.tsv` as `pass_thresholds`, so
a disagreement is visible rather than silent. For the HELIUS table the two differ for 11
of 15,965 bins, all exactly on a boundary (completeness 90.00 or contamination 5.00):
`mimag_hq` is strict where the defaults here are inclusive.

`participant_id` is carried into each family's metadata. It is worth watching: the cohort
is paired and many participants carry the same species, so a clade of near-identical
HELIUS sequences can be one organism sampled repeatedly rather than anything about
transfer. `combine_family` prints how many participants and species each family spans.

### Family construction

| Parameter | Default | Description |
| --- | --- | --- |
| `--gtdb_rank` | `order` | GTDB backbone: one representative per taxon at this rank |
| `--max_family_size` | `1500` | hard cap on family size; `0` removes it |
| `--derep_id` | `0.95` | MMseqs2 clustering identity |
| `--derep_cov` | `0.80` | MMseqs2 coverage |
| `--hmm_bitscore` | `db` | `db` uses each profile's own GA cutoff; a number overrides it for all genes |

Leave `--hmm_bitscore` at `db` unless you are deliberately testing sensitivity. The GA
lines match `hmms/cutoff_manifest.tsv` exactly, so `db` reproduces osmotool's calls.

#### These two set the runtime

Tree inference is superlinear in the number of tips and everything else here is not, so
these two parameters decide whether a run takes a day or does not finish. `--gtdb_rank`
sets how many genomes are searched; `--max_family_size` bounds what reaches IQ-TREE.

| `--gtdb_rank` | GTDB r226 taxa | genomes searched |
| --- | ---: | ---: |
| `class` | 638 | ~640 |
| `order` | 2,164 | ~2,200 |
| `family` | 5,932 | ~5,900 |
| `genus` | 29,405 | ~29,000 |
| `species` | 143,614 | all reps |

`order` is the pilot default: it is enough to tell a long-range jump from vertical
inheritance, and a family built from it fits under the cap with room to spare. Go finer
once a gene looks worth the time — the finer rank is what localises a transfer to a
particular clade.

#### How the cap chooses what to keep

The cap is a **sample, not a filter**: a gene's prevalence and its gain/loss counts then
describe the genomes left in the family, not every genome searched. `COMBINE_FAMILY`
prints what it dropped.

The curated anchors and the outgroup are reserved first (and scaled down if the cap is
tighter than they are). What remains is split between the HELIUS hits and the GTDB
homologues, with each side handing back what it cannot use. Neither side is truncated —
both are subsampled round-robin across groups, so every group keeps one member before any
group keeps two, and the two sides are grouped where their redundancy actually sits:

- **GTDB, by phylum.** The backbone holds one genome per taxon at `--gtdb_rank`, so it is
  not redundant at that rank; what is unequal is how many such taxa each phylum has — 204
  phyla over 2,164 orders. Grouping by phylum keeps the one-order phylum in the tree, and
  a rare phylum carrying the gene is the observation this analysis exists to find.
- **HELIUS, by species.** The cohort is paired and many participants carry the same
  species, so the redundancy here is many sequences per species, which says nothing about
  transfer.

On murB — the worst case, near-universal — a 1,500 cap keeps 668 of 2,061 GTDB sequences
and 667 of 5,691 HELIUS hits, retaining **all 204 GTDB phyla** and **646 of 691 HELIUS
species**. Truncating the same list instead of sampling it would have kept 3 phyla.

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

## Resources and expected runtime

Almost everything here scales with the number of bins or genomes and parallelises across
SLURM, so it finishes in hours whatever the settings. Tree inference does not: it is
superlinear in the number of tips and runs one task per gene, so one broad family sets the
wall clock for the whole run.

For the HELIUS cohort — 15,616 bin FASTAs, 38 GB, 5,496 passing bins — at the defaults:

| Stage | Tasks | Resources | Rough wall clock |
| --- | ---: | --- | --- |
| `PREPARE_GENOMES` | 1 | 1 cpu | minutes |
| `EXTRACT_HITS` | 63 (250 bins each) | 1 cpu | ~20 min |
| `SELECT_GTDB_REPS` | 1 | 1 cpu | minutes |
| `HMMSEARCH_GTDB` | ~6 (400 genomes each) | 6 cpu | ~1 h |
| `COMPOSITION` | 63 | 2 cpu | ~10 min |
| `COMBINE_FAMILY` → `CLIPKIT_TRIM` | 4 per gene | 2–6 cpu | ~1 h |
| `IQTREE_TREE` | 1 per gene | 8 cpu, 24 h limit | **hours to a day** |
| `IQTREE_AUTEST` | 1 per gene | 8 cpu, 24 h limit | a second tree of the same size |
| `GENERAX` | 1 per gene | 6 cpu | hours |
| `GAINLOSS`, `SPECIES_TREE`, `SUMMARISE` | 1 per gene / 1 | 1–2 cpu | minutes |

Expect roughly **12–24 hours** for the six-gene pilot. The figures above the tree rows are
measured or close to it; the tree rows are extrapolations, so treat them as the order of
magnitude rather than a promise.

Two settings move that number, and nothing else does much:

- **`--gtdb_rank`** sets how many genomes are searched. At `genus` the search becomes ~74
  tasks instead of ~6, which is still fine — but the families it feeds become far larger,
  which is not.
- **`--max_family_size`** bounds what reaches IQ-TREE. Without it a near-universal gene
  builds a tree of tens of thousands of tips, which does not finish inside the 24 h limit
  or the 48 h retry. Raising the cap raises the wall clock faster than linearly.

`IQTREE_TREE` and `IQTREE_AUTEST` carry the `process_tree` label (8 CPUs, 24 GB, 24 h,
retrying once at double). If a family still times out, lower `--max_family_size` or
`--derep_id` rather than raising the limit: a tree of that size is usually not telling you
anything the smaller one would not.

Setting `--run_autest false` and `--run_generax false` roughly halves the run, at the cost
of the two strongest lines of evidence. Prefer shrinking the families.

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
