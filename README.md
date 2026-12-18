# barbarahelena/hgtflow

Test osmoadaptation genes for horizontal gene transfer: gene trees against the GTDB
species tree, duplication-transfer-loss reconciliation, and independent evidence.

hgtflow picks up where [osmoflow](https://github.com/barbarahelena/osmoflow) `annotate`
leaves off. It takes the gene coordinates osmoflow wrote for each bin and asks, per gene
family, whether the pattern across genomes is better explained by vertical inheritance
or by transfer.

## What it does

```
osmoflow annotate                 CheckM2 + GTDB-Tk                GTDB r226
  merged_gene_coordinates.tsv       summaries                        trees, taxonomy,
         │                              │                            protein reps
         └──────────────┬───────────────┘                                 │
                        ▼                                                 │
                 PREPARE_GENOMES  ── which bins may be used ──────────────┤
                        │           (completeness, contamination,         │
                        │            and a reference to hang off)         │
                        ▼                                                 ▼
                  EXTRACT_HITS                                     SELECT_GTDB_REPS
            nucleotide + protein per hit                     one genome per genus, plus
                        │                                    every reference a bin sits on
                        │                                             │
                        │                                      HMMSEARCH_GTDB
                        │                                      (profiles' own GA cutoffs)
                        └──────────────┬──────────────────────────────┘
                                       ▼
                               COMBINE_FAMILY
                   HELIUS hits + GTDB homologues + curated anchors + decoy outgroup
                                       │
                     MMSEQS_DEREP → MAFFT → ClipKIT → IQ-TREE 2
                                       │
                                 SPECIES_TREE
                        family placed on the pruned GTDB tree
                                       │
              ┌────────────────────────┼────────────────────────┐
              ▼                        ▼                        ▼
        IQTREE_AUTEST              GENERAX                   GAINLOSS
   species-tree topology      transfers, duplications,   parsimony gains/losses
   rejected or not            losses per family          and consenTRAIT tauD
              └────────────────────────┼────────────────────────┘
                                       ▼
                                   SUMMARISE
                        one row per gene, every signal side by side
                                       ▲
                                 COMPOSITION
                        GC, GC3 and tetranucleotide of each hit
                            against its own genome
```

## Reading the output

`summary/hgt_summary.tsv` has one row per gene family. No column is a verdict; each is
a separate line of evidence with its own failure mode:

| Column | Says | Fails when |
| --- | --- | --- |
| `parsimony_gains`, `consentrait_tauD` | whether the trait is clade-wide or scattered | branch lengths are uneven; parsimony undercounts a gene that is also often lost |
| `p_AU_species_tree_constrained` | whether the data reject a species-tree topology | paralogy, incomplete lineage sorting and poor alignment all reject it too |
| `transfers` | reconciliation's count | depends on the species tree being right for these taxa |
| `composition_outlier_fraction` | hits that look unlike their own genome | an old transfer has ameliorated; a similar donor leaves no trace |
| `calibration_status` | how cleanly the HMM separated members from paralogs | **read this first** |

`calibration_status` comes from osmo_refdb's own `cutoff_manifest.tsv`. Where it is not
a clean separation, the family boundary is uncertain, and every other signal in the row
can be produced by paralogy alone. Those families need curating before their transfer
counts mean anything. `multi_profile_hits` counts sequences that also passed a second
gene's profile, which is the direct measure of that risk.

## Quick start

```bash
# 1. Reference data, once (~95 GB; runs on the staging partition, which has internet)
sbatch scripts/download_gtdb.sh

# 2. The pilot panel
nextflow run barbarahelena/hgtflow \
    --coordinates .../results_osmoflow_annotate/annotate/merged_gene_coordinates.tsv \
    --bins        .../data/bins \
    --mag_results .../mag_results \
    --osmo_db     /projects/0/prjs1784/data/osmo_refdb/releases/v11 \
    --gtdb        /projects/0/prjs1784/data/gtdb/r226 \
    --genes       kdpA,mrpG,opuCB,betL,murB,trkA,mscL,mazG \
    --outdir      results_hgtflow \
    -profile      snellius
```

See [docs/usage.md](docs/usage.md) for every parameter and
[docs/output.md](docs/output.md) for the files produced.

## Choices worth knowing about

**Only quality-filtered bins contribute sequences.** Bin contamination invents transfer:
a contig from another organism in the bin looks exactly like a gene in the wrong place.
The default filter is ≥90% complete and ≤5% contaminated (`--min_completeness`,
`--max_contamination`). Of the 15,965 HELIUS bins, 5,507 pass, and 5,489 of those are
placed on a GTDB reference.

**Thresholds come from the HMMs.** Every osmo_refdb profile carries a `GA` line holding
its calibrated cutoff, so `hmmsearch --cut_ga` reproduces osmotool's own calls rather
than inventing a new threshold.

**The GTDB backbone is subsampled by default.** `--gtdb_rank order` searches one
representative per order — 2,164 in r226, against 29,405 genera and 143,614 species —
which is what makes a pilot affordable. Every reference a passing bin was placed on is
added regardless, because those tips have to exist for the bins to attach to. Go finer
once a gene looks worth it; `--gtdb_rank species` is the full set.

**Families are capped, by sampling rather than truncation.** Tree inference is
superlinear in the number of tips, so `--max_family_size` bounds what reaches IQ-TREE —
without it a near-universal gene like murB builds a tree that never finishes. Both the
HELIUS hits and the GTDB homologues are subsampled round-robin across groups, so every
group keeps one member before any keeps two: GTDB grouped by phylum, because a rare
phylum carrying the gene is the whole point, and HELIUS by species, because its
redundancy is many participants carrying the same organism. The cap is a sample, not a
filter: prevalence and gain/loss counts then describe the family, not every genome
searched.

**Trees are rooted on a decoy family, or failing that a negative set.** osmo_refdb
calibrated each profile against a decoy set, and a sample of it is included as an
outgroup. Reconciliation needs an orientation, and a decoy the profile was explicitly
tested against beats a guess. Only a few genes have one; the rest fall back to the
curated negative set, which roots the tree less firmly, and say so.

**Absence means searched-and-not-found.** The presence/absence table rows every genome
that was searched, not only the carriers, which is what gain and loss rates are
estimated from.

## Status

Version 0.1.0. The Python steps are tested against the HELIUS data; coordinate
extraction, the genome-table join and the trait statistics were each checked on real
input. The phylogenetic steps have been run only as stubs so far, because they need the
GTDB download to finish.

Not yet implemented, and documented as absent rather than silently missing:

- **Mobile-element context** (geNomad, ISEScan, IntegronFinder). The hit coordinates and
  the contig margin needed for it are already recorded (`distance_to_contig_end`), so
  this is the next piece.
- **Synteny** across bins of the same species.
- **Identity against marker identity**, to find near-identical genes in distant genera.
- **Maximum-likelihood gain/loss rates** (PastML, Count). Fitch parsimony and consenTRAIT
  stand in; parsimony is a lower bound on the number of events, not a rate.

## Credits

Written for the HELIUS metagenome analysis by Barbara Verhaar
([@barbarahelena](https://github.com/barbarahelena)). See
[CITATIONS.md](CITATIONS.md) for the tools it depends on.
