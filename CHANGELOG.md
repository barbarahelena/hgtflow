# barbarahelena/hgtflow: changelog

## v0.1.0

First version. Builds a gene family per osmoadaptation gene from the HELIUS bins and GTDB
representatives, infers a gene tree, places it on the GTDB species tree, and reports the
evidence for transfer side by side.

### Added

- `PREPARE_GENOMES` — builds one genome table saying which bins may be used and what they
  are. Quality and taxonomy come either from `--bin_annotation`, a curated per-bin table
  whose own `pass_qc` is then authoritative, or from the CheckM2 summaries filtered here;
  GTDB-Tk is read in both cases for the reference accession each bin is grafted onto. With
  a curated table the thresholds are still computed and reported as `pass_thresholds`, so a
  disagreement is visible rather than silent. `batch` and `participant_id` are carried
  through to each family's metadata, because the same species across many participants
  produces near-identical sequences that are redundancy, not evidence.
- `EXTRACT_HITS` / `MERGE_HITS` — re-cuts each hit out of its bin from osmoflow's
  coordinates, giving both nucleotide and protein sequence without calling genes again.
- `SELECT_GTDB_REPS`, `HMMSEARCH_GTDB`, `COLLECT_GTDB_HITS` — searches a GTDB backbone
  (one representative per genus by default) plus every reference a passing bin sits on,
  using each profile's own GA cutoff.
- `COMBINE_FAMILY` — assembles the family from HELIUS hits, GTDB homologues, osmo_refdb's
  curated positives as anchors, and its decoy set as an outgroup for rooting.
- `MMSEQS_DEREP`, `MAFFT_ALIGN`, `CLIPKIT_TRIM`, `IQTREE_TREE` — the tree.
- `SPECIES_TREE` — places the family on the pruned GTDB tree, writing the GeneRax mapping,
  an AU-test constraint tree, and a presence/absence table over every genome searched.
- `IQTREE_AUTEST` — species-tree-constrained topology against the ML topology.
- `GENERAX` / `GENERAX_EVENTS` — duplication-transfer-loss reconciliation and its counts.
- `GAINLOSS` — Fitch parsimony gains and losses, and consenTRAIT tauD.
- `COMPOSITION` — GC, GC3 and tetranucleotide of each hit against its own genome, with a
  percentile from same-length windows of that genome.
- `SUMMARISE` — one row per gene, every signal beside the profile's calibration status.
- `scripts/download_gtdb.sh` — fetches GTDB r226 on the staging partition.

### Known limitations

- Mobile-element context, synteny, identity-against-marker-identity, and maximum-likelihood
  gain/loss rates are not implemented. `--run_mobile` and `--synteny_window` are reserved
  for them and currently do nothing.
- The AU-test constraint tree assumes gene copies within a species are each other's closest
  relatives. An ancient duplication violates that; read the reconciliation instead when a
  family has many multi-copy species.
- Fitch parsimony gives a lower bound on the number of events, not a rate.
- `gor` is among the default genes but is a poor vertical control on these bins: it is in
  125 of the 5,496 that pass QC. `mscL` (4,422) or `trkA` (3,908) are better. See
  `docs/usage.md`.
