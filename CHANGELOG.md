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
  curated positives as anchors, and an outgroup for rooting: the decoy set where one
  exists (only betL and gor in v11), otherwise the curated negative set, with a warning
  that such a root is provisional. The outgroup's source is recorded in the metadata.
- `MMSEQS_DEREP`, `MAFFT_ALIGN`, `CLIPKIT_TRIM`, `IQTREE_TREE` — the tree.
- `SPECIES_TREE` — places the family on the pruned GTDB tree, writing the GeneRax mapping,
  an AU-test constraint tree, and a presence/absence table over every genome searched.
- `IQTREE_AUTEST` — species-tree-constrained topology against the ML topology.
- `GENERAX` / `GENERAX_EVENTS` — duplication-transfer-loss reconciliation and its counts.
- `GAINLOSS` — Fitch parsimony gains and losses, and consenTRAIT tauD.
- `COMPOSITION` — GC, GC3 and tetranucleotide of each hit against its own genome, with a
  percentile from same-length windows of that genome.
- `SUMMARISE` — one row per gene, every signal beside the profile's calibration status.
  With `--gene_prevalence` it also carries the detector's own grade — `detector_class` and
  `prevalence_bias` — and the gene's prevalence in the cohort, and warns when a gene is
  `neither` (its prevalence is neither an upper nor a lower bound) or absent from the
  table altogether, which is what happens to a subunit folded into a paralog group.
- `scripts/download_gtdb.sh` — fetches GTDB r226 on the staging partition. `STAGE=small`
  gets the trees, taxonomy and metadata in minutes; `STAGE=proteins` does the 94 GB
  archive, after checking there is room for it unpacked.

### Changed

- `--max_family_size` is implemented, where before it was declared and documented as
  advisory but wired to nothing — so a family grew to whatever the search returned, and a
  near-universal gene like murB produced a tree IQ-TREE could not finish. It is now a hard
  cap: anchors and outgroup reserved first, the rest split between the HELIUS hits and the
  GTDB homologues, each subsampled round-robin across groups rather than truncated. GTDB is
  grouped by phylum and HELIUS by species, matching where each side's redundancy sits. At
  the 1,500 default murB keeps all 204 GTDB phyla and 646 of 691 HELIUS species;
  truncation would have kept 3 phyla.
- `mscL` and `mazG` added to the default genes, as extra broad controls: one control can
  itself turn out to be mobile. Both are graded `neither` and were calibrated on
  overlapping distributions, which for a control is the tolerable direction of error — a
  vertical gene that looks slightly mobile sets a conservative bar.
- `SUMMARISE` reports `alignment_sites`, the number of columns the gene tree was inferred
  from, and warns below 150. This is a failure mode independent of the detector: `mrpG`
  (91 profile positions) and `mscL` (111) give weakly resolved trees whatever their size,
  so a non-significant AU test there is absence of signal, not evidence of vertical
  inheritance.
- Default `--gtdb_rank` is now `order` (2,164 taxa) rather than `genus` (29,405). Genus
  rank makes the pilot a multi-week run for no gain at this stage; order rank still
  separates a long-range jump from vertical inheritance.

- Default `--genes` is now `kdpA,mrpG,opuCB,betL,murB,trkA`. `murB` replaces `gor` as the
  vertical control: `gor` is in 125 of the 5,496 passing bins and graded `neither`, while
  `murB` is in 94.2% of them with an unbiased detector. `mrpG` is added as the pilot's
  best-posed question — patchy (8.8% of bins, 5.4% of species) *and* cleanly detected, so
  a scattered distribution cannot be blamed on paralogy. `opuAA` was dropped.

### Known limitations

- Mobile-element context, synteny, identity-against-marker-identity, and maximum-likelihood
  gain/loss rates are not implemented. `--run_mobile` and `--synteny_window` are reserved
  for them and currently do nothing.
- The AU-test constraint tree assumes gene copies within a species are each other's closest
  relatives. An ancient duplication violates that; read the reconciliation instead when a
  family has many multi-copy species.
- Fitch parsimony gives a lower bound on the number of events, not a rate.
- `opuCB` is in the default genes but the current `gene_prevalence.csv` folds it, `opuAB`
  and `opuBB` into one `opu_permease` group: the subunit models cannot be told apart, so a
  tree can be built for `opuCB` but its own prevalence is not a separate fact.
- `ktrB`, `ktrD`, `trkH`, `mrpC` and `mrpD` have HMMs but no row in the prevalence table,
  so nothing says what a count for them would mean.
