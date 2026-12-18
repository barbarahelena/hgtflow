# barbarahelena/hgtflow: output

```
<outdir>/
├── summary/
│   └── hgt_summary.tsv              one row per gene: start here
├── genomes/
│   ├── genomes.tsv                  every bin, its quality and its taxonomy
│   ├── genomes_pass_qc.txt          the bins the analysis is allowed to use
│   └── genomes_qc_summary.tsv       how many passed, how many are placed
├── hits/
│   ├── <gene>.helius.faa            protein of each hit, named <bin>|<protein_id>
│   ├── <gene>.helius.fna            its nucleotide sequence
│   └── helius_hits.tsv              coordinates, contig length, distance to contig end
├── gtdb_hits/
│   ├── <gene>.gtdb.faa              homologues in the searched GTDB genomes
│   ├── gtdb_hits.tsv                scores, and any second profile the protein passed
│   └── gtdb_hits_summary.tsv        per gene: homologues found, calibration status
├── select_gtdb_reps/
│   ├── gtdb_selected.tsv            which genomes were searched, and why
│   └── gtdb_selection_summary.tsv
├── families/<gene>/
│   ├── <gene>.family.faa            the family: HELIUS + GTDB + anchors + outgroup
│   ├── <gene>.family_metadata.tsv   every tree label mapped back to its source
│   ├── <gene>.outgroup.txt          labels the tree is rooted on
│   ├── derep/                       MMseqs2 representatives and cluster membership
│   ├── alignment/                   MAFFT alignment and the ClipKIT-trimmed version
│   ├── tree/                        IQ-TREE's tree, report and chosen model
│   ├── species_tree/                the pruned GTDB tree, mapping and presence table
│   ├── autest/                      the topology test
│   └── generax/                     the reconciliation
├── trait/
│   ├── gainloss/<gene>.trait_summary.tsv
│   ├── gainloss/<gene>.trait_clades.tsv    each trait-carrying clade and its depth
└── evidence/
    └── composition/composition.tsv  per hit: GC, GC3 and tetranucleotide vs its genome
```

## summary/hgt_summary.tsv

One row per gene family. Read `detector_class` and `calibration_status` first: where the
profile was not cleanly separated from its decoys, the family boundary is uncertain and
every other signal in the row can be produced by paralogy alone.

| Column | Meaning |
| --- | --- |
| `calibration_status`, `cutoff_bits` | from osmo_refdb's `cutoff_manifest.tsv` |
| `detector_class`, `prevalence_bias` | the detector's grade, from `--gene_prevalence`: `clean`, `absence_safe` (upper bound), `presence_safe` (lower bound), `specificity_untested`, or `neither` |
| `cohort_bins_present`, `cohort_prevalence`, `cohort_species_present` | the gene's prevalence in the cohort itself, as that table counted it — not the tips on this family's tree |
| `multi_profile_hits` | GTDB proteins that also passed another gene's profile |
| `family_sequences`, `helius_sequences`, `gtdb_sequences` | what the family is made of |
| `phyla_in_family`, `genomes_in_family` | its taxonomic spread |
| `sequences_after_derep` | what the tree was actually built from |
| `genomes_on_species_tree` | tips the family was reconciled against |
| `species_with_multiple_copies` | multi-copy species; many of these weaken the AU test |
| `alignment_sites` | columns the gene tree was inferred from. Under ~150 a protein tree is weakly resolved whatever its size, so a `p_AU` that fails to reject the species tree means no signal either way, not vertical inheritance |
| `tips_present`, `prevalence` | carriers among the genomes searched (GTDB backbone included, so this is not the cohort prevalence above) |
| `parsimony_gains`, `parsimony_losses` | fewest events explaining the pattern |
| `consentrait_tauD` | mean depth of the trait-carrying clades |
| `positive_clades`, `singleton_clades` | how scattered those clades are |
| `p_AU_species_tree_constrained` | AU test p-value for the constrained topology |
| `autest_rejects_species_tree` | that p-value below 0.05 |
| `transfers`, `duplications`, `losses` | GeneRax's counts |
| `generax_source` | which GeneRax file the counts were read from; `none` means nothing was read, so the zeros are not a result |
| `composition_outlier_fraction` | hits above the 95th percentile of their own genome's windows |
| `mean_abs_gc3_diff` | mean absolute GC3 difference from the bin's other genes |

### Reading a row

A gene is a transfer candidate when several signals agree: many shallow independent
gains, a low `consentrait_tauD`, the constrained topology rejected, a non-zero transfer
count, and ideally some composition outliers — **and** a clean calibration status.

A gene looks vertical when the trait sits in few deep clades, the constrained topology is
not rejected, and transfers are near zero.

Watch for the combination of a high `species_with_multiple_copies` and a rejected AU
test: that pattern is what paralogy produces, and the constraint tree assumes copies
within a species are each other's closest relatives. Trust the reconciliation over the
AU test there.

## genomes/genomes.tsv

One row per bin, joining the quality and taxonomy inputs. `pass_qc` says whether the
analysis may use the bin and `placed` whether GTDB-Tk found a reference for it; a bin
needs both to contribute. `closest_reference` is the GTDB genome the bin is attached to
on the species tree, so several bins sharing a reference collapse onto one tip.

`qc_source` records where `pass_qc` came from — `bin_annotation` for a curated table,
`thresholds` for the completeness/contamination filter. `pass_thresholds` is always what
the thresholds alone would say, so when a curated table is in charge the two columns can
be compared; `genomes_qc_summary.tsv` counts the disagreements.

`batch` and `participant_id` are provenance, carried through from the curated table. The
same species in many participants becomes many near-identical sequences in one family,
which is redundancy rather than evidence.

## hits/helius_hits.tsv

Coordinates of every hit, with `contig_length` and `distance_to_contig_end`. That last
column is what the mobile-element and synteny analyses will filter on: a hit near a
contig break has no visible neighbourhood, which is the blind spot a MAG assembly
creates. `internal_stops` flags a hit whose translation contains a stop, meaning a
truncated or frameshifted call.

## families/\<gene\>/\<gene\>.family_metadata.tsv

Maps every tree label to its original name, its source (`helius`, `gtdb`, `reference`,
`outgroup`), its genome and its lineage. Tree labels are made Newick-safe, so this table
is how a tip in a tree viewer is traced back to a bin or a GTDB accession. For `helius`
rows it also carries `batch` and `participant_id`: before reading a tight HELIUS clade as
a transfer, check whether it is one species sampled across many participants.

For `outgroup` rows the `genome` column holds the file the outgroup came from. Only a few
genes in osmo_refdb have a `decoy.faa`, built to sit just outside the family; the rest fall
back to `negative.clustered.faa`, the near-neighbour set the cutoff was calibrated against.
That set need not be a single sister group, so where it was used the root is provisional —
which matters for reading a transfer's direction, though GeneRax re-roots the gene tree
itself.

## families/\<gene\>/species_tree/

`<gene>.presence.tsv` rows every genome searched, with its copy number and lineage, so
absence means searched-and-not-found. `<gene>.mapping.link` is the gene-to-species map in
GeneRax format. `<gene>.constraint.newick` is the species tree expanded into gene labels,
which the AU test scores against.

## trait/gainloss/\<gene\>.trait_clades.tsv

Each clade that carries the trait, with its tip count and mean depth. A gene with many
one-tip clades is scattered; a gene with a few deep clades is inherited. This is the
detail behind `consentrait_tauD`.

## evidence/composition/composition.tsv

Per hit: its GC, its genome's GC, its GC3 against the mean GC3 of the other panel genes
called in the same bin, and the tetranucleotide distance from its genome with a
percentile from same-length random windows of that genome. The GC3 baseline is the
other genes rather than genome-wide GC because third positions are only defined in
frame; it is blank when the bin has fewer than three other calls.
