#!/usr/bin/env python3
"""One row per gene family, gathering what each line of evidence said.

This does not produce a verdict. Each column is a separate line of evidence with its
own failure mode, and they are reported side by side so they can be read together:

  prevalence, phyla          how broadly the gene is distributed
  parsimony_gains, tauD      whether the trait is clade-wide or scattered
  p_AU                       whether the data reject a species-tree topology
  transfers                  reconciliation's count, the closest thing to an answer
  alignment_sites            columns the gene tree was inferred from. Below ~150 a
                             protein tree is weakly resolved whatever its size, and then
                             a p_AU that fails to reject the species tree means there was
                             no signal either way - not that the gene is vertical.
  calibration_status         how cleanly the profile separated true members from
                             paralogs. A family whose cutoff was calibrated on
                             overlapping score distributions can produce every other
                             signal in this table through paralogy alone.
  detector_class,            the detector's own verdict on its prevalence, from the
  prevalence_bias            project's gene_prevalence table. 'neither' /
                             'uninterpretable in either direction' means the count is
                             neither an upper nor a lower bound, so the distribution
                             this whole analysis rests on is not pinned down.
  multi_profile_hits         sequences that also passed another gene's profile

A gene is a transfer candidate when several of these agree and the family is clean.
Where calibration_status is not a clean separation, curate the family before believing
the rest of the row.
"""

import argparse
import csv
import os
import sys


def read_tsv(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_table(path):
    """Read a TSV, or a semicolon-separated CSV as R's write.csv2 writes one. The
    delimiter is taken from the header line, not the extension."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open(path) as fh:
        first = fh.readline()
    delimiter = ";" if first.count(";") > first.count("\t") else "\t"
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def decimal(value):
    """Parse a number written with either a decimal point or a decimal comma."""
    try:
        return float((value or "").strip().replace(",", "."))
    except ValueError:
        return float("nan")


def read_keyed(path):
    """A two-column metric/value table -> dict."""
    out = {}
    for row in read_tsv(path):
        keys = list(row.keys())
        if len(keys) >= 2:
            out[row[keys[0]]] = row[keys[1]]
    return out


def to_float(value, default=None):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--family-metadata", nargs="*", default=[])
    ap.add_argument("--trait-summary", nargs="*", default=[])
    ap.add_argument("--autest", nargs="*", default=[])
    ap.add_argument("--events", nargs="*", default=[])
    ap.add_argument("--species-tree-summary", nargs="*", default=[])
    ap.add_argument("--derep-summary", nargs="*", default=[])
    ap.add_argument("--gtdb-hits-summary", default=None)
    ap.add_argument("--gene-prevalence", default=None,
                    help="the project's gene_prevalence table (TSV, or a semicolon CSV "
                         "with decimal commas): detector_class, prevalence_bias and the "
                         "prevalence in the cohort itself")
    ap.add_argument("--composition", default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    genes = [g.strip() for g in args.genes.split(",") if g.strip()]

    def by_gene(paths, key="gene"):
        """Index rows of several single-family tables by their gene."""
        out = {}
        for path in paths:
            for row in read_tsv(path):
                gene = row.get(key)
                if gene:
                    out.setdefault(gene, []).append(row)
        return out

    trait = {g: rows[0] for g, rows in by_gene(args.trait_summary).items() if rows}
    events = {g: rows[0] for g, rows in by_gene(args.events).items() if rows}
    autest = by_gene(args.autest)
    derep = {g: rows[0] for g, rows in by_gene(args.derep_summary).items() if rows}
    gtdb_hits = {r["gene"]: r for r in read_tsv(args.gtdb_hits_summary)
                 if r.get("gene")}
    prevalence = {r["gene"]: r for r in read_table(args.gene_prevalence)
                  if r.get("gene")}

    # Family composition: counts per source, and how many phyla the hits span
    family = {}
    for path in args.family_metadata:
        rows = read_tsv(path)
        if not rows:
            continue
        gene = rows[0].get("gene", "")
        sources = {}
        phyla = set()
        genomes = set()
        for row in rows:
            sources[row.get("source", "")] = sources.get(row.get("source", ""), 0) + 1
            if row.get("phylum"):
                phyla.add(row["phylum"])
            if row.get("genome"):
                genomes.add(row["genome"])
        family[gene] = {"sources": sources, "phyla": len(phyla),
                        "genomes": len(genomes), "sequences": len(rows)}

    # Species-tree placement, read from each family's own summary
    placement = {}
    for path in args.species_tree_summary:
        keyed = read_keyed(path)
        gene = keyed.get("gene")
        if gene:
            placement[gene] = keyed

    # Composition: share of hits that look unlike their own genome
    comp_by_gene = {}
    for row in read_tsv(args.composition):
        gene = row.get("gene")
        if not gene:
            continue
        bucket = comp_by_gene.setdefault(gene, {"n": 0, "outlier": 0, "gc3": []})
        bucket["n"] += 1
        percentile = to_float(row.get("tetra_percentile"))
        if percentile is not None and percentile >= 0.95:
            bucket["outlier"] += 1
        gc3_diff = to_float(row.get("gc3_diff"))
        if gc3_diff is not None:
            bucket["gc3"].append(abs(gc3_diff))

    fields = [
        "gene", "calibration_status", "detector_class", "prevalence_bias",
        "cohort_bins_present", "cohort_prevalence", "cohort_species_present",
        "cutoff_bits", "multi_profile_hits",
        "family_sequences", "helius_sequences", "gtdb_sequences", "phyla_in_family",
        "genomes_in_family", "sequences_after_derep",
        "genomes_on_species_tree", "species_with_multiple_copies", "alignment_sites",
        "tips_scored", "tips_present", "prevalence",
        "parsimony_gains", "parsimony_losses", "consentrait_tauD", "positive_clades",
        "singleton_clades",
        "p_AU_species_tree_constrained", "deltaL_constrained", "autest_rejects_species_tree",
        "transfers", "duplications", "losses", "transfer_rate", "generax_source",
        "composition_hits", "composition_outliers", "composition_outlier_fraction",
        "mean_abs_gc3_diff",
    ]

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for gene in genes:
            row = {"gene": gene}

            cohort = prevalence.get(gene, {})
            row["detector_class"] = cohort.get("detector_class", "")
            row["prevalence_bias"] = cohort.get("prevalence_bias", "")
            row["cohort_bins_present"] = cohort.get("n_present", "")
            if cohort.get("prevalence"):
                row["cohort_prevalence"] = "%.4f" % decimal(cohort["prevalence"])
            row["cohort_species_present"] = cohort.get("n_species_present", "")

            hits = gtdb_hits.get(gene, {})
            row["calibration_status"] = hits.get("calibration_status", "")
            row["cutoff_bits"] = hits.get("cutoff_bits", "")
            row["multi_profile_hits"] = hits.get("also_passed_another_profile", "")

            fam = family.get(gene)
            if fam:
                row["family_sequences"] = fam["sequences"]
                row["helius_sequences"] = fam["sources"].get("helius", 0)
                row["gtdb_sequences"] = fam["sources"].get("gtdb", 0)
                row["phyla_in_family"] = fam["phyla"]
                row["genomes_in_family"] = fam["genomes"]

            if gene in derep:
                row["sequences_after_derep"] = derep[gene].get("sequences_kept", "")

            place = placement.get(gene, {})
            row["alignment_sites"] = place.get("alignment_sites", "")
            row["genomes_on_species_tree"] = place.get("genomes_in_species_tree", "")
            row["species_with_multiple_copies"] = place.get("species_with_multiple_copies", "")

            t = trait.get(gene, {})
            for src, dst in [("tips_scored", "tips_scored"),
                             ("tips_present", "tips_present"),
                             ("prevalence", "prevalence"),
                             ("parsimony_gains", "parsimony_gains"),
                             ("parsimony_losses", "parsimony_losses"),
                             ("consentrait_tauD", "consentrait_tauD"),
                             ("positive_clades", "positive_clades"),
                             ("singleton_clades", "singleton_clades")]:
                row[dst] = t.get(src, "")

            constrained = [r for r in autest.get(gene, [])
                           if r.get("tree") == "species_tree_constrained"]
            if constrained:
                p_au = to_float(constrained[0].get("p_AU"))
                row["p_AU_species_tree_constrained"] = constrained[0].get("p_AU", "")
                row["deltaL_constrained"] = constrained[0].get("deltaL", "")
                row["autest_rejects_species_tree"] = (
                    "" if p_au is None else ("true" if p_au < 0.05 else "false"))

            e = events.get(gene, {})
            row["transfers"] = e.get("transfers", "")
            row["duplications"] = e.get("duplications", "")
            row["losses"] = e.get("losses", "")
            row["transfer_rate"] = e.get("transfer_rate", "")
            row["generax_source"] = e.get("source", "")

            c = comp_by_gene.get(gene)
            if c and c["n"]:
                row["composition_hits"] = c["n"]
                row["composition_outliers"] = c["outlier"]
                row["composition_outlier_fraction"] = "%.4f" % (
                    c["outlier"] / float(c["n"]))
                if c["gc3"]:
                    row["mean_abs_gc3_diff"] = "%.4f" % (
                        sum(c["gc3"]) / float(len(c["gc3"])))

            writer.writerow(row)

    print("summary written for %d genes" % len(genes), file=sys.stderr)
    unclean = [g for g in genes
               if gtdb_hits.get(g, {}).get("calibration_status", "")
               and "clean" not in gtdb_hits[g]["calibration_status"]]
    if unclean:
        print("note: %s were calibrated on overlapping score distributions; curate "
              "those families before reading their transfer counts"
              % ", ".join(unclean), file=sys.stderr)
    thin = []
    for gene in genes:
        sites = to_float(placement.get(gene, {}).get("alignment_sites", ""))
        if sites is not None and 0 < sites < 150:
            thin.append("%s (%d)" % (gene, int(sites)))
    if thin:
        print("note: %s were inferred from under 150 alignment columns; those gene trees "
              "are weakly resolved, so read a non-significant p_AU as absence of signal "
              "rather than evidence of vertical inheritance"
              % ", ".join(thin), file=sys.stderr)
    if prevalence:
        missing = [g for g in genes if g not in prevalence]
        if missing:
            print("note: %s are absent from the gene_prevalence table; the detector may "
                  "have been withdrawn, or folded into a paralog group, in which case its "
                  "own prevalence is not interpretable on its own"
                  % ", ".join(missing), file=sys.stderr)
        blind = [g for g in genes
                 if prevalence.get(g, {}).get("detector_class") == "neither"]
        if blind:
            print("note: %s are 'uninterpretable in either direction': their prevalence "
                  "is neither an upper nor a lower bound, so read the gain/loss and "
                  "transfer counts as being about the detected set, not the true one"
                  % ", ".join(blind), file=sys.stderr)


if __name__ == "__main__":
    main()
