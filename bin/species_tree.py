#!/usr/bin/env python3
"""Place a gene family on the GTDB species tree and write what reconciliation needs.

Mapping rule
    gtdb      sequence -> its own genome accession
    helius    sequence -> the GTDB genome its bin was placed on (closest_reference)
    reference, outgroup -> no genome, so these leaves are pruned here

Several sequences may map to the same species tip: many HELIUS bins are placed on the
same reference genome, and a genome may carry more than one copy. That is expected, and
is what lets reconciliation call a duplication rather than a transfer.

The constraint tree for the AU test is the pruned species tree with every tip replaced
by a polytomy of the gene copies mapped to it. That encodes "the family follows the
species tree, with copies of one species kept together". It assumes copies within a
species are each other's closest relatives, which an ancient duplication would violate;
when a family has many multi-copy species, read the AU test with that in mind and lean
on the reconciliation instead.
"""

import argparse
import csv
import os
import sys

import dendropy


def bare(accession):
    for p in ("GB_", "RS_"):
        if accession.startswith(p):
            return accession[len(p):]
    return accession


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--gene-tree", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--gtdb-trees", nargs="+", required=True)
    ap.add_argument("--gtdb-selection", required=True)
    ap.add_argument("--alignment", default=None,
                    help="the trimmed alignment the gene tree was built from; its width "
                         "is reported, because a short one cannot resolve a tree")
    ap.add_argument("--out-species", required=True)
    ap.add_argument("--out-gene-tree", required=True)
    ap.add_argument("--out-mapping", required=True)
    ap.add_argument("--out-constraint", required=True)
    ap.add_argument("--out-presence", required=True)
    ap.add_argument("--out-summary", required=True)
    args = ap.parse_args()

    # --- metadata: label -> genome -------------------------------------------
    meta = {}
    with open(args.metadata) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            meta[row["label"]] = row

    # --- gene tree -------------------------------------------------------------
    gene_tree = dendropy.Tree.get(path=args.gene_tree, schema="newick",
                                  preserve_underscores=True,
                                  rooting="default-rooted")

    # --- which species tip each leaf belongs to ----------------------------------
    leaf_to_species = {}
    unmapped = []
    for leaf in gene_tree.leaf_node_iter():
        label = leaf.taxon.label if leaf.taxon else None
        if label is None:
            continue
        row = meta.get(label)
        if row is None:
            unmapped.append(label)
            continue
        source = row.get("source", "")
        if source == "gtdb":
            accession = bare(row.get("genome", ""))
        elif source == "helius":
            accession = bare(row.get("reference_genome", ""))
        else:
            accession = ""      # reference and outgroup: deliberately unmapped
        if accession:
            leaf_to_species[label] = accession
        else:
            unmapped.append(label)

    if not leaf_to_species:
        sys.exit("no leaf of the %s tree could be mapped to a GTDB genome" % args.gene)

    # --- GTDB species tree ----------------------------------------------------------
    # The bacterial and archaeal trees are separate; a family may span both, and two
    # trees cannot be reconciled against at once. The domain with more of the family
    # is used, and the other domain's sequences are reported as dropped.
    wanted = set(leaf_to_species.values())
    trees = {}
    for path in args.gtdb_trees:
        tree = dendropy.Tree.get(path=path, schema="newick",
                                 preserve_underscores=True,
                                 rooting="default-rooted")
        tips = {bare(t.label): t.label for t in tree.taxon_namespace if t.label}
        trees[path] = (tree, tips)

    best_path, best_overlap = None, -1
    for path, (_tree, tips) in trees.items():
        overlap = len(wanted & set(tips))
        if overlap > best_overlap:
            best_path, best_overlap = path, overlap
    if best_overlap <= 0:
        sys.exit("none of the family's genomes are tips of the GTDB trees given; "
                 "check that --gtdb-trees matches the release the bins were classified with")

    tree, tips = trees[best_path]
    present = wanted & set(tips)
    dropped_other_domain = sorted(wanted - present)

    # Prune to the genomes involved. retain_taxa_ns keeps the tree's own topology and
    # branch lengths, which is what reconciliation needs: these are the GTDB branch
    # lengths, not re-estimated ones.
    keep_labels = {tips[a] for a in present}
    keep_taxa = [t for t in tree.taxon_namespace if t.label in keep_labels]
    tree.retain_taxa(keep_taxa)
    tree.purge_taxon_namespace()

    # GeneRax wants a rooted, bifurcating species tree with named internal nodes absent.
    tree.resolve_polytomies(limit=2, update_bipartitions=True)
    tree.suppress_unifurcations()
    for node in tree.internal_nodes():
        node.label = None

    tree.write(path=args.out_species, schema="newick",
               suppress_rooting=True, unquoted_underscores=True,
               suppress_internal_node_labels=True)

    # --- gene tree pruned to the mappable leaves that survived -----------------------
    usable = {label: tips[acc] for label, acc in leaf_to_species.items()
              if acc in present}
    if len(usable) < 4:
        sys.exit("only %d leaves of the %s family map onto the pruned species tree; "
                 "too few to reconcile" % (len(usable), args.gene))

    keep_gene_taxa = [t for t in gene_tree.taxon_namespace
                      if t.label in usable]
    gene_tree.retain_taxa(keep_gene_taxa)
    gene_tree.purge_taxon_namespace()
    gene_tree.suppress_unifurcations()
    for node in gene_tree.internal_nodes():
        node.label = None          # UFBoot values confuse GeneRax's newick reader
    gene_tree.write(path=args.out_gene_tree, schema="newick",
                    suppress_rooting=True, unquoted_underscores=True,
                    suppress_internal_node_labels=True)

    # --- mapping, GeneRax format: 'species:gene1;gene2' -------------------------------
    by_species = {}
    for label, species_label in usable.items():
        by_species.setdefault(species_label, []).append(label)
    with open(args.out_mapping, "w") as fh:
        for species_label in sorted(by_species):
            fh.write("%s:%s\n" % (species_label, ";".join(sorted(by_species[species_label]))))

    # --- constraint tree, in gene labels, for the AU test -------------------------------
    constraint = dendropy.Tree.get(path=args.out_species, schema="newick",
                                   preserve_underscores=True,
                                   rooting="default-rooted")
    for leaf in list(constraint.leaf_node_iter()):
        species_label = leaf.taxon.label if leaf.taxon else None
        copies = by_species.get(species_label, [])
        if not copies:
            continue
        if len(copies) == 1:
            leaf.taxon = constraint.taxon_namespace.require_taxon(label=copies[0])
        else:
            leaf.taxon = None
            for copy in sorted(copies):
                child = leaf.new_child(edge_length=0.0)
                child.taxon = constraint.taxon_namespace.require_taxon(label=copy)
    constraint.purge_taxon_namespace()
    constraint.write(path=args.out_constraint, schema="newick",
                     suppress_rooting=True, unquoted_underscores=True,
                     suppress_internal_node_labels=True,
                     suppress_edge_lengths=True)

    # --- presence/absence per species, for the trait analyses -----------------------------
    # Every genome searched is a row, so absence means searched-and-not-found rather
    # than not-looked-at. That distinction is what gain/loss rates are estimated from.
    selection = {}
    with open(args.gtdb_selection) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            selection[row["accession"]] = row
    copies_per_species = {}
    for label, acc in leaf_to_species.items():
        copies_per_species[acc] = copies_per_species.get(acc, 0) + 1

    with open(args.out_presence, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["accession", "tree_label", "in_species_tree", "copies",
                         "present", "phylum", "class", "order", "family", "genus",
                         "species"])
        for acc in sorted(selection):
            row = selection[acc]
            n = copies_per_species.get(acc, 0)
            writer.writerow([acc, tips.get(acc, ""),
                             "true" if acc in present else "false", n,
                             "1" if n else "0",
                             row.get("phylum", ""), row.get("class", ""),
                             row.get("order", ""), row.get("family", ""),
                             row.get("genus", ""), row.get("species", "")])

    multi_copy = sum(1 for v in by_species.values() if len(v) > 1)
    # How many columns the tree was actually inferred from. A gene tree from a hundred
    # columns is weakly resolved however many tips it has, and then "the gene tree does
    # not conflict with the species tree" means there was no signal either way, not that
    # the gene was inherited vertically. The number belongs next to the conflict tests.
    alignment_sites = 0
    if args.alignment and os.path.exists(args.alignment):
        with open(args.alignment) as fh:
            width, seen = 0, False
            for line in fh:
                if line.startswith(">"):
                    if seen:
                        break
                    seen = True
                elif seen:
                    width += len(line.strip())
            alignment_sites = width

    with open(args.out_summary, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write("gene\t%s\n" % args.gene)
        fh.write("species_tree_used\t%s\n" % os.path.basename(best_path))
        fh.write("gene_tree_leaves\t%d\n" % (len(leaf_to_species) + len(unmapped)))
        fh.write("leaves_mapped\t%d\n" % len(usable))
        fh.write("leaves_unmapped\t%d\n" % len(unmapped))
        fh.write("genomes_in_species_tree\t%d\n" % len(present))
        fh.write("genomes_dropped_other_domain\t%d\n" % len(dropped_other_domain))
        fh.write("species_with_multiple_copies\t%d\n" % multi_copy)
        fh.write("alignment_sites\t%s\n" % (alignment_sites if alignment_sites else ""))

    print("%s: %d leaves on %d species tips (%d multi-copy); %d leaves unmapped"
          % (args.gene, len(usable), len(present), multi_copy, len(unmapped)),
          file=sys.stderr)
    if dropped_other_domain:
        print("  %d genomes dropped: they are tips of the other domain's tree"
              % len(dropped_other_domain), file=sys.stderr)


if __name__ == "__main__":
    main()
