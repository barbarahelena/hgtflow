#!/usr/bin/env python3
"""Gain/loss parsimony and consenTRAIT depth for one gene's presence/absence pattern.

Input is the species tree the family was placed on and the presence table listing every
genome that was searched, so an absence means searched-and-not-found.

Fitch parsimony
    Two passes over the tree. The downward pass assigns each internal node the
    intersection of its children's state sets, or their union when the intersection is
    empty; the upward pass resolves the root and then each node, preferring its parent's
    state when that is allowed. Transitions along branches are then counted as gains
    (0 -> 1) and losses (1 -> 0). This is the fewest events consistent with the data.

consenTRAIT (Martiny et al. 2013, ISME J)
    A clade counts as carrying the trait when at least --consentrait-threshold of its
    tips are positive. Working down from the root, the shallowest such clades are taken,
    so a positive clade nested inside another is not counted twice. tauD is the mean,
    over those clades, of the mean root-to-tip branch-length distance within the clade.
    Singleton positives contribute their own terminal branch length, as in the original.

Reported together with the number of positive clades, which is the more robust of the
two numbers when branch lengths are uneven.
"""

import argparse
import csv
import sys

import dendropy


def read_presence(path):
    """tree_label -> 0/1, for the genomes that are tips of the species tree."""
    states = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("in_species_tree") != "true":
                continue
            label = row.get("tree_label") or row.get("accession")
            if not label:
                continue
            try:
                states[label] = 1 if int(row.get("present", "0")) else 0
            except ValueError:
                states[label] = 0
    return states


def fitch(tree, states):
    """Return (gains, losses, root_state, per-node resolved state)."""
    # --- downward pass: state sets -------------------------------------------
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            label = node.taxon.label if node.taxon else None
            value = states.get(label)
            node.state_set = {value} if value is not None else {0, 1}
        else:
            children = [c.state_set for c in node.child_node_iter()]
            if not children:
                node.state_set = {0, 1}
                continue
            intersection = set.intersection(*children)
            node.state_set = intersection if intersection else set.union(*children)

    # --- upward pass: resolve ------------------------------------------------
    gains = losses = 0
    for node in tree.preorder_node_iter():
        parent = node.parent_node
        if parent is None:
            # Root: prefer absence when both are equally parsimonious, so a trait
            # present in part of the tree is explained by gains rather than by a
            # universal ancestor followed by many losses.
            node.resolved = 0 if 0 in node.state_set else sorted(node.state_set)[0]
            continue
        if parent.resolved in node.state_set:
            node.resolved = parent.resolved
        else:
            node.resolved = sorted(node.state_set)[0]
        if parent.resolved == 0 and node.resolved == 1:
            gains += 1
        elif parent.resolved == 1 and node.resolved == 0:
            losses += 1

    root = tree.seed_node
    return gains, losses, root.resolved


def mean_tip_depth(node):
    """Mean root-to-tip distance inside a clade, measured from the clade's own base.
    For a single tip that is its terminal branch length."""
    depths = []

    def walk(n, acc):
        length = n.edge_length or 0.0
        acc = acc + length
        if n.is_leaf():
            depths.append(acc)
        else:
            for child in n.child_node_iter():
                walk(child, acc)

    if node.is_leaf():
        return node.edge_length or 0.0
    for child in node.child_node_iter():
        walk(child, 0.0)
    return sum(depths) / len(depths) if depths else 0.0


def consentrait(tree, states, threshold):
    """Return (tauD, clades) where clades is a list of dicts."""
    clades = []

    def positive_fraction(node):
        tips = [n for n in node.leaf_iter()]
        known = [states.get(n.taxon.label) for n in tips
                 if n.taxon and states.get(n.taxon.label) is not None]
        if not known:
            return 0.0, 0, 0
        return sum(known) / float(len(known)), sum(known), len(known)

    def walk(node):
        fraction, n_pos, n_known = positive_fraction(node)
        if n_known and fraction >= threshold and n_pos > 0:
            clades.append({
                "n_tips": n_known,
                "n_positive": n_pos,
                "fraction_positive": fraction,
                "depth": mean_tip_depth(node),
                "tips": ";".join(sorted(n.taxon.label for n in node.leaf_iter()
                                        if n.taxon))[:2000],
            })
            return          # do not descend: nested clades are part of this one
        for child in node.child_node_iter():
            walk(child)

    walk(tree.seed_node)
    tau = sum(c["depth"] for c in clades) / len(clades) if clades else 0.0
    return tau, clades


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--presence", required=True)
    ap.add_argument("--consentrait-threshold", type=float, default=0.9)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-clades", required=True)
    args = ap.parse_args()

    states = read_presence(args.presence)
    if not states:
        sys.exit("no genomes in %s are tips of the species tree" % args.presence)

    tree = dendropy.Tree.get(path=args.tree, schema="newick",
                             preserve_underscores=True,
                             rooting="default-rooted")

    tips = [n.taxon.label for n in tree.leaf_node_iter() if n.taxon]
    scored = [t for t in tips if t in states]
    n_present = sum(states[t] for t in scored)

    gains, losses, root_state = fitch(tree, states)
    tau, clades = consentrait(tree, states, args.consentrait_threshold)

    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["gene", "tips_in_tree", "tips_scored", "tips_present",
                         "prevalence", "parsimony_gains", "parsimony_losses",
                         "root_state", "consentrait_tauD", "positive_clades",
                         "singleton_clades", "largest_clade_tips",
                         "gains_per_present_tip"])
        singletons = sum(1 for c in clades if c["n_tips"] == 1)
        largest = max((c["n_tips"] for c in clades), default=0)
        writer.writerow([
            args.gene, len(tips), len(scored), n_present,
            "%.4f" % (n_present / float(len(scored)) if scored else 0.0),
            gains, losses, root_state, "%.6f" % tau, len(clades), singletons,
            largest,
            "%.4f" % (gains / float(n_present) if n_present else 0.0),
        ])

    with open(args.out_clades, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["gene", "clade_index", "n_tips", "n_positive",
                         "fraction_positive", "mean_depth", "tips"])
        for i, c in enumerate(sorted(clades, key=lambda x: -x["n_tips"]), start=1):
            writer.writerow([args.gene, i, c["n_tips"], c["n_positive"],
                             "%.4f" % c["fraction_positive"], "%.6f" % c["depth"],
                             c["tips"]])

    print("%s: %d/%d genomes carry it; %d gains, %d losses (parsimony); "
          "tauD %.4f over %d clades"
          % (args.gene, n_present, len(scored), gains, losses, tau, len(clades)),
          file=sys.stderr)


if __name__ == "__main__":
    main()
