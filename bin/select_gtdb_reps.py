#!/usr/bin/env python3
"""Choose the GTDB representative genomes to search, and split them into chunks.

Two sets are taken and merged:

  1. A backbone: one representative genome per taxon at --rank. At genus level that
     is roughly 5k genomes instead of 113k, which keeps the pilot affordable while
     still spanning the tree. Use --rank species for the full set.

  2. Every GTDB genome a passing HELIUS bin was placed on (closest_reference in the
     genome table). Those tips must be present, or the bins have nothing to attach
     to when the gene family is reconciled against the species tree.

Writes a table of the selected genomes with their lineage, chunk files of
'accession <TAB> path' for the HMM search, and a summary of how the set was built.
"""

import argparse
import csv
import gzip
import os
import sys

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
PREFIX = {"d__": "domain", "p__": "phylum", "c__": "class", "o__": "order",
          "f__": "family", "g__": "genus", "s__": "species"}


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def bare(accession):
    """GTDB writes 'GB_GCA_000007325.1' in the taxonomy and the tree, while GTDB-Tk
    and the protein filenames use 'GCA_000007325.1'. Normalise to the bare form."""
    for p in ("GB_", "RS_"):
        if accession.startswith(p):
            return accession[len(p):]
    return accession


def split_lineage(lineage):
    out = dict.fromkeys(RANKS, "")
    for token in lineage.split(";"):
        token = token.strip()
        rank = PREFIX.get(token[:3])
        if rank:
            out[rank] = token[3:]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--taxonomy", nargs="+", required=True,
                    help="GTDB bac120/ar53 taxonomy TSV (accession <TAB> lineage)")
    ap.add_argument("--protein-index", required=True,
                    help="accession <TAB> path to its protein FASTA")
    ap.add_argument("--genomes", required=True, help="genome table from PREPARE_GENOMES")
    ap.add_argument("--rank", default="genus", choices=RANKS)
    ap.add_argument("--chunk-size", type=int, default=400)
    ap.add_argument("--chunk-prefix", default="chunk_")
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-summary", required=True)
    args = ap.parse_args()

    # --- GTDB taxonomy --------------------------------------------------------
    lineage_of = {}
    for path in args.taxonomy:
        with opener(path) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    lineage_of[bare(parts[0])] = parts[1]
    if not lineage_of:
        sys.exit("no GTDB taxonomy rows read; check --taxonomy")

    # --- which genomes we actually have proteins for --------------------------
    path_of = {}
    with open(args.protein_index) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                path_of[bare(parts[0])] = parts[1]
    if not path_of:
        sys.exit("no protein files indexed; check --protein-index "
                 "(built by scripts/download_gtdb.sh)")

    # --- 1. backbone: one genome per taxon at the chosen rank -----------------
    # Ties are broken by accession so a rerun picks the same genome.
    backbone = {}
    for acc in sorted(path_of):
        lineage = lineage_of.get(acc)
        if not lineage:
            continue
        taxon = split_lineage(lineage).get(args.rank, "")
        if not taxon:
            continue
        backbone.setdefault(taxon, acc)
    backbone_accs = set(backbone.values())

    # --- 2. the references the HELIUS bins hang off ---------------------------
    anchor_accs = set()
    bins_with_anchor = 0
    missing_anchor_proteins = set()
    with open(args.genomes) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("pass_qc") != "true":
                continue
            acc = bare((row.get("closest_reference") or "").strip())
            if not acc:
                continue
            bins_with_anchor += 1
            if acc in path_of:
                anchor_accs.add(acc)
            else:
                missing_anchor_proteins.add(acc)

    selected = sorted(backbone_accs | anchor_accs)
    if not selected:
        sys.exit("no GTDB genomes selected; check --rank and the protein index")

    # --- write the selection --------------------------------------------------
    with open(args.out, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["accession", "path", "source", "lineage"] + RANKS)
        for acc in selected:
            source = []
            if acc in backbone_accs:
                source.append("backbone")
            if acc in anchor_accs:
                source.append("bin_anchor")
            lineage = lineage_of.get(acc, "")
            ranks = split_lineage(lineage) if lineage else dict.fromkeys(RANKS, "")
            writer.writerow([acc, path_of[acc], "+".join(source), lineage]
                            + [ranks[r] for r in RANKS])

    # --- chunk files for the HMM search ---------------------------------------
    n_chunks = 0
    for i in range(0, len(selected), args.chunk_size):
        n_chunks += 1
        with open("%s%04d.txt" % (args.chunk_prefix, n_chunks), "w") as fh:
            for acc in selected[i:i + args.chunk_size]:
                fh.write("%s\t%s\n" % (acc, path_of[acc]))

    with open(args.out_summary, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write("rank\t%s\n" % args.rank)
        fh.write("gtdb_genomes_indexed\t%d\n" % len(path_of))
        fh.write("gtdb_taxa_at_rank\t%d\n" % len(backbone))
        fh.write("backbone_genomes\t%d\n" % len(backbone_accs))
        fh.write("passing_bins_with_a_reference\t%d\n" % bins_with_anchor)
        fh.write("bin_anchor_genomes\t%d\n" % len(anchor_accs))
        fh.write("bin_anchors_without_proteins\t%d\n" % len(missing_anchor_proteins))
        fh.write("genomes_selected\t%d\n" % len(selected))
        fh.write("chunks\t%d\n" % n_chunks)

    print("selected %d GTDB genomes (%d backbone at %s level, %d bin anchors) "
          "in %d chunks" % (len(selected), len(backbone_accs), args.rank,
                            len(anchor_accs), n_chunks), file=sys.stderr)
    if missing_anchor_proteins:
        print("warning: %d references that bins were placed on have no protein file "
              "in the index; those bins keep their own sequences but gain no reference "
              "tip" % len(missing_anchor_proteins), file=sys.stderr)


if __name__ == "__main__":
    main()
