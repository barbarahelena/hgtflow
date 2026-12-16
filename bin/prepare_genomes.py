#!/usr/bin/env python3
"""Build one genome table from the CheckM2 and GTDB-Tk summaries of an nf-core/mag run.

Output columns
    bin                 bin name, as used in the gene coordinates and the bin FASTA name
    completeness        CheckM2
    contamination       CheckM2
    genome_size         CheckM2
    gc_content          CheckM2
    n_contigs           CheckM2
    classification      GTDB-Tk, full lineage
    domain..species     the seven ranks, split out
    closest_reference   GTDB-Tk closest_genome_reference (the accession the bin is grafted onto)
    closest_ani         GTDB-Tk closest_genome_ani
    pass_qc             completeness/contamination filter
    placed              a closest reference exists, so the bin can be put on the species tree

Columns the pipeline relies on downstream: bin, species, closest_reference, pass_qc.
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


def read_tsv(path):
    with opener(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            yield row


def strip_fasta_suffix(name):
    """GTDB-Tk writes 'bin.fa' in user_genome, while CheckM2 and the osmotool
    coordinates use the bare bin name. Normalise to the bare name."""
    for suffix in (".fa.gz", ".fna.gz", ".fasta.gz", ".fa", ".fna", ".fasta"):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


def split_lineage(lineage):
    """'d__Bacteria;p__Bacillota;...' -> {'domain': 'Bacteria', ...}, unset ranks empty."""
    out = dict.fromkeys(RANKS, "")
    if not lineage or lineage in ("N/A", "none", "Unclassified"):
        return out
    for token in lineage.split(";"):
        token = token.strip()
        rank = PREFIX.get(token[:3])
        if rank:
            out[rank] = token[3:]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--checkm2", nargs="+", required=True)
    ap.add_argument("--gtdbtk", nargs="+", required=True)
    ap.add_argument("--gtdb-taxonomy", required=True,
                    help="GTDB *_taxonomy_r*.tsv(.gz); several may be given comma-separated")
    ap.add_argument("--min-completeness", type=float, default=90.0)
    ap.add_argument("--max-contamination", type=float, default=5.0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-pass", required=True)
    ap.add_argument("--out-summary", required=True)
    args = ap.parse_args()

    # --- CheckM2 -------------------------------------------------------------
    checkm = {}
    for path in args.checkm2:
        for row in read_tsv(path):
            name = strip_fasta_suffix(row.get("Name") or row.get("name") or "")
            if not name:
                continue
            if name in checkm:
                print("warning: bin %s appears in more than one CheckM2 summary; "
                      "keeping the first" % name, file=sys.stderr)
                continue
            checkm[name] = row

    # --- GTDB-Tk --------------------------------------------------------------
    gtdbtk = {}
    for path in args.gtdbtk:
        for row in read_tsv(path):
            name = strip_fasta_suffix(row.get("user_genome") or "")
            if name and name not in gtdbtk:
                gtdbtk[name] = row

    if not checkm:
        sys.exit("no CheckM2 rows read; check --checkm2")

    # --- GTDB reference taxonomy, so a bin's reference tip carries a lineage ---
    ref_taxonomy = {}
    for path in str(args.gtdb_taxonomy).split(","):
        path = path.strip()
        if not path or not os.path.exists(path):
            continue
        with opener(path) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    ref_taxonomy[parts[0]] = parts[1]

    fields = (["bin", "completeness", "contamination", "genome_size", "gc_content",
               "n_contigs", "classification"] + RANKS +
              ["closest_reference", "closest_ani", "reference_lineage", "pass_qc", "placed"])

    n_pass = n_placed = n_pass_placed = 0
    with open(args.out, "w", newline="") as out, open(args.out_pass, "w") as passfh:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for name in sorted(checkm):
            c = checkm[name]
            g = gtdbtk.get(name, {})

            try:
                completeness = float(c.get("Completeness", "nan"))
                contamination = float(c.get("Contamination", "nan"))
            except ValueError:
                completeness = contamination = float("nan")

            lineage = g.get("classification", "")
            ranks = split_lineage(lineage)

            # GTDB-Tk writes 'N/A' when a bin was placed but not assigned to a species
            closest = g.get("closest_genome_reference", "") or ""
            if closest in ("N/A", "none"):
                closest = ""
            # Fall back to the placement reference: it still anchors the bin on the tree
            if not closest:
                alt = g.get("closest_placement_reference", "") or ""
                closest = "" if alt in ("N/A", "none") else alt

            passed = (completeness >= args.min_completeness
                      and contamination <= args.max_contamination)
            placed = bool(closest)
            n_pass += int(passed)
            n_placed += int(placed)
            n_pass_placed += int(passed and placed)

            row = {
                "bin": name,
                "completeness": c.get("Completeness", ""),
                "contamination": c.get("Contamination", ""),
                "genome_size": c.get("Genome_Size", ""),
                "gc_content": c.get("GC_Content", ""),
                "n_contigs": c.get("Total_Contigs", ""),
                "classification": lineage,
                "closest_reference": closest,
                "closest_ani": g.get("closest_genome_ani", ""),
                "reference_lineage": ref_taxonomy.get(closest, ""),
                "pass_qc": "true" if passed else "false",
                "placed": "true" if placed else "false",
            }
            row.update(ranks)
            writer.writerow(row)
            if passed:
                passfh.write(name + "\n")

    with open(args.out_summary, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write("bins_total\t%d\n" % len(checkm))
        fh.write("bins_with_taxonomy\t%d\n" % len(gtdbtk))
        fh.write("min_completeness\t%s\n" % args.min_completeness)
        fh.write("max_contamination\t%s\n" % args.max_contamination)
        fh.write("bins_pass_qc\t%d\n" % n_pass)
        fh.write("bins_placed_on_tree\t%d\n" % n_placed)
        fh.write("bins_pass_qc_and_placed\t%d\n" % n_pass_placed)
        fh.write("gtdb_reference_taxa\t%d\n" % len(ref_taxonomy))

    print("%d bins, %d pass QC, %d of those placed on the GTDB tree"
          % (len(checkm), n_pass, n_pass_placed), file=sys.stderr)


if __name__ == "__main__":
    main()
