#!/usr/bin/env python3
"""Build one genome table saying which bins the analysis may use, and what they are.

Two ways to get the bin's quality and taxonomy:

  --bin-annotation   a curated per-bin table (bin_id, completeness, contamination,
                     taxonomy, participant_id, pass_qc, ...). When given, it is
                     authoritative: its own pass_qc flag decides which bins are used,
                     rather than re-deriving one from thresholds. That keeps the
                     pipeline in step with whatever definition the project settled on
                     (for HELIUS, pass_qc is MIMAG high quality).

  --checkm2          CheckM2 summaries, with the filter applied here instead.

Either way --gtdbtk is still needed: it is the only source of closest_genome_reference,
the GTDB accession a bin is grafted onto, without which the bin cannot be placed on the
species tree.

When a curated table is given, the threshold filter is still computed and reported as
`pass_thresholds`, so a disagreement between the two shows up in the summary instead of
passing unnoticed.

Output columns
    bin                 bin name, as used in the gene coordinates and the bin FASTA name
    completeness,
    contamination,
    genome_size,
    gc_content,
    n_contigs           genome statistics
    batch,
    participant_id      provenance, carried through so redundancy stays visible:
                        the same species in many participants becomes many near-identical
                        sequences in one family
    classification      full lineage
    domain..species     the seven ranks, split out
    closest_reference   the accession the bin is grafted onto
    closest_ani         GTDB-Tk closest_genome_ani
    pass_qc             whether the analysis may use this bin
    pass_thresholds     what the completeness/contamination thresholds alone would say
    qc_source           'bin_annotation' or 'thresholds'
    placed              a closest reference exists, so the bin can go on the species tree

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


def read_table(path):
    """Read a TSV, or a semicolon-separated CSV as R's write.csv2 writes one. The
    delimiter is taken from the header line rather than the extension, because the
    curated tables here are named .csv but are semicolon-separated."""
    with opener(path) as fh:
        first = fh.readline()
    delimiter = ";" if first.count(";") > first.count("\t") else "\t"
    with opener(path) as fh:
        for row in csv.DictReader(fh, delimiter=delimiter):
            yield row


def number(value):
    """Parse a number written with either a decimal point or a decimal comma."""
    if value is None:
        return float("nan")
    text = value.strip().replace(",", ".")
    if not text or text.upper() in ("NA", "NAN", "NULL"):
        return float("nan")
    try:
        return float(text)
    except ValueError:
        return float("nan")


def truthy(value):
    return (value or "").strip().upper() in ("TRUE", "T", "1", "YES")


def numeric_text(value, decimals=None):
    """Re-render a number with a decimal point, so a column copied from a decimal-comma
    table can be parsed downstream. Empty or unparseable stays empty."""
    parsed = number(value)
    if parsed != parsed:
        return ""
    if decimals is None:
        return "%d" % parsed if parsed == int(parsed) else repr(parsed)
    return ("%." + str(decimals) + "f") % parsed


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
    ap.add_argument("--bin-annotation",
                    help="curated per-bin table (bin_id;completeness;...;pass_qc). "
                         "When given it decides which bins pass, and --checkm2 is optional.")
    ap.add_argument("--checkm2", nargs="*", default=[])
    ap.add_argument("--gtdbtk", nargs="+", required=True)
    ap.add_argument("--gtdb-taxonomy", required=True,
                    help="GTDB *_taxonomy_r*.tsv(.gz); several may be given comma-separated")
    ap.add_argument("--min-completeness", type=float, default=90.0)
    ap.add_argument("--max-contamination", type=float, default=5.0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-pass", required=True)
    ap.add_argument("--out-summary", required=True)
    args = ap.parse_args()

    if not args.bin_annotation and not args.checkm2:
        sys.exit("give either --bin-annotation or --checkm2")

    # --- curated bin table, when given ----------------------------------------
    # Its pass_qc is the project's own definition of a usable bin, so it wins over
    # anything re-derived here.
    curated = {}
    if args.bin_annotation:
        for row in read_table(args.bin_annotation):
            name = strip_fasta_suffix((row.get("bin_id") or "").strip())
            if not name:
                continue
            if name in curated:
                print("warning: bin %s appears twice in --bin-annotation; "
                      "keeping the first" % name, file=sys.stderr)
                continue
            curated[name] = row
        if not curated:
            sys.exit("no rows read from --bin-annotation; check the file")

    # --- CheckM2 ---------------------------------------------------------------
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

    # --- GTDB-Tk ---------------------------------------------------------------
    gtdbtk = {}
    for path in args.gtdbtk:
        for row in read_tsv(path):
            name = strip_fasta_suffix(row.get("user_genome") or "")
            if name and name not in gtdbtk:
                gtdbtk[name] = row

    bins = sorted(curated) if curated else sorted(checkm)
    if not bins:
        sys.exit("no bins read; check --bin-annotation / --checkm2")

    # A curated table that shares no bin names with GTDB-Tk means the two came from
    # different runs, or the names are spelled differently. Nothing would be placed.
    overlap = sum(1 for b in bins if b in gtdbtk)
    if gtdbtk and overlap == 0:
        sys.exit("none of the %d bins match a GTDB-Tk user_genome; the bin names in "
                 "the two inputs disagree" % len(bins))

    # --- GTDB reference taxonomy, so a bin's reference tip carries a lineage ----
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

    fields = (["bin", "batch", "participant_id", "completeness", "contamination",
               "genome_size", "gc_content", "n_contigs", "classification"] + RANKS +
              ["closest_reference", "closest_ani", "reference_lineage",
               "pass_qc", "pass_thresholds", "qc_source", "placed"])

    qc_source = "bin_annotation" if curated else "thresholds"
    n_pass = n_placed = n_pass_placed = n_thresholds = n_disagree = 0
    with open(args.out, "w", newline="") as out, open(args.out_pass, "w") as passfh:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for name in bins:
            a = curated.get(name, {})
            c = checkm.get(name, {})
            g = gtdbtk.get(name, {})

            # Prefer the curated numbers; fall back to CheckM2 for whatever is missing.
            completeness = number(a.get("completeness")) if a else float("nan")
            contamination = number(a.get("contamination")) if a else float("nan")
            if completeness != completeness:
                completeness = number(c.get("Completeness"))
            if contamination != contamination:
                contamination = number(c.get("Contamination"))

            # GTDB-Tk holds the lineage used for placement; the curated table's split
            # ranks are the fallback when a bin has no GTDB-Tk row.
            lineage = g.get("classification", "")
            if lineage in ("N/A", "none", "Unclassified"):
                lineage = ""
            ranks = split_lineage(lineage)
            if a:
                for rank in RANKS:
                    value = (a.get(rank) or "").strip()
                    if not ranks[rank] and value and value != "NA":
                        ranks[rank] = value

            # GTDB-Tk writes 'N/A' when a bin was placed but not assigned to a species
            closest = g.get("closest_genome_reference", "") or ""
            if closest in ("N/A", "none"):
                closest = ""
            # Fall back to the placement reference: it still anchors the bin on the tree
            if not closest:
                alt = g.get("closest_placement_reference", "") or ""
                closest = "" if alt in ("N/A", "none") else alt

            by_threshold = (completeness >= args.min_completeness
                            and contamination <= args.max_contamination)
            passed = truthy(a.get("pass_qc")) if curated else by_threshold
            placed = bool(closest)
            n_pass += int(passed)
            n_thresholds += int(by_threshold)
            n_placed += int(placed)
            n_pass_placed += int(passed and placed)
            n_disagree += int(passed != by_threshold)

            row = {
                "bin": name,
                "batch": (a.get("batch") or "").strip(),
                "participant_id": (a.get("participant_id") or "").strip(),
                "completeness": "" if completeness != completeness else "%.2f" % completeness,
                "contamination": "" if contamination != contamination else "%.2f" % contamination,
                "genome_size": numeric_text(a.get("genome_size") or c.get("Genome_Size")),
                "gc_content": numeric_text(a.get("gc_content") or c.get("GC_Content"), 4),
                "n_contigs": numeric_text(a.get("n_contigs") or c.get("Total_Contigs")),
                "classification": lineage,
                "closest_reference": closest,
                "closest_ani": g.get("closest_genome_ani", ""),
                "reference_lineage": ref_taxonomy.get(closest, ""),
                "pass_qc": "true" if passed else "false",
                "pass_thresholds": "true" if by_threshold else "false",
                "qc_source": qc_source,
                "placed": "true" if placed else "false",
            }
            row.update(ranks)
            writer.writerow(row)
            if passed:
                passfh.write(name + "\n")

    with open(args.out_summary, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write("bins_total\t%d\n" % len(bins))
        fh.write("qc_source\t%s\n" % qc_source)
        fh.write("bins_in_bin_annotation\t%d\n" % len(curated))
        fh.write("bins_in_checkm2\t%d\n" % len(checkm))
        fh.write("bins_with_taxonomy\t%d\n" % len(gtdbtk))
        fh.write("min_completeness\t%s\n" % args.min_completeness)
        fh.write("max_contamination\t%s\n" % args.max_contamination)
        fh.write("bins_pass_qc\t%d\n" % n_pass)
        fh.write("bins_pass_thresholds\t%d\n" % n_thresholds)
        fh.write("bins_qc_disagrees_with_thresholds\t%d\n" % n_disagree)
        fh.write("bins_placed_on_tree\t%d\n" % n_placed)
        fh.write("bins_pass_qc_and_placed\t%d\n" % n_pass_placed)
        fh.write("gtdb_reference_taxa\t%d\n" % len(ref_taxonomy))

    print("%d bins, %d pass QC (%s), %d of those placed on the GTDB tree"
          % (len(bins), n_pass, qc_source, n_pass_placed), file=sys.stderr)
    if n_disagree:
        print("note: %d bins where pass_qc differs from the completeness/contamination "
              "thresholds given here (%.1f/%.1f); the curated flag was used"
              % (n_disagree, args.min_completeness, args.max_contamination),
              file=sys.stderr)


if __name__ == "__main__":
    main()
