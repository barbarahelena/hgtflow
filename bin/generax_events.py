#!/usr/bin/env python3
"""Read duplication, transfer and loss counts out of a GeneRax run.

GeneRax's output layout has changed between versions, and the per-species event counts
live in different places depending on the options used. Rather than hard-code one path,
this walks the run directory, recognises the files it knows, and records which one the
numbers came from, so a changed layout shows up as 'source = none' instead of as a
silent zero.

Files it understands:
  reconciliations/*_events.txt        per-species event counts, one row per branch
  reconciliations/*.xml               RecPhyloXML, events as tags on the nodes
  stats.txt / *statistics*            run-level totals
"""

import argparse
import csv
import os
import re
import sys

EVENT_KEYS = ["duplications", "transfers", "losses", "speciations", "leaves"]


def find_files(root):
    out = []
    for dirpath, _dirnames, filenames in os.walk(root):
        for name in filenames:
            out.append(os.path.join(dirpath, name))
    return out


def parse_events_txt(path):
    """GeneRax writes a per-species table: 'species D T L' style, with a header.
    Returns (totals, per_branch_rows)."""
    totals = dict.fromkeys(EVENT_KEYS, 0)
    rows = []
    with open(path) as fh:
        header = None
        for line in fh:
            line = line.strip()
            if not line:
                continue
            fields = line.split()
            if header is None:
                # a header if it has no numbers at all
                if not any(re.match(r"^-?\d+(\.\d+)?$", f) for f in fields):
                    header = [f.lower() for f in fields]
                    continue
                header = []
            if len(fields) < 2:
                continue
            species = fields[0]
            numbers = []
            for f in fields[1:]:
                try:
                    numbers.append(float(f))
                except ValueError:
                    numbers.append(None)
            row = {"branch": species}
            if header:
                for key, value in zip(header[1:], numbers):
                    row[key] = value
            else:
                for key, value in zip(["duplications", "transfers", "losses"], numbers):
                    row[key] = value
            rows.append(row)
            for key in EVENT_KEYS:
                value = row.get(key)
                if isinstance(value, float):
                    totals[key] += value
    return totals, rows


def parse_recphyloxml(path):
    """Count event tags in a RecPhyloXML reconciliation."""
    totals = dict.fromkeys(EVENT_KEYS, 0)
    tag_map = {"duplication": "duplications", "branchingOut": "transfers",
               "transferBack": "transfers", "loss": "losses",
               "speciation": "speciations", "leaf": "leaves"}
    with open(path) as fh:
        text = fh.read()
    for tag, key in tag_map.items():
        totals[key] += len(re.findall(r"<%s\b" % tag, text))
    return totals


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--generax-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-per-branch")
    args = ap.parse_args()

    files = find_files(args.generax_dir)
    totals = dict.fromkeys(EVENT_KEYS, 0)
    per_branch = []
    source = "none"

    events_txt = [f for f in files
                  if os.path.basename(f).endswith("_events.txt")
                  or os.path.basename(f) == "events.txt"]
    xmls = [f for f in files if f.endswith(".xml")]

    if events_txt:
        source = os.path.relpath(events_txt[0], args.generax_dir)
        totals, per_branch = parse_events_txt(events_txt[0])
    elif xmls:
        source = os.path.relpath(xmls[0], args.generax_dir)
        totals = parse_recphyloxml(xmls[0])
    else:
        print("warning: no GeneRax event file found under %s; the counts below are "
              "zero because nothing was read, not because nothing happened"
              % args.generax_dir, file=sys.stderr)
        print("         files present: %s"
              % ", ".join(sorted(os.path.relpath(f, args.generax_dir)
                                 for f in files)[:20]), file=sys.stderr)

    # Per-family rates, when GeneRax wrote them
    rates = {}
    for f in files:
        if os.path.basename(f).startswith("per_family_rates") or \
           os.path.basename(f) == "rates.txt":
            with open(f) as fh:
                for line in fh:
                    parts = line.split()
                    if len(parts) >= 2 and args.gene in parts[0]:
                        for i, key in enumerate(["dup_rate", "transfer_rate", "loss_rate"]):
                            if i + 1 < len(parts):
                                rates[key] = parts[i + 1]

    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["gene", "duplications", "transfers", "losses", "speciations",
                         "dup_rate", "transfer_rate", "loss_rate", "source"])
        writer.writerow([
            args.gene,
            "%g" % totals.get("duplications", 0),
            "%g" % totals.get("transfers", 0),
            "%g" % totals.get("losses", 0),
            "%g" % totals.get("speciations", 0),
            rates.get("dup_rate", ""), rates.get("transfer_rate", ""),
            rates.get("loss_rate", ""), source,
        ])

    if args.out_per_branch and per_branch:
        keys = ["branch"] + [k for k in EVENT_KEYS if any(k in r for r in per_branch)]
        with open(args.out_per_branch, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=keys, delimiter="\t",
                                    extrasaction="ignore")
            writer.writeheader()
            for row in per_branch:
                writer.writerow(row)

    print("%s: %g transfers, %g duplications, %g losses (from %s)"
          % (args.gene, totals.get("transfers", 0), totals.get("duplications", 0),
             totals.get("losses", 0), source), file=sys.stderr)


if __name__ == "__main__":
    main()
