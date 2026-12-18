#!/usr/bin/env python3
"""Assemble one gene family and the metadata that goes with it.

Sources, in the order they are added:

  helius      hits in HELIUS bins. Only bins that passed the quality filter are used;
              bin contamination is the main way a transfer signal can be invented.
  gtdb        homologues in the selected GTDB representative genomes.
  reference   osmo_refdb's curated positives (<gene>.positive.clustered.faa), capped
              at --max-reference. They carry species names and anchor the family.
  outgroup    osmo_refdb's decoy family (<gene>.decoy.faa), capped at --max-outgroup,
              so the gene tree has something to be rooted on.

Sequence names are made unique and tree-safe: IQ-TREE, GeneRax and Newick itself all
object to '(', ')', ':', ',' and whitespace in labels, and osmo_refdb's reference
names contain some of these. The metadata table maps every tree label back to its
original name, source, genome and lineage.
"""

import argparse
import csv
import glob
import gzip
import os
import re
import sys

UNSAFE = re.compile(r"[^A-Za-z0-9_.\-]")


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def read_fasta(path):
    if not path or not os.path.exists(path):
        return
    name, chunks = None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def first_existing(*paths):
    for p in paths:
        if p and os.path.exists(p):
            return p
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--helius", required=True)
    ap.add_argument("--gtdb", required=True)
    ap.add_argument("--osmo-refdb", required=True)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--gtdb-selection", required=True)
    ap.add_argument("--max-reference", type=int, default=150)
    ap.add_argument("--max-outgroup", type=int, default=15)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-metadata", required=True)
    ap.add_argument("--out-outgroup", required=True)
    args = ap.parse_args()

    gene = args.gene

    # --- lineage lookups -------------------------------------------------------
    bin_info = {}
    with open(args.genomes) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            bin_info[row["bin"]] = row

    gtdb_info = {}
    with open(args.gtdb_selection) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gtdb_info[row["accession"]] = row

    # --- make tree-safe, unique labels ------------------------------------------
    used = set()

    def label_for(stem):
        base = UNSAFE.sub("_", stem)[:90].strip("_") or "seq"
        candidate = base
        i = 1
        while candidate in used:
            i += 1
            candidate = "%s_%d" % (base, i)
        used.add(candidate)
        return candidate

    records = []        # (label, sequence)
    metadata = []       # dict per sequence
    outgroup_labels = []

    # --- 1. HELIUS hits, quality-filtered ----------------------------------------
    n_helius_dropped = 0
    for name, seq in read_fasta(args.helius):
        bin_name = name.split("|")[0]
        info = bin_info.get(bin_name)
        if info is None or info.get("pass_qc") != "true":
            n_helius_dropped += 1
            continue
        label = label_for(name)
        records.append((label, seq))
        metadata.append({
            "label": label, "original_name": name, "source": "helius",
            "gene": gene, "genome": bin_name,
            "batch": info.get("batch", ""),
            "participant_id": info.get("participant_id", ""),
            "reference_genome": info.get("closest_reference", ""),
            "domain": info.get("domain", ""), "phylum": info.get("phylum", ""),
            "class": info.get("class", ""), "order": info.get("order", ""),
            "family": info.get("family", ""), "genus": info.get("genus", ""),
            "species": info.get("species", ""),
            "completeness": info.get("completeness", ""),
            "contamination": info.get("contamination", ""),
            "length": len(seq),
        })

    # --- 2. GTDB homologues --------------------------------------------------------
    for name, seq in read_fasta(args.gtdb):
        accession = name.split("|")[0]
        info = gtdb_info.get(accession, {})
        label = label_for(name)
        records.append((label, seq))
        metadata.append({
            "label": label, "original_name": name, "source": "gtdb",
            "gene": gene, "genome": accession, "reference_genome": accession,
            "domain": info.get("domain", ""), "phylum": info.get("phylum", ""),
            "class": info.get("class", ""), "order": info.get("order", ""),
            "family": info.get("family", ""), "genus": info.get("genus", ""),
            "species": info.get("species", ""),
            "completeness": "", "contamination": "", "length": len(seq),
        })

    # --- 3. curated positives, as anchors --------------------------------------------
    refs_dir = os.path.join(args.osmo_refdb, "refs")
    positive = first_existing(
        os.path.join(refs_dir, "%s.positive.clustered.faa" % gene),
        os.path.join(refs_dir, "%s.positive.faa" % gene),
        os.path.join(refs_dir, "%s.positive.train.faa" % gene))
    n_reference = 0
    if positive:
        # Evenly spaced rather than the first N, so the cap does not bias to one clade:
        # the files are grouped by source organism.
        entries = list(read_fasta(positive))
        if len(entries) > args.max_reference and args.max_reference > 0:
            step = len(entries) / float(args.max_reference)
            entries = [entries[int(i * step)] for i in range(args.max_reference)]
        for name, seq in entries:
            label = label_for("ref_" + name)
            records.append((label, seq))
            # osmo_refdb names look like 'betL|A0A0K9YX85|Brevibacillus_reuszeri'
            parts = name.split("|")
            organism = parts[2] if len(parts) > 2 else ""
            metadata.append({
                "label": label, "original_name": name, "source": "reference",
                "gene": gene, "genome": parts[1] if len(parts) > 1 else name,
                "batch": "", "participant_id": "", "reference_genome": "", "domain": "", "phylum": "", "class": "",
                "order": "", "family": "", "genus": "", "species": organism,
                "completeness": "", "contamination": "", "length": len(seq),
            })
            n_reference += 1
    else:
        print("note: no curated positives found for %s under %s" % (gene, refs_dir),
              file=sys.stderr)

    # --- 4. decoys, as an outgroup ------------------------------------------------------
    # A decoy set is the ideal outgroup: sequences built to sit just outside the family.
    # Only a few genes have one, so fall back to the detector's curated negative set,
    # which is the near-neighbour sequences the cutoff was calibrated against. That set
    # is not guaranteed to be a single sister group, so it roots the tree less reliably;
    # which file was used is printed, and recorded in the metadata as the outgroup source.
    decoy = first_existing(
        os.path.join(refs_dir, "%s.decoy.faa" % gene),
        os.path.join(refs_dir, "%s.negative.clustered.faa" % gene),
        os.path.join(refs_dir, "%s.negative.faa" % gene),
    )
    outgroup_source = os.path.basename(decoy).replace(gene + ".", "") if decoy else ""
    n_outgroup = 0
    if decoy and args.max_outgroup > 0:
        entries = list(read_fasta(decoy))
        if len(entries) > args.max_outgroup:
            step = len(entries) / float(args.max_outgroup)
            entries = [entries[int(i * step)] for i in range(args.max_outgroup)]
        for name, seq in entries:
            label = label_for("outgroup_" + name)
            records.append((label, seq))
            outgroup_labels.append(label)
            metadata.append({
                "label": label, "original_name": name, "source": "outgroup",
                "gene": gene, "genome": outgroup_source,
                "batch": "", "participant_id": "", "reference_genome": "",
                "domain": "", "phylum": "", "class": "", "order": "", "family": "",
                "genus": "", "species": "", "completeness": "", "contamination": "",
                "length": len(seq),
            })
            n_outgroup += 1
    else:
        print("note: no decoy or negative set for %s; the gene tree will be left unrooted"
              % gene, file=sys.stderr)
    if n_outgroup and outgroup_source != "decoy.faa":
        print("note: %s has no decoy set; rooted on %d sequences from %s instead, which "
              "need not form a single sister group - treat the root as provisional"
              % (gene, n_outgroup, outgroup_source), file=sys.stderr)

    if not records:
        sys.exit("family %s is empty: no sequences from any source" % gene)

    # --- write ---------------------------------------------------------------------------
    with open(args.out, "w") as fh:
        for label, seq in records:
            fh.write(">%s\n%s\n" % (label, seq))

    fields = ["label", "original_name", "source", "gene", "genome",
              "batch", "participant_id", "reference_genome",
              "domain", "phylum", "class", "order", "family", "genus", "species",
              "completeness", "contamination", "length"]
    with open(args.out_metadata, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in metadata:
            writer.writerow(row)

    with open(args.out_outgroup, "w") as fh:
        for label in outgroup_labels:
            fh.write(label + "\n")

    n_helius = sum(1 for m in metadata if m["source"] == "helius")
    n_gtdb = sum(1 for m in metadata if m["source"] == "gtdb")
    print("%s: %d sequences (%d HELIUS, %d GTDB, %d reference, %d outgroup)"
          % (gene, len(records), n_helius, n_gtdb, n_reference, n_outgroup),
          file=sys.stderr)
    if n_helius_dropped:
        print("  %d HELIUS hits dropped: their bin did not pass the quality filter"
              % n_helius_dropped, file=sys.stderr)
    # The cohort is paired and many participants carry the same species, so a family can
    # hold many near-identical sequences that say nothing new about transfer. Reporting
    # the spread here makes that visible before the tree is read.
    if n_helius:
        participants = set(m.get("participant_id", "") for m in metadata
                           if m["source"] == "helius" and m.get("participant_id"))
        species = set(m.get("species", "") for m in metadata
                      if m["source"] == "helius" and m.get("species"))
        if participants or species:
            print("  HELIUS hits span %d participants and %d species"
                  % (len(participants), len(species)), file=sys.stderr)


if __name__ == "__main__":
    main()
