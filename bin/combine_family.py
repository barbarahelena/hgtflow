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


def spread_order(items):
    """Order items so that any prefix of the result is spread over the whole list,
    by repeated midpoint subdivision. Taking the first k of this order is close to
    taking k evenly spaced items, without needing to know k in advance. Deterministic.
    """
    n = len(items)
    if n <= 2:
        return list(items)
    out, seen = [], set()
    for idx in (0, n - 1):
        out.append(items[idx])
        seen.add(idx)
    queue = [(0, n - 1)]
    while queue:
        lo, hi = queue.pop(0)
        mid = (lo + hi) // 2
        if lo < mid < hi and mid not in seen:
            out.append(items[mid])
            seen.add(mid)
            queue.append((lo, mid))
            queue.append((mid, hi))
    for idx, item in enumerate(items):      # whatever the subdivision skipped
        if idx not in seen:
            out.append(item)
    return out


def stratified_pick(items, keep, group_of, priority_of=None):
    """Keep `keep` of `items`, spreading the cut across groups rather than across the
    list. Round-robin over the groups, so every group keeps one member before any group
    keeps two: that is what preserves breadth, which proportional sampling would not,
    since it would cut the rare phyla first - and a rare phylum carrying the gene is
    exactly the observation a transfer analysis is looking for.

    Within a group, `priority_of` (lower first) decides who is drawn first, and the
    draw order within each priority is spread over that whole set.
    """
    if keep <= 0:
        return []
    if keep >= len(items):
        return list(items)

    groups = {}
    for item in items:
        groups.setdefault(group_of(item) or "", []).append(item)

    orders = {}
    for name, members in groups.items():
        members = sorted(members)
        if priority_of is None:
            orders[name] = spread_order(members)
        else:
            order = []
            for tier in sorted(set(priority_of(m) for m in members)):
                order.extend(spread_order([m for m in members if priority_of(m) == tier]))
            orders[name] = order

    names = sorted(groups)
    cursor = dict.fromkeys(names, 0)
    picked = []
    while len(picked) < keep:
        progressed = False
        for name in names:
            if len(picked) >= keep:
                break
            if cursor[name] < len(orders[name]):
                picked.append(orders[name][cursor[name]])
                cursor[name] += 1
                progressed = True
        if not progressed:
            break
    return picked


def finest(info):
    """The most specific taxon name a genome row carries, species first. Used as the
    grouping key where redundancy sits at species level."""
    for rank in ("species", "genus", "family", "order", "class", "phylum"):
        value = (info.get(rank) or "").strip()
        if value and value != "NA":
            return rank + ":" + value
    return ""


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
    ap.add_argument("--max-family-size", type=int, default=0,
                    help="cap on the whole family; 0 means no cap. The curated anchors "
                         "and the outgroup are reserved first, and what is left is split "
                         "between the HELIUS hits and the GTDB homologues, each "
                         "subsampled across phyla rather than across the file.")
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
    helius_entries = []
    for name, seq in read_fasta(args.helius):
        bin_name = name.split("|")[0]
        info = bin_info.get(bin_name)
        if info is None or info.get("pass_qc") != "true":
            n_helius_dropped += 1
            continue
        helius_entries.append((name, seq))

    # --- 2. GTDB homologues, read before either is cut ----------------------------
    gtdb_entries = [(name, seq) for name, seq in read_fasta(args.gtdb)]

    # --- the cap ------------------------------------------------------------------
    # Tree inference, not the search, is what a big family costs: IQ-TREE with
    # ModelFinder and 1000 bootstrap replicates is superlinear in the number of tips,
    # so an uncapped family of tens of thousands does not finish at all. The budget is
    # spent on breadth, because a transfer shows up as a sequence sitting among distant
    # relatives: both sides are subsampled across phyla, never across the file.
    n_helius_cut = n_gtdb_cut = 0
    eff_reference = max(args.max_reference, 0)
    eff_outgroup = max(args.max_outgroup, 0)
    if args.max_family_size > 0:
        # The anchors and outgroup are reserved first, but the reservation itself has to
        # fit: a cap tighter than max_reference + max_outgroup would otherwise be
        # overshot by the reservation alone. Hold it to half the cap and scale both down
        # together, so the ratio asked for is kept.
        reserved = eff_reference + eff_outgroup
        allowance = max(args.max_family_size // 2, 2)
        if reserved > allowance:
            scale = allowance / float(reserved)
            eff_reference = max(int(eff_reference * scale), 1) if eff_reference else 0
            eff_outgroup = max(int(eff_outgroup * scale), 1) if eff_outgroup else 0
            print("note: --max-family-size %d is tighter than --max-reference %d plus "
                  "--max-outgroup %d; using %d and %d instead"
                  % (args.max_family_size, args.max_reference, args.max_outgroup,
                     eff_reference, eff_outgroup), file=sys.stderr)
            reserved = eff_reference + eff_outgroup
        budget = max(args.max_family_size - reserved, 2)
        # Half each, then each side hands back what it cannot use.
        share = budget // 2
        keep_helius = min(len(helius_entries), share)
        keep_gtdb = min(len(gtdb_entries), budget - keep_helius)
        keep_helius = min(len(helius_entries), budget - keep_gtdb)

        # The two sides are redundant at different depths, so they are grouped at
        # different depths. The cohort is paired and many participants carry the same
        # species, so the HELIUS redundancy is many sequences per species: grouping by
        # species keeps one of each before any species keeps two, which drops
        # participant duplicates and keeps the species. Grouping it by phylum instead
        # would throw away species to keep duplicates.
        if keep_helius < len(helius_entries):
            n_helius_cut = len(helius_entries) - keep_helius
            helius_entries = stratified_pick(
                helius_entries, keep_helius,
                lambda e: finest(bin_info.get(e[0].split("|")[0], {})))
        # The backbone holds one genome per taxon at --gtdb_rank, so it is not redundant
        # at that rank; what is unequal is how many of those taxa each phylum has (r226:
        # 204 phyla over 2,164 orders). Grouping by phylum is what keeps a one-order
        # phylum in the tree, and a rare phylum carrying the gene is the observation a
        # transfer analysis exists to find.
        if keep_gtdb < len(gtdb_entries):
            n_gtdb_cut = len(gtdb_entries) - keep_gtdb
            # The genomes a HELIUS bin was grafted onto are its nearest named relatives,
            # so within each phylum they are drawn before the rest of the backbone.
            gtdb_entries = stratified_pick(
                gtdb_entries, keep_gtdb,
                lambda e: gtdb_info.get(e[0].split("|")[0], {}).get("phylum", ""),
                lambda e: 0 if "bin_anchor" in gtdb_info.get(
                    e[0].split("|")[0], {}).get("source", "") else 1)

    for name, seq in helius_entries:
        bin_name = name.split("|")[0]
        info = bin_info.get(bin_name, {})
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

    for name, seq in gtdb_entries:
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
        if len(entries) > eff_reference and eff_reference > 0:
            step = len(entries) / float(eff_reference)
            entries = [entries[int(i * step)] for i in range(eff_reference)]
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
    if decoy and eff_outgroup > 0:
        entries = list(read_fasta(decoy))
        if len(entries) > eff_outgroup:
            step = len(entries) / float(eff_outgroup)
            entries = [entries[int(i * step)] for i in range(eff_outgroup)]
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
    if n_helius_cut or n_gtdb_cut:
        kept_phyla = len(set(m.get("phylum", "") for m in metadata
                             if m["source"] in ("helius", "gtdb") and m.get("phylum")))
        print("  capped at --max-family-size %d: dropped %d HELIUS and %d GTDB "
              "sequences, keeping %d phyla"
              % (args.max_family_size, n_helius_cut, n_gtdb_cut, kept_phyla),
              file=sys.stderr)
        print("  the cap is a sample, not a filter: prevalence and gain/loss counts "
              "describe the genomes left in the family, not every genome searched",
              file=sys.stderr)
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
