#!/usr/bin/env python3
"""Turn hmmsearch domain tables into one protein FASTA per gene family.

hmmsearch was run with the profiles' own GA thresholds, so every row in the domain
tables already passed osmo_refdb's calibrated cutoff. What is left to do is:

  * keep one row per (gene, protein): the best-scoring domain,
  * resolve proteins that pass more than one profile. A protein hit by both trkH and
    ktrB, say, is assigned to its best-scoring profile and the runner-up is recorded.
    These are exactly the proteins that make a family tree look like transfer when it
    is really paralogy, so the table names them rather than hiding them,
  * write <gene>.gtdb.faa with the sequences, named '<accession>|<protein_id>'.

The cutoff manifest is read only to carry each gene's calibration status into the
summary, as a standing warning about how trustworthy the family boundary is.
"""

import argparse
import csv
import gzip
import os
import sys


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def read_fasta(path):
    name, chunks = None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--domtbl", nargs="+", required=True)
    ap.add_argument("--faa", nargs="+", required=True)
    ap.add_argument("--cutoffs", required=True, help="osmo_refdb hmms/cutoff_manifest.tsv")
    ap.add_argument("--genes", required=True)
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--out-hits", required=True)
    ap.add_argument("--out-summary", required=True)
    args = ap.parse_args()

    genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    gene_set = set(genes)

    # --- best domain per (gene, protein) -------------------------------------
    # domtblout columns: 0 target, 3 query(profile), 7 full-sequence score,
    # 13 domain score, 15/16 hmm from/to, 17/18 ali from/to, 2 target length
    best = {}
    for path in args.domtbl:
        with opener(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split()
                if len(f) < 19:
                    continue
                target, tlen, profile = f[0], f[2], f[3]
                if profile not in gene_set:
                    continue
                try:
                    full_score = float(f[7])
                    dom_score = float(f[13])
                    ali_from, ali_to = int(f[17]), int(f[18])
                except ValueError:
                    continue
                key = (profile, target)
                prev = best.get(key)
                if prev is None or dom_score > prev["dom_score"]:
                    best[key] = {
                        "gene": profile, "target": target, "target_length": tlen,
                        "full_score": full_score, "dom_score": dom_score,
                        "ali_from": ali_from, "ali_to": ali_to,
                    }

    if not best:
        print("warning: no hits passed in any domain table", file=sys.stderr)

    # --- proteins claimed by more than one profile ----------------------------
    by_protein = {}
    for (gene, target), rec in best.items():
        by_protein.setdefault(target, []).append(rec)

    assignment = {}
    for target, recs in by_protein.items():
        recs.sort(key=lambda r: -r["full_score"])
        winner = recs[0]
        assignment[target] = {
            "gene": winner["gene"],
            "competitors": ";".join(
                "%s:%.1f" % (r["gene"], r["full_score"]) for r in recs[1:]),
            "n_profiles": len(recs),
        }

    # --- sequences -------------------------------------------------------------
    # Only the proteins that won a profile are kept in memory.
    needed = set(assignment)
    sequences = {}
    for path in args.faa:
        for name, seq in read_fasta(path):
            if name in needed and name not in sequences:
                sequences[name] = seq

    # --- calibration status per gene --------------------------------------------
    status = {}
    cutoff_bits = {}
    if os.path.exists(args.cutoffs):
        with open(args.cutoffs) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                fam = row.get("family", "")
                if fam:
                    status[fam] = row.get("status", "")
                    cutoff_bits[fam] = row.get("cutoff_bits", "")

    # --- write ------------------------------------------------------------------
    handles = {g: open(os.path.join(args.out_dir, g + ".gtdb.faa"), "w") for g in genes}
    counts = dict.fromkeys(genes, 0)
    multi = dict.fromkeys(genes, 0)
    missing_seq = 0

    with open(args.out_hits, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["seq_name", "gene", "accession", "protein_id", "full_score",
                         "domain_score", "ali_from", "ali_to", "target_length",
                         "n_profiles_passed", "other_profiles"])
        for target in sorted(assignment):
            a = assignment[target]
            gene = a["gene"]
            rec = best[(gene, target)]
            seq = sequences.get(target)
            if seq is None:
                missing_seq += 1
                continue
            accession, _, protein_id = target.partition("|")
            handles[gene].write(">%s\n%s\n" % (target, seq))
            counts[gene] += 1
            if a["n_profiles"] > 1:
                multi[gene] += 1
            writer.writerow([target, gene, accession, protein_id,
                             "%.1f" % rec["full_score"], "%.1f" % rec["dom_score"],
                             rec["ali_from"], rec["ali_to"], rec["target_length"],
                             a["n_profiles"], a["competitors"]])

    for fh in handles.values():
        fh.close()

    with open(args.out_summary, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["gene", "gtdb_homologues", "also_passed_another_profile",
                         "cutoff_bits", "calibration_status"])
        for gene in genes:
            writer.writerow([gene, counts[gene], multi[gene],
                             cutoff_bits.get(gene, ""), status.get(gene, "")])

    for gene in genes:
        print("%s: %d GTDB homologues (%d also passed another profile)"
              % (gene, counts[gene], multi[gene]), file=sys.stderr)
    if missing_seq:
        print("warning: %d hits had no sequence in the chunk FASTAs" % missing_seq,
              file=sys.stderr)


if __name__ == "__main__":
    main()
