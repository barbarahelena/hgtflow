#!/usr/bin/env python3
"""Compare each hit's sequence composition with the genome it sits in.

A gene acquired recently from a donor with a different base composition still looks
like the donor, so a hit whose composition is unlike its host genome is a candidate
transfer. The converse does not hold: an old transfer has had time to ameliorate, and
a donor of similar composition leaves no signal at all. This is corroboration, never a
test on its own.

Three measures per hit, each against the genome that carries it:

  GC          of the gene, and the difference from the genome's GC
  GC3         GC at third codon positions, which drifts faster than overall GC and so
              carries more of the donor's signature. Its baseline is the mean GC3 of
              the other panel genes called in the same bin, not the genome's overall
              GC: third positions are only defined in frame, and genome-wide GC sits
              systematically below in-frame GC3, which would make every gene look
              shifted in the same direction. The baseline is therefore narrow, and
              blank when the bin has too few other hits to form one.
  tetra_dist  Euclidean distance between the gene's tetranucleotide frequency vector
              and the genome's

A raw distance is not interpretable by itself, because short sequences and
compositionally odd genomes both inflate it. Each hit is therefore compared with a
background of random windows of the same length drawn from the same genome: the
reported percentile is the fraction of those windows whose distance is smaller. A hit
above the 95th percentile is unusual for its own genome, by its own genome's standard.
"""

import argparse
import csv
import gzip
import os
import random
import sys
from itertools import product

COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn",
                           "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")
TETRAMERS = ["".join(p) for p in product("ACGT", repeat=4)]
TETRA_INDEX = {t: i for i, t in enumerate(TETRAMERS)}


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, chunks = None, []
    with op(path, "rt") as fh:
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


def bin_name(path):
    base = os.path.basename(path)
    for suffix in (".fa.gz", ".fna.gz", ".fasta.gz", ".fa", ".fna", ".fasta"):
        if base.endswith(suffix):
            return base[:-len(suffix)]
    return os.path.splitext(base)[0]


def gc_fraction(seq):
    seq = seq.upper()
    at = seq.count("A") + seq.count("T")
    gc = seq.count("G") + seq.count("C")
    return gc / float(gc + at) if (gc + at) else 0.0


def gc3(seq):
    """GC at third codon positions. The sequence is assumed to be in frame."""
    third = seq.upper()[2::3]
    return gc_fraction(third)


def tetra_vector(seq):
    """Strand-independent tetranucleotide frequencies, as a unit-sum vector."""
    seq = seq.upper()
    counts = [0] * len(TETRAMERS)
    total = 0
    for s in (seq, revcomp(seq)):
        for i in range(len(s) - 3):
            idx = TETRA_INDEX.get(s[i:i + 4])
            if idx is not None:
                counts[idx] += 1
                total += 1
    if not total:
        return None
    return [c / float(total) for c in counts]


def euclidean(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--coordinates", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--bins", nargs="+", required=True)
    ap.add_argument("--background-windows", type=int, default=200,
                    help="random same-length windows per hit, for the percentile")
    ap.add_argument("--min-gc3-baseline", type=int, default=3,
                    help="other in-frame genes a bin needs before a GC3 baseline is reported")
    ap.add_argument("--all-genes", default="",
                    help="comma-separated genes to use for the in-frame GC3 baseline; "
                         "defaults to --genes. Pass the whole osmo panel to widen it.")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    gene_set = set(g.strip() for g in args.genes.split(",") if g.strip())
    baseline_genes = set(g.strip() for g in args.all_genes.split(",") if g.strip())
    bins = {bin_name(p): p for p in args.bins}

    # Hits to report on, and the wider set of in-frame calls that forms the GC3
    # baseline. When --all-genes is not given the baseline is the panel being tested.
    wanted = {}
    baseline = {}
    header_seen = False
    with open(args.coordinates) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not header_seen:
                header_seen = True
                if parts[:2] == ["sample", "gene"]:
                    continue
            if len(parts) < 8:
                continue
            sample, gene, protein_id, contig, start, end, strand = parts[:7]
            if sample not in bins:
                continue
            try:
                record = (gene, protein_id, contig, int(start), int(end), int(strand))
            except ValueError:
                continue
            if gene in gene_set:
                wanted.setdefault(sample, []).append(record)
            if not baseline_genes or gene in baseline_genes:
                baseline.setdefault(sample, []).append(record)

    with open(args.out, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["seq_name", "gene", "bin", "gene_gc", "genome_gc", "gc_diff",
                         "gene_gc3", "gc3_baseline", "gc3_diff", "gc3_baseline_n",
                         "tetra_distance", "tetra_percentile", "background_windows",
                         "gene_length"])

        for sample, records in sorted(wanted.items()):
            contigs = dict(read_fasta(bins[sample]))
            if not contigs:
                continue
            genome_seq = "".join(contigs.values())
            genome_gc = gc_fraction(genome_seq)
            genome_tetra = tetra_vector(genome_seq)
            if genome_tetra is None:
                continue
            contig_names = [c for c in contigs if len(contigs[c]) > 1000]

            # In-frame GC3 of every panel gene called in this bin, keyed by hit, so
            # each gene can be compared with the others rather than with the genome.
            gc3_of = {}
            for b_gene, b_protein, b_contig, b_start, b_end, b_strand in baseline.get(sample, []):
                host = contigs.get(b_contig)
                if host is None:
                    continue
                piece = host[b_start - 1:b_end]
                if b_strand == -1:
                    piece = revcomp(piece)
                if len(piece) >= 60:
                    gc3_of[(b_gene, b_protein)] = gc3(piece)

            for gene, protein_id, contig, start, end, strand in records:
                seq = contigs.get(contig)
                if seq is None:
                    continue
                nt = seq[start - 1:end]
                if strand == -1:
                    nt = revcomp(nt)
                if len(nt) < 60:
                    continue
                vector = tetra_vector(nt)
                if vector is None:
                    continue
                distance = euclidean(vector, genome_tetra)

                # background: same-length windows from the same genome
                closer = 0
                drawn = 0
                for _ in range(args.background_windows):
                    if not contig_names:
                        break
                    name = contig_names[rng.randrange(len(contig_names))]
                    host = contigs[name]
                    if len(host) <= len(nt):
                        continue
                    offset = rng.randrange(0, len(host) - len(nt))
                    window = host[offset:offset + len(nt)]
                    window_vector = tetra_vector(window)
                    if window_vector is None:
                        continue
                    drawn += 1
                    if euclidean(window_vector, genome_tetra) < distance:
                        closer += 1
                percentile = (closer / float(drawn)) if drawn else ""

                # GC3 baseline: the other in-frame calls in this bin, this hit excluded
                others = [v for key, v in gc3_of.items()
                          if key != (gene, protein_id)]
                if len(others) >= args.min_gc3_baseline:
                    baseline_gc3 = sum(others) / float(len(others))
                    gc3_baseline = "%.4f" % baseline_gc3
                    gc3_diff = "%.4f" % (gc3(nt) - baseline_gc3)
                else:
                    gc3_baseline = ""
                    gc3_diff = ""

                writer.writerow([
                    "%s|%s" % (sample, protein_id), gene, sample,
                    "%.4f" % gc_fraction(nt), "%.4f" % genome_gc,
                    "%.4f" % (gc_fraction(nt) - genome_gc),
                    "%.4f" % gc3(nt), gc3_baseline, gc3_diff, len(others),
                    "%.6f" % distance,
                    ("%.4f" % percentile) if percentile != "" else "",
                    drawn, len(nt),
                ])

    print("composition written for %d bins" % len(wanted), file=sys.stderr)


if __name__ == "__main__":
    main()
