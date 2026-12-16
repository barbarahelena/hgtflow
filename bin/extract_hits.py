#!/usr/bin/env python3
"""Cut osmotool's gene hits out of the bins they were found in.

Input is the merged gene_coordinates.tsv of an osmoflow annotate run:

    sample  gene  protein_id  contig  start  end  strand  gene_index

Coordinates are Prodigal's: 1-based and inclusive, on the contig as written in the
bin FASTA, with strand 1 or -1. For each hit this writes the nucleotide sequence
(needed for GC3, tetranucleotide and identity) and its translation (needed for the
trees), so no gene caller has to run again.

Sequence names are '<bin>|<protein_id>', which keys back to the genome table.
A per-hit table records the coordinates, the contig length and the distance to the
nearer contig end, which later decides whether the hit has enough genomic context
for the mobile-element and synteny checks.
"""

import argparse
import gzip
import os
import sys

# Bacterial/archaeal code (translation table 11). Only the stop codons differ from
# the standard code, and those differences do not touch table 1 vs 11 here.
CODONS = {}
_BASES = "TCAG"
_AAS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
_i = 0
for _b1 in _BASES:
    for _b2 in _BASES:
        for _b3 in _BASES:
            CODONS[_b1 + _b2 + _b3] = _AAS[_i]
            _i += 1

COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn",
                           "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def translate(seq):
    """Translate a CDS. Table 11; an incomplete trailing codon is dropped, and a
    single trailing stop is removed. Internal stops are kept as '*' and reported."""
    aa = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa.append(CODONS.get(seq[i:i + 3].upper(), "X"))
    if aa and aa[-1] == "*":
        aa.pop()
    return "".join(aa)


def read_fasta(path):
    """Yield (name, sequence). The name is the first whitespace-delimited token."""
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
    """Bin name as it appears in the coordinates table: the FASTA name without suffix."""
    base = os.path.basename(path)
    for suffix in (".fa.gz", ".fna.gz", ".fasta.gz", ".fa", ".fna", ".fasta"):
        if base.endswith(suffix):
            return base[:-len(suffix)]
    return os.path.splitext(base)[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--coordinates", required=True)
    ap.add_argument("--genes", required=True, help="comma-separated gene names to extract")
    ap.add_argument("--bins", nargs="+", required=True, help="bin FASTA files")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--out-hits", required=True)
    args = ap.parse_args()

    genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    gene_set = set(genes)
    bins = {bin_name(p): p for p in args.bins}

    # --- coordinates for the genes and bins of this chunk --------------------
    # Keyed by bin so each FASTA is read once.
    wanted = {}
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
            if gene not in gene_set or sample not in bins:
                continue
            try:
                start_i, end_i, strand_i = int(start), int(end), int(strand)
            except ValueError:
                continue
            wanted.setdefault(sample, []).append(
                (gene, protein_id, contig, start_i, end_i, strand_i, parts[7]))

    if args.out_dir and not os.path.isdir(args.out_dir):
        os.makedirs(args.out_dir, exist_ok=True)
    faa_out = {g: open(os.path.join(args.out_dir, g + ".faa"), "w") for g in genes}
    fna_out = {g: open(os.path.join(args.out_dir, g + ".fna"), "w") for g in genes}

    n_written = 0
    n_missing_contig = 0
    n_internal_stop = 0
    with open(args.out_hits, "w") as hits:
        hits.write("\t".join([
            "seq_name", "gene", "bin", "protein_id", "contig", "start", "end",
            "strand", "gene_index", "nt_length", "aa_length", "contig_length",
            "distance_to_contig_end", "internal_stops"]) + "\n")

        for sample, records in sorted(wanted.items()):
            contigs = dict(read_fasta(bins[sample]))
            for gene, protein_id, contig, start, end, strand, gene_index in records:
                seq = contigs.get(contig)
                if seq is None:
                    n_missing_contig += 1
                    continue
                # 1-based inclusive -> python slice
                nt = seq[start - 1:end]
                if strand == -1:
                    nt = revcomp(nt)
                aa = translate(nt)
                internal = aa.count("*")
                if internal:
                    n_internal_stop += 1

                name = "%s|%s" % (sample, protein_id)
                faa_out[gene].write(">%s\n%s\n" % (name, aa))
                fna_out[gene].write(">%s\n%s\n" % (name, nt))
                n_written += 1

                hits.write("\t".join(str(x) for x in [
                    name, gene, sample, protein_id, contig, start, end, strand,
                    gene_index, len(nt), len(aa), len(seq),
                    min(start - 1, len(seq) - end), internal]) + "\n")

    for fh in list(faa_out.values()) + list(fna_out.values()):
        fh.close()

    print("extracted %d hits from %d bins" % (n_written, len(wanted)), file=sys.stderr)
    if n_missing_contig:
        print("warning: %d hits named a contig absent from its bin FASTA"
              % n_missing_contig, file=sys.stderr)
    if n_internal_stop:
        print("note: %d hits translate with an internal stop (truncated or "
              "frameshifted call)" % n_internal_stop, file=sys.stderr)


if __name__ == "__main__":
    main()
