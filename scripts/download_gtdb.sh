#!/bin/bash
#SBATCH --job-name=download_gtdb
#SBATCH --partition=staging
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --output=slurm-%x-%j.out

# Download the GTDB reference data hgtflow needs, release r226 (the release the
# HELIUS GTDB-Tk run used, see mag_results/summaries/batch*/nf_core_mag_software_mqc_versions.yml).
#
# The staging partition is used because compute nodes have no outbound internet.
# Submit with:  sbatch download_gtdb.sh
#
# STAGE splits the work, because the two halves have very different costs:
#   STAGE=small     the trees, taxonomy, metadata and marker MSA   (~0.6 GB, minutes)
#   STAGE=proteins  the protein reps: download, verify, unpack     (~94 GB, hours)
#   STAGE=all       both, in that order                            (the default)
# Run 'small' first if you want to start work before the big archive lands.
#
# What it fetches (~95 GB, mostly the protein reps):
#   bac120_r226.tree, ar53_r226.tree             species tree (reconciliation, AU test)
#   *_taxonomy_r226.tsv                          tip -> taxonomy
#   bac120_metadata_r226.tsv                     genome quality, representative flags
#   bac120_msa_reps_r226.faa                     marker MSA (marker-identity baseline)
#   gtdb_proteins_aa_reps_r226.tar.gz            protein reps, for the HMM search  (~94 GB)
#   gtdb_proteins_nt_reps_r226.tar.gz            OPTIONAL, set WITH_NT=1           (~133 GB)
#
# Re-running is safe: curl -C - resumes, and finished steps are skipped via .done markers.

set -euo pipefail

RELEASE=${RELEASE:-226}
BASE=https://data.gtdb.ecogenomic.org/releases/release${RELEASE}/${RELEASE}.0
DEST=${DEST:-/projects/0/prjs1784/data/gtdb/r${RELEASE}}
WITH_NT=${WITH_NT:-0}
STAGE=${STAGE:-all}

case "$STAGE" in
    small|proteins|all) ;;
    *) echo "STAGE must be small, proteins or all (got '$STAGE')" >&2; exit 2 ;;
esac

mkdir -p "$DEST"/{trees,taxonomy,metadata,proteins_aa,markers}
cd "$DEST"

fetch() {  # fetch <url-path> <local-file>
    local url="$BASE/$1" out="$2"
    if [ -s "$out.done" ]; then echo "[skip] $out"; return; fi
    echo "[get ] $out"
    curl -fSL --retry 10 --retry-delay 15 --retry-all-errors -C - -o "$out" "$url"
    touch "$out.done"
}

# The protein stage needs ~94 GB for the archive and ~300 GB unpacked. Finding that out
# after six hours of downloading is the expensive way to find it out.
check_space() {  # check_space <gigabytes needed>
    local need=$1 avail
    avail=$(df -BG --output=avail "$DEST" | tail -1 | tr -dc '0-9')
    if [ -n "$avail" ] && [ "$avail" -lt "$need" ]; then
        echo "Only ${avail} GB free at $DEST; the protein stage needs about ${need} GB" >&2
        echo "(94 GB archive plus ~300 GB unpacked). Free space or set DEST elsewhere." >&2
        exit 1
    fi
    echo "    ${avail} GB free, ${need} GB needed"
}

echo "=== GTDB r${RELEASE} -> $DEST"
echo "=== stage $STAGE, started $(date -Is)"

# --- small files -------------------------------------------------------------
if [ "$STAGE" != "proteins" ]; then
fetch "bac120_r226.tree"                  "trees/bac120_r${RELEASE}.tree"
fetch "ar53_r226.tree"                    "trees/ar53_r${RELEASE}.tree"
fetch "bac120_taxonomy_r226.tsv.gz"       "taxonomy/bac120_taxonomy_r${RELEASE}.tsv.gz"
fetch "ar53_taxonomy_r226.tsv.gz"         "taxonomy/ar53_taxonomy_r${RELEASE}.tsv.gz"
fetch "bac120_metadata_r226.tsv.gz"       "metadata/bac120_metadata_r${RELEASE}.tsv.gz"
fetch "ar53_metadata_r226.tsv.gz"         "metadata/ar53_metadata_r${RELEASE}.tsv.gz"
fetch "genomic_files_reps/bac120_msa_reps_r226.faa.gz" "markers/bac120_msa_reps_r${RELEASE}.faa.gz"

# --- decompress the taxonomy, so the pipeline can read it directly ------------
for g in taxonomy/*.tsv.gz; do
    [ -e "$g" ] || continue
    [ -s "${g%.gz}" ] || zcat "$g" > "${g%.gz}"
done
fi

# --- MD5SUM, to verify the big archives --------------------------------------
fetch "MD5SUM.txt" "MD5SUM.txt"

if [ "$STAGE" = "small" ]; then
    echo "=== stage 'small' done $(date -Is); run with STAGE=proteins for the rest"
    du -sh "$DEST"
    exit 0
fi

# --- protein reps ------------------------------------------------------------
echo "=== checking free space before the protein stage"
check_space 420
# One tar.gz with one faa per species representative, in nested directories.
fetch "genomic_files_reps/gtdb_proteins_aa_reps_r226.tar.gz" "proteins_aa/gtdb_proteins_aa_reps_r${RELEASE}.tar.gz"

if [ "$WITH_NT" = "1" ]; then
    mkdir -p nucleotides
    fetch "genomic_files_reps/gtdb_proteins_nt_reps_r226.tar.gz" "nucleotides/gtdb_proteins_nt_reps_r${RELEASE}.tar.gz"
fi

# --- verify the protein archive against the release MD5SUM -------------------
if [ ! -s proteins_aa/md5.ok ]; then
    echo "=== verifying gtdb_proteins_aa_reps_r${RELEASE}.tar.gz (this reads 94 GB)"
    want=$(awk '$2 ~ /gtdb_proteins_aa_reps/ {print $1}' MD5SUM.txt | head -1)
    if [ -n "$want" ]; then
        got=$(md5sum "proteins_aa/gtdb_proteins_aa_reps_r${RELEASE}.tar.gz" | awk '{print $1}')
        if [ "$want" = "$got" ]; then
            touch proteins_aa/md5.ok
            echo "    md5 OK"
        else
            echo "    MD5 MISMATCH: expected $want, got $got" >&2
            echo "    delete the file and its .done marker, then resubmit" >&2
            exit 1
        fi
    else
        echo "    no md5 for the protein archive in MD5SUM.txt; skipping the check" >&2
    fi
fi

# --- unpack, and index the per-genome protein files --------------------------
# The files are kept one per genome rather than concatenated: hgtflow searches a
# subset of GTDB (one representative per genus by default), and selecting whole
# files is far cheaper than filtering a 300 GB fasta.
if [ ! -s proteins_aa/unpacked.done ]; then
    echo "=== unpacking protein reps (~300 GB, ~113k files)"
    mkdir -p proteins_aa/faa
    tar -xzf "proteins_aa/gtdb_proteins_aa_reps_r${RELEASE}.tar.gz" -C proteins_aa/faa
    touch proteins_aa/unpacked.done
fi

# accession <TAB> absolute path, for every representative genome
if [ ! -s proteins_aa/protein_index.tsv ]; then
    echo "=== indexing protein files by accession"
    find "$PWD/proteins_aa/faa" \( -name '*_protein.faa' -o -name '*_protein.faa.gz' \) \
        | sort \
        | awk -F/ '{f=$NF; acc=f; sub(/_protein\.faa(\.gz)?$/,"",acc); print acc "\t" $0}' \
        > proteins_aa/protein_index.tsv
    echo "    $(wc -l < proteins_aa/protein_index.tsv) genomes indexed"
fi

if [ "$(wc -l < proteins_aa/protein_index.tsv)" -lt 1000 ]; then
    echo "WARNING: the protein index looks short. Check the layout under" >&2
    echo "         proteins_aa/faa and adjust the find pattern in this script." >&2
fi

cat > "$DEST/RELEASE_INFO.txt" <<EOF
GTDB release    : r${RELEASE}
source          : $BASE
downloaded      : $(date -Is)
host            : $(hostname)
matches         : GTDB-Tk 2.5.2 / gtdb_db r226, as used by the HELIUS nf-core/mag run
protein index   : proteins_aa/protein_index.tsv  (accession <TAB> path to its .faa)
EOF

echo "=== done $(date -Is)"
du -sh "$DEST"
