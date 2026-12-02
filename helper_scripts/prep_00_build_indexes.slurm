#!/bin/bash
#SBATCH --job-name=prep_indexes
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --constraint=cal
#
# =============================================================================
#  Builds the tomato bowtie2 index (host removal) and the SortMeRNA rRNA index,
#  shared by all experiments. Submitted automatically by 3.PreprocessingRNAseq.sh
#  when an index is missing. Indexes that already exist are skipped.
#  Paths and modules are set in helper_scripts/prep_config.sh.
# =============================================================================

set -euo pipefail
CONFIG="${SLURM_SUBMIT_DIR:-$PWD}/helper_scripts/prep_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Submit through 3.PreprocessingRNAseq.sh (or from the folder that contains helper_scripts/)." >&2; exit 1; }
source "$CONFIG"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
make_local_tmp    # temporary files on the compute node's local disk

# ---------------- host (tomato) bowtie2 index ---------------------------------
if host_index_ready; then
  log "Host index exists: $HOST_INDEX (skipped)"
else
  [[ -s "$HOST_FASTA" ]] || die "HOST_FASTA not found: $HOST_FASTA"
  for f in $HOST_EXTRA_FASTA; do [[ -s "$f" ]] || die "HOST_EXTRA_FASTA file not found: $f"; done
  mkdir -p "$(dirname "$HOST_INDEX")"
  HOST_ALL="$MYLOCALSCRATCH/host_sequences.fa"
  log "Combining host sequences into $HOST_ALL"
  : > "$HOST_ALL"
  for f in "$HOST_FASTA" $HOST_EXTRA_FASTA; do
    if [[ "$f" == *.gz ]]; then gzip -dc "$f" >> "$HOST_ALL"; else cat "$f" >> "$HOST_ALL"; fi
  done
  log "Host: $(grep -c '^>' "$HOST_ALL") sequences"
  mod_load "$MODULE_BOWTIE2"; need bowtie2-build
  log "Building bowtie2 host index (about 1-2 h for the tomato genome)"
  bowtie2-build --threads "$THREADS" "$HOST_ALL" "$HOST_INDEX" > "$(dirname "$HOST_INDEX")/bowtie2-build.log" 2>&1
  mod_unload "$MODULE_BOWTIE2"
  host_index_ready || die "bowtie2-build finished but no index found at $HOST_INDEX"
  rm -f "$HOST_ALL"
  log "Host index ready: $HOST_INDEX"
fi

# ---------------- SortMeRNA rRNA index ----------------------------------------
# SortMeRNA builds its index on first use and reuses it from --idx-dir later.
# Running it once here on a single read builds the index safely before the
# array jobs start (they would otherwise all try to build it at the same time).
if sortmerna_index_ready; then
  log "SortMeRNA index exists: $SORTMERNA_IDX (skipped)"
else
  [[ -s "$SORTMERNA_DB" ]] || die "SORTMERNA_DB not found: $SORTMERNA_DB"
  mod_load "$MODULE_SORTMERNA"; need sortmerna
  mkdir -p "$SORTMERNA_IDX"
  TMPW="$MYLOCALSCRATCH/sortmerna_build"; mkdir -p "$TMPW"
  # one 100-nt read taken from the database itself
  awk '/^>/ { if (s) exit; next } { s = s $0 } END { print "@index_build_read"; print substr(s, 1, 100); print "+"; q = sprintf("%100s", ""); gsub(/ /, "I", q); print q }' \
    "$SORTMERNA_DB" > "$TMPW/one_read.fq"
  log "Building SortMeRNA index (can take an hour or more)"
  sortmerna --ref "$SORTMERNA_DB" --idx-dir "$SORTMERNA_IDX" --reads "$TMPW/one_read.fq" \
    --workdir "$TMPW/wd" --threads "$THREADS" > "$(dirname "$SORTMERNA_IDX")/sortmerna_index_build.log" 2>&1
  mod_unload "$MODULE_SORTMERNA"
  sortmerna_index_ready || die "SortMeRNA finished but $SORTMERNA_IDX is empty"
  log "SortMeRNA index ready: $SORTMERNA_IDX"
fi

log "Done."
