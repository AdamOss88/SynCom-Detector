#!/bin/bash
#SBATCH --job-name=prep_reads
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --constraint=cal
#
# =============================================================================
#  Preprocessing of one sample (one array task per sample in the sample sheet):
#    1  trimming and QC        fastp, per lane; lanes then merged   -> 01_fastp/<sample>/
#    2  rRNA removal           SortMeRNA (pairs where neither mate is rRNA) -> 02_sortmerna/<sample>/
#    3  host read removal      bowtie2 vs tomato; keep pairs where both mates are unmapped
#                                                                   -> 03_host_removal/<sample>/
#  Final reads for mapping: 03_host_removal/<sample>/<sample>_clean_R1.fq.gz / _R2.fq.gz
#
#  Submitted by 3.PreprocessingRNAseq.sh (one array task per sample).
#  A sample that finished before is skipped (delete 03_host_removal/<sample>/.done to redo it).
# =============================================================================

set -euo pipefail
CONFIG="${SLURM_SUBMIT_DIR:-$PWD}/helper_scripts/prep_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Submit through 3.PreprocessingRNAseq.sh (or from the folder that contains helper_scripts/)." >&2; exit 1; }
source "$CONFIG"

EXP="${1:-}"
[[ -n "$EXP" && -d "$EXP" ]] || die "Usage: sbatch --array=1-N helper_scripts/prep_01_reads.slurm /path/to/EXPERIMENT"
EXP="$(cd "$EXP" && pwd)"
SS="$EXP/00_sample_info/samplesheet.csv"
[[ -s "$SS" ]] || die "Sample sheet not found: $SS (run 2.SummarizeSamples.sh first)"
host_index_ready      || die "Host index not found ($HOST_INDEX); the index job has not finished successfully."
sortmerna_index_ready || die "SortMeRNA index not found ($SORTMERNA_IDX); the index job has not finished successfully."

TASK="${SLURM_ARRAY_TASK_ID:-${2:-}}"
[[ "$TASK" =~ ^[0-9]+$ ]] || die "No array task number (submit with --array, or give it as 2nd argument for a test)"
mapfile -t SAMPLES < <(tail -n +2 "$SS" | tr -d '\r' | cut -d, -f1 | awk 'NF && !seen[$0]++')
(( TASK >= 1 && TASK <= ${#SAMPLES[@]} )) || die "Task $TASK is outside 1-${#SAMPLES[@]} (number of samples)"
SAMPLE="${SAMPLES[$((TASK - 1))]}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

D1="$EXP/01_fastp/$SAMPLE"
D2="$EXP/02_sortmerna/$SAMPLE"
D3="$EXP/03_host_removal/$SAMPLE"
DONE="$D3/.done"
log "Sample $SAMPLE (task $TASK of ${#SAMPLES[@]}), $THREADS threads"
if [[ -f "$DONE" ]]; then log "$SAMPLE already finished; delete $DONE to redo it"; exit 0; fi
mkdir -p "$D1" "$D2" "$D3"

# Working files on the compute node's local disk (removed when the job ends)
make_local_tmp
WORK="$MYLOCALSCRATCH/$SAMPLE"; mkdir -p "$WORK"
# Rough space check: up to ~3x the compressed input is needed at the peak (SortMeRNA)
IN_KB=$(tail -n +2 "$SS" | tr -d '\r' | awk -F, -v s="$SAMPLE" '$1 == s { print $4; print $5 }' | xargs du -kL | awk '{ t += $1 } END { print t + 0 }')
if (( $(free_kb "$WORK") < 3 * IN_KB )); then
  log "WARNING: $(( $(free_kb "$WORK") / 1048576 )) GB free on local disk, input is $(( IN_KB / 1048576 )) GB; the job may run out of space"
fi

# ---------------- 1. fastp (per lane) -----------------------------------------
log "Step 1: fastp"
mod_load "$MODULE_FASTP"; need fastp
FT=$(( THREADS > 16 ? 16 : THREADS ))     # fastp uses at most 16 threads
RAW_PAIRS=0; TRIM_PAIRS=0; N_UNITS=0
: > "$WORK/units_R1.txt"; : > "$WORK/units_R2.txt"; : > "$WORK/units_in.txt"
while IFS=, read -r s _ unit f1 f2; do
  [[ "$s" == "$SAMPLE" ]] || continue
  [[ -s "$f1" && -s "$f2" ]] || die "Input file missing: $f1 / $f2"
  grep -qxF "$f1" "$WORK/units_in.txt" 2>/dev/null && die "$(basename "$f1") is listed twice for $SAMPLE in $SS"
  echo "$f1" >> "$WORK/units_in.txt"
  N_UNITS=$((N_UNITS + 1))
  tag="${SAMPLE}_${unit}"
  # Two rows with the same unit name (sample sheet from an older 2.SummarizeSamples.sh):
  # give the second its own file names, so it cannot overwrite the first.
  if grep -qxF "$WORK/${tag}_R1.fq.gz" "$WORK/units_R1.txt"; then
    tag="${tag}_${N_UNITS}"
    log "  NOTE: unit name $unit used twice for $SAMPLE; this one is processed as ${tag#${SAMPLE}_}"
  fi
  log "  ${tag#${SAMPLE}_}: $(basename "$f1") + $(basename "$f2")"
  fastp -i "$f1" -I "$f2" -o "$WORK/${tag}_R1.fq.gz" -O "$WORK/${tag}_R2.fq.gz" \
    --detect_adapter_for_pe --correction --length_required "$MIN_LEN" $FASTP_EXTRA \
    --thread "$FT" --json "$D1/$tag.fastp.json" --html "$D1/$tag.fastp.html" \
    --report_title "$SAMPLE $unit" 2> "$D1/$tag.fastp.log"
  # first two "total_reads" in the JSON = summary before / after filtering (both mates)
  read -r before after < <(grep -o '"total_reads": *[0-9]*' "$D1/$tag.fastp.json" | head -n 2 | grep -o '[0-9]*$' | tr '\n' ' ') || true
  [[ "${before:-}" =~ ^[0-9]+$ && "${after:-}" =~ ^[0-9]+$ ]] || die "Could not read read counts from $D1/$tag.fastp.json"
  RAW_PAIRS=$((RAW_PAIRS + before / 2)); TRIM_PAIRS=$((TRIM_PAIRS + after / 2))
  echo "$WORK/${tag}_R1.fq.gz" >> "$WORK/units_R1.txt"
  echo "$WORK/${tag}_R2.fq.gz" >> "$WORK/units_R2.txt"
done < <(tail -n +2 "$SS" | tr -d '\r')
mod_unload "$MODULE_FASTP"
(( N_UNITS > 0 )) || die "No rows for sample $SAMPLE in $SS"

# merge lanes (gzip files can be concatenated directly)
T1="$WORK/trimmed_R1.fq.gz"; T2="$WORK/trimmed_R2.fq.gz"
mapfile -t U1 < "$WORK/units_R1.txt"; mapfile -t U2 < "$WORK/units_R2.txt"
cat "${U1[@]}" > "$T1"; rm -f "${U1[@]}"
cat "${U2[@]}" > "$T2"; rm -f "${U2[@]}"
log "  read pairs: raw $RAW_PAIRS, after trimming $TRIM_PAIRS ($N_UNITS lane(s))"
if [[ "$KEEP_INTERMEDIATE" == 1 ]]; then
  cp "$T1" "$D1/${SAMPLE}_trimmed_R1.fq.gz"; cp "$T2" "$D1/${SAMPLE}_trimmed_R2.fq.gz"
fi

# ---------------- 2. SortMeRNA (rRNA removal) ----------------------------------
# --paired_in: a pair counts as rRNA if either mate matches, so the 'other'
# output keeps only pairs in which neither mate is rRNA.
log "Step 2: SortMeRNA"
mod_load "$MODULE_SORTMERNA"; need sortmerna
SMR="$WORK/sortmerna"; mkdir -p "$SMR"
sortmerna --ref "$SORTMERNA_DB" --idx-dir "$SORTMERNA_IDX" \
  --reads "$T1" --reads "$T2" --workdir "$SMR/wd" \
  --fastx --aligned "$SMR/rRNA" --other "$SMR/non_rRNA" \
  --paired_in --out2 --num_alignments 1 --threads "$THREADS" \
  > "$D2/$SAMPLE.sortmerna.stdout" 2>&1 || die "SortMeRNA failed for $SAMPLE (see $D2/$SAMPLE.sortmerna.stdout)"
mod_unload "$MODULE_SORTMERNA"
rm -f "$SMR"/rRNA_*.f*q* "$SMR"/rRNA.f*q*                  # rRNA reads are not needed
for lg in "$SMR"/rRNA.log "$SMR"/wd/out/*.log; do [[ -f "$lg" ]] && { cp "$lg" "$D2/$SAMPLE.sortmerna.log"; break; }; done

# collect non-rRNA reads (compress if SortMeRNA wrote them uncompressed)
NR1="$WORK/non_rRNA_R1.fq.gz"; NR2="$WORK/non_rRNA_R2.fq.gz"
# (SortMeRNA 4.x names them non_rRNA_fwd / non_rRNA_rev; other spellings are also accepted)
for pair in "1:$NR1" "2:$NR2"; do
  r="${pair%%:*}"; dest="${pair#*:}"; src=()
  if [[ $r == 1 ]]; then pats=(fwd R1 1); else pats=(rev R2 2); fi
  for p in "${pats[@]}"; do
    for c in "$SMR"/non_rRNA_"$p".* "$SMR"/non_rRNA."$p".*; do [[ -e "$c" ]] && src+=("$c"); done
    (( ${#src[@]} > 0 )) && break
  done
  if (( ${#src[@]} != 1 )); then
    echo "Files written by SortMeRNA:" >&2; ls -l "$SMR" >&2
    die "Could not identify the non-rRNA read-$r file for $SAMPLE (send the list above to adapt the names)"
  fi
  if [[ "${src[0]}" == *.gz ]]; then mv "${src[0]}" "$dest"; else gzip -c "${src[0]}" > "$dest"; rm -f "${src[0]}"; fi
done
rm -rf "$SMR" "$T1" "$T2"
NONRRNA_PAIRS=$(count_reads "$NR1")
log "  non-rRNA read pairs: $NONRRNA_PAIRS"
if [[ "$KEEP_INTERMEDIATE" == 1 ]]; then
  cp "$NR1" "$D2/${SAMPLE}_non_rRNA_R1.fq.gz"; cp "$NR2" "$D2/${SAMPLE}_non_rRNA_R2.fq.gz"
fi

# ---------------- 3. host read removal (bowtie2 vs tomato) ---------------------
# Keep a pair only if both mates are unmapped (SAM flags 4 + 8 = 12).
log "Step 3: host removal (bowtie2)"
mod_load "$MODULE_BOWTIE2"; need bowtie2
mod_load "$MODULE_SAMTOOLS"; need samtools
C1="$WORK/clean_R1.fq.gz"; C2="$WORK/clean_R2.fq.gz"
bowtie2 -p "$THREADS" -x "$HOST_INDEX" -1 "$NR1" -2 "$NR2" 2> "$D3/$SAMPLE.bowtie2.log" \
  | samtools fastq -f 12 -F 256 -n -0 /dev/null -s /dev/null -1 "$C1" -2 "$C2" - \
  || die "Host removal failed for $SAMPLE (see $D3/$SAMPLE.bowtie2.log)"
mod_unload "$MODULE_SAMTOOLS"; mod_unload "$MODULE_BOWTIE2"
rm -f "$NR1" "$NR2"
CLEAN_PAIRS=$(count_reads "$C1")
(( CLEAN_PAIRS > 0 )) || die "No reads left after host removal for $SAMPLE"
mv "$C1" "$D3/${SAMPLE}_clean_R1.fq.gz"; mv "$C2" "$D3/${SAMPLE}_clean_R2.fq.gz"
log "  clean read pairs: $CLEAN_PAIRS"

# ---------------- per-sample read counts ---------------------------------------
awk -v s="$SAMPLE" -v raw="$RAW_PAIRS" -v tr="$TRIM_PAIRS" -v nr="$NONRRNA_PAIRS" -v cl="$CLEAN_PAIRS" 'BEGIN {
  OFS = "\t"
  print "sample", "raw_pairs", "trimmed_pairs", "non_rRNA_pairs", "clean_pairs", "pct_kept_trimming", "pct_rRNA", "pct_host", "pct_clean_of_raw"
  print s, raw, tr, nr, cl, \
    (raw ? sprintf("%.1f", 100 * tr / raw) : "NA"), \
    (tr ? sprintf("%.1f", 100 * (tr - nr) / tr) : "NA"), \
    (nr ? sprintf("%.1f", 100 * (nr - cl) / nr) : "NA"), \
    (raw ? sprintf("%.1f", 100 * cl / raw) : "NA")
}' > "$D3/$SAMPLE.read_counts.tsv"

touch "$DONE"
log "Finished $SAMPLE: $CLEAN_PAIRS of $RAW_PAIRS raw read pairs kept"
