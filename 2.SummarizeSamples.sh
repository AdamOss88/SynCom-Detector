#!/bin/bash
#SBATCH --job-name=fq_summary
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --constraint=cal
#
# =============================================================================
#  2. Set up the experiment folder, summarize the raw RNA-seq data and write
#  the sample sheet.
#
#  Expected layout (experiment folder, e.g. PST-SAL):
#    PST-SAL/raw_data/<sample>/<...>_1.fq.gz  <...>_2.fq.gz   (paired-end; usually
#                                                             2 lanes = 4 files)
#  Read 1 / read 2 are recognised from the end of the file name:
#    _1.fq.gz / _2.fq.gz,  _R1.fq.gz / _R2.fq.gz,  _R1_001.fastq.gz / _R2_001.fastq.gz
#
#  Created inside the experiment folder (raw_data is left untouched):
#    00_sample_info/    samplesheet.csv, file_summary.tsv, sample_summary.tsv, problems.txt
#    01_fastp/  02_sortmerna/  03_host_removal/  04_mapping/  05_coverm/  06_featurecounts/  logs/
#
#  Usage (one or more experiment folders)
#    Quick mode (file names, pairing, sizes, read length; a few minutes,
#    fine on the login node):
#      bash 2.SummarizeSamples.sh /path/to/PST-SAL
#    Deep mode (also counts every read and checks MD5 sums when the sample
#    folder has an MD5 file; reads all data, so submit it as a job):
#      mkdir -p logs && sbatch 2.SummarizeSamples.sh --deep /path/to/PST-SAL
# =============================================================================

set -euo pipefail
shopt -s nullglob

# ----------------------------- settings --------------------------------------
RAW_SUBDIR="raw_data"                   # folder with the sample folders, inside each experiment
INFO_SUBDIR="00_sample_info"            # sample sheet and summaries
STEP_DIRS=(01_fastp 02_sortmerna 03_host_removal 04_mapping 05_coverm 06_featurecounts logs)
THREADS="${SLURM_CPUS_PER_TASK:-4}"     # parallel files in deep mode
EXPECTED_FILES=4                        # files per sample; other numbers are reported
# -----------------------------------------------------------------------------

DEEP=0
EXP_DIRS=()
for a in "$@"; do
  case "$a" in
    --deep) DEEP=1 ;;
    -h|--help) sed -n '9,30p' "$0"; exit 0 ;;
    *) EXP_DIRS+=("$a") ;;
  esac
done
(( ${#EXP_DIRS[@]} > 0 )) || { echo "Usage: bash $0 [--deep] <experiment folder> [<experiment folder> ...]" >&2; exit 1; }

log() { echo "[$(date '+%F %T')] $*"; }

DECOMP="gzip -dc"
command -v pigz >/dev/null 2>&1 && DECOMP="pigz -dc -p 2"
export DECOMP

# Longest read among the first 1000 reads (fast; does not read the whole file)
read_length() {
  { $DECOMP "$1" 2>/dev/null || true; } | head -n 4000 \
    | awk 'NR % 4 == 2 { l = length($0); if (l > m) m = l } END { print m + 0 }'
}

# Deep-mode worker: path -> path, reads, file check, md5 status
count_one() {
  set -o pipefail
  local f="$1" dir name lines reads ok md5f expect got md5="no_md5_file"
  dir="$(dirname "$f")"; name="$(basename "$f")"
  if lines=$($DECOMP "$f" | wc -l); then
    reads=$((lines / 4)); ok="ok"; (( lines % 4 == 0 )) || ok="line_count_not_multiple_of_4"
  else
    reads="NA"; ok="corrupt_or_truncated"
  fi
  for md5f in "$dir"/MD5.txt "$dir"/md5.txt "$dir"/*.md5; do
    [[ -f "$md5f" ]] || continue
    expect=$(awk -v n="$name" '{ p = $2; sub(/^\*/, "", p); sub(/.*\//, "", p); if (p == n) { print $1; exit } }' "$md5f")
    [[ -n "$expect" ]] || continue
    got=$(md5sum "$f" | cut -d' ' -f1)
    if [[ "${got,,}" == "${expect,,}" ]]; then md5="ok"; else md5="MISMATCH"; fi
    break
  done
  printf "%s\t%s\t%s\t%s\n" "$f" "$reads" "$ok" "$md5"
}
export -f count_one

summarise_experiment() {
  local exp_abs exp raw out problems file_list metrics deep_res sdir sample files f name key keys u unit f1 f2 r n_samples used_units
  exp_abs="$(cd "$1" && pwd)"
  exp="$(basename "$exp_abs")"
  raw="$exp_abs/$RAW_SUBDIR"
  out="$exp_abs/$INFO_SUBDIR"

  echo
  log "===== Experiment $exp ====="
  [[ -d "$raw" ]] || { echo "ERROR: $raw not found (expected the raw files in $exp/$RAW_SUBDIR/<sample>/)" >&2; return 1; }

  # ---- folder structure for the pipeline steps ----
  mkdir -p "$out"
  for d in "${STEP_DIRS[@]}"; do mkdir -p "$exp_abs/$d"; done
  log "Folders ready in $exp_abs: $INFO_SUBDIR ${STEP_DIRS[*]}"

  problems="$out/problems.txt"; : > "$problems"
  problem() { echo "$*" >> "$problems"; echo "PROBLEM: $*" >&2; }

  # ---- 1. find samples and pair the files ----
  file_list="$out/.files.tsv"; : > "$file_list"     # experiment sample unit read path size
  printf "sample,experiment,unit,fastq_1,fastq_2\n" > "$out/samplesheet.csv"
  n_samples=0
  for sdir in "$raw"/*/; do
    sdir="${sdir%/}"; sample="$(basename "$sdir")"
    files=("$sdir"/*.fq.gz "$sdir"/*.fastq.gz)
    (( ${#files[@]} > 0 )) || continue
    n_samples=$((n_samples + 1))
    (( ${#files[@]} == EXPECTED_FILES )) || problem "$exp/$sample has ${#files[@]} FASTQ files (expected $EXPECTED_FILES)"

    declare -A R1=() R2=()
    for f in "${files[@]}"; do
      name="$(basename "$f")"
      if [[ "$name" =~ ^(.+)_R?([12])(_001)?\.(fq|fastq)\.gz$ ]]; then
        key="${BASH_REMATCH[1]}"
        if [[ "${BASH_REMATCH[2]}" == 1 ]]; then R1[$key]="$f"; else R2[$key]="$f"; fi
      else
        problem "$exp/$sample: cannot tell read 1 from read 2 in file name $name"
      fi
    done

    keys=$(printf '%s\n' "${!R1[@]}" "${!R2[@]}" | sort -u)
    u=0; used_units=""
    while read -r key; do
      [[ -n "$key" ]] || continue
      u=$((u + 1))
      if [[ "$key" =~ _(L[0-9]+)$ ]]; then unit="${BASH_REMATCH[1]}"; else unit="U$u"; fi
      # The same lane number can come from two sequencing runs (e.g. a top-up run on
      # another flowcell): then the run ID before the lane is added to keep units unique.
      if [[ " $used_units " == *" $unit "* ]]; then
        if [[ "$key" =~ _([^_]+_L[0-9]+)$ ]]; then unit="${BASH_REMATCH[1]}"; else unit="${unit}_$u"; fi
        if [[ " $used_units " == *" $unit "* ]]; then unit="${unit}_$u"; fi
      fi
      used_units="$used_units $unit"
      f1="${R1[$key]:-}"; f2="${R2[$key]:-}"
      if [[ -z "$f1" || -z "$f2" ]]; then
        problem "$exp/$sample: unpaired file for ${key} (read $([[ -z $f1 ]] && echo 1 || echo 2) missing)"
        continue
      fi
      printf "%s,%s,%s,%s,%s\n" "$sample" "$exp" "$unit" "$f1" "$f2" >> "$out/samplesheet.csv"
      for r in 1 2; do
        f=$([[ $r == 1 ]] && echo "$f1" || echo "$f2")
        printf "%s\t%s\t%s\tR%s\t%s\t%s\n" "$exp" "$sample" "$unit" "$r" "$f" "$(stat -c %s "$f")" >> "$file_list"
      done
    done <<< "$keys"
    unset R1 R2
  done
  log "$n_samples samples in $RAW_SUBDIR/"
  if [[ ! -s "$file_list" ]]; then
    problem "No paired FASTQ files found in $raw"
    rm -f "$file_list"; return 1
  fi

  # ---- 2. per-file metrics ----
  log "Reading the start of each file for read length"
  metrics="$out/.metrics.tsv"; : > "$metrics"
  while IFS=$'\t' read -r _ _ _ _ f _; do
    printf "%s\t%s\n" "$f" "$(read_length "$f")" >> "$metrics"
  done < "$file_list"

  deep_res="$out/.deep.tsv"; : > "$deep_res"
  if [[ $DEEP == 1 ]]; then
    log "Counting reads in $(wc -l < "$file_list") files, $THREADS at a time (this reads all the data)"
    cut -f5 "$file_list" | xargs -P "$THREADS" -I{} bash -c 'count_one "$1"' _ {} > "$deep_res"
  fi

  # ---- 3. summaries ----
  awk -F'\t' -v OFS='\t' -v deep="$DEEP" -v prob="$problems" \
      -v fs="$out/file_summary.tsv" -v ss="$out/sample_summary.tsv" \
      -v metrics="$metrics" -v deepres="$deep_res" '
    FILENAME == metrics { len[$1] = $2; next }
    FILENAME == deepres { rd[$1] = $2; chk[$1] = $3; md5[$1] = $4; next }
    FNR == 1 {
      h = "experiment\tsample\tunit\tread\tfile\tsize_GB\tread_length"
      if (deep) h = h "\treads\tfile_check\tmd5"
      print h > fs
    }
    {
      ex = $1; s = $2; u = $3; r = $4; f = $5; gb = $6 / 1e9
      n = f; sub(/.*\//, "", n)
      line = ex OFS s OFS u OFS r OFS n OFS sprintf("%.2f", gb) OFS len[f]
      if (deep) line = line OFS rd[f] OFS chk[f] OFS md5[f]
      print line > fs
      key = ex SUBSEP s
      if (!(key in nf)) order[++ns] = key
      nf[key]++; sgb[key] += gb; rl[key] = (len[f] > rl[key] ? len[f] : rl[key])
      if (r == "R1") { units[key]++; if (deep) pairs[key] += rd[f] }
      if (deep) {
        if (r == "R1") r1[key, u] = rd[f]; else r2[key, u] = rd[f]
        if (chk[f] != "ok") print ex "/" s ": " n " " chk[f] >> prob
        if (md5[f] == "MISMATCH") print ex "/" s ": " n " MD5 mismatch" >> prob
        if (md5[f] == "no_md5_file") nomd5++
        if (r == "R2" && r1[key, u] != r2[key, u]) print ex "/" s " " u ": read 1 and read 2 have different read counts (" r1[key, u] " vs " r2[key, u] ")" >> prob
      }
    }
    END {
      h = "experiment\tsample\tpaired_files\tlane_pairs\tsize_GB\tread_length"
      if (deep) h = h "\tread_pairs_M"
      print h > ss
      for (i = 1; i <= ns; i++) {
        k = order[i]; split(k, p, SUBSEP)
        line = p[1] OFS p[2] OFS nf[k] OFS units[k] OFS sprintf("%.2f", sgb[k]) OFS rl[k]
        if (deep) line = line OFS sprintf("%.2f", pairs[k] / 1e6)
        print line > ss
      }
      if (deep && nomd5) print "Note: " nomd5 " files had no MD5 file to check against" > "/dev/stderr"
    }' "$metrics" "$deep_res" "$file_list"

  # Read lengths that differ from the most common one
  awk -F'\t' 'NR > 1 { c[$7]++; k = $1 "/" $2; if (!((k, $7) in seen)) { seen[k, $7] = 1; n[$7] = n[$7] " " k } } END {
      for (l in c) if (c[l] > m) { m = c[l]; top = l }
      for (l in c) if (l != top) print "Read length " l " (most files: " top ") in:" n[l] }' \
    "$out/file_summary.tsv" | sort -u >> "$problems"

  # Status per sample: CHECK if the sample is named anywhere in problems.txt
  awk -F'\t' -v OFS='\t' '
    FILENAME == ARGV[1] { line[FNR] = $0; next }
    FNR == 1 { print $0, "status"; next }
    { k = $1 "/" $2; st = "ok"
      for (i in line) if (index(line[i], k ":") || index(line[i], k " ") || line[i] ~ (" " k "( |$)")) { st = "CHECK"; break }
      print $0, st }' "$problems" "$out/sample_summary.tsv" > "$out/.ss.tmp" && mv "$out/.ss.tmp" "$out/sample_summary.tsv"

  rm -f "$file_list" "$metrics" "$deep_res"

  # ---- 4. overview ----
  awk -F'\t' -v deep="$DEEP" -v ex="$exp" 'NR > 1 {
      ns++; gb += $5
      if (deep) { v = $7 + 0; rp += v; if (ns == 1 || v < mn) mn = v; if (v > mx) mx = v }
    } END {
      printf "%s: %d samples, %.1f GB", ex, ns, gb
      if (deep) printf ", %.1f M read pairs (per sample %.1f-%.1f M)", rp, mn, mx
      printf "\n"
    }' "$out/sample_summary.tsv"
  echo "  Sample sheet : $out/samplesheet.csv ($(( $(wc -l < "$out/samplesheet.csv") - 1 )) read pairs)"
  echo "  Per sample   : $out/sample_summary.tsv"
  echo "  Per file     : $out/file_summary.tsv"
  if [[ -s "$problems" ]]; then
    echo "  Problems ($(wc -l < "$problems")), see $problems:"; head -n 20 "$problems" | sed 's/^/    /'
  else
    echo "  No problems found."
  fi
}

log "Mode: $([[ $DEEP == 1 ]] && echo 'deep (counting reads, checking MD5)' || echo quick)"
status=0
for e in "${EXP_DIRS[@]}"; do
  if [[ ! -d "$e" ]]; then echo "ERROR: experiment folder not found: $e" >&2; status=1; continue; fi
  summarise_experiment "$e" || status=1
done
exit $status
