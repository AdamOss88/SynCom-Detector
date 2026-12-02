#!/bin/bash
#SBATCH --job-name=map_reads
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --constraint=cal
#
# =============================================================================
#  One sample (one array task per sample in the sample sheet):
#    4  competitive mapping   bowtie2 vs all SynCom genomes, sorted BAM
#                                                  -> 04_mapping/<sample>/
#    5  genome-level counts   CoverM genome (identity and MAPQ filters)
#                                                  -> 05_coverm/<sample>.coverm.tsv
#  Gene-level counts (featureCounts) run for all samples together in map_02_summary.
#  Submitted by 4.MappingRNAseq.sh. A finished sample is skipped
#  (delete 04_mapping/<sample>/.done to redo it).
# =============================================================================

set -euo pipefail
CONFIG="${SLURM_SUBMIT_DIR:-$PWD}/helper_scripts/map_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Submit through 4.MappingRNAseq.sh." >&2; exit 1; }
source "$CONFIG"

EXP="${1:-}"
[[ -n "$EXP" && -d "$EXP" ]] || die "Usage: sbatch --array=1-N helper_scripts/map_01_sample.slurm /path/to/EXPERIMENT"
EXP="$(cd "$EXP" && pwd)"
SS="$EXP/00_sample_info/samplesheet.csv"
[[ -s "$SS" ]] || die "Sample sheet not found: $SS"
check_syncom_files
syncom_index_ready || die "SynCom index not found ($SYNCOM_INDEX); the index job has not finished successfully."

TASK="${SLURM_ARRAY_TASK_ID:-}"
[[ "$TASK" =~ ^[0-9]+$ ]] || die "No array task number (submit through 4.MappingRNAseq.sh)"
mapfile -t SAMPLES < <(list_samples "$SS")
(( TASK >= 1 && TASK <= ${#SAMPLES[@]} )) || die "Task $TASK is outside 1-${#SAMPLES[@]} (number of samples)"
SAMPLE="${SAMPLES[$((TASK - 1))]}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

IN="$EXP/03_host_removal/$SAMPLE"
R1="$IN/${SAMPLE}_clean_R1.fq.gz"; R2="$IN/${SAMPLE}_clean_R2.fq.gz"
D4="$EXP/04_mapping/$SAMPLE"; D5="$EXP/05_coverm"
DONE="$D4/.done"
log "Sample $SAMPLE (task $TASK of ${#SAMPLES[@]}), $THREADS threads"
if [[ -f "$DONE" ]]; then log "$SAMPLE already mapped; delete $DONE to redo it"; exit 0; fi
[[ -f "$IN/.done" && -s "$R1" && -s "$R2" ]] || die "Clean reads for $SAMPLE not found or preprocessing not finished ($IN)"
mkdir -p "$D4" "$D5"

make_local_tmp
WORK="$MYLOCALSCRATCH/$SAMPLE"; mkdir -p "$WORK"
BAM="$WORK/$SAMPLE.bam"

# ---------------- 4. competitive mapping ---------------------------------------
# Every read goes to its best place among all SynCom genomes.
# Unaligned reads are not kept (--no-unal); the read-count table from
# preprocessing gives the total for normalization.
log "Step 4: bowtie2 vs SynCom reference"
mod_load "$MODULE_BOWTIE2"; need bowtie2
mod_load "$MODULE_SAMTOOLS"; need samtools
ST=$(( THREADS > 4 ? 4 : THREADS ))
bowtie2 -p "$THREADS" --no-unal -x "$SYNCOM_INDEX" -1 "$R1" -2 "$R2" 2> "$D4/$SAMPLE.bowtie2.log" \
  | samtools sort -@ "$ST" -m 2G -T "$WORK/sort" -o "$BAM" - \
  || die "Mapping failed for $SAMPLE (see $D4/$SAMPLE.bowtie2.log)"
samtools index "$BAM"
samtools flagstat -@ "$ST" "$BAM" > "$D4/$SAMPLE.flagstat.txt"
samtools idxstats "$BAM" > "$D4/$SAMPLE.idxstats.txt"
log "  $(grep -m1 'overall alignment rate' "$D4/$SAMPLE.bowtie2.log" || echo 'alignment rate not found in log')"

# ---------------- 5. CoverM genome-level counts --------------------------------
log "Step 5: CoverM genome (identity >= $MIN_IDENTITY%, aligned >= $MIN_ALIGNED%, MAPQ >= $MIN_MAPQ)"
CBAM="$BAM"
if (( MIN_MAPQ > 0 )); then
  mkdir -p "$WORK/q"; CBAM="$WORK/q/$SAMPLE.bam"
  samtools view -@ "$ST" -b -q "$MIN_MAPQ" -o "$CBAM" "$BAM"
fi
mod_unload "$MODULE_SAMTOOLS"; mod_unload "$MODULE_BOWTIE2"
load_container_runtime
[[ -s "$COVERM_SIF" ]] || die "CoverM image not found: $COVERM_SIF (run 4.MappingRNAseq.sh, which downloads it)"
# -B makes the local scratch and the SynCom reference folder visible inside the container
$SING exec -B "$MYLOCALSCRATCH" -B "$(dirname "$GENOME_DEF")" "$COVERM_SIF" \
  coverm genome --bam-files "$CBAM" --genome-definition "$GENOME_DEF" \
  --min-read-percent-identity "$MIN_IDENTITY" --min-read-aligned-percent "$MIN_ALIGNED" \
  --min-covered-fraction 0 --methods count rpkm covered_bases length -t "$THREADS" \
  > "$WORK/$SAMPLE.coverm.tsv" 2> "$D4/$SAMPLE.coverm.log" \
  || die "CoverM failed for $SAMPLE (see $D4/$SAMPLE.coverm.log)"
[[ -n "$MODULE_SINGULARITY" ]] && mod_unload "$MODULE_SINGULARITY"
# keep a simple header: genome, reads, rpkm, covered_bases, length
{ printf "genome\treads\trpkm\tcovered_bases\tlength\n"; tail -n +2 "$WORK/$SAMPLE.coverm.tsv"; } > "$D5/$SAMPLE.coverm.tsv"

mv "$BAM" "$BAM.bai" "$D4/"
touch "$DONE"
log "Finished $SAMPLE"
