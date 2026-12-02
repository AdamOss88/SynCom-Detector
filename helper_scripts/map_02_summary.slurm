#!/bin/bash
#SBATCH --job-name=map_summary
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --constraint=cal
#
# =============================================================================
#  After all samples are mapped:
#    6  gene-level counts      featureCounts on all BAMs  -> 06_featurecounts/
#       genes detected per genome and sample (>= GENE_MIN_READS read pairs)
#    -  genome-level table     CoverM + gene breadth, reads per million clean reads
#                                                       -> 05_coverm/genome_level.tsv
#    -  detection calls        when 00_sample_info/sample_metadata.tsv gives SynCom+/-
#                                                       -> 05_coverm/syncom_detection.tsv
#    -  MultiQC report         -> 00_sample_info/multiqc_mapping/
#  Submitted by 4.MappingRNAseq.sh after the sample jobs.
# =============================================================================

set -euo pipefail
shopt -s nullglob
CONFIG="${SLURM_SUBMIT_DIR:-$PWD}/helper_scripts/map_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Submit through 4.MappingRNAseq.sh." >&2; exit 1; }
source "$CONFIG"

EXP="${1:-}"
[[ -n "$EXP" && -d "$EXP" ]] || die "Usage: sbatch helper_scripts/map_02_summary.slurm /path/to/EXPERIMENT"
EXP="$(cd "$EXP" && pwd)"
INFO="$EXP/00_sample_info"; SS="$INFO/samplesheet.csv"
D4="$EXP/04_mapping"; D5="$EXP/05_coverm"; D6="$EXP/06_featurecounts"
[[ -s "$SS" ]] || die "Sample sheet not found: $SS"
check_syncom_files
mkdir -p "$D5" "$D6"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

# ---------------- which samples are mapped -------------------------------------
mapfile -t SAMPLES < <(list_samples "$SS")
DONE_S=(); BAMS=(); MISSING=()
for s in "${SAMPLES[@]}"; do
  if [[ -f "$D4/$s/.done" && -s "$D4/$s/$s.bam" && -s "$D5/$s.coverm.tsv" ]]; then
    DONE_S+=("$s"); BAMS+=("$D4/$s/$s.bam")
  else
    MISSING+=("$s")
  fi
done
(( ${#DONE_S[@]} > 0 )) || die "No mapped samples yet in $D4"
log "Mapped samples: ${#DONE_S[@]} of ${#SAMPLES[@]}"
if (( ${#MISSING[@]} > 0 )); then
  printf '%s\n' "${MISSING[@]}" > "$INFO/mapping_unfinished.txt"
  log "NOT mapped (${#MISSING[@]}): ${MISSING[*]}"
  log "  -> run 4.MappingRNAseq.sh again once their preprocessing has finished (mapped samples are skipped)"
else
  rm -f "$INFO/mapping_unfinished.txt"
fi

# SynCom genome labels (only genomes listed in genome_metadata.tsv are reported)
TARGETS="$D5/.targets.txt"
awk -F'\t' 'NR > 1 && $1 != "" { print $1 }' "$GENOME_META" > "$TARGETS"

# ---------------- 6. featureCounts ---------------------------------------------
log "Step 6: featureCounts on ${#BAMS[@]} BAM files (strandedness $STRANDEDNESS, MAPQ >= $MIN_MAPQ)"
mod_load "$MODULE_SUBREAD"; need featureCounts
PAIR_OPT=(-p)
featureCounts 2>&1 | grep -q -- '--countReadPairs' && PAIR_OPT=(-p --countReadPairs)
# -C: pairs whose mates map to different contigs (e.g. two genomes) are not counted
featureCounts -T "$THREADS" "${PAIR_OPT[@]}" -C --primary -Q "$MIN_MAPQ" -s "$STRANDEDNESS" \
  -t CDS -g locus_tag -a "$SYNCOM_GFF" -o "$D6/featurecounts_raw.tsv" "${BAMS[@]}" \
  > "$D6/featurecounts.log" 2>&1 || die "featureCounts failed (see $D6/featurecounts.log)"
mod_unload "$MODULE_SUBREAD"

# Clean gene table: gene, genome, contig, start, end, strand, length, one column per sample
awk -F'\t' -v OFS='\t' '
  FILENAME == ARGV[1] { g[$2] = $1; next }
  /^#/ { next }
  $1 == "Geneid" {
    printf "gene\tgenome\tcontig\tstart\tend\tstrand\tlength"
    for (i = 7; i <= NF; i++) { n = $i; sub(/.*\//, "", n); sub(/\.bam$/, "", n); printf "\t%s", n }
    printf "\n"; next }
  { c = $2; sub(/;.*/, "", c); s = $3; sub(/;.*/, "", s); e = $4; sub(/.*;/, "", e); st = $5; sub(/;.*/, "", st)
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s", $1, (c in g ? g[c] : "unknown"), c, s, e, st, $6
    for (i = 7; i <= NF; i++) printf "\t%s", $i
    printf "\n" }' "$GENOME_DEF" "$D6/featurecounts_raw.tsv" > "$D6/gene_counts.tsv"

# Genes detected per genome and sample
awk -F'\t' -v OFS='\t' -v minr="$GENE_MIN_READS" '
  NR == 1 { for (i = 8; i <= NF; i++) smp[i] = $i; last = NF; next }
  { tot[$2]++; for (i = 8; i <= last; i++) if ($i + 0 >= minr) det[$2, i]++ }
  END {
    print "sample", "genome", "genes_total", "genes_detected", "genes_detected_pct"
    for (gnm in tot) for (i = 8; i <= last; i++)
      printf "%s\t%s\t%d\t%d\t%.1f\n", smp[i], gnm, tot[gnm], det[gnm, i], 100 * det[gnm, i] / tot[gnm]
  }' "$D6/gene_counts.tsv" | (read -r h; echo "$h"; sort -k1,1 -k2,2) > "$D6/genes_detected.tsv"
log "  gene counts: $D6/gene_counts.tsv ($(( $(wc -l < "$D6/gene_counts.tsv") - 1 )) genes)"

# ---------------- genome-level table --------------------------------------------
# reads_per_million = reads on the genome per million clean reads of the sample
# (clean read pairs x 2, from preprocessing); covered_fraction = covered_bases / length
log "Genome-level table"
{
  printf "sample\tgenome\treads\treads_per_million\trpkm\tcovered_fraction\tgenes_detected_pct\n"
  for s in "${DONE_S[@]}"; do
    rc="$EXP/03_host_removal/$s/$s.read_counts.tsv"
    clean=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "clean_pairs") c = i; next } { print $c; exit }' "$rc" 2>/dev/null || true)
    [[ "$clean" =~ ^[0-9]+$ && "$clean" -gt 0 ]] || { echo "WARNING: no clean read count for $s ($rc); reads_per_million set to NA" >&2; clean=0; }
    awk -F'\t' -v OFS='\t' -v s="$s" -v clean="$clean" '
      FILENAME == ARGV[1] { t[$1] = 1; next }
      FILENAME == ARGV[2] { if ($1 == s) gp[$2] = $5; next }
      FNR == 1 { next }
      ($1 in t) {
        rpm = (clean > 0 ? sprintf("%.3f", $2 / (2 * clean) * 1e6) : "NA")
        cf = ($5 > 0 ? sprintf("%.4f", $4 / $5) : "NA")
        print s, $1, $2, rpm, $3, cf, (($1 in gp) ? gp[$1] : "NA") }' \
      "$TARGETS" "$D6/genes_detected.tsv" "$D5/$s.coverm.tsv"
  done
} > "$D5/genome_level.tsv"

# Wide matrix: reads per million, genomes x samples
awk -F'\t' 'NR > 1 { v[$2, $1] = $4; if (!($2 in g)) { g[$2]; go[++ng] = $2 } if (!($1 in sm)) { sm[$1]; so[++ns] = $1 } }
  END { printf "genome"; for (j = 1; j <= ns; j++) printf "\t%s", so[j]; printf "\n"
        for (i = 1; i <= ng; i++) { printf "%s", go[i]; for (j = 1; j <= ns; j++) printf "\t%s", v[go[i], so[j]]; printf "\n" } }' \
  "$D5/genome_level.tsv" > "$D5/genome_reads_per_million.tsv"
log "  $D5/genome_level.tsv and $D5/genome_reads_per_million.tsv"

# ---------------- detection calls -----------------------------------------------
META="$INFO/sample_metadata.tsv"
if [[ -s "$META" ]]; then
  log "Detection calls using $META"
  bash "${SLURM_SUBMIT_DIR:-$PWD}/helper_scripts/detection_calls.sh" "$D5/genome_level.tsv" "$META" \
       "$D5/syncom_detection.tsv" "$DETECT_FOLD" "$DETECT_MIN_GENE_PCT" \
    || log "Detection calls skipped (see the error above)"
else
  TEMPLATE="$INFO/sample_metadata_template.tsv"
  { printf "sample\tsyncom\tcondition\n"; for s in "${SAMPLES[@]}"; do printf "%s\t\t\n" "$s"; done; } > "$TEMPLATE"
  log "No $META: detection calls skipped."
  log "  Fill in $TEMPLATE (syncom: + or -), save it as sample_metadata.tsv, then run (seconds, login node):"
  log "  bash 5.SynComDetection.sh $EXP"
fi
rm -f "$TARGETS"

# ---------------- MultiQC -------------------------------------------------------
mod_load "$MODULE_MULTIQC"; need multiqc
multiqc --force --fn_as_s_name -m bowtie2 -m samtools -m featurecounts \
  -o "$INFO/multiqc_mapping" -n mapping_multiqc.html "$D4" "$D6" > "$D6/multiqc.log" 2>&1 \
  || log "WARNING: MultiQC failed (see $D6/multiqc.log); the tables above are not affected"
mod_unload "$MODULE_MULTIQC"
log "Done. MultiQC: $INFO/multiqc_mapping/mapping_multiqc.html"
