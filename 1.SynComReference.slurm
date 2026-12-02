#!/bin/bash
#SBATCH --job-name=syncom_ref
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --constraint=cal              # node type on the Picasso cluster; remove or adapt elsewhere
#
# =============================================================================
#  1. SynCom reference preparation, run once.
#
#  Input : one folder with the SynCom genomes as nucleotide FASTA, each file
#          named by its label in the key table (e.g. BV.fna, PP.fasta, PaP.fa;
#          .gz also accepted). Labels without a genome file (e.g. PT) are
#          skipped with a warning.
#  Steps : 1  parse key table, find genome files
#          2  standardize: uppercase, rename contigs <LABEL>_c0001 ...   (awk)
#          3  genome QC: completeness/contamination                       (checkm2/1.1.0)
#          4  pairwise ANI between the SynCom genomes                     (skani, from gtdb-tk/2.7.2)
#          5  annotation: uniform GFF3 for featureCounts                  (bakta/1.11.3)
#          6  build reference: SynCom genomes, genome definition, merged annotation
#          7  index                                                       (bowtie2; optional strobealign)
#
#  Databases: CheckM2 and Bakta use the databases configured by their modules.
#
#  Set the paths in the settings section below, then submit
#  (the logs/ folder must exist before sbatch):
#    mkdir -p logs && sbatch 1.SynComReference.slurm   # all steps (1-7)
#  Resume from a later step (earlier outputs in OUT_DIR are reused):
#    sbatch 1.SynComReference.slurm 5                  # steps 5-7
#  Run a single step, e.g. only Bakta:
#    sbatch 1.SynComReference.slurm 5 5                # step 5 only
# =============================================================================

set -euo pipefail
shopt -s nullglob

# ----------------------------- settings --------------------------------------
GENOME_DIR="${GENOME_DIR:-/path/to/genomes}"          # SynCom FASTA files named <LABEL>.<ext>
KEY_TSV="${KEY_TSV:-/path/to/strains.tsv}"            # key table (label in column 1)
OUT_DIR="${OUT_DIR:-/path/to/syncom_reference}"       # results

# Modules (as named on the HPC)
MODULE_CHECKM2="${MODULE_CHECKM2:-checkm2/1.1.0}"
MODULE_BAKTA="${MODULE_BAKTA:-bakta/1.11.3}"
MODULE_SKANI="${MODULE_SKANI:-gtdb-tk/2.7.2}"         # provides skani
MODULE_BOWTIE2="${MODULE_BOWTIE2:-bowtie/2.5.4}"      # provides bowtie2-build
MODULE_STROBEALIGN="${MODULE_STROBEALIGN:-strobealign}"  # only used with BUILD_STROBEALIGN=1 (not tested)


MIN_COMPLETENESS="${MIN_COMPLETENESS:-90}"   # CheckM2 warning thresholds (%)
MAX_CONTAMINATION="${MAX_CONTAMINATION:-5}"
ANI_WARN="${ANI_WARN:-95}"                   # warn when two SynCom genomes are this similar (%)

BUILD_STROBEALIGN="${BUILD_STROBEALIGN:-0}"  # 1 = also build a strobealign index
READ_LEN="${READ_LEN:-150}"                  # read length, used by the strobealign index

# Steps to run: given as arguments after the script name (sbatch script.slurm 5 7),
# otherwise these defaults. Steps before START_STEP reuse their existing outputs.
START_STEP="${1:-1}"                         # first step to run (1-7)
STOP_STEP="${2:-7}"                          # last step to run (1-7)

THREADS="${SLURM_CPUS_PER_TASK:-8}"
# -----------------------------------------------------------------------------

log()  { echo "[$(date '+%F %T')] $*"; }
warn() { echo "WARNING: $*" | tee -a "$WARN_FILE" >&2; }
die()  { echo "ERROR: $*" >&2; exit 1; }

# Make the 'module' command available in the batch shell if it is not already
if ! type module >/dev/null 2>&1; then
  for init in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do
    if [[ -f "$init" ]]; then set +u; source "$init"; set -u; break; fi
  done
fi
type module >/dev/null 2>&1 || die "The 'module' command is not available in this shell"

mod_load()   { set +u; module load "$1" || die "Could not load module $1"; set -u; }
mod_unload() { set +u; module unload "$1" >/dev/null 2>&1 || true; set -u; }
need()       { command -v "$1" >/dev/null 2>&1 || die "'$1' not found after loading module $2"; }
run_step()   { (( START_STEP <= $1 && $1 <= STOP_STEP )); }
[[ "$START_STEP" =~ ^[1-7]$ && "$STOP_STEP" =~ ^[1-7]$ ]] || die "Steps must be numbers 1-7 (got: $START_STEP $STOP_STEP)"
(( START_STEP <= STOP_STEP )) || die "First step ($START_STEP) is after last step ($STOP_STEP)"
require()    { [[ -s "$1" ]] || die "Missing $1 (output of step $2). Run from step $2 or earlier."; }

# Stop early if the paths in the settings section were not filled in
for v in GENOME_DIR KEY_TSV OUT_DIR; do
  [[ "${!v}" == /path/to/* ]] && die "$v is still the placeholder '${!v}'. Edit the settings section at the top of this script."
done
[[ -d "$GENOME_DIR" ]] || die "GENOME_DIR not found: $GENOME_DIR"
[[ -f "$KEY_TSV" ]]    || die "KEY_TSV not found: $KEY_TSV"
mkdir -p "$OUT_DIR" 2>/dev/null || die "Cannot create OUT_DIR $OUT_DIR (check the path and your write permission)"

MAN_DIR="$OUT_DIR/00_manifest"
STD_DIR="$OUT_DIR/01_standardized/syncom"
QC_DIR="$OUT_DIR/02_qc"
BAKTA_DIR="$OUT_DIR/03_bakta"
REF_DIR="$OUT_DIR/04_reference"
IDX_DIR="$OUT_DIR/05_index"
mkdir -p "$MAN_DIR" "$STD_DIR" "$QC_DIR" "$BAKTA_DIR" "$REF_DIR" "$IDX_DIR"
WARN_FILE="$QC_DIR/warnings.txt"
if (( START_STEP <= 1 )); then : > "$WARN_FILE"; else echo "--- resumed at step $START_STEP ($(date '+%F %T')) ---" >> "$WARN_FILE"; fi

log "Job ${SLURM_JOB_ID:-local} on $(hostname), $THREADS threads"
log "Genomes: $GENOME_DIR | key: $KEY_TSV | output: $OUT_DIR"
log "Running steps $START_STEP to $STOP_STEP"

# ---------------- 1. parse key table, locate genome files --------------------
# Removes Windows line endings; genus = text before the first comma
# (e.g. "Paraburkholderia,Burkholderia" -> "Paraburkholderia").
if run_step 1; then
  log "Step 1: reading key table"
  tr -d '\r' < "$KEY_TSV" \
    | awk -F'\t' 'NR > 1 && $1 != "" { g = $2; sub(/,.*/, "", g); print $1 "\t" g "\t" $3 "\t" $4 }' \
    > "$MAN_DIR/key_clean.tsv"

  find_genome() {
    local lab="$1" ext hits=()
    for ext in fna fa fasta fas fna.gz fa.gz fasta.gz fas.gz; do
      [[ -f "$GENOME_DIR/$lab.$ext" ]] && hits+=("$GENOME_DIR/$lab.$ext")
    done
    (( ${#hits[@]} > 1 )) && die "More than one genome file for label $lab: ${hits[*]}"
    (( ${#hits[@]} == 1 )) && echo "${hits[0]}"
    return 0
  }

  printf "label\tgenus\tspecies\tstrain\tsource_file\n" > "$MAN_DIR/manifest.tsv"
  : > "$MAN_DIR/missing_genomes.txt"
  while IFS=$'\t' read -r lab genus species strain; do
    src="$(find_genome "$lab")"
    if [[ -z "$src" ]]; then
      warn "No genome file for $lab ($genus $species $strain); skipped"
      echo "$lab" >> "$MAN_DIR/missing_genomes.txt"
      continue
    fi
    printf "%s\t%s\t%s\t%s\t%s\n" "$lab" "$genus" "$species" "$strain" "$src" >> "$MAN_DIR/manifest.tsv"
  done < "$MAN_DIR/key_clean.tsv"
fi
require "$MAN_DIR/manifest.tsv" 1
N_GENOMES=$(( $(wc -l < "$MAN_DIR/manifest.tsv") - 1 ))
(( N_GENOMES > 0 )) || die "No genome files matched the labels in $KEY_TSV"
log "SynCom genomes: $N_GENOMES"

# ---------------- 2. standardize FASTA and contig names ----------------------
# Contigs become <LABEL>_c0001, <LABEL>_c0002, ... so every contig name is
# unique and short, and its genome is unambiguous. Sequences are uppercased
# and the original headers are kept in contig_map.tsv.
if run_step 2; then
  log "Step 2: standardizing FASTA files"
  printf "genome\tcontig\toriginal_header\trole\n" > "$REF_DIR/contig_map.tsv"

  standardize() {  # standardize <label> <source file> <output file> <role>
    local lab="$1" src="$2" out="$3" role="$4" reader="cat"
    [[ "$src" == *.gz ]] && reader="gzip -dc"
    if ! $reader "$src" | awk -v lab="$lab" -v role="$role" -v out="$out" -v map="$REF_DIR/contig_map.tsv" '
      BEGIN { printf "" > out }
      { sub(/\r$/, "") }
      /^>/ { n++; id = sprintf("%s_c%04d", lab, n); h = substr($0, 2)
             print ">" id > out; print lab "\t" id "\t" h "\t" role >> map; next }
      n == 0 && NF > 0 { bad = 1; exit }
      { gsub(/[ \t]/, ""); if (length($0) > 0) print toupper($0) > out }
      END { if (bad) exit 2; if (n == 0) exit 3 }'; then
      die "$src does not look like a nucleotide FASTA file"
    fi
  }

  genome_stats() {  # genome_stats <fasta> -> contigs, length, GC%
    awk '/^>/ { n++; next } { L += length($0); gc += gsub(/[GC]/, "&"); at += gsub(/[AT]/, "&") }
         END { printf "%d\t%d\t%.2f\n", n, L, (gc + at > 0 ? 100 * gc / (gc + at) : 0) }' "$1"
  }

  rm -f "$STD_DIR"/*.fna
  printf "label\tcontigs\tlength_bp\tGC_pct\n" > "$QC_DIR/genome_stats_syncom.tsv"
  tail -n +2 "$MAN_DIR/manifest.tsv" | while IFS=$'\t' read -r lab genus species strain src; do
    standardize "$lab" "$src" "$STD_DIR/$lab.fna" target
    printf "%s\t%s\n" "$lab" "$(genome_stats "$STD_DIR/$lab.fna")" >> "$QC_DIR/genome_stats_syncom.tsv"
  done
fi
tail -n +2 "$MAN_DIR/manifest.tsv" | cut -f1 | while read -r lab; do require "$STD_DIR/$lab.fna" 2; done
require "$REF_DIR/contig_map.tsv" 2

# ---------------- 3. CheckM2: completeness and contamination -----------------
CHECKM2_REPORT="$QC_DIR/checkm2/quality_report.tsv"
if run_step 3; then
  log "Step 3: CheckM2 ($MODULE_CHECKM2)"
  mod_load "$MODULE_CHECKM2"; need checkm2 "$MODULE_CHECKM2"
  checkm2 predict --threads "$THREADS" --input "$STD_DIR" -x fna \
    --output-directory "$QC_DIR/checkm2" --force
  mod_unload "$MODULE_CHECKM2"
  [[ -s "$CHECKM2_REPORT" ]] || die "CheckM2 report missing: $CHECKM2_REPORT"

  awk -F'\t' -v minc="$MIN_COMPLETENESS" -v maxc="$MAX_CONTAMINATION" '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    { n = $col["Name"]; c = $col["Completeness"]; x = $col["Contamination"]
      if (c + 0 < minc) print "WARNING: " n " completeness " c "% (< " minc "%)"
      if (x + 0 > maxc) print "WARNING: " n " contamination " x "% (> " maxc "%)" }
  ' "$CHECKM2_REPORT" | tee -a "$WARN_FILE" >&2 || true
fi

# ---------------- 4. skani: pairwise ANI -------------------------------------
if run_step 4; then
  log "Step 4: skani ANI ($MODULE_SKANI)"
  mod_load "$MODULE_SKANI"; need skani "$MODULE_SKANI"
  skani triangle "$STD_DIR"/*.fna -t "$THREADS" -o "$QC_DIR/skani_syncom_pairs.tsv"

  # Prints "<genome A>\t<genome B>\t<ANI>" from skani output, using column names.
  ani_pairs() {
    awk -F'\t' '
      NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
      { r = $col["Ref_file"]; q = $col["Query_file"]
        sub(/.*\//, "", r); sub(/\.fna$/, "", r); sub(/.*\//, "", q); sub(/\.fna$/, "", q)
        print r "\t" q "\t" $col["ANI"] }' "$1"
  }

  ani_pairs "$QC_DIR/skani_syncom_pairs.tsv" \
    | awk -F'\t' -v t="$ANI_WARN" '$3 + 0 >= t { print "WARNING: SynCom genomes " $1 " and " $2 " share " $3 "% ANI; reads in shared regions will be ambiguous" }' \
    | tee -a "$WARN_FILE" >&2 || true
  mod_unload "$MODULE_SKANI"
fi

# ---------------- 5. Bakta annotation ----------------------------------------
# --keep-contig-headers keeps the <LABEL>_c#### names, so the GFF matches the
# reference FASTA. Locus tags become SC<LABEL>_#####. Finished genomes are skipped
# on re-runs.
if run_step 5; then
  log "Step 5: Bakta annotation ($MODULE_BAKTA)"
  mod_load "$MODULE_BAKTA"; need bakta "$MODULE_BAKTA"
  # Database: taken from BAKTA_DB if the module sets it (quote marks in the value are
  # removed; some module files store the path with literal quotes), else Bakta's default
  BAKTA_DB_ARG=()
  if [[ -n "${BAKTA_DB:-}" ]]; then BAKTA_DB_ARG=(--db "${BAKTA_DB//[\'\"]/}"); fi
  tail -n +2 "$MAN_DIR/manifest.tsv" | while IFS=$'\t' read -r lab genus species strain src; do
    gff="$BAKTA_DIR/$lab/$lab.gff3"
    if [[ -s "$gff" ]]; then log "  $lab: annotation exists, skipped"; continue; fi
    log "  $lab: $genus $species $strain"
    bakta "${BAKTA_DB_ARG[@]}" --output "$BAKTA_DIR/$lab" --prefix "$lab" \
      --locus-tag "SC${lab^^}" --genus "$genus" --species "$species" --strain "$strain" \
      --keep-contig-headers --skip-plot --threads "$THREADS" --force "$STD_DIR/$lab.fna"
    [[ -s "$gff" ]] || die "Bakta produced no GFF for $lab"
  done
  mod_unload "$MODULE_BAKTA"
fi

# ---------------- 6. build the combined reference ----------------------------
REF="$REF_DIR/syncom_reference.fna"
if run_step 6; then
  log "Step 6: building combined reference"
  require "$CHECKM2_REPORT" 3
  tail -n +2 "$MAN_DIR/manifest.tsv" | cut -f1 | while read -r lab; do require "$BAKTA_DIR/$lab/$lab.gff3" 5; done
  cat "$STD_DIR"/*.fna > "$REF"
  awk -F'\t' 'NR > 1 { print $1 "\t" $2 }' "$REF_DIR/contig_map.tsv" > "$REF_DIR/genome_definition.tsv"

  DUPS=$(grep '^>' "$REF" | sort | uniq -d | head -n 5)
  [[ -z "$DUPS" ]] || die "Duplicate contig names in reference: $DUPS"

  # Combined annotation for featureCounts (FASTA section removed from each GFF)
  {
    echo "##gff-version 3"
    tail -n +2 "$MAN_DIR/manifest.tsv" | cut -f1 | while read -r lab; do
      sed '/^##FASTA/,$d' "$BAKTA_DIR/$lab/$lab.gff3" | awk '!/^#/'
    done
  } > "$REF_DIR/syncom_annotation.gff3"

  # Per-genome metadata for later interpretation
  awk -F'\t' '
    FNR == 1 { file++ }
    file == 1 && FNR > 1 { meta[$1] = $2 "\t" $3 "\t" $4 }
    file == 2 && FNR > 1 { st[$1] = $2 "\t" $3 "\t" $4 }
    file == 3 && FNR == 1 { for (i = 1; i <= NF; i++) k[$i] = i; next }
    file == 3 { q[$k["Name"]] = $k["Completeness"] "\t" $k["Contamination"] }
    END {
      print "label\tgenus\tspecies\tstrain\tcontigs\tlength_bp\tGC_pct\tcompleteness\tcontamination"
      for (l in meta) print l "\t" meta[l] "\t" st[l] "\t" q[l]
    }' "$MAN_DIR/manifest.tsv" "$QC_DIR/genome_stats_syncom.tsv" "$CHECKM2_REPORT" \
    | (read -r h; echo "$h"; sort) > "$REF_DIR/genome_metadata.tsv"
fi

# ---------------- 7. index ----------------------------------------------------
if run_step 7; then
  log "Step 7: indexing ($MODULE_BOWTIE2)"
  require "$REF" 6
  mod_load "$MODULE_BOWTIE2"; need bowtie2-build "$MODULE_BOWTIE2"
  bowtie2-build --threads "$THREADS" "$REF" "$IDX_DIR/syncom_reference" > "$IDX_DIR/bowtie2-build.log" 2>&1
  mod_unload "$MODULE_BOWTIE2"
  if [[ "$BUILD_STROBEALIGN" == "1" ]]; then
    mod_load "$MODULE_STROBEALIGN"; need strobealign "$MODULE_STROBEALIGN"
    strobealign --create-index -t "$THREADS" -r "$READ_LEN" "$REF" > "$IDX_DIR/strobealign_index.log" 2>&1
    mod_unload "$MODULE_STROBEALIGN"
  fi
fi

# ---------------- summary -----------------------------------------------------
if (( STOP_STEP < 6 )); then log "Done (steps $START_STEP-$STOP_STEP)."; exit 0; fi
log "Done."
log "  SynCom genomes in reference : $N_GENOMES"
log "  Reference FASTA             : $REF"
log "  Genome definition (CoverM)  : $REF_DIR/genome_definition.tsv"
log "  Annotation (featureCounts)  : $REF_DIR/syncom_annotation.gff3"
log "  Bowtie2 index prefix        : $IDX_DIR/syncom_reference"
if command -v column >/dev/null; then column -t -s $'\t' "$REF_DIR/genome_metadata.tsv"; else cat "$REF_DIR/genome_metadata.tsv"; fi
if [[ -s "$WARN_FILE" ]]; then
  echo; echo "Warnings ($WARN_FILE):"; cat "$WARN_FILE"
fi

# Downstream use, for reference:
#   coverm genome --bam-files sample.bam --genome-definition 04_reference/genome_definition.tsv \
#     --min-read-percent-identity 97 --min-read-aligned-percent 90 --min-covered-fraction 0 \
#     --methods count rpkm covered_bases length -t 8 > sample_coverm.tsv
#   (do not add --reference when using --bam-files; covered fraction = covered_bases / length)
#   featureCounts -p --countReadPairs -t CDS -g locus_tag -a 04_reference/syncom_annotation.gff3 \
#     -o counts.tsv -T 8 *.bam
