#!/bin/bash
# =============================================================================
#  Detection calls for the SynCom strains (used by map_02_summary.slurm and
#  5.SynComDetection.sh; not meant to be run on its own).
#
#    bash detection_calls.sh <genome_level.tsv> <sample_metadata.tsv> <output.tsv> <fold> <min_gene_pct>
#
#  Background of a strain = mean reads per million (RPM) over the SynCom- samples.
#  A strain is "detected" in a sample when
#    (RPM + 0.1) / (background + 0.1) >= fold     (0.1 avoids dividing by zero)
#    and genes_detected_pct >= min_gene_pct
#  The calls are also made for the SynCom- samples: a "detected" there is a false positive.
# =============================================================================
set -euo pipefail
GL="$1"; META="$2"; OUT="$3"; FOLD="$4"; MINGP="$5"
[[ -s "$GL" ]]   || { echo "ERROR: $GL not found" >&2; exit 1; }
[[ -s "$META" ]] || { echo "ERROR: $META not found" >&2; exit 1; }

TMP_META="$(mktemp)"; TMP_OUT="$(mktemp)"
trap 'rm -f "$TMP_META" "$TMP_OUT"' EXIT
tr -d '\r' < "$META" > "$TMP_META"

awk -F'\t' -v OFS='\t' -v fold="$FOLD" -v mingp="$MINGP" '
  FILENAME == ARGV[1] {
    if (FNR == 1) { for (i = 1; i <= NF; i++) { h = tolower($i); if (h == "sample") cs = i; if (h == "syncom") cy = i }
                    if (!cs || !cy) { print "ERROR: sample_metadata.tsv needs columns named sample and syncom" > "/dev/stderr"; bad = 1; exit 1 }
                    next }
    if ($cs == "") next
    v = tolower($cy); gsub(/[ "]/, "", v)
    if (v ~ /^(\+|yes|y|1|true|sc\+|syncom\+|plus|with)$/) grp[$cs] = "SynCom+"
    else if (v ~ /^(-|no|n|0|false|sc-|syncom-|minus|without)$/) grp[$cs] = "SynCom-"
    else if (v == "") print "NOTE: no syncom value for sample " $cs "; left out of the calls" > "/dev/stderr"
    else print "WARNING: unclear syncom value \"" $cy "\" for sample " $cs " (use + or -); left out of the calls" > "/dev/stderr"
    listed[$cs] = 1
    next }
  FNR == 1 { next }
  { s = $1; gnm = $2; rpm[s, gnm] = $4; gp[s, gnm] = $7
    if (!(gnm in seen)) { seen[gnm]; go[++ng] = gnm }
    if (!(s in sseen)) { sseen[s]; so[++ns] = s; if (!(s in listed)) print "NOTE: sample " s " is not in sample_metadata.tsv; left out of the calls" > "/dev/stderr" }
    if (grp[s] == "SynCom-" && $4 != "NA") { bsum[gnm] += $4; bn[gnm]++ } }
  END {
    if (bad) exit 1
    for (i = 1; i <= ng; i++) if (!bn[go[i]]) nobg = 1
    if (nobg) { print "ERROR: no SynCom- samples with data; the calls need them as background" > "/dev/stderr"; exit 1 }
    print "sample", "syncom", "genome", "reads_per_million", "background_rpm", "fold_over_background", "genes_detected_pct", "call"
    for (j = 1; j <= ns; j++) { s = so[j]; if (!(s in grp)) continue
      for (i = 1; i <= ng; i++) { gnm = go[i]; bg = bsum[gnm] / bn[gnm]
        if (rpm[s, gnm] == "NA") { call = "NA"; f = "NA" }
        else { f = (rpm[s, gnm] + 0.1) / (bg + 0.1)
               call = (f >= fold && gp[s, gnm] + 0 >= mingp) ? "detected" : "not_detected"; f = sprintf("%.1f", f) }
        print s, grp[s], gnm, rpm[s, gnm], sprintf("%.3f", bg), f, gp[s, gnm], call } }
  }' "$TMP_META" "$GL" > "$TMP_OUT"

mv "$TMP_OUT" "$OUT"
printf "fold_over_background\t%s\nmin_genes_detected_pct\t%s\nmetadata\t%s\ncreated\t%s\n" \
  "$FOLD" "$MINGP" "$META" "$(date '+%F %T')" > "${OUT%.tsv}_settings.txt"

echo
echo "Detected in samples (per strain), >= ${FOLD}x SynCom- background and >= ${MINGP}% genes:"
awk -F'\t' 'NR > 1 && $8 != "NA" { n[$3, $2]++; if ($8 == "detected") d[$3, $2]++; if (!($3 in g)) { g[$3]; go[++k] = $3 } }
  END { printf "  %-28s %16s %22s\n", "strain", "SynCom+ samples", "SynCom- (false pos.)"
        for (i = 1; i <= k; i++) { x = go[i]; printf "  %-28s %7d of %-6d %10d of %-6d\n", x, d[x, "SynCom+"], n[x, "SynCom+"], d[x, "SynCom-"], n[x, "SynCom-"] } }' "$OUT"
