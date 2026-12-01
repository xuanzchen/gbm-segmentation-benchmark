#!/bin/bash
# build_meeting.sh: the comparison page as one offline HTML file (bash + jq: fine on a login node).
#   <work_dir>/viewer/data/<S>.json (segbench viewer-export + viewer-purity) -> <work_dir>/viewer/overview.json;
#   <work_dir>/<S>/reassign/eval.json (segbench evaluate) -> <work_dir>/viewer/reassign.json (per base x method x family:
#   cells, reads, other-type marker share, own lineage, lineage shares; "updated" = time of the newest eval file);
#   then viewer/meeting.html with all of them embedded as <script type="application/json"> -> GBM_segmentation_meeting.html.
# The page's subcluster data (joint.sub) is not embedded.
set -euo pipefail
export SEGBENCH_REPO=${SEGBENCH_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
source "$SEGBENCH_REPO/slurm/lib.sh"
V=$WORK/viewer
D=$V/data
T=$SEGBENCH_REPO/viewer/meeting.html
OUT=$V/GBM_segmentation_meeting.html
"$JQ" -c -n '[inputs | {(.sample): .overview}] | add' "$D"/*.json > "$V/overview.json"
shopt -s nullglob
EV=("$WORK"/*/reassign/eval.json)
if (( ${#EV[@]} )); then
  up=$(date -r "$(ls -t "${EV[@]}" | head -1)" '+%F %H:%M')
  "$JQ" -c -n --arg up "$up" \
    '{updated: $up, samples: [inputs | {s: .sample, b: (.bases | with_entries(.value |= ((.families // {}) | with_entries(.value |= with_entries(.value |= {c: .cells, r: .reads, o: .other, own: .own, sh: .share})))))}]}' \
    "${EV[@]}" > "$V/reassign.json"
else
  echo '{"updated": "", "samples": []}' > "$V/reassign.json"
fi
L=$(grep -n '^<script>$' "$T" | cut -d: -f1)
if grep -l '</' "$D"/*.json "$V/overview.json" "$V/reassign.json"; then echo "a data file contains '</'; not embedded"; exit 1; fi
{
printf '<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n<meta name="viewport" content="width=device-width, initial-scale=1">\n<style>body{margin:0}[hidden]{display:none!important}</style>\n'
head -n $((L - 1)) "$T"
printf '<script type="application/json" id="overview-data">'; cat "$V/overview.json"; printf '</script>\n'
printf '<script type="application/json" id="reassign-data">'; cat "$V/reassign.json"; printf '</script>\n'
for f in "$D"/*.json; do
  s=$(basename "$f" .json)
  printf '<script type="application/json" id="data-%s">' "$s"; "$JQ" -c 'del(.joint.sub)' "$f"; printf '</script>\n'
done
tail -n +"$L" "$T"
printf '</html>\n'
} > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
echo "$(date '+%F %T') comparison page: $OUT $(stat -c %s "$OUT") bytes, samples: $(ls "$D" | sed 's/\.json$//' | tr '\n' ' ')"
