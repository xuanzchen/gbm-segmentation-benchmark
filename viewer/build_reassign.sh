#!/bin/bash
# build_reassign.sh: the read-reassignment page as one offline HTML file (bash + jq: fine on a login node).
#   <work_dir>/<S>/reassign/eval.json (per family the other-type marker share, per base cluster the dot-plot numbers of
#   every method) + the marker groups and label families of the comparison page data (viewer/data/<S>.json)
#   -> <work_dir>/viewer/reassign_view.json, then viewer/reassign.html with that data embedded -> GBM_reassignment.html.
set -euo pipefail
export SEGBENCH_REPO=${SEGBENCH_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
source "$SEGBENCH_REPO/slurm/lib.sh"
V=$WORK/viewer
VD=$V/data
T=$SEGBENCH_REPO/viewer/reassign.html
OUT=$V/GBM_reassignment.html
EV=("$WORK"/*/reassign/eval.json)
up=$(date -r "$(ls -t "${EV[@]}" | head -1)" '+%F %H:%M')
labels=$(for f in "$VD"/*.json; do "$JQ" -c '[.labels[] | {(.name): .family}] | add' "$f"; done | "$JQ" -s -c 'add')
# marker groups (cell types and tumour states) of one sample's page data: the same groups in every sample
last=$(ls "$VD"/*.json | tail -1)
groups=$("$JQ" -c '[.groups[] | select(.section != "specific") | {id: .id, "label": .label, lin: .lineage, sec: .section, genes: .genes}]' "$last")
"$JQ" -s -c --arg up "$up" --argjson labels "$labels" --argjson groups "$groups" '
  if ([.[] | .bases[] | .genes] | unique | length) != 1 then error("the marker gene lists differ between samples") else . end
  | {updated: $up, genes: .[0].bases.comseg.genes, groups: $groups, labels: $labels, lineages: .[0].lineages,
     samples: [.[] | {s: .sample, b: (.bases | with_entries(.value |= {
       ids: .clusters.ids, lab: .clusters.label, n: .clusters.n,
       cs: (.cluster_stats | with_entries(.value |= {m: .mean, p: .pct})),
       fam: (.families | with_entries(.value |= with_entries(.value |= {c: .cells, r: .reads, o: .other})))}))}]}' \
  "${EV[@]}" > "$V/reassign_view.json"
{ sed '/<!--DATA-->/,$d' "$T"
  printf '<script type="application/json" id="rv-data">'; cat "$V/reassign_view.json"; printf '</script>\n'
  sed '1,/<!--DATA-->/d' "$T"; } > "$OUT"
echo "$(date '+%F %T') reassignment page: $OUT $(stat -c %s "$OUT") bytes, data as of $up"
