#!/bin/bash
# Download cardioid unified motif hit calls (hits_labeled.bed.gz + .tbi) for every Ci_* cluster
# and rename them as cardioid_C<cluster>_<cell_type_level2>.bed.gz (cell type from Cluster_annotations_2.xlsx).
# Clusters without annotation keep only the cluster id: cardioid_C<cluster>.bed.gz
#
# Usage: bash download_cardioid_motif_hits.sh [outdir]
set -uo pipefail
BASE=https://mitra.stanford.edu/kundaje/oak/ryanzhao/cardioid/tf_profiles/unified_motif_hitcalls
OUT=${1:-cardioid_motif_hits}
mkdir -p "$OUT"

# cluster -> Cell type level 2 (spaces -> _, dots and parentheses removed)
declare -A CT
while IFS=$'\t' read -r c t; do CT[$c]=$t; done <<'EOF'
0	Pluripotent
1	Precardiac_Mesoderm
2	Pluripotent
3	Epiblast_0-1
4	Epiblast_0-1
5	Mesoderm
6	Precardiac_Mesoderm
7	Ventricular_CM
8	Pluripotent_Prolif
9	Dev_CM_MYOCD
10	Ectoderm
11	Pluripotent_Prolif
12	Pluripotent_Prolif
13	Mesendoderm
14	Epiblast_15-2
15_0	KD-CMs
15_1	KD-CMs
16	Dev_pCM_1
17	Pluripotent_Prolif
18	Pluripotent_Prolif
19	Hepatic_Progenitors
20	Pacemaker_CM
21	Definitive_Endoderm
22	Mesoderm
23	Early_Ectoderm
24	Dev_CM
25	Dev_pCM_2
26	Hepatocyte-like
27	Pluripotent_Prolif
28	Late_AE
29	Early_AE
30	Pacemaker_CM
31	Endothelial_Cells
EOF

# cluster directories present on the server (Ci_18, Ci_15_0, Ci_EC, ...)
CLUSTERS=$(curl -fsSL "$BASE/" | grep -oE 'href="Ci_[^"/]+/' | sed -E 's/href="Ci_//; s#/##' | sort -u)
[ -n "$CLUSTERS" ] || { echo "Could not list $BASE/"; exit 1; }
echo "Clusters found: $(echo $CLUSTERS | wc -w)"

: > "$OUT/download_log.tsv"
for c in $CLUSTERS; do
  name="cardioid_C${c}${CT[$c]:+_${CT[$c]}}"
  ok=1
  for ext in "" ".tbi"; do
    curl -fsSL --retry 3 -o "$OUT/${name}.bed.gz${ext}" "$BASE/Ci_${c}/hits_labeled.bed.gz${ext}" || ok=0
  done
  status=$([ $ok -eq 1 ] && echo OK || echo FAILED)
  printf "Ci_%s\t%s.bed.gz\t%s\n" "$c" "$name" "$status" | tee -a "$OUT/download_log.tsv"
done
