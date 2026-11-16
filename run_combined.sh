#!/bin/bash
# Combined (coding + non-coding) HTML report for every family, plus index.html.
# Reads the step 2 candidates of both pipelines; changes nothing in them or in their reports.
# Lives in noncoding_pipeline/ next to combined_report.py and its template; the HTML goes to $OUT.
#
# Usage (from this folder):
#   bash run_combined.sh              # all families, runs here (a few seconds per family)
#   bash run_combined.sh H558 H109    # only these
#
# Rebuild the template after the SNV template changes:
#   python3 make_combined_template.py "$SNV_PIPE_DIR/snv_report_template.html" combined_report_template.html

set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# ---- paths ------------------------------------------------------------------
SNV_PIPE_DIR=/bioit/crelanor/genome.analysis/snv_coding_analysis/snv_pipeline      # snv_report.py, pathway_sets.py
CODING_CAND=/bioit/crelanor/genome.analysis/snv_coding_analysis/candidates           # <FAM>/<FAM>.candidates.tsv.gz
NC_CAND=/bioit/crelanor/genome.analysis/noncoding_stanford/s4_noncoding_pipeline/candidates   # <FAM>.candidates.tsv.gz
OUT=/bioit/crelanor/genome.analysis/noncoding_stanford/combined_reports/reports
PED=/bioit/crelanor/genome.analysis/structural_variants/analysis/resources/ped
ANNOT_DIR=/bioit/crelanor/genome.analysis/filtering/annotation_data
GENESETS_DIR=$ANNOT_DIR/genesets                                                      # optional
CLINICAL=/bioit/crelanor/genome.analysis/snv_coding_analysis/HCM_WGS_cohort_description.xlsx
CLINICAL_SHEET=Samples
CELLTYPE_MAP=/bioit/crelanor/genome.analysis/structural_variants/analysis/resources/cardioid_cluster_celltypes.tsv
CELLTYPE_MAP_COL=""                                                                   # empty = cell_type_level2
REPORT_MAX_AF=0.01
COHORT=HCM
FAMILIES="H109 H1152 H1206 H1301 H1749 H1761 H2672 H2788 H356 H4091 H530 H558 H886"
CONDA_SH=/home/crelanor/miniconda3/etc/profile.d/conda.sh
CONDA_ENV=segregation                                                                 # pandas (+ openpyxl for the .xlsx)
# ------------------------------------------------------------------------------

source "$CONDA_SH"; conda activate "$CONDA_ENV"
[[ $# -gt 0 ]] && FAMS=("$@") || read -r -a FAMS <<< "$FAMILIES"
extra=()
[[ -d "$GENESETS_DIR" ]] && extra+=(--genesets-dir "$GENESETS_DIR")
[[ -s "$CLINICAL" ]] && extra+=(--clinical "$CLINICAL" --clinical-sheet "$CLINICAL_SHEET")
[[ -s "$CELLTYPE_MAP" ]] && extra+=(--celltype-map "$CELLTYPE_MAP" --celltype-map-col "$CELLTYPE_MAP_COL")
mkdir -p "$OUT"
for fam in "${FAMS[@]}"; do
    if [[ ! -s "$CODING_CAND/$fam/$fam.candidates.json" ]]; then
        echo "$fam: no coding candidates in $CODING_CAND/$fam, skipped" >&2; continue
    fi
    python3 "$HERE/combined_report.py" family --family "$fam" \
        --coding "$CODING_CAND/$fam/$fam" --noncoding "$NC_CAND/$fam" \
        --snv-pipe-dir "$SNV_PIPE_DIR" --out "$OUT" --ped "$PED" --cohort "$COHORT" \
        --annot-dir "$ANNOT_DIR" --report-max-af "$REPORT_MAX_AF" ${extra[@]+"${extra[@]}"}
done
python3 "$HERE/combined_report.py" index --reports "$OUT"
