#!/bin/bash
#$ -N nc_build_annot
#$ -cwd
#$ -o logs/
#
# Step 0a of the non-coding pipeline: cohort-wide annotation table (ChromBPNet + scE2G +
# PromoterAI + number of families), ready for bcftools annotate.
#
# Usage (from the pipeline folder):
#   mkdir -p logs
#   source noncoding.conf
#   qsub $QSUB_OPTS -l h_vmem=$MEM_STEP0A build_annotations.sh      # or: bash build_annotations.sh
#
# Output in $ANNOT_OUT:
#   families.tsv                         CHROM POS REF ALT N_FAM FAMILIES (region or promoter VCFs)
#   variant_annotations.tsv.gz (+ .tbi)  one row per scored variant, INFO columns
#   variant_annotations.hdr              ##INFO lines
#   chrombpnet_prioritized_long.tsv.gz   variant x model, prioritized pairs only
#   e2g_links_prioritized.tsv.gz         variant x scE2G link, prioritized variants only
#   build_summary.txt / .json

set -euo pipefail
HERE=${SGE_O_WORKDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
CONF=${CONF:-$HERE/noncoding.conf}
# shellcheck disable=SC1090
source "$CONF"
source "$CONDA_SH"

for f in "$CBP_SUMMARY" "$CBP_MODELS" "$PAI_SCORES" "$E2G_FETAL" "$E2G_CARDIOID" ${E2G_HCA:+"$E2G_HCA"}; do
    [[ -s "$f" ]] || { echo "ERROR: file not found: $f" >&2; exit 1; }
done
mkdir -p "$ANNOT_OUT"
tmp=$(mktemp -d "$ANNOT_OUT/tmp.XXXXXX"); trap 'rm -rf "$tmp"' EXIT; export TMPDIR="$tmp"

# 1) families per variant: a variant is in a family if it is in that family's region VCF
#    or promoter VCF (same CHROM, POS, REF, ALT)
conda activate "$BCFTOOLS_ENV"
read -r -a FAMS <<< "$FAMILIES"
for fam in "${FAMS[@]}"; do
    for f in "$FILT_DIR/$fam$REG_SUFFIX" "$PROM_DIR/$fam$PROM_SUFFIX"; do
        [[ -s "$f" ]] || { echo "ERROR: file not found: $f" >&2; exit 1; }
        bcftools query -f "%CHROM\t%POS\t%REF\t%ALT\t$fam\n" "$f"
    done
done | sort -k1,1V -k2,2n -k3,3 -k4,4 -k5,5 -u \
  | awk -F'\t' -v OFS='\t' '
      { key = $1 OFS $2 OFS $3 OFS $4 }
      key != prev { if (NR > 1) print prev, n, fams; prev = key; n = 0; fams = "" }
      { n++; fams = (fams == "" ? $5 : fams "," $5) }
      END { if (NR > 0) print prev, n, fams }' > "$ANNOT_OUT/families.tsv"
echo "[$(date)] families.tsv: $(wc -l < "$ANNOT_OUT/families.tsv") distinct variants in ${#FAMS[@]} families"

# 2) annotation table
conda activate "$CONDA_ENV"
python3 "$PIPE_DIR/build_annotations.py" \
    --chrombpnet "$CBP_SUMMARY" --models "$CBP_MODELS" --promoterai "$PAI_SCORES" \
    --e2g-fetal "$E2G_FETAL" --e2g-cardioid "$E2G_CARDIOID" ${E2G_HCA:+--e2g-hca "$E2G_HCA"} \
    --families "$ANNOT_OUT/families.tsv" --out-dir "$ANNOT_OUT"

bgzip -f "$ANNOT_OUT/variant_annotations.tsv"
tabix -f -s1 -b2 -e2 "$ANNOT_OUT/variant_annotations.tsv.gz"
echo "[$(date)] done: $ANNOT_OUT/variant_annotations.tsv.gz"
