#!/bin/bash
#$ -N nc_annotate
#$ -cwd
#$ -o logs/
#$ -t 1-13
#
# Step 0b of the non-coding pipeline: annotated VCF per family (one array task per family,
# in the order of FAMILIES in noncoding.conf).
#
# Starts from <FAM>.qc.maf.vcf.gz and adds:
#   - the region tags of <FAM>.qc.maf.reg_prox.vcf.gz (ATAC_PEAK, E2G_*, PROX_*)
#   - the promoter tags of <FAM>.qc.maf.prom.vcf.gz (PROM_GENE, PROM_LINK)
#   - every column of the step 0a table (N_FAM, FAMILIES, CBP_*, PAI_*)
# and keeps the variants with a ChromBPNet or PromoterAI score (NC_SCORED = 1). The ChromBPNet
# summary only lists prioritized variants, so non-prioritized region variants are left out.
#
# Usage (after build_annotations.sh):
#   source noncoding.conf
#   qsub $QSUB_OPTS -l h_vmem=$MEM_STEP0B annotate_vcfs.sh
#
# Output in $VCF_OUT:
#   <FAM>.nc.annot.vcf.gz (+ .tbi)
#   counts/<FAM>.tsv   family, qc_maf, region, promoter, region_or_promoter, scored,
#                      region_or_promoter_not_scored, cbp_prioritized, cbp_prioritized_cardiac,
#                      cbp_prio_with_e2g, pai_abs_ge_0.1, pai_abs_ge_0.2

set -euo pipefail
HERE=${SGE_O_WORKDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
CONF=${CONF:-$HERE/noncoding.conf}
# shellcheck disable=SC1090
source "$CONF"
source "$CONDA_SH"
conda activate "$BCFTOOLS_ENV"

read -r -a FAMS <<< "$FAMILIES"
fam=${FAM:-${FAMS[$(( ${SGE_TASK_ID:-1} - 1 ))]}}
in=$FILT_DIR/$fam$QCMAF_SUFFIX
reg=$FILT_DIR/$fam$REG_SUFFIX
prom=$PROM_DIR/$fam$PROM_SUFFIX
ann=$ANNOT_OUT/variant_annotations.tsv.gz
hdr=$ANNOT_OUT/variant_annotations.hdr
for f in "$in" "$reg" "$prom" "$ann" "$ann.tbi" "$hdr"; do
    [[ -s "$f" ]] || { echo "ERROR: file not found: $f" >&2; exit 1; }
done
mkdir -p "$VCF_OUT/counts"
out=$VCF_OUT/$fam.nc.annot.vcf.gz
tmp=$(mktemp -d "$VCF_OUT/tmp.$fam.XXXXXX"); trap 'rm -rf "$tmp"' EXIT; export TMPDIR="$tmp"

# INFO tags present in a file but not in the input VCF
new_tags() {
    comm -13 <(bcftools view -h "$in" | grep -o '^##INFO=<ID=[^,]*' | cut -d= -f3 | sort) \
             <(bcftools view -h "$1"  | grep -o '^##INFO=<ID=[^,]*' | cut -d= -f3 | sort) \
      | sed 's/^/INFO\//' | paste -sd, -
}
reg_cols=$(new_tags "$reg")
prom_cols=$(new_tags "$prom")
ann_cols=$(tabix -H "$ann" | tail -1 | sed 's/^#//' | tr '\t' ',')   # tabix -H: no SIGPIPE under pipefail
echo "[$(date)] $fam: region tags: $reg_cols | promoter tags: $prom_cols"

# annotating from a VCF needs an indexed target, hence the intermediate BCFs
bcftools annotate "$in" -a "$reg" -c "$reg_cols" -Ob -o "$tmp/a1.bcf" && bcftools index -f "$tmp/a1.bcf"
bcftools annotate "$tmp/a1.bcf" -a "$prom" -c "$prom_cols" -Ob -o "$tmp/a2.bcf" && bcftools index -f "$tmp/a2.bcf"
bcftools annotate "$tmp/a2.bcf" -a "$ann" -h "$hdr" -c "$ann_cols" -Ou \
  | bcftools view -i 'INFO/NC_SCORED=1' -Oz -o "$out"
bcftools index -f -t "$out"

# counts and consistency check
q() { bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$1"; }
n_in=$(bcftools index -n "$in")
n_reg=$(bcftools index -n "$reg")
n_prom=$(bcftools index -n "$prom")
n_union=$(cat <(q "$reg") <(q "$prom") | sort -u | wc -l)
n_out=$(bcftools index -n "$out")
n_miss=$(comm -23 <(cat <(q "$reg") <(q "$prom") | sort -u) <(q "$out" | sort -u) | wc -l)
read -r n_prio n_prio_c n_prio_e2g n_pai1 n_pai2 < <(
    bcftools query -f '%INFO/CBP_N_PRIO\t%INFO/CBP_N_PRIO_CARDIAC\t%INFO/CBP_E2G_GENE\t%INFO/PAI_MIN\t%INFO/PAI_MAX\n' "$out" \
    | awk -F'\t' 'function a(x) { return x < 0 ? -x : x }
        { if ($1 != "." && $1 > 0) { p++; if ($3 != ".") e++ }
          if ($2 != "." && $2 > 0) c++
          m = 0; if ($4 != ".") m = a($4); if ($5 != "." && a($5) > m) m = a($5)
          if (m >= 0.1) s1++; if (m >= 0.2) s2++ }
        END { print p + 0, c + 0, e + 0, s1 + 0, s2 + 0 }')
{
    printf 'family\tqc_maf\tregion\tpromoter\tregion_or_promoter\tscored\tregion_or_promoter_not_scored\t'
    printf 'cbp_prioritized\tcbp_prioritized_cardiac\tcbp_prio_with_e2g\tpai_abs_ge_0.1\tpai_abs_ge_0.2\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "$n_in" "$n_reg" "$n_prom" "$n_union" "$n_out" \
        "$n_miss" "$n_prio" "$n_prio_c" "$n_prio_e2g" "$n_pai1" "$n_pai2"
} > "$VCF_OUT/counts/$fam.tsv"
cat "$VCF_OUT/counts/$fam.tsv"
# expected > 0: the ChromBPNet summary only lists prioritized variants, so region variants that no
# model prioritized (and that are not in a promoter) have no score and are left out
echo "$n_miss region/promoter variants of $fam are neither prioritized by ChromBPNet nor scored by PromoterAI (left out)"
echo "[$(date)] $fam: done -> $out"
