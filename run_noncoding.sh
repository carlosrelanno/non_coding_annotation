#!/bin/bash
# Master script of the non-coding pipeline. Submits to SGE only the steps that are missing or
# out of date, chained with -hold_jid (same logic as snv_pipeline/run_pipeline.sh):
#
#   step 0a  build_annotations.sh  cohort table: ChromBPNet + scE2G + PromoterAI + families (once)
#   step 0b  annotate_vcfs.sh      annotated VCF per family (<FAM>.nc.annot.vcf.gz)
#   step 1   nc_segregation.py     segregation counts and cap, per family
#   step 2   nc_filter_score.py    frequency, heart genes, evidence levels, per family
#   step 3   nc_report.py          HTML report per family (+ index.html once all are done)
#   combined run_combined.sh       coding + non-coding report of the families of this run, as a last job
#                                  held on every job submitted in this run (only if something was submitted)
#
# Usage:
#   bash run_noncoding.sh                  # all families in noncoding.conf
#   bash run_noncoding.sh H558 H109        # only these (step 0a is shared and always checked)
#   bash run_noncoding.sh --dry-run        # show what would be submitted
#   bash run_noncoding.sh --force 2        # rerun step 2 (and nothing before it)
#   bash run_noncoding.sh --force 0        # rerun everything
#   bash run_noncoding.sh --only 2         # check and submit only step 2, from the outputs already there
#   bash run_noncoding.sh --adopt          # accept outputs already there that have no signature yet
#                                          # (e.g. steps 0a/0b launched by hand); checks nothing else
#   bash run_noncoding.sh -c other.conf    # another configuration file
#   bash run_noncoding.sh --no-combined    # do not submit the combined report at the end
#
# --force N reruns step N and every step after it (0 = 0a, 0b = 0b). Each step writes a signature
# (.sig) when it finishes: the md5 of its code, its inputs (size and date), the parameters that
# change its results and the signature of the previous step. If any of them changes, that step
# and the following ones rerun. A step whose job is still queued or running is not resubmitted.

set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CONF=$HERE/noncoding.conf
DRY=0; ADOPT=0; COMBINED=1; FORCE=""; ONLY=""; FAMS=()
while [ $# -gt 0 ]; do
    case $1 in
        -c|--conf) CONF=$(cd "$(dirname "$2")" && pwd)/$(basename "$2"); shift 2 ;;
        -n|--dry-run) DRY=1; shift ;;
        -f|--force) FORCE=$2; shift 2 ;;
        -o|--only) ONLY=$2; shift 2 ;;
        --adopt) ADOPT=1; shift ;;
        --no-combined) COMBINED=0; shift ;;
        -h|--help) sed -n '2,29p' "$0"; exit 0 ;;
        -*) echo "Unknown option $1"; exit 1 ;;
        *) FAMS+=("$1"); shift ;;
    esac
done
[ -f "$CONF" ] || { echo "Missing configuration file $CONF"; exit 1; }
# shellcheck disable=SC1090
source "$CONF"
export CONF
[ ${#FAMS[@]} -gt 0 ] || read -r -a FAMS <<< "$FAMILIES"

order() { case $1 in 0|0a) echo 0 ;; 0b) echo 1 ;; 1) echo 2 ;; 2) echo 3 ;; 3) echo 4 ;; "") echo 99 ;;
          *) echo "steps are 0a (or 0), 0b, 1, 2, 3" >&2; exit 1 ;; esac; }
F=$(order "$FORCE"); O=$(order "$ONLY")
[[ -z "$ONLY" ]] && O=""
forced() { [[ $(order "$1") -ge $F ]]; }
wanted() { [[ -z "$O" || $(order "$1") -eq $O ]]; }

mkdir -p "$HERE/logs" "$ANNOT_OUT" "$VCF_OUT" "$SEG_OUT" "$CAND_OUT" "$REPORT_DIR"
fp()  { for f in "$@"; do [[ -e "$f" ]] && stat -c '%n %s %Y' "$f" || echo "$f missing"; done; }
md5() { md5sum | cut -c1-32; }
# a job is pending only if its .jobid holds a numeric id that qstat still knows; a stale or empty one is removed
pending() {
    local id=""; [[ -f "$1.jobid" ]] && id=$(tr -dc '0-9' < "$1.jobid")
    if [[ -n "$id" ]] && qstat -j "$id" >/dev/null 2>&1; then return 0; fi
    rm -f "$1.jobid"; return 1
}

# submit <step> <sig file> <sig> <name> <mem> <hold> <output> <command...>; prints the job id ("" if not needed)
submit() {
    local step=$1 sf=$2 sig=$3 name=$4 mem=$5 hold=$6 output=$7; shift 7
    if [[ "$hold" == FAILED ]]; then echo "  $name: not submitted (previous step failed)" >&2; echo FAILED; return; fi
    if pending "$sf"; then
        echo "  $name: queued/running (job $(cat "$sf.jobid"))" >&2; cat "$sf.jobid"; return
    fi
    if ! wanted "$step"; then echo ""; return; fi
    if [[ $ADOPT -eq 1 && ! -f "$sf" && -s "$output" && -z "$hold" ]]; then
        [[ $DRY -eq 1 ]] || echo "$sig" > "$sf"
        echo "  $name: adopted existing $output" >&2; echo ""; return
    fi
    if [[ -z "$hold" ]] && ! forced "$step" && [[ -f "$sf" && "$(cat "$sf")" == "$sig" ]]; then
        echo "  $name: up to date" >&2; echo ""; return
    fi
    local h=(); [[ -n "$hold" ]] && h=(-hold_jid "$hold")
    if [[ $DRY -eq 1 ]]; then echo "  $name: would submit ${h[*]:-}" >&2; echo "dry_$name"; return; fi
    # shellcheck disable=SC2086
    local id out
    out=$(cd "$HERE" && qsub -terse $QSUB_OPTS -N "$name" -l h_vmem="$mem" -o "$HERE/logs/" \
              -v CONF="$CONF" ${h[@]+"${h[@]}"} "$HERE/nc_job.sh" "$sf" "$sig" "$@" 2>&1) || true
    id=$(printf '%s\n' "$out" | grep -m1 -oE '^[0-9]+' || true)
    if [[ -z "$id" ]]; then
        echo "  $name: ERROR, qsub did not return a job id: $out" >&2
        echo "  (later steps of this family are not submitted)" >&2
        echo "FAILED"; return
    fi
    echo "$id" > "$sf.jobid"
    echo "  $name: submitted job $id ${h[*]:-}" >&2
    echo "$id"
}
# signature of a step that already ran (or will run): what downstream steps depend on
sigof() { [[ -f "$1" ]] && cat "$1" || echo "pending"; }

echo "Step 0a (cohort annotation table)"
read -r -a ALL <<< "$FAMILIES"
REPORT_JOBS=(); RUN_JOBS=()
isjob() { [[ "$1" =~ ^([0-9]+|dry_.*)$ ]]; }
in0=$(fp "$CBP_SUMMARY" "$CBP_MODELS" "$PAI_SCORES" "$E2G_FETAL" "$E2G_CARDIOID" ${E2G_HCA:+"$E2G_HCA"} \
         $(for f in "${ALL[@]}"; do echo "$FILT_DIR/$f$REG_SUFFIX $PROM_DIR/$f$PROM_SUFFIX"; done))
s0=$(echo "$in0 $FAMILIES $(cat "$HERE/build_annotations.sh" "$HERE/build_annotations.py" | md5)" | md5)
sf0=$ANNOT_OUT/variant_annotations.sig
j0=$(submit 0a "$sf0" "$s0" nc0a_annot "$MEM_STEP0A" "" "$ANNOT_OUT/variant_annotations.tsv.gz.tbi" bash "$HERE/build_annotations.sh")
[[ -n "$j0" ]] && s0_eff=$s0 || s0_eff=$(sigof "$sf0")
isjob "$j0" && RUN_JOBS+=("$j0")

code1=$(md5 < "$HERE/nc_segregation.py")
code2=$(cat "$HERE/nc_filter_score.py" "$SNV_PIPE_DIR/filter_score.py" | md5)
annot_fp=$(ls -l --time-style=+%s "$ANNOT_DIR" "$ANNOT_DIR/tsv" 2>/dev/null | md5)
motif_fp=none
[[ -n "${MOTIF_DIR:-}" && -d "${MOTIF_DIR:-}" ]] && motif_fp=$(ls -l --time-style=+%s "$MOTIF_DIR" | md5)
finemo_fp=none
[[ -n "${FINEMO_TABLE:-}" && -f "${FINEMO_TABLE:-}" ]] && finemo_fp=$(md5 < "$FINEMO_TABLE")
for fam in "${FAMS[@]}"; do
    echo "$fam"
    sf=$VCF_OUT/$fam.nc.annot.sig
    s=$(echo "$s0_eff $(fp "$FILT_DIR/$fam$QCMAF_SUFFIX" "$FILT_DIR/$fam$REG_SUFFIX" "$PROM_DIR/$fam$PROM_SUFFIX") \
             $(md5 < "$HERE/annotate_vcfs.sh")" | md5)
    j1=$(submit 0b "$sf" "$s" "nc0b_$fam" "$MEM_STEP0B" "$j0" "$VCF_OUT/$fam.nc.annot.vcf.gz.tbi" env FAM="$fam" bash "$HERE/annotate_vcfs.sh")
    [[ -n "$j1" ]] && sb=$s || sb=$(sigof "$sf")

    sf=$SEG_OUT/$fam.nc.segregation.sig
    s=$(echo "$sb $(fp "$SAMPLES") $MAX_AFFECTED_NONCARRIER $MIN_AFFECTED_CARRIERS $MIN_GQ $MIN_DP $code1" | md5)
    j2=$(submit 1 "$sf" "$s" "nc1_$fam" "$MEM_STEP1" "$j1" "$SEG_OUT/$fam.nc.segregation.meta.json" python3 "$HERE/nc_segregation.py" \
            --family "$fam" --vcf "$VCF_OUT/$fam.nc.annot.vcf.gz" --samples "$SAMPLES" \
            --out "$SEG_OUT/$fam.nc.segregation.tsv.gz" \
            --max-affected-noncarrier "$MAX_AFFECTED_NONCARRIER" --min-affected-carriers "$MIN_AFFECTED_CARRIERS" \
            --min-gq "$MIN_GQ" --min-dp "$MIN_DP")
    [[ -n "$j2" ]] && s1=$s || s1=$(sigof "$sf")

    sf=$CAND_OUT/$fam.candidates.sig
    p2="${MOTIF_DIR:-} ${MOTIF_EXCLUDE:-_save} $motif_fp ${FINEMO_TABLE:-} $finemo_fp $MAX_AF ${MAX_UNAFFECTED_FRAC:-0.5} $MIN_AB $MAX_AB $TAU_MIN $CBP_LEVEL_MODELS $CBP_STRONG_LOGFC $CBP_MODERATE_LOGFC $PAI_STRONG $PAI_MODERATE $PAI_SUPPORTING $MIN_LEVEL"
    s=$(echo "$s1 $p2 $annot_fp $code2" | md5)
    j3=$(submit 2 "$sf" "$s" "nc2_$fam" "$MEM_STEP2" "$j2" "$CAND_OUT/$fam.candidates.json" python3 "$HERE/nc_filter_score.py" \
        --family "$fam" --input "$SEG_OUT/$fam.nc.segregation.tsv.gz" --annot-dir "$ANNOT_DIR" \
        --snv-pipe-dir "$SNV_PIPE_DIR" --gencc "$GENCC" --out-prefix "$CAND_OUT/$fam" \
        --max-af "$MAX_AF" --max-unaffected-frac "${MAX_UNAFFECTED_FRAC:-0.5}" --min-ab "$MIN_AB" --max-ab "$MAX_AB" --tau-min "$TAU_MIN" \
        --cbp-models "$CBP_LEVEL_MODELS" --cbp-strong "$CBP_STRONG_LOGFC" --cbp-moderate "$CBP_MODERATE_LOGFC" \
        --pai-strong "$PAI_STRONG" --pai-moderate "$PAI_MODERATE" --pai-supporting "$PAI_SUPPORTING" \
        --min-level "$MIN_LEVEL" --motif-dir "${MOTIF_DIR:-}" --motif-exclude "${MOTIF_EXCLUDE:-_save}" \
        --finemo-table "${FINEMO_TABLE:-}")
    [[ -n "$j3" ]] && s2=$s || s2=$(sigof "$sf")

    sf=$REPORT_DIR/$fam.nc_report.sig
    s=$(echo "$s2 $(fp "$PED" "$CLINICAL" "${SCE2G_CELLTYPE_MAP:-}") ${SCE2G_CELLTYPE_MAP_COL:-} $REPORT_MAX_AF $COHORT \
             $(cat "$HERE/nc_report.py" "$HERE/nc_report_template.html" "$SNV_PIPE_DIR/snv_report.py" | md5)" | md5)
    extra=(); [[ -n "${CLINICAL:-}" ]] && extra+=(--clinical "$CLINICAL" --clinical-sheet "$CLINICAL_SHEET")
    [[ -n "${GENESETS_DIR:-}" && -d "${GENESETS_DIR:-}" ]] && extra+=(--genesets-dir "$GENESETS_DIR")
    [[ -n "${SCE2G_CELLTYPE_MAP:-}" ]] && extra+=(--celltype-map "$SCE2G_CELLTYPE_MAP" --celltype-map-col "${SCE2G_CELLTYPE_MAP_COL:-}")
    j4=$(submit 3 "$sf" "$s" "nc3_$fam" "$MEM_STEP3" "$j3" "$REPORT_DIR/$fam.nc_report.html" python3 "$HERE/nc_report.py" family \
            --family "$fam" --candidates "$CAND_OUT/$fam" --snv-pipe-dir "$SNV_PIPE_DIR" --out "$REPORT_DIR" \
            --ped "$PED" --cohort "$COHORT" --annot-dir "$ANNOT_DIR" --report-max-af "$REPORT_MAX_AF" ${extra[@]+"${extra[@]}"})
    [[ "$j4" =~ ^([0-9]+|dry_.*)$ ]] && REPORT_JOBS+=("$j4")
    for j in "$j1" "$j2" "$j3" "$j4"; do isjob "$j" && RUN_JOBS+=("$j"); done
done

# cohort index of the reports: after every report job submitted in this run (quick, no signature)
if wanted 3 && [[ ${#REPORT_JOBS[@]} -gt 0 ]]; then
    if [[ $DRY -eq 1 ]]; then echo "Index: would submit after ${#REPORT_JOBS[@]} report jobs" >&2
    else
        # shellcheck disable=SC2086
        id=$(cd "$HERE" && qsub -terse $QSUB_OPTS -N nc3_index -l h_vmem=2G -o "$HERE/logs/" -v CONF="$CONF" \
             -hold_jid "$(IFS=,; echo "${REPORT_JOBS[*]}")" "$HERE/nc_job.sh" "$REPORT_DIR/index.sig" "index" \
             python3 "$HERE/nc_report.py" index --reports "$REPORT_DIR" --candidates-dir "$CAND_OUT" | cut -d. -f1)
        echo "Index: submitted job $id" >&2
        RUN_JOBS+=("$id")
    fi
fi

# combined (coding + non-coding) report: last job, after every job of this run (quick, no signature).
# Only when this run submitted something; otherwise run it by hand: bash run_combined.sh
if [[ $COMBINED -eq 1 ]] && { [[ -z "$O" ]] || wanted 2 || wanted 3; }; then
    if [[ ${#RUN_JOBS[@]} -eq 0 ]]; then
        echo "Combined report: nothing submitted in this run, not needed (bash run_combined.sh to rebuild it)" >&2
    elif [[ $DRY -eq 1 ]]; then
        echo "Combined report: would submit after ${#RUN_JOBS[@]} jobs (${FAMS[*]})" >&2
    else
        hold=$(printf '%s\n' "${RUN_JOBS[@]}" | grep -E '^[0-9]+$' | sort -u | paste -sd,)
        # shellcheck disable=SC2086
        id=$(cd "$HERE" && qsub -terse $QSUB_OPTS -N nc_combined -l h_vmem="${MEM_COMBINED:-8G}" -o "$HERE/logs/" \
             -v CONF="$CONF" ${hold:+-hold_jid "$hold"} "$HERE/nc_job.sh" "$REPORT_DIR/combined.sig" "combined" \
             bash "$HERE/run_combined.sh" "${FAMS[@]}" | cut -d. -f1)
        echo "Combined report: submitted job $id (after ${#RUN_JOBS[@]} jobs)" >&2
    fi
fi
