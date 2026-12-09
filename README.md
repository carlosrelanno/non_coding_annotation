# Non-coding variant pipeline (HCM families)

Same structure as `snv_pipeline`: one configuration file (`noncoding.conf`), one master script
(`run_noncoding.sh`) that submits to SGE only what is missing or out of date, chained with
`-hold_jid`, and signatures (`.sig`) that record code, inputs and parameters of each step.

| Step | Script | Scope | Output |
|---|---|---|---|
| 0a | `build_annotations.sh` + `build_annotations.py` | cohort | `annotations/variant_annotations.tsv.gz` (ChromBPNet, scE2G, PromoterAI, families) |
| 0b | `annotate_vcfs.sh` | family | `vcf/<FAM>.nc.annot.vcf.gz` + `vcf/counts/<FAM>.tsv` |
| 1 | `nc_segregation.py` | family | `segregation/<FAM>.nc.segregation.tsv.gz` + `.meta.json` |
| 2 | `nc_filter_score.py` | family | `candidates/<FAM>.candidates.tsv.gz`, `.heart_all.tsv.gz`, `.nonheart.candidates.tsv.gz`, `.candidates.json` |
| 3 | `nc_report.py` + `nc_report_template.html` | family + index | `reports/<FAM>.nc_report.html`, `reports/index.html` |

Tables edited by hand: `chrombpnet_models.tsv` (label and `cardiac` yes/no of every ChromBPNet
model) and `cardioid_cell_types.tsv` (cardioid cluster -> cell type level 2).

## Usage

```bash
cd /bioit/crelanor/genome.analysis/noncoding_stanford/noncoding_pipeline
bash run_noncoding.sh --dry-run      # what would be submitted
bash run_noncoding.sh                # all families
bash run_noncoding.sh --adopt        # once, if steps 0a/0b were run by hand: accept their outputs
bash run_noncoding.sh --force 2      # rerun step 2 (e.g. after changing the level thresholds)
```

## Rules

- Segregation (step 1-2, same as the SNV pipeline): affected carriers >= max(n_affected - k,
  min(floor, n_affected)); unaffected carriers <= half of the unaffected.
- Frequency: gnomAD v4 grpmax joint AF (fallback joint AF) < `MAX_AF`.
- Target genes: promoter (PROM_GENE) > scE2G (fetal heart + cardioid, any cell type) >
  +-10 kb proximity > nearest gene (only when there is no other link). One row per variant and gene.
- Heart filter: gene detected in heart (HPA) or in a cardiac panel (same annotations and code as
  `filter_score.py`, imported from `SNV_PIPE_DIR`).
- Variant level = max(PromoterAI, ChromBPNet):
  - PromoterAI, per gene: |score| >= 0.5 strong, >= 0.2 moderate, >= 0.1 supporting.
  - ChromBPNet: prioritized by >= 1 model of the chosen set (`CBP_LEVEL_MODELS`, cardiac by
    default); top |logFC| >= `CBP_STRONG_LOGFC` strong, >= `CBP_MODERATE_LOGFC` moderate,
    otherwise supporting. Thresholds are provisional.
- TF motifs (annotation only, they do not change the level):
  - Cardioid motif hit calls (`MOTIF_DIR`): promoter and ChromBPNet-prioritized variants that overlap
    a reference motif instance (`MOTIF_*` columns).
  - Fi-NeMo REF/ALT (`FINEMO_TABLE`): motifs the ChromBPNet models use at the variant base in REF and
    ALT (DeepSHAP + Fi-NeMo, 30 models). Per variant, model and motif family, max hit coefficient in
    each allele: lost (no ALT hit), weakened (log2 ALT/REF <= -1), gained (no REF hit, ALT hit
    correlation >= 0.8), strengthened (log2 >= +1, correlation >= 0.8), otherwise stable
    (`FINEMO_*` columns). The table is made on Sherlock from the Fi-NeMo results with
    `finemo_summarize.py --results-dir <results> --out finemo_variant_annot.tsv.gz`.
