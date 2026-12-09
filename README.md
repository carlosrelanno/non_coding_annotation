# Non-coding variant pipeline · HCM families

Prioritization of **non-coding variants** in 13 families with non-sarcomeric hypertrophic
cardiomyopathy (WGS). The pipeline links each variant to its target genes and scores it with
sequence-based models: **ChromBPNet** for accessibility and **PromoterAI** for promoter activity.
It then checks segregation in the family and builds an interactive HTML report per family.

It follows the conventions of `snv_pipeline`:
- a single configuration file, `noncoding.conf`;
- a single master script, `run_noncoding.sh`, which submits to SGE only the steps that are missing
  or out of date, chained with `-hold_jid`;
- signature files (`.sig`) that record the code, inputs and parameters of every step.

```
 family VCFs (QC + MAF)          ChromBPNet · PromoterAI · scE2G
          │                                   │
          ▼                                   ▼
   0b  annotated VCF  ◀─────────────  0a  cohort annotation table
          │
          ▼
    1  segregation
          │
          ▼
    2  filter + score  ◀── cardioid TF motifs · Fi-NeMo REF/ALT · gene annotations (snv_pipeline)
          │
          ├──▶ 3  non-coding report  (per family + index)
          └──▶    combined report    (coding + non-coding, run_combined.sh)
```

---

## Steps

| Step | Script | Scope | Output (under `OUT_BASE`) |
|:-:|---|---|---|
| **0a** | `build_annotations.sh` → `build_annotations.py` | cohort | `annotations/variant_annotations.tsv.gz` (ChromBPNet, PromoterAI, scE2G, families) + `build_summary.txt` |
| **0b** | `annotate_vcfs.sh` | family | `vcf/<FAM>.nc.annot.vcf.gz`, `vcf/counts/<FAM>.tsv` (keeps scored variants only) |
| **1** | `nc_segregation.py` | family | `segregation/<FAM>.nc.segregation.tsv.gz` + `.meta.json` |
| **2** | `nc_filter_score.py` | family | `candidates/<FAM>.candidates.tsv.gz`, `.heart_all`, `.nonheart.candidates`, `.candidates.json` |
| **3** | `nc_report.py` + `nc_report_template.html` | family + index | `reports/<FAM>.nc_report.html`, `reports/index.html` |
| end | `run_combined.sh` → `combined_report.py` | family + index | `combined_reports/reports/` (coding + non-coding in one table) |

`nc_job.sh` wraps every SGE job. It writes the step's signature only when the job succeeds.

---

## Usage

```bash
cd /bioit/crelanor/genome.analysis/noncoding_stanford/noncoding_pipeline

bash run_noncoding.sh --dry-run       # show what would be submitted
bash run_noncoding.sh                 # every family; only steps that are missing or out of date
bash run_noncoding.sh --force 2       # rerun step 2 and everything after it (e.g. new thresholds)
bash run_noncoding.sh --only 3        # run only one step
bash run_noncoding.sh --adopt         # once, if steps 0a/0b were run by hand: accept their outputs
bash run_noncoding.sh -c other.conf   # use another configuration file
bash run_noncoding.sh --no-combined   # do not submit the combined report at the end

bash run_combined.sh                  # combined reports by hand (a few seconds per family)
bash run_combined.sh H558 H109        # only these families
```

> Every change of code, input or parameter changes the signature of the affected step, so
> `run_noncoding.sh` reruns that step and the steps after it without being told.
> At the end of every run that submits something, `run_noncoding.sh` also submits the combined
> report (`run_combined.sh` for the families of that run), held until every other job of the run
> has finished. Use `--no-combined` to skip it, or run `bash run_combined.sh` by hand.

> Steps 0a and 0b need `bgzip` and `tabix`, which live in the `segregation` and `bcftools`
> conda environments, not in `base`.

---

## How a variant is scored

### Target genes

Each variant gets one row per gene it is linked to. Links, from strongest to weakest:

1. **promoter**: the variant is within ±500 bp of a TSS of the gene (`PROM_GENE`).
2. **scE2G**: an enhancer–gene link from fetal heart (ENCODE), cardioid or the
   **Heart Cell Atlas** (`E2G_HCA`), in any cell type.
3. **proximity**: the gene is within 10 kb.
4. **nearest**: the nearest gene, used only when the variant has no other link.

### Evidence level

The variant level is the higher of the ChromBPNet and PromoterAI levels.

| | supporting | moderate | strong |
|---|:-:|:-:|:-:|
| **PromoterAI** \|score\| for the gene | ≥ 0.1 | ≥ 0.2 | ≥ 0.5 |
| **ChromBPNet**: prioritized by ≥ 1 model in `CBP_LEVEL_MODELS`; top \|logFC\| | any | ≥ 0.5 | ≥ 1.0 |

- A model prioritizes a variant when \|logFC\| ≥ 0.25 and the active-allele quantile is ≥ 0.05.
- By default only cardiac models count for the level (`cardiac = yes` in `chrombpnet_models.tsv`).
- The ChromBPNet thresholds are provisional.

### Filters

- **Segregation** (same rules as the SNV pipeline):
  - affected carriers ≥ max(n_affected − 3, min(2, n_affected));
  - unaffected carriers ≤ half of the unaffected.
- **Frequency**: gnomAD v4 grpmax joint AF (falls back to joint AF) < `MAX_AF`. The report shows
  `REPORT_MAX_AF` by default.
- **Heart genes**: the gene is detected in heart (HPA) or is in a cardiac panel. These gene
  annotations come from `filter_score.py` in `SNV_PIPE_DIR`.

### TF motifs (annotation only; they do not change the level)

| | Source | Columns |
|---|---|---|
| **Cardioid motif hits** | Reference motif instances per cardioid cluster (`MOTIF_DIR`). Tested for promoter and ChromBPNet-prioritized variants: SNVs, deletions and insertions inside a motif | `MOTIF_*` |
| **Fi-NeMo REF/ALT** | Motifs the ChromBPNet models use at the variant base, called on DeepSHAP contribution scores for the REF and ALT sequences (30 models: 29 cardioid + HLHS endothelial) (`FINEMO_TABLE`) | `FINEMO_*` |

Fi-NeMo compares, per variant, model and motif family, the strongest hit coefficient in REF and in ALT:

| Call | Rule |
|---|---|
| lost | hit in REF, none in ALT |
| weakened | log2(ALT/REF) ≤ −1 |
| gained | no hit in REF; ALT hit with correlation ≥ 0.8 |
| strengthened | log2(ALT/REF) ≥ +1; correlation ≥ 0.8 |
| stable | anything else |

The Fi-NeMo table is built on Sherlock, where the Fi-NeMo results are, and then copied to
`FINEMO_TABLE`:

```bash
python3 finemo_summarize.py --results-dir <finemo_ref_alt/results> --out finemo_variant_annot.tsv.gz
```

---

## Reports

Each family report is a single HTML file (no server needed) with:

- a pedigree with genotypes, a genotype strip per variant and a Mendelian check;
- filters for evidence level, gene link, segregation tier and gnomAD AF;
- motif filters, which apply to ChromBPNet-prioritized variants only:
  - *only with a TF motif*;
  - *Fi-NeMo: motif lost / gained*;
- a variant detail panel with these blocks:
  - PromoterAI;
  - ChromBPNet models;
  - scE2G genes;
  - cardioid motifs, with JASPAR links;
  - Fi-NeMo REF → ALT coefficients per model;
  - family genotypes.

  Motifs found in a cell type whose ChromBPNet model prioritizes the variant are marked ★;
- gene links to gnomAD, UCSC, GTEx, HPA single cell, Affinage, GeneCards and GenCC;
- row tags such as `motif ×N ★`, `motif lost ×N` and `motif gained ×N`;
- a counter of the variants shown ("X of Y variants shown");
- reviews that you write, kept in the browser.

The **combined report** puts the coding candidates (`snv_pipeline`) and the non-coding candidates
of each family in one table. Its template is built from the SNV template:

```bash
python3 make_combined_template.py "$SNV_PIPE_DIR/snv_report_template.html" combined_report_template.html
```

`add_motif_features.py` patches the motif and Fi-NeMo features into both templates.
`make_combined_template.py` calls it.

---

## Files

| File | What it is |
|---|---|
| `noncoding.conf` | Paths, cluster options, thresholds |
| `chrombpnet_models.tsv` | ChromBPNet models: label, group, cell type, `cardiac` yes/no (edited by hand) |
| `cardioid_cell_types.tsv` | Cardioid cluster → cell type levels (edited by hand) |
| `download_cardioid_motif_hits.sh` | Downloads the cardioid motif hit calls as `cardioid_C<n>_<cell type>.bed.gz` |
| `finemo_summarize.py` | Fi-NeMo `hits_long` → per-variant REF/ALT motif table |
| `nc_gene_variant_counts.py` | Unique variants per gene across the cohort (tables + figures) |
| `combine_gene_counts.py` | Merges the coding and non-coding gene counts and redraws the figures |

---

## Requirements

- SGE (`qsub -P prod`).
- Conda environment `segregation`: Python 3.11, pandas, cyvcf2, htslib.
- Conda environment `bcftools`.
- `snv_pipeline`, which provides the gene annotations, the pedigree and the report helpers.

Git remotes: `origin` is GitLab (bioinfo-git.cnic.es) and `github` is GitHub. Pull from GitHub
and push to GitLab.
