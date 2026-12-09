#!/usr/bin/env python3
"""HTML report of the coding AND non-coding candidate variants of one family, in one table (and a cohort index).

  combined_report.py family --family H558 --coding CAND_DIR/H558/H558 --noncoding CAND_OUT/H558 \\
                            --snv-pipe-dir SNV --out DIR [--ped PED] [--celltype-map TSV]
  combined_report.py index  --reports DIR

--coding / --noncoding are the step 2 output prefixes of each pipeline (<prefix>.candidates.tsv.gz and .json).
The existing reports are not changed: this is a separate page (combined_report_template.html, built from the SNV
template by make_combined_template.py). The pedigree, Mendelian check, clinical table and gene set helpers come
from snv_report.py / pathway_sets.py in --snv-pipe-dir. Every row carries source = coding | noncoding; for
non-coding rows the class is the gene link (promoter, scE2G element, ...), as in the non-coding report.
"""
import argparse
import csv
import glob
import gzip
import html
import json
import os
import sys
import time
from urllib.parse import unquote

csv.field_size_limit(1 << 30)
HERE = os.path.dirname(os.path.abspath(__file__))

COMMON = ["variant_id", "CHROM", "POS", "REF", "ALT", "FILTER", "QUAL", "SYMBOL", "Gene", "var_class", "var_level_n",
          "var_evidence", "MAF", "maf_tier", "gnomADv4_grpmax_joint", "seg_tier", "n_affected", "n_affected_carrier",
          "n_affected_carrier_lowq", "n_affected_hom", "n_affected_noncarrier", "n_affected_uncalled", "n_unaffected",
          "n_unaffected_carrier", "n_unaffected_carrier_lowq", "n_unaffected_hom", "n_unaffected_noncarrier",
          "n_unaffected_uncalled", "AB_outliers", "gene_known_n", "gencc_hcm", "gencc_cardiomyopathy", "panel_HCM",
          "panel_IHD", "panel_DCM_LVNC", "GWAS_HCM", "plausibility", "plausibility_groups", "heart_detected",
          "heart_enriched", "vCM_tau", "omics_DE", "IMPC_CV", "ZFIN_CV", "sarcomeric", "interacts_sarcomere",
          "interacts_HCM_panel", "heart_GO", "CADD_phred", "phyloP100way_vertebrate", "Existing_variation"]
CODING = ["QD", "VQSLOD", "Feature", "Consequence", "HGVSc", "HGVSp", "max_SpliceAI", "REVEL", "am_class",
          "am_pathogenicity", "predictors_disagree", "MetaRNN_score", "SIFT", "PolyPhen", "LOEUF", "pLI_gene_value",
          "LoFtool", "5UTR_consequence", "5UTR_annotation", "regulatory_feature", "motifs", "ClinVar_current",
          "ClinVar_PLP_dbNSFP", "clinvar_clnsig", "clinvar_trait", "CLIN_SIG", "MANE_SELECT", "CANONICAL", "EXON",
          "INTRON", "BIOTYPE"]
NONCODING = ["gene_links", "best_link", "effect_direction", "predictors_agree", "PAI_level", "PAI_gene_score",
             "PAI_DETAIL", "CBP_level", "CBP_logfc_level_set", "CBP_model_level_set", "CBP_PRIO", "CBP_N_PRIO",
             "CBP_N_PRIO_CARDIAC", "CBP_LOGFC_CARDIAC", "CBP_MODEL_CARDIAC", "CBP_LOGFC_ANY", "CBP_MODEL_ANY",
             "CBP_JSD_ANY", "CBP_AAQ_ANY", "CBP_MAX_ABS_LOGFC", "CBP_PRIO_MODELS", "CBP_E2G_GENE", "gene_e2g_links",
             "CBP_NEAREST", "N_FAM", "FAMILIES", "ATAC_PEAK", "PROX_UP", "PROX_DOWN", "PROM_LINK",
             "MOTIF_HIT", "MOTIF_N", "MOTIF_N_SITES", "MOTIF_N_CELLTYPES", "MOTIF_NAMES", "MOTIF_DETAIL",
             "FINEMO_TESTED", "FINEMO_CHANGE", "FINEMO_N_LOSS_MODELS", "FINEMO_N_GAIN_MODELS", "FINEMO_LOST", "FINEMO_GAINED", "FINEMO_DETAIL"]
FALSY = {"", ".", "False", "nan", "NA", "None"}


def clean(v):
    return "" if v in FALSY else v


def read_celltype_map(path, col):
    """Cardioid cluster -> cell type name (same rules as nc_report.py)."""
    if not path or not os.path.exists(path):
        if path:
            sys.stderr.write(f"WARNING: cell type map {path} not found; cardioid clusters shown as Ci_<n>\n")
        return {}
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames or []
        norm = {c.lower().replace(" ", "_"): c for c in cols}
        key = next((norm[k] for k in ("cluster", "cluster_number", "cluster_id", "celltype", "cell_type_id") if k in norm), cols[0])
        val = norm.get((col or "cell_type_level2").lower().replace(" ", "_"))
        if not val:
            sys.stderr.write(f"WARNING: column '{col or 'cell_type_level2'}' not in {path}; no cell type names\n")
            return {}
        out = {}
        for r in rd:
            k, v = (r.get(key) or "").strip(), (r.get(val) or "").strip()
            if k and v:
                out[k[3:] if k.startswith("Ci_") else k] = v
    return out


def name_clusters(text, ctmap):
    if not ctmap or not text:
        return text
    def one(tok):
        head, _, ct = tok.rpartition(":")
        if ct.startswith("Ci_") and ct[3:] in ctmap:
            ct = f"{ct} ({ctmap[ct[3:]]})"
        return f"{head}:{ct}" if head else ct
    return ";".join(one(t) for t in text.split(";"))


def cmd_family(a):
    sys.path.insert(0, a.snv_pipe_dir)
    import snv_report as sr

    summ_c = json.load(open(a.coding + ".candidates.json"))
    summ_n = json.load(open(a.noncoding + ".candidates.json")) if os.path.exists(a.noncoding + ".candidates.json") else {}
    samples = summ_c["samples"]
    rank = {"unaffected": 0, "excluded": 1, "affected": 2}
    ordered = sorted(samples, key=lambda s: rank[s["role"]])
    members = [s["sample"] for s in ordered]
    groups = [{"affected": "Affected", "unaffected": "Unaffected"}.get(s["role"], "Unknown") for s in ordered]
    cond = {s["sample"]: s["condition"] for s in samples}
    if summ_n and sorted(s["sample"] for s in summ_n.get("samples", [])) != sorted(members):
        sys.stderr.write("WARNING: the coding and non-coding step 2 list different samples; genotypes follow the coding one\n")
    ped = sr.read_ped(a.ped, a.family, members)
    p1 = summ_c.get("step1_params", {})
    min_gq, min_dp = p1.get("min_gq", 20), p1.get("min_dp", 8)
    step1_stats = summ_c.get("step1_stats")
    meta1 = summ_c.get("input", "").replace(".tsv.gz", ".meta.json")
    if not step1_stats and meta1 and os.path.exists(meta1):
        step1_stats = json.load(open(meta1)).get("stats")
    ctmap = read_celltype_map(a.celltype_map, a.celltype_map_col)

    def load(path, source, tag):
        out = []
        if not os.path.exists(path):
            if source == "noncoding":
                sys.stderr.write(f"WARNING: {path} not found; no non-coding rows\n")
            return out
        keep = COMMON + (CODING if source == "coding" else NONCODING)
        with gzip.open(path, "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                d = {k: clean(r.get(k, "")) for k in keep}
                d = {k: v for k, v in d.items() if v != ""}
                d["source"] = source
                if source == "noncoding":
                    d["var_class"] = d.get("best_link", "nearest")
                    gl = d.get("gene_links", "").split(",")
                    if "promoter" in gl and "scE2G" in gl:
                        d["var_class"] = "promoter+scE2G"
                    if "gene_e2g_links" in d:
                        d["gene_e2g_links"] = name_clusters(d["gene_e2g_links"], ctmap)
                for k in ("HGVSc", "HGVSp"):
                    if k in d:
                        d[k] = unquote(d[k])
                if "heart_GO" in d:
                    d["heart_GO_n"] = len(d["heart_GO"].split(";"))
                d["gt"] = [r.get(f"{s}_GT", "") for s in members]
                d["ad"] = [r.get(f"{s}_AD", "") for s in members]
                d["gq"] = [r.get(f"{s}_GQ", "") for s in members]
                d["lq"] = []
                for i in range(len(members)):
                    gq, ad = d["gq"][i], d["ad"][i]
                    dp = sum(int(x) for x in ad.split(",") if x.isdigit()) if ad else 0
                    d["lq"].append(1 if (not gq or int(gq) < min_gq or dp < min_dp) else 0)
                ne, nd = sr.mendel(dict(zip(members, d["gt"])), ped, d.get("CHROM", ""))
                if ne or nd:
                    d["mendel_errors"], d["mendel_detail"] = ne, nd
                d["uid"] = tag + d["variant_id"] + "|" + d.get("SYMBOL", "")
                out.append(d)
        return out

    rc = load(a.coding + ".candidates.tsv.gz", "coding", "c:")
    rn = load(a.noncoding + ".candidates.tsv.gz", "noncoding", "n:")
    ids_c, ids_n = {r["variant_id"] for r in rc}, {r["variant_id"] for r in rn}
    for r in rc:
        if r["variant_id"] in ids_n:
            r["also_in"] = "non-coding"
    for r in rn:
        if r["variant_id"] in ids_c:
            r["also_in"] = "coding"
    rows = rc + rn
    # same order as the single reports: PASS, evidence level, gene evidence, plausibility, rarest first
    rows.sort(key=lambda r: (r.get("FILTER") != "PASS", -int(r.get("var_level_n", 0) or 0),
                             -int(r.get("gene_known_n", 0) or 0), -int(r.get("plausibility", 0) or 0),
                             float(r.get("MAF", 0) or 0)))
    hcm = load(a.coding + ".hcm_genes.candidates.tsv.gz", "coding", "hcm:")
    hcm.sort(key=lambda r: (r.get("FILTER") != "PASS", -int(r.get("var_level_n", 0) or 0),
                            -int(r.get("gene_known_n", 0) or 0), -int(r.get("plausibility", 0) or 0),
                            float(r.get("MAF", 0) or 0)))
    hcm_info = summ_c.get("hcm_genes") or {}

    gsets = None
    if a.genesets_dir or a.annot_dir:
        try:
            import pathway_sets
            fam_genes = {r["SYMBOL"] for r in rows + hcm if r.get("SYMBOL")}
            names, colls, sizes, g2s, cl = [], [], [], {}, []
            for c, n, k, s in pathway_sets.filtered_sets(a.annot_dir, a.genesets_dir, a.pathway_min_size, a.pathway_max_size):
                hit = fam_genes & s
                if len(hit) < 2:
                    continue
                if c not in cl:
                    cl.append(c)
                j = len(names)
                names.append(pathway_sets.nice(n)); colls.append(cl.index(c)); sizes.append(k)
                for g in hit:
                    g2s.setdefault(g, []).append(j)
            gsets = {"names": names, "coll": colls, "size": sizes, "collections": cl, "g2s": g2s}
        except Exception as e:
            sys.stderr.write(f"WARNING: gene sets not loaded ({e}); no shared gene set panel\n")

    clin = sr.read_clinical(a.clinical, a.clinical_sheet, a.family, members) if a.clinical else None
    funnel_nc = {("min_level" if k.startswith("level_ge_") else k): v for k, v in summ_n.get("funnel_variants", {}).items()}
    params = dict(summ_c.get("params", {}))
    params["max_af"] = max(float(params.get("max_af", 0) or 0), float(summ_n.get("params", {}).get("max_af", 0) or 0)) or 0.05
    data = {
        "family": a.family, "generated": time.strftime("%Y-%m-%d %H:%M"), "cohort": a.cohort,
        "members": members, "groups": groups, "conditions": [cond[m] for m in members],
        "funnel": summ_c.get("funnel_variants", {}), "funnel_nc": funnel_nc,
        "params": params, "params_nc": summ_n.get("params", {}),
        "step1": p1, "step1_stats": step1_stats or {}, "min_gq": min_gq, "min_dp": min_dp,
        "rows": rows, "hcm": hcm, "hcm_genes": hcm_info.get("genes", []),
        "hcm_removed": hcm_info.get("removed_by_quality_or_class", hcm_info.get("removed_by_quality", 0)),
        "ped": ped, "gsets": gsets, "clin": clin, "report_max_af": a.report_max_af,
        "motif_clusters": summ_n.get("motif_clusters", {}),
    }
    tpl = open(os.path.join(HERE, "combined_report_template.html")).read()
    blob = json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    out = tpl.replace("__TITLE__", html.escape("Coding + non-coding · " + a.family)).replace("__DATA__", blob)
    os.makedirs(a.out, exist_ok=True)
    dest = os.path.join(a.out, a.family + ".combined_report.html")
    with open(dest + ".tmp", "w") as fh:
        fh.write(out)
    os.replace(dest + ".tmp", dest)
    sys.stderr.write(f"{a.family}: report at {dest} ({len(rc)} coding + {len(rn)} non-coding rows, "
                     f"{len(ids_c & ids_n)} variants in both, {os.path.getsize(dest) / 1e6:.1f} MB)\n")


def cmd_index(a):
    rows = []
    for rep in sorted(glob.glob(os.path.join(a.reports, "*.combined_report.html"))):
        f = os.path.basename(rep).replace(".combined_report.html", "")
        t = time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(rep)))
        rows.append(f'<tr><td><a href="{html.escape(f)}.combined_report.html">{html.escape(f)}</a></td><td class="muted">{t}</td></tr>')
    page = INDEX_TPL.replace("__ROWS__", "\n".join(rows) or '<tr><td colspan="2" class="muted">No reports yet.</td></tr>')
    dest = os.path.join(a.reports, "index.html")
    with open(dest + ".tmp", "w") as fh:
        fh.write(page)
    os.replace(dest + ".tmp", dest)
    sys.stderr.write(f"Index at {dest} ({len(rows)} families)\n")


INDEX_TPL = """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Coding and non-coding reports</title>
<style>
:root{--bg:#fbfbfa;--fg:#1d1f21;--muted:#6b7075;--line:#e3e3df;--card:#fff;--accent:#1F5F9E}
@media (prefers-color-scheme:dark){:root{--bg:#16181a;--fg:#e6e6e3;--muted:#9a9fa4;--line:#2c2f33;--card:#1e2124;--accent:#7FB0E0}}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:700px;margin:0 auto;padding:40px 16px}h1{font-size:26px;margin:0 0 4px}p.sub{color:var(--muted);margin:0 0 28px}
table{width:100%;border-collapse:collapse;background:var(--card);border:1px solid var(--line);border-radius:10px;overflow:hidden}
th,td{padding:10px 14px;border-bottom:1px solid var(--line);text-align:left}th{font-size:12px;color:var(--muted);font-weight:600;text-transform:uppercase;letter-spacing:.04em}
.muted{color:var(--muted)}a{color:var(--accent);font-weight:600;text-decoration:none}a:hover{text-decoration:underline}
</style></head><body><main><h1>Coding and non-coding variants</h1><p class="sub">One report per family</p>
<table><thead><tr><th>Family</th><th>Updated</th></tr></thead><tbody>__ROWS__</tbody></table></main></body></html>
"""


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("family")
    c.add_argument("--family", required=True)
    c.add_argument("--coding", required=True, help="coding step 2 prefix, e.g. candidates/H558/H558")
    c.add_argument("--noncoding", required=True, help="non-coding step 2 prefix, e.g. s4_noncoding_pipeline/candidates/H558")
    c.add_argument("--snv-pipe-dir", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--ped")
    c.add_argument("--cohort", default="HCM")
    c.add_argument("--annot-dir")
    c.add_argument("--genesets-dir")
    c.add_argument("--report-max-af", type=float, default=0.01)
    c.add_argument("--clinical")
    c.add_argument("--clinical-sheet", default="Samples")
    c.add_argument("--pathway-min-size", type=int, default=10)
    c.add_argument("--pathway-max-size", type=int, default=500)
    c.add_argument("--celltype-map")
    c.add_argument("--celltype-map-col", default="")
    c.set_defaults(func=cmd_family)
    c = sub.add_parser("index")
    c.add_argument("--reports", required=True)
    c.set_defaults(func=cmd_index)
    a = p.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
