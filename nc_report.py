#!/usr/bin/env python3
"""Step 3 of the non-coding pipeline: HTML report per family (and a cohort index page).

  nc_report.py family --family H558 --candidates CAND/H558 --snv-pipe-dir SNV [--ped PED] [--out DIR]
  nc_report.py index  --reports DIR --candidates-dir CAND

--candidates is the step 2 output prefix (reads <prefix>.candidates.tsv.gz and .json).
Same interface as snv_report.py (pedigree, genotype strip, plot, filters, reviews kept in the
browser); the pedigree, Mendelian check, clinical table and gene set helpers are imported from
snv_report.py / pathway_sets.py in --snv-pipe-dir, the page comes from nc_report_template.html.
"Class" in the page is the gene link of the row (promoter, scE2G element, within 10 kb, nearest).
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

csv.field_size_limit(1 << 30)
HERE = os.path.dirname(os.path.abspath(__file__))

KEEP = ["variant_id", "CHROM", "POS", "REF", "ALT", "FILTER", "QUAL", "SYMBOL", "Gene",
        "gene_links", "best_link", "var_level_n", "var_evidence", "effect_direction", "predictors_agree",
        "PAI_level", "PAI_gene_score", "PAI_DETAIL", "CBP_level", "CBP_logfc_level_set", "CBP_model_level_set",
        "CBP_PRIO", "CBP_N_PRIO", "CBP_N_PRIO_CARDIAC", "CBP_LOGFC_CARDIAC", "CBP_MODEL_CARDIAC",
        "CBP_LOGFC_ANY", "CBP_MODEL_ANY", "CBP_JSD_ANY", "CBP_AAQ_ANY", "CBP_MAX_ABS_LOGFC", "CBP_PRIO_MODELS",
        "CBP_E2G_GENE", "gene_e2g_links", "gene_cbp_e2g", "CBP_NEAREST",
        "MOTIF_HIT", "MOTIF_N", "MOTIF_N_SITES", "MOTIF_N_CELLTYPES", "MOTIF_NAMES", "MOTIF_DETAIL",
        "FINEMO_TESTED", "FINEMO_CHANGE", "FINEMO_N_LOSS_MODELS", "FINEMO_N_GAIN_MODELS", "FINEMO_LOST", "FINEMO_GAINED", "FINEMO_DETAIL",
        "MAF", "maf_tier", "gnomADv4_grpmax_joint", "N_FAM", "FAMILIES",
        "seg_tier", "n_affected", "n_affected_carrier", "n_affected_carrier_lowq", "n_affected_hom",
        "n_affected_noncarrier", "n_affected_uncalled", "n_unaffected", "n_unaffected_carrier",
        "n_unaffected_carrier_lowq", "n_unaffected_hom", "n_unaffected_noncarrier", "n_unaffected_uncalled",
        "AB_outliers", "gene_known_n", "gencc_hcm", "gencc_cardiomyopathy", "panel_HCM", "panel_IHD",
        "panel_DCM_LVNC", "GWAS_HCM", "plausibility", "plausibility_groups",
        "heart_detected", "heart_enriched", "vCM_tau", "omics_DE", "IMPC_CV", "ZFIN_CV", "sarcomeric",
        "interacts_sarcomere", "interacts_HCM_panel", "heart_GO",
        "ATAC_PEAK", "PROX_UP", "PROX_DOWN", "PROM_LINK", "CADD_phred", "phyloP100way_vertebrate",
        "Existing_variation"]
FALSY = {"", ".", "False", "nan", "NA", "None"}


def clean(v):
    return "" if v in FALSY else v


def read_celltype_map(path, col):
    """Cardioid cluster -> cell type name, e.g. {"7": "Ventricular CM"}. Same file and column choice as
    the SV reports: the key is the cluster column (cluster / Cluster number / first column, 'Ci_' prefix
    optional) and the value the column `col` (empty = cell_type_level2, also matched as 'Cell type level 2')."""
    if not path:
        return {}
    if not os.path.exists(path):
        sys.stderr.write(f"WARNING: cell type map {path} not found; cardioid clusters shown as Ci_<n>\n")
        return {}
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames or []
        norm = {c.lower().replace(" ", "_"): c for c in cols}
        key = next((norm[k] for k in ("cluster", "cluster_number", "cluster_id", "celltype", "cell_type_id") if k in norm), cols[0])
        want = (col or "cell_type_level2").lower().replace(" ", "_")
        val = norm.get(want)
        if not val:
            sys.stderr.write(f"WARNING: column '{col or 'cell_type_level2'}' not in {path} (columns: {cols}); no cell type names\n")
            return {}
        out = {}
        for r in rd:
            k, v = (r.get(key) or "").strip(), (r.get(val) or "").strip()
            if k and v:
                out[k[3:] if k.startswith("Ci_") else k] = v
    sys.stderr.write(f"Cell type map: {len(out)} cardioid clusters named from '{val}'\n")
    return out


def name_clusters(text, ctmap):
    """'scE2G_cardioid:Ci_7;...' -> 'scE2G_cardioid:Ci_7 (Ventricular CM);...' (also bare 'Ci_7' tokens)."""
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
    import snv_report as sr        # read_ped, mendel, read_clinical: same as the SNV reports

    with open(a.candidates + ".candidates.json") as fh:
        summ = json.load(fh)
    samples = summ["samples"]
    rank = {"unaffected": 0, "excluded": 1, "affected": 2}
    ordered = sorted(samples, key=lambda s: rank[s["role"]])
    members = [s["sample"] for s in ordered]
    groups = [{"affected": "Affected", "unaffected": "Unaffected"}.get(s["role"], "Unknown") for s in ordered]
    cond = {s["sample"]: s["condition"] for s in samples}
    ped = sr.read_ped(a.ped, a.family, members)
    step1_stats = None
    meta1 = summ.get("input", "").replace(".tsv.gz", ".meta.json")
    if meta1 and os.path.exists(meta1):
        step1_stats = json.load(open(meta1)).get("stats")
    p1 = summ.get("step1_params", {})
    min_gq, min_dp = p1.get("min_gq", 20), p1.get("min_dp", 8)

    funnel = {}
    for k, v in summ.get("funnel_variants", {}).items():
        funnel["min_level" if k.startswith("level_ge_") else k] = v

    ctmap = read_celltype_map(a.celltype_map, a.celltype_map_col)
    rows = []
    with gzip.open(a.candidates + ".candidates.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = {k: clean(r.get(k, "")) for k in KEEP}
            d = {k: v for k, v in d.items() if v != ""}
            d["var_class"] = d.get("best_link", "nearest")
            for k in ("gene_e2g_links", "gene_cbp_e2g"):
                if k in d:
                    d[k] = name_clusters(d[k], ctmap)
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
            d["uid"] = d["variant_id"] + "|" + d.get("SYMBOL", "")
            rows.append(d)

    gsets = None
    if a.genesets_dir or a.annot_dir:
        try:
            import pathway_sets
            fam_genes = {r["SYMBOL"] for r in rows if r.get("SYMBOL")}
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
    data = {
        "family": a.family, "generated": time.strftime("%Y-%m-%d %H:%M"), "cohort": a.cohort,
        "members": members, "groups": groups, "conditions": [cond[m] for m in members],
        "funnel": funnel, "params": summ.get("params", {}), "step1": p1, "step1_stats": step1_stats or {},
        "min_gq": min_gq, "min_dp": min_dp, "rows": rows, "hcm": [], "hcm_genes": [], "hcm_removed": 0,
        "ped": ped, "gsets": gsets, "clin": clin, "report_max_af": a.report_max_af,
        "motif_clusters": summ.get("motif_clusters", {}),
    }
    tpl = open(os.path.join(HERE, "nc_report_template.html")).read()
    blob = json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    out = tpl.replace("__TITLE__", html.escape("Non-coding report · " + a.family)).replace("__DATA__", blob)
    os.makedirs(a.out, exist_ok=True)
    dest = os.path.join(a.out, a.family + ".nc_report.html")
    with open(dest + ".tmp", "w") as fh:
        fh.write(out)
    os.replace(dest + ".tmp", dest)
    nv = len({r["variant_id"] for r in rows})
    sys.stderr.write(f"{a.family}: report at {dest} ({len(rows)} rows, {nv} variants, {len(ped)} people in the PED, "
                     f"{os.path.getsize(dest) / 1e6:.1f} MB)\n")


def cmd_index(a):
    fams = []
    for rep in sorted(glob.glob(os.path.join(a.reports, "*.nc_report.html"))):
        f = os.path.basename(rep).replace(".nc_report.html", "")
        js = os.path.join(a.candidates_dir, f + ".candidates.json")
        if not os.path.exists(js):
            continue
        s = json.load(open(js))
        fu, c = s.get("funnel_variants", {}), s.get("candidates", {})
        lv = c.get("by_level", {})
        fams.append((f, fu.get("variants", ""), c.get("variants", ""), lv.get("strong", 0), lv.get("moderate", 0),
                     time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(rep)))))
    fmt = lambda n: f"{n:,}" if isinstance(n, int) else n
    rows = "\n".join(
        f'<tr><td><a href="{html.escape(f)}.nc_report.html">{html.escape(f)}</a></td><td class="n">{fmt(n0)}</td>'
        f'<td class="n">{fmt(nc)}</td><td class="n strong">{fmt(ns)}</td><td class="n">{fmt(nm)}</td><td class="muted">{t}</td></tr>'
        for f, n0, nc, ns, nm, t in fams)
    page = INDEX_TPL.replace("__ROWS__", rows or '<tr><td colspan="6" class="muted">No reports yet.</td></tr>')
    dest = os.path.join(a.reports, "index.html")
    with open(dest + ".tmp", "w") as fh:
        fh.write(page)
    os.replace(dest + ".tmp", dest)
    sys.stderr.write(f"Index at {dest} ({len(fams)} families)\n")


INDEX_TPL = """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Non-coding reports</title>
<style>
:root{--bg:#fbfbfa;--fg:#1d1f21;--muted:#6b7075;--line:#e3e3df;--card:#fff;--accent:#1F5F9E}
@media (prefers-color-scheme:dark){:root{--bg:#16181a;--fg:#e6e6e3;--muted:#9a9fa4;--line:#2c2f33;--card:#1e2124;--accent:#7FB0E0}}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:900px;margin:0 auto;padding:40px 16px}
h1{font-size:26px;margin:0 0 4px}p.sub{color:var(--muted);margin:0 0 28px}
.wrap{overflow-x:auto}
table{width:100%;border-collapse:collapse;background:var(--card);border:1px solid var(--line);border-radius:10px;overflow:hidden}
th,td{padding:10px 14px;border-bottom:1px solid var(--line);text-align:left}th{font-size:12px;color:var(--muted);font-weight:600;text-transform:uppercase;letter-spacing:.04em}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}.strong{font-weight:650}.muted{color:var(--muted)}
a{color:var(--accent);font-weight:600;text-decoration:none}a:hover{text-decoration:underline}
</style></head><body><main><h1>Non-coding variants</h1><p class="sub">One report per family · PromoterAI, ChromBPNet and scE2G</p>
<div class="wrap"><table><thead><tr><th>Family</th><th class="n">Pass segregation cap</th><th class="n">Candidates</th><th class="n">Strong</th><th class="n">Moderate</th><th>Updated</th></tr></thead>
<tbody>__ROWS__</tbody></table></div></main></body></html>
"""


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("family")
    c.add_argument("--family", required=True)
    c.add_argument("--candidates", required=True, help="step 2 prefix, e.g. candidates/H558")
    c.add_argument("--snv-pipe-dir", required=True, help="folder of the SNV pipeline (snv_report.py, pathway_sets.py)")
    c.add_argument("--out", required=True, help="output folder for the HTML")
    c.add_argument("--ped", help="PED pedigree (file, or folder with <family>.ped)")
    c.add_argument("--cohort", default="HCM")
    c.add_argument("--annot-dir", help="annotation folder (curated cardiac gene sets)")
    c.add_argument("--genesets-dir", help="folder from fetch_genesets.py")
    c.add_argument("--report-max-af", type=float, default=0.01)
    c.add_argument("--clinical", help="per-sample clinical table (.xlsx or .tsv)")
    c.add_argument("--clinical-sheet", default="Samples")
    c.add_argument("--pathway-min-size", type=int, default=10)
    c.add_argument("--pathway-max-size", type=int, default=500)
    c.add_argument("--celltype-map", help="cardioid cluster -> cell type table (same as the SV reports)")
    c.add_argument("--celltype-map-col", default="", help="column with the name [cell_type_level2]")
    c.set_defaults(func=cmd_family)
    c = sub.add_parser("index")
    c.add_argument("--reports", required=True, help="folder with the <family>.nc_report.html files")
    c.add_argument("--candidates-dir", required=True)
    c.set_defaults(func=cmd_index)
    a = p.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
