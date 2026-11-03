#!/usr/bin/env python3
"""
Step 2 of the non-coding pipeline: per-family filtering and scoring.

Input:  <family>.nc.segregation.tsv.gz (step 1, one row per variant) and the gene annotations
        of the SNV pipeline (ANNOT_DIR; the gene functions are imported from filter_score.py so
        that both pipelines rank genes in the same way).
Output: <prefix>.candidates.tsv.gz          one row per variant and target gene; heart genes,
                                            variant level >= --min-level
        <prefix>.heart_all.tsv.gz           same rows without the level filter (level 'none' included)
        <prefix>.nonheart.candidates.tsv.gz genes neither detected in heart nor in a cardiac panel,
                                            variant level >= --min-level (for the cohort gene counts)
        <prefix>.candidates.json            parameters and filter funnel

Hard filters (in this order; same rules as the SNV pipeline):
  1. FILTER != LowQual (non-PASS sites kept with site_pass = False).
  2. Segregation: at least max(n_affected - k, min(floor, n_affected)) affected carriers
     (k and floor from the step 1 meta.json). Tiers 'complete', 'minus_one', 'minus_2', ...
     Unaffected carriers <= ceil(n_unaffected x --max-unaffected-frac) (0.5 = half, rounded up).
  3. Frequency: gnomAD v4 grpmax joint AF (falling back to joint AF) < --max-af.
  4. At least one target gene (see below).
  5. Target gene detected in heart (HPA) or in a cardiac panel.
  6. (candidates only) variant evidence level >= --min-level.

Target genes of a variant (one output row per gene; 'gene_links' lists every link type):
  promoter    a TSS within the promoter window (PROM_GENE)
  scE2G       a fetal heart or cardioid scE2G element overlapping the variant is linked to the gene
              (E2G_GENE of the region filter, any cell type, plus CBP_E2G_GENE)
  proximity   the variant is within 10 kb upstream or downstream of the gene (PROX_UP, PROX_DOWN)
  nearest     nearest genes from the ChromBPNet summary, only when there is no other link

Variant evidence level (strong 3, moderate 2, supporting 1, none 0) = the maximum of:
  PromoterAI  |score| of the variant for that gene (only for promoter links; max over strands):
              >= --pai-strong, >= --pai-moderate, >= --pai-supporting
  ChromBPNet  only if prioritized by at least one model of the set chosen with --cbp-models
              (cardiac: models with cardiac = yes; all: every model). With the largest |logFC|
              among those models: >= --cbp-strong, >= --cbp-moderate, otherwise supporting.
The ChromBPNet level is a property of the variant (same for all its genes); the link type
tells how the gene is connected to it. The two predictors are reported separately as well.

Scoring axes (not combined): variant (level, predictors), gene (known cardiac link and
plausibility, from filter_score.annotate_genes), link type, family (segregation tier).
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

LEVELS = {3: "strong", 2: "moderate", 1: "supporting", 0: "none"}
LEVEL_N = {v: k for k, v in LEVELS.items()}
LINK_RANK = {"promoter": 4, "scE2G": 3, "proximity": 2, "nearest": 1}


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def split_list(x):
    if not isinstance(x, str) or x in ("", "."):
        return []
    return [e for e in x.split(",") if e and e != "."]


def to_num(s):
    return pd.to_numeric(s.replace({".": np.nan, "": np.nan}), errors="coerce")


def seg_tier(missing):
    m = missing.astype(int)
    return np.where(m == 0, "complete", np.where(m == 1, "minus_one", "minus_" + m.astype(str)))


# ---------------------------------------------------------------- target genes

def gene_rows(df):
    """One row per (variant, gene) with the link types."""
    recs = []
    for r in df[["variant_id", "PROM_GENE", "E2G_GENE", "CBP_E2G_GENE", "PROX_UP", "PROX_DOWN",
                 "CBP_NEAREST"]].itertuples(index=False):
        links = {}
        for g in split_list(r.PROM_GENE):
            links.setdefault(g, set()).add("promoter")
        for g in split_list(r.E2G_GENE) + split_list(r.CBP_E2G_GENE):
            links.setdefault(g, set()).add("scE2G")
        for g in split_list(r.PROX_UP) + split_list(r.PROX_DOWN):
            links.setdefault(g, set()).add("proximity")
        if not links:
            for g in split_list(r.CBP_NEAREST):
                links.setdefault(g, set()).add("nearest")
        for g, ls in links.items():
            ls = sorted(ls, key=lambda x: -LINK_RANK[x])
            recs.append((r.variant_id, g, ",".join(ls), ls[0], LINK_RANK[ls[0]]))
    return pd.DataFrame(recs, columns=["variant_id", "SYMBOL", "gene_links", "best_link", "best_link_n"])


def gene_detail(detail, gene, sep=":"):
    """Entries of a 'gene:...' list that belong to gene, without the gene prefix."""
    return ";".join(e.split(sep, 1)[1] for e in split_list(detail) if e.split(sep, 1)[0] == gene and sep in e)


def pai_for_gene(detail, gene):
    best = np.nan
    for e in split_list(detail):
        p = e.split(":")
        if len(p) == 3 and p[0] == gene and p[2] not in ("NA", "."):
            s = float(p[2])
            if np.isnan(best) or abs(s) > abs(best):
                best = s
    return best


# ---------------------------------------------------------------- variant level

def classify(df, args):
    pai = np.array([pai_for_gene(d, g) if "promoter" in l.split(",") else np.nan
                    for d, g, l in zip(df["PAI_DETAIL"], df["SYMBOL"], df["gene_links"])])
    a = np.abs(pai)
    lv_pai = np.select([a >= args.pai_strong, a >= args.pai_moderate, a >= args.pai_supporting], [3, 2, 1], 0)

    tag = "CARDIAC" if args.cbp_models == "cardiac" else "ANY"
    lf = to_num(df[f"CBP_LOGFC_{tag}"]).to_numpy()
    prio = ~np.isnan(lf)
    al = np.abs(lf)
    lv_cbp = np.where(prio, np.select([al >= args.cbp_strong, al >= args.cbp_moderate], [3, 2], 1), 0)

    level = np.maximum(lv_pai, lv_cbp)
    df["PAI_gene_score"] = pai
    df["PAI_level"] = pd.Series(lv_pai, index=df.index).map(LEVELS)
    df["CBP_logfc_level_set"] = lf
    df["CBP_model_level_set"] = df[f"CBP_MODEL_{tag}"].replace(".", "")
    df["CBP_level"] = pd.Series(lv_cbp, index=df.index).map(LEVELS)
    df["var_level_n"] = level
    df["var_level"] = pd.Series(level, index=df.index).map(LEVELS)

    sp, sc = np.sign(np.where(lv_pai > 0, pai, np.nan)), np.sign(np.where(lv_cbp > 0, lf, np.nan))
    both = ~np.isnan(sp) & ~np.isnan(sc)
    one = np.where(np.isnan(sp), sc, sp)
    df["effect_direction"] = np.where(both & (sp != sc), "discordant",
                                      np.where(np.isnan(one), "", np.where(one < 0, "down", "up")))
    df["predictors_agree"] = np.where(both, np.where(sp == sc, "yes", "no"), "")

    ev = []
    n_all, n_card = df["CBP_N_PRIO"].replace(".", "0"), df["CBP_N_PRIO_CARDIAC"].replace(".", "0")
    for i in range(len(df)):
        e = []
        if lv_pai[i]:
            e.append(f"PromoterAI {df['SYMBOL'].iat[i]}={pai[i]:.3f}")
        if lv_cbp[i]:
            e.append(f"ChromBPNet {df['CBP_model_level_set'].iat[i]} logFC={lf[i]:.2f} "
                     f"({n_all.iat[i]} models, {n_card.iat[i]} cardiac)")
        ev.append("; ".join(e))
    df["var_evidence"] = ev
    return df


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--family", required=True)
    ap.add_argument("--input", required=True, help="<family>.nc.segregation.tsv.gz from step 1")
    ap.add_argument("--meta", help="step 1 meta.json [next to --input]")
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--snv-pipe-dir", required=True, help="folder of the SNV pipeline (filter_score.py)")
    ap.add_argument("--gencc", help="GenCC TSV [annot-dir/gencc_submissions.tsv]")
    ap.add_argument("--constraint", help="gnomAD v4 constraint TSV [optional]")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--max-af", type=float, default=0.05)
    ap.add_argument("--max-unaffected-frac", type=float, default=0.5,
                    help="unaffected carriers allowed: ceil(n_unaffected x this) [0.5], as in filter_score.py")
    ap.add_argument("--min-ab", type=float, default=0.2)
    ap.add_argument("--max-ab", type=float, default=0.8)
    ap.add_argument("--tau-min", type=float, default=0.7)
    ap.add_argument("--cbp-models", choices=["cardiac", "all"], default="cardiac")
    ap.add_argument("--cbp-strong", type=float, default=1.0)
    ap.add_argument("--cbp-moderate", type=float, default=0.5)
    ap.add_argument("--pai-strong", type=float, default=0.5)
    ap.add_argument("--pai-moderate", type=float, default=0.2)
    ap.add_argument("--pai-supporting", type=float, default=0.1)
    ap.add_argument("--min-level", choices=["none", "supporting", "moderate", "strong"], default="supporting")
    args = ap.parse_args()

    sys.path.insert(0, args.snv_pipe_dir)
    import filter_score as fs   # gene annotations shared with the SNV pipeline

    annot = Path(args.annot_dir)
    args.gencc = args.gencc or str(annot / "gencc_submissions.tsv")
    meta = json.loads(Path(args.meta or str(args.input).replace(".tsv.gz", ".meta.json")).read_text())
    samples = meta["samples"]
    members = [s["sample"] for s in samples if s["role"] in ("affected", "unaffected")]
    n_aff = sum(s["role"] == "affected" for s in samples)
    n_una = sum(s["role"] == "unaffected" for s in samples)
    max_una = math.ceil(round(n_una * args.max_unaffected_frac, 9))   # same rule as filter_score.py
    p1 = meta["params"]
    min_aff = max(n_aff - int(p1["max_affected_noncarrier"]), min(int(p1["min_affected_carriers"]), n_aff))
    log(f"{args.family}: {n_aff} affected, {n_una} unaffected; affected carriers >= {min_aff}; "
        f"unaffected carriers <= {max_una}")

    ann = fs.load_annotations(annot, args)
    sym2ens = {}
    for f in ("HPA_heart_detected.tsv", "tissue_category_rna_heart.tsv"):
        t = pd.read_csv(annot / f, sep="\t", dtype=str, usecols=["Gene", "Ensembl"]).dropna()
        sym2ens.update(dict(zip(t.Gene, t.Ensembl)))

    df = pd.read_csv(args.input, sep="\t", dtype=str, keep_default_na=False)
    funnel = {"variants": len(df)}
    df = df[df["FILTER"] != "LowQual"].copy()
    funnel["not_LowQual"] = len(df)
    for c in [x for x in df.columns if x.startswith("n_")]:
        df[c] = df[c].astype(int)
    car_aff = df.n_affected_carrier + df.n_affected_carrier_lowq
    df = df[car_aff >= min_aff].copy()
    df["seg_tier"] = seg_tier(df.n_affected - df.n_affected_carrier - df.n_affected_carrier_lowq)
    funnel["segregation"] = len(df)
    df = df[df.n_unaffected_carrier + df.n_unaffected_carrier_lowq <= max_una]
    funnel["unaffected_carriers"] = len(df)
    maf = to_num(df["gnomADv4_AF_grpmax_joint"]).fillna(to_num(df["gnomADv4_AF_joint"])).fillna(0)
    df = df.assign(MAF=maf)[maf < args.max_af]
    funnel["frequency"] = len(df)
    for c in ("PROM_GENE", "E2G_GENE", "CBP_E2G_GENE", "PROX_UP", "PROX_DOWN", "CBP_NEAREST", "E2G_LINK",
              "CBP_E2G_FETAL", "CBP_E2G_CARDIOID", "PAI_DETAIL", "CBP_N_PRIO", "CBP_N_PRIO_CARDIAC",
              "CBP_LOGFC_ANY", "CBP_LOGFC_CARDIAC", "CBP_MODEL_ANY", "CBP_MODEL_CARDIAC"):
        if c not in df:
            log(f"WARNING: column {c} missing; treated as empty")
            df[c] = ""

    g = gene_rows(df)
    funnel["with_target_gene"] = int(g.variant_id.nunique())
    d = g.merge(df, on="variant_id", how="left")
    d["gene_e2g_links"] = [gene_detail(a, s) for a, s in zip(d.E2G_LINK, d.SYMBOL)]
    d["gene_cbp_e2g"] = [";".join(x for x in (gene_detail(f, s), gene_detail(c, s)) if x)
                         for f, c, s in zip(d.CBP_E2G_FETAL, d.CBP_E2G_CARDIOID, d.SYMBOL)]
    d = classify(d, args)
    d["Gene"] = d.SYMBOL.map(sym2ens).fillna("")
    d = fs.annotate_genes(d, ann, args.tau_min)

    any_panel = d.panel_HCM | d.panel_IHD | d.panel_DCM_LVNC
    heart = d.heart_detected | any_panel
    nonheart, d = d[~heart], d[heart]
    funnel["heart_expression"] = int(d.variant_id.nunique())
    keep = d.var_level_n >= LEVEL_N[args.min_level]
    funnel[f"level_ge_{args.min_level}"] = int(d.loc[keep, "variant_id"].nunique())

    def finish(x):
        x = x.copy()
        def ab(row):
            bad = []
            for s in members:
                gt, ad = row.get(f"{s}_GT", ""), row.get(f"{s}_AD", "")
                if gt.replace("|", "/") in ("0/1", "1/0") and "," in ad:
                    r, a = (int(v) for v in ad.split(","))
                    if r + a > 0 and not (args.min_ab <= a / (r + a) <= args.max_ab):
                        bad.append(f"{s}:{a / (r + a):.2f}")
            return ";".join(bad)
        x["AB_outliers"] = x.apply(ab, axis=1) if len(x) else ""
        x["maf_tier"] = np.select([x.MAF < 1e-4, x.MAF < 1e-3, x.MAF < 1e-2], ["<1e-4", "<1e-3", "<1e-2"], ">=1e-2")
        x["site_pass"] = x.FILTER == "PASS"
        x = x.sort_values(["site_pass", "var_level_n", "best_link_n", "gene_known_n", "plausibility", "MAF"],
                          ascending=[False, False, False, False, False, True])
        front = [c for c in FRONT if c in x.columns]
        rest = [c for c in x.columns if c not in front and not c.startswith("Sample_s")]
        geno = [c for c in x.columns if c.startswith("Sample_s")]
        return x[front + rest + geno]

    out = Path(args.out_prefix)
    out.parent.mkdir(parents=True, exist_ok=True)
    cand = finish(d[keep])
    cand.to_csv(f"{out}.candidates.tsv.gz", sep="\t", index=False, compression="gzip")
    finish(d).to_csv(f"{out}.heart_all.tsv.gz", sep="\t", index=False, compression="gzip")
    finish(nonheart[nonheart.var_level_n >= LEVEL_N[args.min_level]]).to_csv(
        f"{out}.nonheart.candidates.tsv.gz", sep="\t", index=False, compression="gzip")

    v = cand.drop_duplicates("variant_id")
    summary = {
        "family": args.family, "input": str(args.input),
        "params": {k: getattr(args, k) for k in ("max_af", "max_unaffected_frac", "min_ab", "max_ab", "tau_min", "cbp_models",
                                                  "cbp_strong", "cbp_moderate", "pai_strong", "pai_moderate",
                                                  "pai_supporting", "min_level")}
                  | {"min_affected_carriers": min_aff, "max_unaffected_carriers": max_una},
        "samples": samples, "step1_params": p1, "funnel_variants": funnel,
        "candidates": {"variants": int(len(v)), "rows": int(len(cand)),
                       "by_level": v.var_level.value_counts().to_dict(),
                       "by_best_link": cand.sort_values("best_link_n", ascending=False)
                                           .drop_duplicates("variant_id").best_link.value_counts().to_dict(),
                       "by_seg_tier": v.seg_tier.value_counts().to_dict(),
                       "PromoterAI_level": cand[cand.PAI_level != "none"].drop_duplicates("variant_id")
                                               .PAI_level.value_counts().to_dict(),
                       "ChromBPNet_level": v[v.CBP_level != "none"].CBP_level.value_counts().to_dict(),
                       "genes": int(cand.SYMBOL.nunique())},
    }
    Path(f"{out}.candidates.json").write_text(json.dumps(summary, indent=2))
    log(json.dumps(funnel))
    log(json.dumps(summary["candidates"]))


FRONT = ["variant_id", "CHROM", "POS", "ID", "REF", "ALT", "FILTER", "site_pass", "QUAL",
         "SYMBOL", "Gene", "gene_links", "best_link",
         "var_level", "var_level_n", "var_evidence", "effect_direction", "predictors_agree",
         "PAI_level", "PAI_gene_score", "PAI_MIN", "PAI_MAX", "PAI_DETAIL",
         "CBP_level", "CBP_logfc_level_set", "CBP_model_level_set",
         "CBP_PRIO", "CBP_N_PRIO", "CBP_N_PRIO_CARDIAC", "CBP_LOGFC_CARDIAC", "CBP_MODEL_CARDIAC",
         "CBP_LOGFC_ANY", "CBP_MODEL_ANY", "CBP_JSD_ANY", "CBP_AAQ_ANY", "CBP_MAX_ABS_LOGFC", "CBP_PRIO_MODELS",
         "gene_e2g_links", "gene_cbp_e2g", "CBP_E2G_N_CELLTYPES",
         "MAF", "maf_tier", "gnomADv4_grpmax_joint", "N_FAM", "FAMILIES",
         "seg_tier", "n_affected", "n_affected_carrier", "n_affected_carrier_lowq", "n_affected_hom",
         "n_affected_noncarrier", "n_affected_uncalled", "n_unaffected", "n_unaffected_carrier",
         "n_unaffected_carrier_lowq", "n_unaffected_hom", "n_unaffected_noncarrier",
         "n_unaffected_uncalled", "n_discordant", "AB_outliers",
         "gene_known", "gene_known_n", "gencc_hcm", "gencc_cardiomyopathy", "panel_HCM", "panel_IHD",
         "panel_DCM_LVNC", "GWAS_HCM", "plausibility", "plausibility_groups",
         "heart_detected", "heart_enriched", "vCM_tau", "omics_DE", "IMPC_CV", "ZFIN_CV",
         "sarcomeric", "interacts_sarcomere", "interacts_HCM_panel", "heart_GO",
         "ATAC_PEAK", "E2G_SET", "PROX_UP", "PROX_DOWN", "PROM_GENE", "PROM_LINK", "CBP_NEAREST",
         "CADD_phred", "phyloP100way_vertebrate", "Existing_variation"]


if __name__ == "__main__":
    main()
