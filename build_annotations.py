#!/usr/bin/env python3
"""
Step 0a of the non-coding pipeline: one cohort-wide annotation table per variant.

Joins, by CHROM/POS/REF/ALT:
  - ChromBPNet (variant summary with one block of columns per model)
  - scE2G links (fetal heart + cardioid + Heart Cell Atlas, if given) of every variant prioritized by ChromBPNet
  - PromoterAI scores (one row per variant, gene and strand)
  - number of families carrying the variant (table written by build_annotations.sh)

Outputs (in --out-dir):
  variant_annotations.tsv          one row per variant; columns = VCF INFO fields
                                   (bgzipped and tabix-indexed by build_annotations.sh)
  variant_annotations.hdr          ##INFO header lines for bcftools annotate
  chrombpnet_prioritized_long.tsv.gz   one row per variant and model where the model prioritized it
  e2g_links_prioritized.tsv.gz     one row per ChromBPNet-prioritized variant and overlapping scE2G link
  build_summary.json / .txt        counts, model list and score distributions

Definitions:
  prioritized (per model)   the <model>_prioritized column of the ChromBPNet summary
  CBP_PRIO                  the global 'prioritized' column (1/0)
  *_ANY                     among the models that prioritized the variant, the one with the
                            largest |logFC| (its logFC, JSD, active allele quantile, label)
  *_CARDIAC                 same, only models with cardiac = yes in the model table
  CBP_MAX_ABS_LOGFC         largest |logFC| over all models, prioritized or not
  scE2G                     every link (fetal heart, cardioid, Heart Cell Atlas; any cell type) whose element
                            overlaps the variant; computed only for prioritized variants
  PAI_MIN / PAI_MAX         lowest / highest PromoterAI score over the variant's gene-strand rows
                            (rows skipped by PromoterAI have score NA and are ignored here)
"""

import argparse
import gzip
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

SUFFIXES = ("logfc", "jsd", "active_allele_quantile", "in_peak", "prioritized")
MODEL_RE = re.compile(r"^(.+__[0-9a-f]{12})_(logfc|jsd|active_allele_quantile|in_peak|prioritized|score_lineage_id)$")

INFO = [  # (ID, Number, Type, Description)
    ("NC_SCORED", "1", "Integer", "1 if the variant has a ChromBPNet or a PromoterAI score"),
    ("N_FAM", "1", "Integer", "Number of families carrying the variant (QC + MAF, in a region or promoter window)"),
    ("FAMILIES", ".", "String", "Families carrying the variant"),
    ("CBP_SCORED", "1", "Integer", "1 if the variant is in the ChromBPNet summary"),
    ("CBP_PRIO", "1", "Integer", "ChromBPNet global 'prioritized' (1/0)"),
    ("CBP_N_PRIO", "1", "Integer", "Number of ChromBPNet models that prioritized the variant"),
    ("CBP_N_PRIO_CARDIAC", "1", "Integer", "Number of cardiac ChromBPNet models that prioritized the variant"),
    ("CBP_LOGFC_ANY", "1", "Float", "logFC in the prioritizing model with the largest |logFC|"),
    ("CBP_JSD_ANY", "1", "Float", "JSD in that model"),
    ("CBP_AAQ_ANY", "1", "Float", "Active allele quantile in that model"),
    ("CBP_MODEL_ANY", "1", "String", "Label of that model"),
    ("CBP_LOGFC_CARDIAC", "1", "Float", "logFC in the cardiac prioritizing model with the largest |logFC|"),
    ("CBP_JSD_CARDIAC", "1", "Float", "JSD in that model"),
    ("CBP_AAQ_CARDIAC", "1", "Float", "Active allele quantile in that model"),
    ("CBP_MODEL_CARDIAC", "1", "String", "Label of that model"),
    ("CBP_MAX_ABS_LOGFC", "1", "Float", "Largest |logFC| over all ChromBPNet models, prioritized or not"),
    ("CBP_PRIO_MODELS", ".", "String", "label:logFC of every model that prioritized the variant, by decreasing |logFC|"),
    ("CBP_NEAREST", ".", "String", "Nearest genes (ChromBPNet summary)"),
    ("CBP_E2G_GENE", ".", "String", "Genes linked by scE2G (fetal heart, cardioid or Heart Cell Atlas, any cell type) to an element overlapping a ChromBPNet-prioritized variant"),
    ("CBP_E2G_FETAL", ".", "String", "gene:cell_type of the fetal heart scE2G links overlapping the variant"),
    ("CBP_E2G_CARDIOID", ".", "String", "gene:cell_type of the cardioid scE2G links overlapping the variant"),
    ("CBP_E2G_HCA", ".", "String", "gene:cell_type of the Heart Cell Atlas scE2G links overlapping the variant"),
    ("CBP_E2G_N_CELLTYPES", "1", "Integer", "Number of distinct (source, cell type) with a scE2G link overlapping the variant"),
    ("PAI_SCORED", "1", "Integer", "1 if the variant has a PromoterAI score (non-NA) for at least one gene"),
    ("PAI_MIN", "1", "Float", "Lowest PromoterAI score over the variant's promoter genes"),
    ("PAI_MAX", "1", "Float", "Highest PromoterAI score over the variant's promoter genes"),
    ("PAI_DETAIL", ".", "String", "gene:strand:score of every PromoterAI row of the variant (NA = skipped)"),
]
COLS = [i[0] for i in INFO]
KEY = ["CHROM", "POS", "REF", "ALT"]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def safe(s):
    """Text usable inside a VCF INFO value (no spaces, commas, semicolons or '=')."""
    return re.sub(r"[\s,;=]+", "_", str(s))


def is_true(s):
    return s.fillna("").astype(str).str.strip().str.lower().isin(["true", "1", "t", "yes"]).to_numpy()


def chrom_order(c):
    c = c.replace("chr", "")
    return (0, int(c), "") if c.isdigit() else (1, 0, c)


# ---------------------------------------------------------------- ChromBPNet

def load_models(path, header_models):
    tab = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    for c in ("model", "label", "cardiac"):
        if c not in tab.columns:
            sys.exit(f"ERROR: column '{c}' missing from {path}")
    info = {r["model"]: (safe(r["label"]), r["cardiac"].strip().lower() == "yes", r.get("group", ""))
            for r in tab.to_dict("records")}
    missing = [m for m in header_models if m not in info]
    unused = [m for m in info if m not in header_models]
    if missing:
        log(f"WARNING: {len(missing)} models in the ChromBPNet summary are not in {path}; "
            f"used with their own name and cardiac = no: {missing}")
    if unused:
        log(f"WARNING: {len(unused)} models in {path} are not in the ChromBPNet summary: {unused}")
    labels = [info[m][0] if m in info else safe(re.sub(r"__[0-9a-f]{12}$", "", m)) for m in header_models]
    cardiac = np.array([info[m][1] if m in info else False for m in header_models])
    groups = [info[m][2] if m in info else "" for m in header_models]
    if len(set(labels)) != len(labels):
        sys.exit("ERROR: model labels are not unique")
    return labels, cardiac, groups


def nearest_names(s, n=3):
    if not isinstance(s, str) or not s.startswith("["):
        return ""
    try:
        d = json.loads(s)
    except ValueError:
        return ""
    out = []
    for x in d:
        g = x.get("gene_name") or x.get("gene_id") if isinstance(x, dict) else x
        if g and g not in out:
            out.append(safe(g))
        if len(out) == n:
            break
    return ",".join(out)


def pick(mask, absl, *mats):
    """Per row, values of the column with the largest |logFC| among the masked ones."""
    score = np.where(mask, absl, -1.0)
    score = np.where(np.isnan(score), -1.0, score)
    j = score.argmax(axis=1)
    has = mask.any(axis=1)
    rows = np.arange(len(j))
    return has, j, [np.where(has, m[rows, j], np.nan) for m in mats]


def read_chrombpnet(path, models_path, chunksize, out_dir, stats):
    header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    models = []
    for c in header:
        m = MODEL_RE.match(c)
        if m and m.group(1) not in models:
            models.append(m.group(1))
    for col in ("variant_id", "prioritized"):
        if col not in header:
            sys.exit(f"ERROR: column '{col}' missing from {path}")
    incomplete = [m for m in models if any(f"{m}_{s}" not in header for s in SUFFIXES)]
    if incomplete:
        sys.exit(f"ERROR: models without all of {SUFFIXES}: {incomplete}")
    labels, cardiac, groups = load_models(models_path, models)
    log(f"ChromBPNet: {len(models)} models ({int(cardiac.sum())} cardiac)")
    stats["models"] = [{"model": m, "label": l, "cardiac": bool(c), "group": g}
                       for m, l, c, g in zip(models, labels, cardiac, groups)]
    lab = np.array(labels, dtype=object)

    usecols = ["variant_id", "prioritized"] + (["nearest_genes"] if "nearest_genes" in header else [])
    usecols += [f"{m}_{s}" for m in models for s in SUFFIXES]
    long_fh = gzip.open(out_dir / "chrombpnet_prioritized_long.tsv.gz", "wt", compresslevel=4)
    long_fh.write("CHROM\tPOS\tREF\tALT\tmodel_label\tgroup\tcardiac\tlogfc\tjsd\tactive_allele_quantile\tin_peak\n")

    parts = []
    n_prio_cells, min_abs_prio, min_aaq_prio, min_jsd_prio = 0, np.inf, np.inf, np.inf
    max_abs_nonprio_inpeak = 0.0
    prio_abs_cardiac = []
    n = 0
    for ch in pd.read_csv(path, sep="\t", usecols=usecols, dtype=str, chunksize=chunksize, keep_default_na=False):
        def mat(s):
            return ch[[f"{m}_{s}" for m in models]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        L, J, Q = mat("logfc"), mat("jsd"), mat("active_allele_quantile")
        P = np.column_stack([is_true(ch[f"{m}_prioritized"]) for m in models])
        IP = np.column_stack([is_true(ch[f"{m}_in_peak"]) for m in models])
        A = np.abs(L)

        k = ch["variant_id"].str.split(":", expand=True)
        if k.shape[1] != 4:
            sys.exit("ERROR: variant_id is not CHROM:POS:REF:ALT")
        df = pd.DataFrame({"CHROM": k[0].values, "POS": k[1].astype(int).values,
                           "REF": k[2].values, "ALT": k[3].values})
        df["CBP_SCORED"] = 1
        df["CBP_PRIO"] = is_true(ch["prioritized"]).astype(int)
        df["CBP_N_PRIO"] = P.sum(axis=1)
        df["CBP_N_PRIO_CARDIAC"] = (P & cardiac).sum(axis=1)
        for tag, mask in (("ANY", P), ("CARDIAC", P & cardiac)):
            has, j, (lf, js, aq) = pick(mask, A, L, J, Q)
            df[f"CBP_LOGFC_{tag}"], df[f"CBP_JSD_{tag}"], df[f"CBP_AAQ_{tag}"] = lf, js, aq
            df[f"CBP_MODEL_{tag}"] = np.where(has, lab[j], "")
        with np.errstate(all="ignore"):
            df["CBP_MAX_ABS_LOGFC"] = np.where(np.isnan(A).all(axis=1), np.nan, np.nanmax(np.where(np.isnan(A), -1, A), axis=1))
        df["CBP_NEAREST"] = ch["nearest_genes"].map(nearest_names).values if "nearest_genes" in ch else ""

        rows, cols = np.nonzero(P)
        order = np.lexsort((-A[rows, cols], rows))
        rows, cols = rows[order], cols[order]
        acc = {}
        for r, c in zip(rows, cols):
            acc.setdefault(r, []).append(f"{lab[c]}:{L[r, c]:.3g}")
            long_fh.write(f"{df.CHROM.iat[r]}\t{df.POS.iat[r]}\t{df.REF.iat[r]}\t{df.ALT.iat[r]}\t{lab[c]}\t{groups[c]}\t"
                          f"{'yes' if cardiac[c] else 'no'}\t{L[r, c]:.4g}\t{J[r, c]:.4g}\t{Q[r, c]:.4g}\t{int(IP[r, c])}\n")
        df["CBP_PRIO_MODELS"] = [",".join(acc.get(i, [])) for i in range(len(df))]

        if P.any():
            n_prio_cells += int(P.sum())
            min_abs_prio = min(min_abs_prio, np.nanmin(np.where(P, A, np.inf)))
            min_aaq_prio = min(min_aaq_prio, np.nanmin(np.where(P, Q, np.inf)))
            min_jsd_prio = min(min_jsd_prio, np.nanmin(np.where(P, J, np.inf)))
        npi = (~P) & IP
        if npi.any():
            max_abs_nonprio_inpeak = max(max_abs_nonprio_inpeak, float(np.nanmax(np.where(npi, A, -1))))
        pc = df["CBP_LOGFC_CARDIAC"].abs().dropna().to_numpy()
        prio_abs_cardiac.append(pc)
        parts.append(df)
        n += len(df)
        log(f"  ChromBPNet: {n} variants read")
    long_fh.close()
    cbp = pd.concat(parts, ignore_index=True)
    pc = np.concatenate(prio_abs_cardiac) if prio_abs_cardiac else np.array([])
    stats["chrombpnet"] = {
        "variants": int(len(cbp)), "prioritized_global": int(cbp.CBP_PRIO.sum()),
        "prioritized_any_model": int((cbp.CBP_N_PRIO > 0).sum()),
        "prioritized_cardiac_model": int((cbp.CBP_N_PRIO_CARDIAC > 0).sum()),
        "prioritized_global_but_no_model": int(((cbp.CBP_PRIO == 1) & (cbp.CBP_N_PRIO == 0)).sum()),
        "prioritized_cells": n_prio_cells,
        "prioritized_cells_min_abs_logfc": None if n_prio_cells == 0 else float(min_abs_prio),
        "prioritized_cells_min_jsd": None if n_prio_cells == 0 else float(min_jsd_prio),
        "prioritized_cells_min_active_allele_quantile": None if n_prio_cells == 0 else float(min_aaq_prio),
        "not_prioritized_in_peak_max_abs_logfc": max_abs_nonprio_inpeak,
        "cardiac_top_abs_logfc_quantiles": {str(q): float(np.quantile(pc, q)) for q in (0, .25, .5, .75, .9, .99, 1)} if len(pc) else {},
        "cardiac_top_abs_logfc_ge": {str(t): int((pc >= t).sum()) for t in (0.25, 0.5, 1, 1.5, 2)},
    }
    return cbp


# ---------------------------------------------------------------- scE2G

def read_links(path, source):
    head = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    need = {"chr": None, "start": None, "end": None, "TargetGene": None, "CellType": None}
    for c in need:
        if c not in head:
            sys.exit(f"ERROR: column '{c}' missing from {path}")
    score = "E2G.Score.qnorm" if "E2G.Score.qnorm" in head else None
    use = list(need) + ([score] if score else [])
    t = pd.read_csv(path, sep="\t", usecols=use, dtype={"chr": "category", "TargetGene": "category", "CellType": "category"})
    t = t.rename(columns={"chr": "chrom", score: "score"} if score else {"chr": "chrom"})
    if "score" not in t:
        t["score"] = np.nan
    t["source"] = source
    log(f"scE2G {source}: {len(t)} links, {t.CellType.nunique()} cell types, {t.TargetGene.nunique()} genes")
    return t


def overlap_links(var, links):
    """Rows (variant index, link index) where the link element overlaps the variant (REF span)."""
    out_v, out_l = [], []
    v0 = var.POS.to_numpy() - 1
    v1 = v0 + var.REF.str.len().to_numpy()
    for chrom, vi in var.groupby("CHROM").indices.items():
        lk = links[links.chrom == chrom]
        if lk.empty:
            continue
        o = np.argsort(lk.start.to_numpy(), kind="stable")
        st, en, idx = lk.start.to_numpy()[o], lk.end.to_numpy()[o], lk.index.to_numpy()[o]
        maxlen = int((en - st).max())
        for i in vi:
            lo = np.searchsorted(st, v0[i] - maxlen, side="left")
            hi = np.searchsorted(st, v1[i], side="left")
            if hi > lo:
                hit = en[lo:hi] > v0[i]
                if hit.any():
                    out_l.extend(idx[lo:hi][hit])
                    out_v.extend([i] * int(hit.sum()))
    return np.array(out_v, dtype=int), np.array(out_l, dtype=int)


E2G_SETS = (("fetal_heart", "CBP_E2G_FETAL"), ("cardioid", "CBP_E2G_CARDIOID"), ("hca_heart", "CBP_E2G_HCA"))


def e2g_annotation(cbp, fetal_path, cardioid_path, out_dir, stats, hca_path=None):
    var = cbp.loc[(cbp.CBP_PRIO == 1) | (cbp.CBP_N_PRIO > 0), KEY].reset_index()
    log(f"scE2G overlap for {len(var)} prioritized variants")
    rows = []
    for path, source in ((fetal_path, "fetal_heart"), (cardioid_path, "cardioid"), (hca_path, "hca_heart")):
        if not path:
            continue
        links = read_links(path, source).reset_index(drop=True)
        vi, li = overlap_links(var, links)
        h = links.loc[li, ["source", "CellType", "TargetGene", "score", "chrom", "start", "end"]].reset_index(drop=True)
        h["row"] = var["index"].to_numpy()[vi]
        rows.append(h)
        stats.setdefault("e2g", {})[source] = {"links": int(len(links)), "overlaps": int(len(h)),
                                              "variants_with_link": int(h.row.nunique())}
        del links
    hits = pd.concat(rows, ignore_index=True)
    hits["CellType"] = hits.CellType.astype(str).map(safe)
    hits["TargetGene"] = hits.TargetGene.astype(str).map(safe)

    lo = hits.merge(cbp[KEY], left_on="row", right_index=True)
    lo[KEY + ["source", "CellType", "TargetGene", "score", "chrom", "start", "end"]].rename(
        columns={"chrom": "element_chrom", "start": "element_start", "end": "element_end", "CellType": "cell_type",
                 "TargetGene": "gene", "score": "E2G_score_qnorm"}).to_csv(
        out_dir / "e2g_links_prioritized.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 4})

    def uniq_join(x):
        return ",".join(dict.fromkeys(x))
    hits["pair"] = hits.TargetGene + ":" + hits.CellType
    g = hits.groupby("row")
    cbp["CBP_E2G_GENE"] = g.TargetGene.agg(uniq_join).reindex(cbp.index).fillna("")
    for source, col in E2G_SETS:
        cbp[col] = hits[hits.source == source].groupby("row").pair.agg(uniq_join).reindex(cbp.index).fillna("")
    nct = hits.drop_duplicates(["row", "source", "CellType"]).groupby("row").size()
    cbp["CBP_E2G_N_CELLTYPES"] = nct.reindex(cbp.index)
    prio = (cbp.CBP_PRIO == 1) | (cbp.CBP_N_PRIO > 0)
    cbp.loc[prio & cbp.CBP_E2G_N_CELLTYPES.isna(), "CBP_E2G_N_CELLTYPES"] = 0
    stats["e2g"]["prioritized_variants"] = int(prio.sum())
    stats["e2g"]["prioritized_with_any_link"] = int((cbp.CBP_E2G_GENE != "").sum())
    return cbp


# ---------------------------------------------------------------- PromoterAI

def read_promoterai(path, stats):
    t = pd.read_csv(path, sep="\t", dtype=str)
    for c in ("chrom", "pos", "ref", "alt", "strand", "gene", "score"):
        if c not in t.columns:
            sys.exit(f"ERROR: column '{c}' missing from {path}")
    t["s"] = pd.to_numeric(t.score, errors="coerce")
    t["detail"] = t.gene.map(safe) + ":" + t.strand + ":" + t.s.map(lambda x: "NA" if pd.isna(x) else f"{x:.3g}")
    g = t.groupby(["chrom", "pos", "ref", "alt"], sort=False)
    out = pd.DataFrame({"PAI_MIN": g.s.min(), "PAI_MAX": g.s.max(), "PAI_DETAIL": g.detail.agg(",".join)}).reset_index()
    out.columns = KEY + ["PAI_MIN", "PAI_MAX", "PAI_DETAIL"]
    out["POS"] = out.POS.astype(int)
    out["PAI_SCORED"] = out.PAI_MIN.notna().astype(int)
    best = out[["PAI_MIN", "PAI_MAX"]].abs().max(axis=1)
    stats["promoterai"] = {"rows": int(len(t)), "rows_NA": int(t.s.isna().sum()), "variants": int(len(out)),
                           "variants_scored": int(out.PAI_SCORED.sum()),
                           "variants_abs_ge": {str(x): int((best >= x).sum()) for x in (0.1, 0.2, 0.5)}}
    log(f"PromoterAI: {len(t)} rows, {len(out)} variants")
    return out


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chrombpnet", required=True, help="ChromBPNet variant summary (.tsv.gz)")
    ap.add_argument("--models", required=True, help="model table (model, label, cardiac, ...)")
    ap.add_argument("--promoterai", required=True, help="promoterai_scores.tsv")
    ap.add_argument("--e2g-fetal", required=True)
    ap.add_argument("--e2g-cardioid", required=True)
    ap.add_argument("--e2g-hca", default="", help="Heart Cell Atlas scE2G links (chr start end TargetGene CellType) [optional]")
    ap.add_argument("--families", required=True, help="CHROM POS REF ALT N_FAM FAMILIES (no header)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chunksize", type=int, default=50000)
    args = ap.parse_args()

    t0 = time.time()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stats = {"inputs": {k: str(v) for k, v in vars(args).items()}}

    cbp = read_chrombpnet(args.chrombpnet, args.models, args.chunksize, out, stats)
    dup = cbp.duplicated(KEY)
    if dup.any():
        sys.exit(f"ERROR: {int(dup.sum())} duplicated variants in the ChromBPNet summary")
    cbp = e2g_annotation(cbp, args.e2g_fetal, args.e2g_cardioid, out, stats, args.e2g_hca or None)
    pai = read_promoterai(args.promoterai, stats)
    fam = pd.read_csv(args.families, sep="\t", header=None, names=KEY + ["N_FAM", "FAMILIES"],
                      dtype={"CHROM": str, "POS": int, "REF": str, "ALT": str, "N_FAM": int, "FAMILIES": str})

    tab = cbp.merge(pai, on=KEY, how="outer")
    tab = tab.merge(fam, on=KEY, how="left")
    tab["NC_SCORED"] = 1
    for c in ("CBP_SCORED", "PAI_SCORED"):
        tab[c] = tab[c].fillna(0).astype(int)
    stats["table"] = {"variants": int(len(tab)),
                      "chrombpnet_only": int(((tab.CBP_SCORED == 1) & tab.PAI_DETAIL.isna()).sum()),
                      "promoterai_only": int(((tab.CBP_SCORED == 0) & tab.PAI_DETAIL.notna()).sum()),
                      "both": int(((tab.CBP_SCORED == 1) & tab.PAI_DETAIL.notna()).sum()),
                      "without_family": int(tab.N_FAM.isna().sum())}
    if stats["table"]["without_family"]:
        log(f"WARNING: {stats['table']['without_family']} scored variants are in no family file "
            "(scored from another variant list?)")

    tab["_o"] = tab.CHROM.map(chrom_order)
    tab = tab.sort_values(["_o", "POS", "REF", "ALT"]).drop(columns="_o")
    for c in ("N_FAM", "CBP_N_PRIO", "CBP_N_PRIO_CARDIAC", "CBP_PRIO", "CBP_E2G_N_CELLTYPES"):
        tab[c] = tab[c].astype("Int64")
    floats = [i[0] for i in INFO if i[2] == "Float"]
    tab[floats] = tab[floats].round(5)
    tab = tab[KEY + COLS].astype(object).where(tab[KEY + COLS].notna(), ".").replace("", ".")
    tab = tab.rename(columns={"CHROM": "#CHROM"})
    tab.to_csv(out / "variant_annotations.tsv", sep="\t", index=False)

    with open(out / "variant_annotations.hdr", "w") as fh:
        for i, num, typ, desc in INFO:
            fh.write(f'##INFO=<ID={i},Number={num},Type={typ},Description="{desc}">\n')

    stats["runtime_s"] = round(time.time() - t0, 1)
    (out / "build_summary.json").write_text(json.dumps(stats, indent=2))
    with open(out / "build_summary.txt", "w") as fh:
        c, p, e, t = stats["chrombpnet"], stats["promoterai"], stats["e2g"], stats["table"]
        fh.write(f"ChromBPNet: {c['variants']} variants, {len(stats['models'])} models\n"
                 f"  prioritized (global column): {c['prioritized_global']}\n"
                 f"  prioritized by >= 1 model: {c['prioritized_any_model']}; by >= 1 cardiac model: {c['prioritized_cardiac_model']}\n"
                 f"  prioritized cells: min |logFC| {c['prioritized_cells_min_abs_logfc']}, min JSD {c['prioritized_cells_min_jsd']}, "
                 f"min active allele quantile {c['prioritized_cells_min_active_allele_quantile']}\n"
                 f"  not prioritized but in peak: max |logFC| {c['not_prioritized_in_peak_max_abs_logfc']}\n"
                 f"  top cardiac |logFC| of prioritized variants >= 0.25/0.5/1/1.5/2: "
                 f"{'/'.join(str(v) for v in c['cardiac_top_abs_logfc_ge'].values())}\n"
                 f"scE2G: {e['prioritized_with_any_link']} of {e['prioritized_variants']} prioritized variants overlap a link "
                 f"(fetal {e['fetal_heart']['variants_with_link']}, cardioid {e['cardioid']['variants_with_link']}"
                 + (f", Heart Cell Atlas {e['hca_heart']['variants_with_link']}" if "hca_heart" in e else "") + ")\n"
                 f"PromoterAI: {p['variants']} variants ({p['variants_scored']} scored); |score| >= 0.1/0.2/0.5: "
                 f"{'/'.join(str(v) for v in p['variants_abs_ge'].values())}\n"
                 f"Table: {t['variants']} variants (ChromBPNet only {t['chrombpnet_only']}, PromoterAI only "
                 f"{t['promoterai_only']}, both {t['both']}; without family {t['without_family']})\n")
    log(f"Done in {stats['runtime_s']} s -> {out}")
    sys.stderr.write((out / "build_summary.txt").read_text())


if __name__ == "__main__":
    main()
