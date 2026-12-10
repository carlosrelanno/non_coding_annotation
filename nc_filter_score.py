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
  scE2G       a fetal heart, cardioid or Heart Cell Atlas scE2G element overlapping the variant is linked
              to the gene (E2G_GENE of the region filter, any cell type, plus CBP_E2G_GENE of step 0a)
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

Cardioid TF motifs (--motif-dir, optional): variants in a promoter window or prioritized by ChromBPNet
(any model) are intersected with the motif hit calls of every cardioid cluster (<dir>/cardioid_C<n>_<cell
type>.bed.gz, tabix-indexed; files whose name contains --motif-exclude are skipped). A motif counts when:
  SNV / MNV   the substituted base(s) fall inside the motif
  deletion    any deleted base falls inside the motif (the affected motif positions are reported)
  insertion   the insertion point lies between two bases of the motif
Columns: MOTIF_HIT (yes / no = tested without overlap / empty = not tested), MOTIF_N (motif names),
MOTIF_N_SITES, MOTIF_N_CELLTYPES, MOTIF_NAMES and MOTIF_DETAIL (one entry per motif site:
name|patterns|start|end|strand|max score|effect|clusters). This is a separate prioritization flag:
it does not change the evidence level.

Fi-NeMo REF/ALT motifs (--finemo-table, optional): per-variant table from finemo_summarize.py
(ChromBPNet DeepSHAP contribution scores + Fi-NeMo hit calling in REF and ALT, 30 models), joined by
variant_id. FINEMO_TESTED, FINEMO_CHANGE (loss / gain / loss+gain / none), FINEMO_N_LOSS_MODELS,
FINEMO_N_GAIN_MODELS, FINEMO_LOST, FINEMO_GAINED, FINEMO_DETAIL. Annotation only (no effect on the level).

Scoring axes (not combined): variant (level, predictors), gene (known cardiac link and
plausibility, from filter_score.annotate_genes), link type, family (segregation tier).
"""

import argparse
import bisect
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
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


# ---------------------------------------------------------------- cardioid TF motifs

MOTIF_COLS = ["MOTIF_HIT", "MOTIF_N", "MOTIF_N_SITES", "MOTIF_N_CELLTYPES", "MOTIF_NAMES", "MOTIF_DETAIL"]
# Fi-NeMo REF/ALT motif calls (finemo_summarize.py output, joined by variant_id; --finemo-table)
FINEMO_COLS = ["FINEMO_TESTED", "FINEMO_CHANGE", "FINEMO_N_LOSS_MODELS", "FINEMO_N_GAIN_MODELS", "FINEMO_LOST", "FINEMO_GAINED", "FINEMO_DETAIL"]


def annotate_finemo(df, path):
    """Adds the FINEMO_* columns (empty = variant not scored by Fi-NeMo)."""
    fm = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    fm = fm[[c for c in ["variant_id"] + FINEMO_COLS if c in fm]].drop_duplicates("variant_id")
    df = df.drop(columns=[c for c in FINEMO_COLS if c in df]).merge(fm, on="variant_id", how="left")
    for c in FINEMO_COLS:
        df[c] = df[c].fillna("") if c in df else ""
    return df, {"tested": int((df.FINEMO_TESTED == "yes").sum()),
                "change": df.loc[df.FINEMO_TESTED == "yes", "FINEMO_CHANGE"].value_counts().to_dict()}


def motif_files(motif_dir, exclude):
    """[(path, cluster id 'C7', cell type 'Ventricular CM')] for <dir>/cardioid_C7_Ventricular_CM.bed.gz."""
    out = []
    for f in sorted(os.listdir(motif_dir)):
        if not f.endswith(".bed.gz") or (exclude and exclude in f):
            continue
        m = re.match(r"^(?:cardioid_)?(C\d+(?:_\d+)?)(?:_(.+))?\.bed\.gz$", f)
        cl, ct = (m.group(1), (m.group(2) or "").replace("_", " ")) if m else (f[:-7], "")
        out.append((os.path.join(motif_dir, f), cl, ct))
    return out


def read_hits(path, regions_bed, regions):
    """Motif lines of a tabix-indexed BED overlapping the query regions (tabix CLI, pysam, or a full scan)."""
    if shutil.which("tabix"):
        r = subprocess.run(["tabix", "-R", regions_bed, path], capture_output=True, text=True)
        if r.returncode == 0:
            return set(r.stdout.splitlines())
        log(f"WARNING: tabix failed on {path}: {r.stderr.strip()[:200]}; reading the whole file")
    try:
        import pysam
        tb, out = pysam.TabixFile(path), set()
        for c, s, e in regions:
            try:
                out.update(tb.fetch(c, s, e))
            except ValueError:
                pass
        return out
    except ImportError:
        pass
    by = {}
    for c, s, e in regions:
        by.setdefault(c, []).append((s, e))
    for c in by:
        by[c].sort()
    starts = {c: [x[0] for x in v] for c, v in by.items()}
    out = set()
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t", 3)
            if f[0] not in by:
                continue
            s, e = int(f[1]), int(f[2])
            iv, st = by[f[0]], starts[f[0]]
            i = bisect.bisect_left(st, e)
            for j in range(max(0, i - 50), i):
                if iv[j][1] > s:
                    out.add(line.rstrip("\n"))
                    break
    return out


def variant_window(pos, ref, alt):
    """0-based half-open interval of the reference bases changed by the variant, and its kind.
    Insertions return the two bases around the insertion point (a motif must contain both)."""
    p0, lr, la = int(pos) - 1, len(ref), len(alt)
    if lr == la:
        return p0, p0 + lr, "substituted"
    if lr > la and ref[:la] == alt:                       # deletion after la anchor bases
        return p0 + la, p0 + lr, "deleted"
    if la > lr and alt[:lr] == ref:                       # insertion after the anchor
        return p0 + lr - 1, p0 + lr + 1, "insertion"
    return p0, p0 + lr, "changed"


def motif_effect(kind, s, e, strand, ws, we):
    """Text for the motif positions touched by the variant (positions in the motif's own orientation)."""
    L = e - s
    a, b = max(s, ws), min(e, we)
    if kind == "insertion":
        k = ws - s + 1                                    # inserted after the base at genomic ws
        k = L - k if strand == "-" else k
        return f"insertion after bp {k} of {L}"
    i, j = a - s + 1, b - s
    if strand == "-":
        i, j = L - j + 1, L - i + 1
    rng = f"bp {i}" if i == j else f"bp {i}-{j}"
    if kind == "deleted" and a == s and b == e:
        return f"whole motif deleted ({L} bp)"
    return f"{kind} {rng} of {L}"


def annotate_motifs(df, files, exclude_note=""):
    """Adds the MOTIF_* columns to df (one row per variant). Only promoter or ChromBPNet-prioritized variants are tested."""
    for c in MOTIF_COLS:
        df[c] = ""
    n_prio = pd.to_numeric(df["CBP_N_PRIO"].replace({".": "0", "": "0"}), errors="coerce").fillna(0)
    lf_any = to_num(df["CBP_LOGFC_ANY"])
    elig = (df["PROM_GENE"].fillna("").str.strip().isin(["", "."]) == False) | (n_prio > 0) | lf_any.notna()
    sub = df[elig]
    if sub.empty or not files:
        return df, {"tested": 0, "with_hit": 0}
    wins, regions = {}, []
    for vid, c, p, rf, al in zip(sub.variant_id, sub.CHROM, sub.POS, sub.REF, sub.ALT):
        ws, we, kind = variant_window(p, rf, al)
        wins[vid] = (c, ws, we, kind)
        regions.append((c, max(0, ws - 1), we + 1))
    regions = sorted(set(regions))
    hits = {}          # chrom -> list of (start, end, name, score, strand, cluster)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
        for c, s, e in regions:
            tf.write(f"{c}\t{s}\t{e}\n")
        rbed = tf.name
    try:
        for path, cl, _ in files:
            for line in read_hits(path, rbed, regions):
                f = line.split("\t")
                if len(f) < 3:
                    continue
                # some files split "<family> (neg.N)" over two tab-separated fields: join them back
                while len(f) > 4 and f[4].startswith("("):
                    f[3] = f"{f[3]} {f[4]}"
                    del f[4]
                name = f[3] if len(f) > 3 else "motif"
                try:
                    score = float(f[4]) if len(f) > 4 and f[4] not in ("", ".") else float("nan")
                except ValueError:
                    score = float("nan")
                strand = f[5] if len(f) > 5 else "."
                hits.setdefault(f[0], []).append((int(f[1]), int(f[2]), name, score, strand, cl))
    finally:
        os.unlink(rbed)
    for c in hits:
        hits[c].sort()
    starts = {c: [h[0] for h in v] for c, v in hits.items()}
    maxlen = {c: max(h[1] - h[0] for h in v) for c, v in hits.items()}
    res = {}
    for vid, (c, ws, we, kind) in wins.items():
        if c not in hits:
            res[vid] = None
            continue
        hv, st = hits[c], starts[c]
        lo, hi = bisect.bisect_left(st, ws - maxlen[c]), bisect.bisect_left(st, we)
        sites = {}
        for s, e, name, score, strand, cl in hv[lo:hi]:
            ok = (s <= ws and e >= we) if kind == "insertion" else (s < we and e > ws)
            if not ok:
                continue
            m = re.match(r"^(.*?)\s*\(((?:pos|neg)\.[^)]*)\)\s*$", name)
            fam, pat = (m.group(1), m.group(2)) if m else (name, "")
            fam = fam.replace("|", "_").replace(";", "_").strip() or "motif"
            k = (fam, s, e, strand)
            x = sites.setdefault(k, {"pats": set(), "score": float("-inf"), "cl": set(),
                                     "eff": motif_effect(kind, s, e, strand, ws, we)})
            if pat:
                x["pats"].add(pat)
            if score == score:
                x["score"] = max(x["score"], score)
            x["cl"].add(cl)
        res[vid] = sites
    ckey = lambda c: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", c)]
    rows = {}
    for vid, sites in res.items():
        if not sites:
            rows[vid] = ("no", "0", "0", "0", "", "")
            continue
        fam_cl = {}
        for (fam, *_), x in sites.items():
            fam_cl.setdefault(fam, set()).update(x["cl"])
        allcl = set().union(*fam_cl.values())
        order = sorted(sites.items(), key=lambda kv: (-len(kv[1]["cl"]), -kv[1]["score"]))
        det = ";".join(f"{fam}|{','.join(sorted(x['pats']))}|{s + 1}|{e}|{strand}|"
                       f"{'' if x['score'] == float('-inf') else round(x['score'], 1)}|{x['eff']}|{','.join(sorted(x['cl'], key=ckey))}"
                       for (fam, s, e, strand), x in order)
        names = ",".join(sorted(fam_cl, key=lambda f: -len(fam_cl[f])))
        rows[vid] = ("yes", str(len(fam_cl)), str(len(sites)), str(len(allcl)), names, det)
    vals = df.variant_id.map(rows)
    m = vals.notna()
    for i, c in enumerate(MOTIF_COLS):
        df.loc[m, c] = vals[m].map(lambda t: t[i])
    stats = {"tested": int(len(wins)), "with_hit": int(sum(1 for v in rows.values() if v[0] == "yes"))}
    return df, stats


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
    ap.add_argument("--motif-dir", default="", help="folder with cardioid_C<n>_<cell type>.bed.gz motif hit calls (+ .tbi) [none]")
    ap.add_argument("--motif-exclude", default="_save", help="skip motif files whose name contains this [_save]")
    ap.add_argument("--finemo-table", default="", help="Fi-NeMo REF/ALT per-variant table (finemo_summarize.py) [none]")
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
              "CBP_E2G_FETAL", "CBP_E2G_CARDIOID", "CBP_E2G_HCA", "PAI_DETAIL", "CBP_N_PRIO", "CBP_N_PRIO_CARDIAC",
              "CBP_LOGFC_ANY", "CBP_LOGFC_CARDIAC", "CBP_MODEL_ANY", "CBP_MODEL_CARDIAC"):
        if c not in df:
            log(f"WARNING: column {c} missing; treated as empty")
            df[c] = ""

    motif_stats, motif_clusters = {}, {}
    if args.motif_dir:
        if os.path.isdir(args.motif_dir):
            mf = motif_files(args.motif_dir, args.motif_exclude)
            motif_clusters = {cl: ct for _, cl, ct in mf}
            log(f"Motifs: {len(mf)} cell type files in {args.motif_dir}")
            df, motif_stats = annotate_motifs(df.copy(), mf)
            log(f"Motifs: {motif_stats['with_hit']} of {motif_stats['tested']} promoter / ChromBPNet variants overlap a motif")
        else:
            log(f"WARNING: --motif-dir {args.motif_dir} not found; no motif annotation")
    for c in MOTIF_COLS:
        if c not in df:
            df[c] = ""
    finemo_stats = {}
    if args.finemo_table:
        if os.path.isfile(args.finemo_table):
            df, finemo_stats = annotate_finemo(df, args.finemo_table)
            log(f"Fi-NeMo: {finemo_stats['tested']} variants scored; {finemo_stats['change']}")
        else:
            log(f"WARNING: --finemo-table {args.finemo_table} not found; no Fi-NeMo annotation")
    for c in FINEMO_COLS:
        if c not in df:
            df[c] = ""

    g = gene_rows(df)
    funnel["with_target_gene"] = int(g.variant_id.nunique())
    d = g.merge(df, on="variant_id", how="left")
    d["gene_e2g_links"] = [gene_detail(a, s) for a, s in zip(d.E2G_LINK, d.SYMBOL)]
    d["gene_cbp_e2g"] = [";".join(x for x in (gene_detail(f, s), gene_detail(c, s), gene_detail(h, s)) if x)
                         for f, c, h, s in zip(d.CBP_E2G_FETAL, d.CBP_E2G_CARDIOID, d.CBP_E2G_HCA, d.SYMBOL)]
    # Heart Cell Atlas links (step 0a only, not in the region filter): added to the per-gene link list
    d["gene_e2g_links"] = [";".join(dict.fromkeys([x for x in e.split(";") if x] +
                                                   [f"scE2G_hca:{ct}" for ct in gene_detail(h, s).split(";") if ct]))
                           for e, h, s in zip(d.gene_e2g_links, d.CBP_E2G_HCA, d.SYMBOL)]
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
        "motif_dir": args.motif_dir, "motif_clusters": motif_clusters, "motif_stats_after_frequency": motif_stats,
        "finemo_table": args.finemo_table, "finemo_stats_after_frequency": finemo_stats,
        "candidates": {"variants": int(len(v)), "rows": int(len(cand)),
                       "by_level": v.var_level.value_counts().to_dict(),
                       "by_best_link": cand.sort_values("best_link_n", ascending=False)
                                           .drop_duplicates("variant_id").best_link.value_counts().to_dict(),
                       "by_seg_tier": v.seg_tier.value_counts().to_dict(),
                       "PromoterAI_level": cand[cand.PAI_level != "none"].drop_duplicates("variant_id")
                                               .PAI_level.value_counts().to_dict(),
                       "ChromBPNet_level": v[v.CBP_level != "none"].CBP_level.value_counts().to_dict(),
                       "genes": int(cand.SYMBOL.nunique()),
                       "motif_hit": int((v.MOTIF_HIT == "yes").sum()),
                       "finemo_change": v.loc[v.FINEMO_TESTED == "yes", "FINEMO_CHANGE"].value_counts().to_dict()},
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
         "gene_e2g_links", "gene_cbp_e2g", "CBP_E2G_HCA", "CBP_E2G_N_CELLTYPES",
         "MOTIF_HIT", "MOTIF_N", "MOTIF_N_SITES", "MOTIF_N_CELLTYPES", "MOTIF_NAMES", "MOTIF_DETAIL",
         "FINEMO_TESTED", "FINEMO_CHANGE", "FINEMO_N_LOSS_MODELS", "FINEMO_N_GAIN_MODELS", "FINEMO_LOST", "FINEMO_GAINED", "FINEMO_DETAIL",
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
