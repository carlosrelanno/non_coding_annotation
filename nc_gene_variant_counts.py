#!/usr/bin/env python3
"""
Non-coding variants: number of unique variants per gene across the cohort, and in how many families each
variant is found. Same tables and figures as gene_variant_counts.py of the SNV pipeline.

Variants: the step 2 candidates of every family, all genes (<FAM>.candidates.tsv.gz + <FAM>.nonheart.candidates.tsv.gz,
both in --cand-dir): PASS, unaffected carriers <= half, and a gene link of the kinds in --links:
  promoter   a TSS of the gene within the promoter window (+-500 bp)                       [default]
  scE2G      a fetal heart or cardioid scE2G element overlapping the variant is linked to the gene  [default]
  proximity  within 10 kb of the gene         (only with --links including it)
  nearest    nearest gene, when no other link  (only with --links including it)
A variant is counted for every gene it is linked to by one of those kinds (one scE2G element can link several genes).

Evidence: the variant level of the reports (var_level_n): the higher of
  PromoterAI  |score| for that gene (promoter links): >= 0.1 supporting, >= 0.2 moderate, >= 0.5 strong
  ChromBPNet  prioritized by a cardiac model: supporting; top cardiac |logFC| >= 0.5 moderate, >= 1.0 strong
(the step 2 thresholds in noncoding.conf). The candidate files only hold variants >= supporting (MIN_LEVEL).

On top of that, for every combination of
  evidence      >= supporting (default), moderate or strong (--evidence)
  segregation   all          carried by every affected member of the family (seg_tier = complete)
                all_but_one  also variants missing in one affected (complete + minus_one)
  gnomAD AF     < each value of --max-af (default 0.05, 0.01, 0.001; absent from gnomAD counts as 0)
  genes         all genes, cardiac genes (detected in heart by HPA or in a cardiac panel), heart-enriched
                genes (HPA tissue category "enriched"), or panel/GenCC genes (gene evidence >= "other cardiac")
A variant is counted once per gene, however many families carry it (variant_id = chrom:pos:ref:alt).

Outputs in --out-dir:
  gene_variant_counts.tsv   one row per genes set x segregation x evidence x AF x gene: n_variants, n_families,
                            n_variants_in_1_family, _2_families, ..., families, variants
  gene_variant_list.tsv     one row per genes set x segregation x evidence x AF x gene x variant: families carrying it
  <genes>_<seg>_<evidence>_af<AF>_variants.png   top genes by number of unique variants
  <genes>_<seg>_<evidence>_af<AF>_families.png   the same bars split by the number of families sharing each variant
  <genes>_<seg>_<evidence>_af<AF>_classes.png    one square per variant, coloured by how it is linked to the gene
                                                  (promoter, scE2G element, both); number inside = families (if > 1)
Usage:
  python nc_gene_variant_counts.py --cand-dir CAND_OUT --families H109,H1152,... --out-dir nc_gene_counts
  python nc_gene_variant_counts.py --out-dir nc_gene_counts --replot --top 40     (figures only, from the tables)
Figures show genes with >= --min-variants unique variants (default 2), PNG only unless --pdf; the tables keep every gene.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

SEG = {"all": (["complete"], "In all affected"),
       "all_but_one": (["complete", "minus_one"], "In all affected, or all but one")}
EVID = {"supporting": (1, "evidence ≥ supporting"), "moderate": (2, "evidence ≥ moderate"),
        "strong": (3, "strong evidence")}
GENES = {"all": "All genes", "cardiac": "Cardiac genes (heart-detected or cardiac panel)",
         "enriched": "Heart-enriched genes (HPA)", "known": "Panel / GenCC genes"}
LINKS = ["promoter", "scE2G", "proximity", "nearest"]
LINK_LABEL = {"promoter": "promoter", "scE2G": "scE2G", "proximity": "±10 kb", "nearest": "nearest gene"}

# figure 3 classes: how the variant is linked to the gene (report colours)
CLASSES = [("promoter+scE2G", "Promoter + scE2G element", "#8565A8"), ("promoter", "Promoter", "#1F5F9E"),
           ("scE2G", "scE2G element", "#2B8C88"), ("proximity", "Within 10 kb", "#A47E93"),
           ("nearest", "Nearest gene", "#a8a7a1")]


def log(m):
    print(m, file=sys.stderr, flush=True)


def af_tag(x):
    return f"{x:g}".replace(".", "")          # 0.01 -> 001


def link_class(links, keep):
    ls = [l for l in links.split(",") if l in keep]
    if "promoter" in ls and "scE2G" in ls:
        return "promoter+scE2G"
    return ls[0] if ls else ""


def evidence_text(r):
    e = []
    try:
        if r["PAI_level"] not in ("", "none") and r["PAI_gene_score"] != "":
            e.append(f"PAI {float(r['PAI_gene_score']):+.2f}")
    except ValueError:
        pass
    try:
        if r["CBP_level"] not in ("", "none") and r["CBP_logfc_level_set"] != "":
            e.append(f"CBP {float(r['CBP_logfc_level_set']):+.2f} ({r['CBP_model_level_set']})")
    except ValueError:
        pass
    return ", ".join(e)


def load(cand_dir, families, keep_links):
    parts = []
    cols = ["variant_id", "FILTER", "SYMBOL", "seg_tier", "MAF", "gene_links", "var_level", "var_level_n",
            "gene_known_n", "heart_enriched", "PAI_level", "PAI_gene_score", "CBP_level", "CBP_logfc_level_set",
            "CBP_model_level_set"]
    for fam in families:
        got = False
        for kind, fn in (("heart", "candidates"), ("nonheart", "nonheart.candidates")):
            f = Path(cand_dir) / f"{fam}.{fn}.tsv.gz"
            if not f.exists():
                log(f"WARNING: {fam}: {f.name} not found")
                continue
            got = True
            have = pd.read_csv(f, sep="\t", nrows=0).columns
            d = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False, usecols=[c for c in cols if c in have])
            for c in cols:
                if c not in d:
                    d[c] = ""
            d = d[(d["FILTER"] == "PASS") & (d["SYMBOL"] != "")].copy()
            d["family"], d["cardiac"] = fam, kind == "heart"
            parts.append(d)
        if not got:
            log(f"WARNING: {fam}: no step 2 candidates in {cand_dir}")
    d = pd.concat(parts, ignore_index=True)
    d["link_class"] = d["gene_links"].map(lambda x: link_class(x, keep_links))
    n0 = d["variant_id"].nunique()
    d = d[d["link_class"] != ""].copy()
    log(f"{d['variant_id'].nunique()} of {n0} PASS candidate variants linked to a gene by {', '.join(keep_links)}")
    d["MAF"] = pd.to_numeric(d["MAF"], errors="coerce").fillna(0)
    d["var_level_n"] = pd.to_numeric(d["var_level_n"], errors="coerce").fillna(0).astype(int)
    d["enriched"] = d["cardiac"] & (d["heart_enriched"].astype(str) == "True")
    d["known"] = d["cardiac"] & (pd.to_numeric(d["gene_known_n"], errors="coerce").fillna(0) >= 2)
    d["change"] = [evidence_text(r) for r in d.to_dict("records")]
    return d.drop_duplicates(["family", "variant_id", "SYMBOL"])


def count(d, families, max_afs, gene_sets, evidence):
    rows, vrows = [], []
    for gs in gene_sets:
        for seg in SEG:
            for ev in evidence:
                for af in max_afs:
                    dg = d if gs == "all" else d[d[gs]]
                    x = dg[dg["seg_tier"].isin(SEG[seg][0]) & (dg["MAF"] < af) & (dg["var_level_n"] >= EVID[ev][0])]
                    if x.empty:
                        log(f"{gs} / {seg} / {ev} / AF < {af:g}: no variants")
                        continue
                    v = (x.groupby(["SYMBOL", "variant_id"])
                           .agg(families=("family", lambda s: ";".join(sorted(set(s)))), n_families=("family", "nunique"),
                                change=("change", "first"), var_class=("link_class", "first"),
                                var_level=("var_level_n", "max"), MAF=("MAF", "first"),
                                seg_tiers=("seg_tier", lambda s: ";".join(sorted(set(s)))))
                           .reset_index())
                    v.insert(0, "max_af", af); v.insert(0, "evidence", ev); v.insert(0, "segregation", seg); v.insert(0, "genes", gs)
                    vrows.append(v)
                    for sym, g in v.groupby("SYMBOL"):
                        fams = sorted(set(";".join(g["families"]).split(";")))
                        r = {"genes": gs, "segregation": seg, "evidence": ev, "max_af": af, "SYMBOL": sym,
                             "n_variants": len(g), "n_families": len(fams)}
                        for k in range(1, len(families) + 1):
                            r[f"n_variants_in_{k}_families"] = int((g["n_families"] == k).sum())
                        r["families"] = ";".join(fams)
                        r["variants"] = "; ".join(f"{a} {c} {b} [{f}]" for a, b, c, f in
                                                  g.sort_values(["n_families", "variant_id"], ascending=[False, True])
                                                  [["variant_id", "change", "var_class", "families"]].itertuples(index=False))
                        rows.append(r)
    T = pd.DataFrame(rows)
    if T.empty:
        sys.exit("No variants in any combination")
    T = T.sort_values(["genes", "segregation", "evidence", "max_af", "n_variants", "n_families", "SYMBOL"],
                      ascending=[True, True, True, False, False, False, True])
    kc = [c for c in T.columns if c.startswith("n_variants_in_")]
    T = T.drop(columns=[c for c in kc if T[c].sum() == 0 and int(c.split("_")[3]) > 1])
    return T, pd.concat(vrows, ignore_index=True)


def plot_units(V, T, out, top, plt, exts):
    """Per gene, one square per variant coloured by gene link; families sharing it written inside (>= 2)."""
    from matplotlib.patches import Rectangle, Patch
    ink, ink2 = "#0b0b0b", "#52514e"
    rank = {c: i for i, (c, _, _) in enumerate(CLASSES)}
    col = {c: k for c, _, k in CLASSES}
    n = 0
    for (gs, seg, ev, af), t in T.groupby(["genes", "segregation", "evidence", "max_af"], sort=False):
        t = t.sort_values(["n_variants", "n_families", "SYMBOL"], ascending=[False, False, True]).head(top).iloc[::-1]
        v = V[(V["genes"] == gs) & (V["segregation"] == seg) & (V["evidence"] == ev) & (V["max_af"] == af)]
        if v.empty or t.empty:
            continue
        v = v.assign(_r=v["var_class"].map(rank).fillna(len(CLASSES)))
        maxn = int(t["n_variants"].max())
        w = min(13.0, max(6.0, 2.4 + 0.22 * maxn))
        fig, ax = plt.subplots(figsize=(w, 0.24 * len(t) + 2.3))
        for y, sym in enumerate(t["SYMBOL"]):
            g = v[v["SYMBOL"] == sym].sort_values(["_r", "n_families"], ascending=[True, False])
            for x, r in enumerate(g.itertuples()):
                ax.add_patch(Rectangle((x + 0.06, y - 0.38), 0.88, 0.76, color=col.get(r.var_class, "#a8a7a1"), lw=0))
                if r.n_families > 1:
                    ax.text(x + 0.5, y, str(r.n_families), ha="center", va="center", fontsize=6.5, color="white",
                            fontweight="bold")
        ax.set_xlim(0, maxn + 0.3); ax.set_ylim(-0.7, len(t) - 0.3)
        ax.set_yticks(range(len(t)), t["SYMBOL"], fontsize=7.5)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_xlabel("Unique non-coding variants in the cohort\n(one square per variant; number inside = families carrying it, if > 1)")
        for sp in ("left", "top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis="y", length=0)
        present = [c for c, _, _ in CLASSES if c in set(v["var_class"])]
        ax.legend(handles=[Patch(color=col[c], label=lab) for c, lab, _ in CLASSES if c in present],
                  frameon=False, fontsize=7.5, ncol=min(len(present), 5), loc="lower left", bbox_to_anchor=(0, 1.0),
                  handlelength=1.0, columnspacing=1.0, borderaxespad=0.2)
        ax.set_title(f"Top {len(t)} genes: non-coding variants by gene link", loc="left", fontsize=11, color=ink, pad=52)
        ax.annotate(f"{GENES[gs]}\n{SEG[seg][1]} · {EVID[ev][1]} · gnomAD AF < {af:g}", (0, 1), xycoords="axes fraction",
                    xytext=(0, 22), textcoords="offset points", fontsize=8, color=ink2, va="bottom")
        fig.tight_layout()
        base = out / f"{gs}_{seg}_{ev}_af{af_tag(af)}"
        for ext in exts:
            fig.savefig(f"{base}_classes.{ext}", dpi=300)
        plt.close(fig)
        n += 1
    return n


def plot(T, out, top, V=None, min_variants=2, pdf=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, ink2, grid = "#0b0b0b", "#52514e", "#e1e0d9"
    one = "#2a78d6"
    ramp = ["#a6cbf5", "#3987e5", "#1c5cab", "#0d366b", "#06244a"]   # 1, 2, 3, 4, >=5 families (light -> dark)
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.edgecolor": grid, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False})
    exts = ("png", "pdf") if pdf else ("png",)
    T = T[T["n_variants"] >= min_variants]
    kcols = sorted([c for c in T.columns if c.startswith("n_variants_in_")], key=lambda c: int(c.split("_")[3]))
    n = 0
    for (gs, seg, ev, af), t in T.groupby(["genes", "segregation", "evidence", "max_af"], sort=False):
        t = t.sort_values(["n_variants", "n_families", "SYMBOL"], ascending=[False, False, True]).head(top).iloc[::-1]
        y = range(len(t))
        sub = f"{GENES[gs]}\n{SEG[seg][1]} · {EVID[ev][1]} · gnomAD AF < {af:g}"
        base = out / f"{gs}_{seg}_{ev}_af{af_tag(af)}"
        h = 0.24 * len(t) + 1.5
        # 1) number of unique variants per gene
        fig, ax = plt.subplots(figsize=(6.0, h))
        ax.barh(y, t["n_variants"], height=0.72, color=one)
        for yi, nv in zip(y, t["n_variants"]):
            ax.text(nv, yi, f"  {nv}", va="center", fontsize=7, color=ink2)
        ax.set_yticks(list(y), t["SYMBOL"], fontsize=7.5)
        ax.set_xlabel("Unique non-coding variants in the cohort")
        ax.grid(axis="x", color=grid, lw=0.6); ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_title(f"Top {len(t)} genes by number of non-coding variants\n\n", loc="left", fontsize=11, color=ink)
        ax.text(0, 1.0, sub, transform=ax.transAxes, fontsize=8, color=ink2, va="bottom")
        fig.tight_layout()
        for ext in exts:
            fig.savefig(f"{base}_variants.{ext}", dpi=300)
        plt.close(fig)
        # 2) the same bars split by the number of families carrying each variant
        groups = [(c, int(c.split("_")[3])) for c in kcols]
        segs = [([c for c, k in groups if k == i], f"{i} famil{'y' if i == 1 else 'ies'}") for i in range(1, 5)]
        segs.append(([c for c, k in groups if k >= 5], "≥ 5 families"))
        segs = [(cs, lab) for cs, lab in segs if cs and t[cs].values.sum() > 0]
        fig, ax = plt.subplots(figsize=(6.0, h))
        left = [0] * len(t)
        for (cs, lab), colr in zip(segs, ramp[:len(segs)] if len(segs) > 1 else [one]):
            v = t[cs].sum(axis=1).values
            ax.barh(y, v, left=left, height=0.72, color=colr, edgecolor="white", linewidth=0.8, label=lab)
            left = [a + b for a, b in zip(left, v)]
        for yi, nv, nf in zip(y, t["n_variants"], t["n_families"]):
            ax.text(nv, yi, f"  {nf} fam.", va="center", fontsize=7, color=ink2)
        ax.set_yticks(list(y), t["SYMBOL"], fontsize=7.5)
        ax.set_xlabel("Unique non-coding variants in the cohort\n(label: families with any variant in the gene)")
        ax.grid(axis="x", color=grid, lw=0.6); ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_xlim(0, max(left) * 1.15 + 0.5)
        ax.legend(title="Variant found in", title_fontsize=7.5, frameon=False, fontsize=7.5, loc="lower right")
        ax.set_title(f"Top {len(t)} genes: non-coding variants by number of families\n\n", loc="left", fontsize=11, color=ink)
        ax.text(0, 1.0, sub, transform=ax.transAxes, fontsize=8, color=ink2, va="bottom")
        fig.tight_layout()
        for ext in exts:
            fig.savefig(f"{base}_families.{ext}", dpi=300)
        plt.close(fig)
        n += 2
    if V is not None and not V.empty:
        n += plot_units(V, T, out, top, plt, exts)
    log(f"{n} figures ({' + '.join(exts)}; genes with >= {min_variants} variants) in {out}/")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cand-dir", help="step 2 output folder (CAND_OUT in noncoding.conf)")
    ap.add_argument("--families", help="comma-separated")
    ap.add_argument("--links", default="promoter,scE2G",
                    help="gene links that count, of: promoter, scE2G, proximity, nearest [promoter,scE2G]")
    ap.add_argument("--max-af", default="0.05,0.01,0.001", help="comma-separated gnomAD AF thresholds [0.05,0.01,0.001]")
    ap.add_argument("--genes", default="all,cardiac,enriched", help="comma-separated, of: all, cardiac, enriched, known [all,cardiac,enriched]")
    ap.add_argument("--evidence", default="supporting",
                    help="comma-separated variant evidence levels, of: supporting, moderate, strong [supporting]")
    ap.add_argument("--top", type=int, default=30, help="genes per figure [30]")
    ap.add_argument("--min-variants", type=int, default=2, help="genes in the figures: at least this many unique variants [2]")
    ap.add_argument("--pdf", action="store_true", help="also write PDF figures (default: PNG only)")
    ap.add_argument("--out-dir", default="nc_gene_counts")
    ap.add_argument("--replot", action="store_true", help="only redraw the figures from <out-dir>/gene_variant_counts.tsv")
    a = ap.parse_args()
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    if a.replot:
        T = pd.read_csv(out / "gene_variant_counts.tsv", sep="\t")
        vf = out / "gene_variant_list.tsv"
        V = pd.read_csv(vf, sep="\t", keep_default_na=False) if vf.exists() else None
    else:
        if not (a.cand_dir and a.families):
            ap.error("--cand-dir and --families are needed unless --replot")
        families = [f for f in a.families.split(",") if f]
        gene_sets = [g for g in a.genes.split(",") if g]
        bad = [g for g in gene_sets if g not in GENES]
        if bad:
            ap.error(f"--genes: unknown {bad}; use all, cardiac, enriched, known")
        evidence = [e for e in a.evidence.split(",") if e]
        if "any" in evidence:
            log("NOTE: the candidate files only hold variants >= supporting; 'any' is the same as 'supporting'")
            evidence = ["supporting" if e == "any" else e for e in evidence]
            evidence = list(dict.fromkeys(evidence))
        bad = [e for e in evidence if e not in EVID]
        if bad:
            ap.error(f"--evidence: unknown {bad}; use supporting, moderate, strong")
        links = [l for l in a.links.split(",") if l]
        bad = [l for l in links if l not in LINKS]
        if bad:
            ap.error(f"--links: unknown {bad}; use {', '.join(LINKS)}")
        d = load(a.cand_dir, families, links)
        T, V = count(d, families, [float(x) for x in a.max_af.split(",")], gene_sets, evidence)
        T.to_csv(out / "gene_variant_counts.tsv", sep="\t", index=False)
        V.to_csv(out / "gene_variant_list.tsv", sep="\t", index=False)
        s = T.groupby(["genes", "segregation", "evidence", "max_af"]).agg(genes_n=("SYMBOL", "size"), variants=("n_variants", "sum"),
                                                             genes_2plus_variants=("n_variants", lambda x: int((x >= 2).sum())))
        print(s.to_string())
        log(f"Tables: {out}/gene_variant_counts.tsv, {out}/gene_variant_list.tsv")
    try:
        plot(T, out, a.top, V, a.min_variants, a.pdf)
    except ImportError:
        log("matplotlib not installed: tables written, no figures")


if __name__ == "__main__":
    main()
