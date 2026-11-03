#!/usr/bin/env python3
"""
Coding + non-coding variants per gene: combines the per-variant tables of gene_variant_counts.py (SNV pipeline)
and nc_gene_variant_counts.py (non-coding pipeline) and redraws the three figures for both together.

Inputs: <coding-dir>/gene_variant_list.tsv and <noncoding-dir>/gene_variant_list.tsv (same columns; one row per
gene set x segregation x evidence x AF x gene x variant). Each pipeline keeps its own variant criteria and evidence
levels; a combination (gene set, segregation, evidence, AF) present in only one of them is kept with that one only.
Gene counts are recomputed from the variants, so a family with a coding and a non-coding variant in the same gene
counts once (n_families = union of families).

Outputs in --out-dir:
  combined_variant_list.tsv   both lists, with a 'source' column (coding / noncoding)
  combined_gene_counts.tsv    one row per gene set x segregation x evidence x AF x gene: n_variants, n_coding,
                              n_noncoding, n_families, n_variants_in_1_family, ..., families, variants
  <genes>_<seg>_<evidence>_af<AF>_variants.png   top genes by unique variants, bars split coding / non-coding
  <genes>_<seg>_<evidence>_af<AF>_families.png   the same bars split by the number of families sharing each variant
  <genes>_<seg>_<evidence>_af<AF>_classes.png    one square per variant, coloured by class (coding classes, then
                                                  non-coding gene link); number inside = families carrying it (> 1)
Usage:
  python combine_gene_counts.py --coding gene_counts --noncoding nc_gene_counts --out-dir combined_gene_counts
  python combine_gene_counts.py --out-dir combined_gene_counts --replot --top 40
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

SEG = {"all": "In all affected", "all_but_one": "In all affected, or all but one"}
EVID = {"any": "any evidence", "supporting": "evidence ≥ supporting", "moderate": "evidence ≥ moderate",
        "strong": "strong evidence"}
GENES = {"all": "All genes", "cardiac": "Cardiac genes (heart-detected or cardiac panel)",
         "enriched": "Heart-enriched genes (HPA)", "known": "Panel / GenCC genes"}
KEY = ["genes", "segregation", "evidence", "max_af"]
SOURCE_COL = {"coding": ("Coding", "#2a78d6"), "noncoding": ("Non-coding", "#e07b39")}
# coding classes (report palette), then non-coding gene links (distinct colours)
CLASSES = [("LoF", "LoF", "#1F5F9E"), ("splicing", "Splicing", "#D0661C"),
           ("missense_inframe", "Missense / inframe", "#4E8A4A"), ("5UTR", "5′UTR", "#8565A8"),
           ("3UTR", "3′UTR", "#A47E93"), ("regulatory", "Regulatory (coding pipeline)", "#2B8C88"),
           ("other", "Other", "#a8a7a1"),
           ("promoter+scE2G", "NC: promoter + scE2G", "#7A4A1E"), ("promoter", "NC: promoter", "#B83A6E"),
           ("scE2G", "NC: scE2G element", "#D9A521"), ("proximity", "NC: within 10 kb", "#C9A3B6"),
           ("nearest", "NC: nearest gene", "#d4d2cb")]


def log(m):
    print(m, file=sys.stderr, flush=True)


def af_tag(x):
    return f"{x:g}".replace(".", "")


def combine(coding_dir, noncoding_dir):
    parts = []
    for src, d in (("coding", coding_dir), ("noncoding", noncoding_dir)):
        f = Path(d) / "gene_variant_list.tsv"
        if not f.exists():
            sys.exit(f"ERROR: {f} not found (run {'gene_variant_counts.py' if src == 'coding' else 'nc_gene_variant_counts.py'} first)")
        v = pd.read_csv(f, sep="\t", keep_default_na=False)
        v["max_af"] = v["max_af"].astype(float)
        v.insert(0, "source", src)
        parts.append(v)
        log(f"{src}: {len(v)} rows, {v['variant_id'].nunique()} variants, "
            f"{v.groupby(KEY).ngroups} combinations")
    V = pd.concat(parts, ignore_index=True)
    both = set(map(tuple, parts[0][KEY].drop_duplicates().values)) & set(map(tuple, parts[1][KEY].drop_duplicates().values))
    only = V.groupby(KEY).ngroups - len(both)
    if only:
        log(f"NOTE: {only} combinations exist in only one of the two inputs; kept with that one only")
    dup = V.duplicated(KEY + ["SYMBOL", "variant_id"])
    if dup.any():
        log(f"NOTE: {int(dup.sum())} variant-gene rows in both inputs; kept once (coding)")
        V = V[~dup]
    return V


def count(V):
    rows = []
    kmax = int(V["n_families"].max())
    for (gs, seg, ev, af), x in V.groupby(KEY, sort=False):
        for sym, g in x.groupby("SYMBOL"):
            fams = sorted(set(";".join(g["families"]).split(";")))
            r = {"genes": gs, "segregation": seg, "evidence": ev, "max_af": af, "SYMBOL": sym,
                 "n_variants": len(g), "n_coding": int((g["source"] == "coding").sum()),
                 "n_noncoding": int((g["source"] == "noncoding").sum()), "n_families": len(fams)}
            for k in range(1, kmax + 1):
                r[f"n_variants_in_{k}_families"] = int((g["n_families"] == k).sum())
            r["families"] = ";".join(fams)
            r["variants"] = "; ".join(f"{a} [{s}] {c} {b} [{f}]" for a, s, c, b, f in
                                      g.sort_values(["source", "n_families", "variant_id"], ascending=[True, False, True])
                                      [["variant_id", "source", "var_class", "change", "families"]].itertuples(index=False))
            rows.append(r)
    T = pd.DataFrame(rows).sort_values(KEY + ["n_variants", "n_families", "SYMBOL"],
                                       ascending=[True, True, True, False, False, False, True])
    kc = [c for c in T.columns if c.startswith("n_variants_in_")]
    return T.drop(columns=[c for c in kc if T[c].sum() == 0 and int(c.split("_")[3]) > 1])


def plot(T, V, out, top, min_variants, pdf):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, Patch
    ink, ink2, grid = "#0b0b0b", "#52514e", "#e1e0d9"
    ramp = ["#a6cbf5", "#3987e5", "#1c5cab", "#0d366b", "#06244a"]
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.edgecolor": grid, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False})
    exts = ("png", "pdf") if pdf else ("png",)
    T = T[T["n_variants"] >= min_variants]
    kcols = sorted([c for c in T.columns if c.startswith("n_variants_in_")], key=lambda c: int(c.split("_")[3]))
    rank = {c: i for i, (c, _, _) in enumerate(CLASSES)}
    ccol = {c: k for c, _, k in CLASSES}
    n = 0
    for (gs, seg, ev, af), t in T.groupby(KEY, sort=False):
        t = t.sort_values(["n_variants", "n_families", "SYMBOL"], ascending=[False, False, True]).head(top).iloc[::-1]
        y = list(range(len(t)))
        sub = (f"{GENES.get(gs, gs)}\n{SEG.get(seg, seg)} · {EVID.get(ev, ev)} (criteria of each pipeline) · "
               f"gnomAD AF < {af:g}")
        base = out / f"{gs}_{seg}_{ev}_af{af_tag(af)}"
        h = 0.24 * len(t) + 1.7

        # 1) unique variants per gene, coding / non-coding
        fig, ax = plt.subplots(figsize=(6.4, h))
        left = [0] * len(t)
        for src in ("coding", "noncoding"):
            vals = t[f"n_{src}"].values
            lab, col = SOURCE_COL[src]
            ax.barh(y, vals, left=left, height=0.72, color=col, edgecolor="white", linewidth=0.8, label=lab)
            left = [a + b for a, b in zip(left, vals)]
        for yi, nv in zip(y, t["n_variants"]):
            ax.text(nv, yi, f"  {nv}", va="center", fontsize=7, color=ink2)
        ax.set_yticks(y, t["SYMBOL"], fontsize=7.5)
        ax.set_xlabel("Unique variants in the cohort")
        ax.grid(axis="x", color=grid, lw=0.6); ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_xlim(0, max(left) * 1.12 + 0.5)
        ax.legend(frameon=False, fontsize=7.5, loc="lower right")
        ax.set_title(f"Top {len(t)} genes by number of variants (coding + non-coding)\n\n", loc="left", fontsize=11, color=ink)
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
        fig, ax = plt.subplots(figsize=(6.4, h))
        left = [0] * len(t)
        for (cs, lab), colr in zip(segs, ramp[:len(segs)] if len(segs) > 1 else ["#2a78d6"]):
            v = t[cs].sum(axis=1).values
            ax.barh(y, v, left=left, height=0.72, color=colr, edgecolor="white", linewidth=0.8, label=lab)
            left = [a + b for a, b in zip(left, v)]
        for yi, nv, nf in zip(y, t["n_variants"], t["n_families"]):
            ax.text(nv, yi, f"  {nf} fam.", va="center", fontsize=7, color=ink2)
        ax.set_yticks(y, t["SYMBOL"], fontsize=7.5)
        ax.set_xlabel("Unique variants in the cohort (coding + non-coding)\n(label: families with any variant in the gene)")
        ax.grid(axis="x", color=grid, lw=0.6); ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_xlim(0, max(left) * 1.15 + 0.5)
        ax.legend(title="Variant found in", title_fontsize=7.5, frameon=False, fontsize=7.5, loc="lower right")
        ax.set_title(f"Top {len(t)} genes: variants by number of families\n\n", loc="left", fontsize=11, color=ink)
        ax.text(0, 1.0, sub, transform=ax.transAxes, fontsize=8, color=ink2, va="bottom")
        fig.tight_layout()
        for ext in exts:
            fig.savefig(f"{base}_families.{ext}", dpi=300)
        plt.close(fig)

        # 3) one square per variant, coloured by class
        v = V[(V["genes"] == gs) & (V["segregation"] == seg) & (V["evidence"] == ev) & (V["max_af"] == af)]
        v = v.assign(_r=v["var_class"].map(rank).fillna(len(CLASSES)))
        maxn = int(t["n_variants"].max())
        w = min(13.0, max(6.4, 2.4 + 0.22 * maxn))
        fig, ax = plt.subplots(figsize=(w, 0.24 * len(t) + 2.6))
        for yi, sym in enumerate(t["SYMBOL"]):
            g = v[v["SYMBOL"] == sym].sort_values(["_r", "n_families"], ascending=[True, False])
            for x, r in enumerate(g.itertuples()):
                ax.add_patch(Rectangle((x + 0.06, yi - 0.38), 0.88, 0.76, color=ccol.get(r.var_class, "#a8a7a1"), lw=0))
                if r.n_families > 1:
                    ax.text(x + 0.5, yi, str(r.n_families), ha="center", va="center", fontsize=6.5, color="white",
                            fontweight="bold")
        ax.set_xlim(0, maxn + 0.3); ax.set_ylim(-0.7, len(t) - 0.3)
        ax.set_yticks(range(len(t)), t["SYMBOL"], fontsize=7.5)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_xlabel("Unique variants in the cohort\n(one square per variant; number inside = families carrying it, if > 1)")
        for sp in ("left", "top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis="y", length=0)
        shown = set(v[v["SYMBOL"].isin(t["SYMBOL"])]["var_class"])
        present = [c for c, _, _ in CLASSES if c in shown]
        ax.legend(handles=[Patch(color=ccol[c], label=lab) for c, lab, _ in CLASSES if c in present],
                  frameon=False, fontsize=7.5, ncol=min(len(present), 4), loc="lower left", bbox_to_anchor=(0, 1.0),
                  handlelength=1.0, columnspacing=1.0, borderaxespad=0.2)
        nrow = (len(present) + 3) // 4
        ax.set_title(f"Top {len(t)} genes: variants by class (coding + non-coding)", loc="left", fontsize=11, color=ink,
                     pad=40 + 13 * nrow)
        ax.annotate(sub, (0, 1), xycoords="axes fraction", xytext=(0, 10 + 13 * nrow), textcoords="offset points",
                    fontsize=8, color=ink2, va="bottom")
        fig.tight_layout()
        for ext in exts:
            fig.savefig(f"{base}_classes.{ext}", dpi=300)
        plt.close(fig)
        n += 3
    log(f"{n} figures ({' + '.join(exts)}; genes with >= {min_variants} variants) in {out}/")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--coding", help="--out-dir of gene_variant_counts.py (SNV pipeline)")
    ap.add_argument("--noncoding", help="--out-dir of nc_gene_variant_counts.py")
    ap.add_argument("--out-dir", default="combined_gene_counts")
    ap.add_argument("--top", type=int, default=30, help="genes per figure [30]")
    ap.add_argument("--min-variants", type=int, default=2, help="genes in the figures: at least this many unique variants [2]")
    ap.add_argument("--pdf", action="store_true", help="also write PDF figures (default: PNG only)")
    ap.add_argument("--replot", action="store_true", help="only redraw the figures from the combined tables in --out-dir")
    a = ap.parse_args()
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    if a.replot:
        V = pd.read_csv(out / "combined_variant_list.tsv", sep="\t", keep_default_na=False)
        T = pd.read_csv(out / "combined_gene_counts.tsv", sep="\t", keep_default_na=False)
        V["max_af"] = V["max_af"].astype(float); T["max_af"] = T["max_af"].astype(float)
    else:
        if not (a.coding and a.noncoding):
            ap.error("--coding and --noncoding are needed unless --replot")
        V = combine(a.coding, a.noncoding)
        T = count(V)
        V.to_csv(out / "combined_variant_list.tsv", sep="\t", index=False)
        T.to_csv(out / "combined_gene_counts.tsv", sep="\t", index=False)
        s = T.groupby(KEY).agg(genes_n=("SYMBOL", "size"), coding=("n_coding", "sum"), noncoding=("n_noncoding", "sum"),
                               genes_both=("SYMBOL", lambda x: int(((T.loc[x.index, "n_coding"] > 0) &
                                                                     (T.loc[x.index, "n_noncoding"] > 0)).sum())))
        print(s.to_string())
        log(f"Tables: {out}/combined_variant_list.tsv, {out}/combined_gene_counts.tsv")
    try:
        plot(T, V, out, a.top, a.min_variants, a.pdf)
    except ImportError:
        log("matplotlib not installed: tables written, no figures")


if __name__ == "__main__":
    main()
