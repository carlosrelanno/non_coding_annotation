#!/usr/bin/env python3
"""
Per-variant summary of the ChromBPNet + Fi-NeMo REF/ALT motif calls, for the non-coding pipeline.

Input (results folder of the Fi-NeMo run, see claude/finemo_ref_alt_results_handoff.md):
  hits_long.tsv.gz              one row per Fi-NeMo hit (model, allele, motif_family, coefficient, ...)
  variant_summary_wide.tsv.gz   one row per evaluated variant (to know which variants were scored)

For every variant x model x motif family (hits that contain the variant base, strict_overlap = True) it
takes the largest hit_coefficient in REF and in ALT (and the hit_correlation of that hit) and calls:
  lost          REF hit, no ALT hit
  weakened      both, log2(ALT/REF) <= -MIN_LOG2
  gained        ALT hit with correlation >= GAIN_MIN_CORR and no REF hit
  strengthened  both, log2(ALT/REF) >= +MIN_LOG2 and ALT correlation >= GAIN_MIN_CORR
  stable        anything else (also low-correlation ALT-only hits)

Output (one row per evaluated variant; empty values for variants without hits):
  variant_id
  FINEMO_TESTED          yes (scored by >= 1 model)
  FINEMO_CHANGE          loss | gain | loss+gain | none
  FINEMO_N_LOSS_MODELS   models with a lost or weakened motif
  FINEMO_N_GAIN_MODELS   models with a gained or strengthened motif
  FINEMO_LOST            motif families lost/weakened, most models first
  FINEMO_GAINED          motif families gained/strengthened, most models first
  FINEMO_DETAIL          family|model:status:ref_coef:alt_coef:alt_corr,model:...;family|...
                         (every family with a hit in REF or ALT, stable ones included)

Usage (on Sherlock, where the results are):
  python3 finemo_summarize.py --results-dir /oak/.../finemo_ref_alt/results --out finemo_variant_annot.tsv.gz
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def log(m):
    print(m, file=sys.stderr, flush=True)


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--results-dir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--min-log2", type=float, default=1.0, help="|log2(ALT/REF)| for weakened / strengthened [1]")
ap.add_argument("--gain-min-corr", type=float, default=0.8, help="min ALT hit correlation for a gain [0.8]")
ap.add_argument("--chunksize", type=int, default=2_000_000)
a = ap.parse_args()
res = Path(a.results_dir)

# ---- 1) max coefficient per variant x model x family x allele (chunked; max is associative)
use = ["model", "source", "variant_id", "allele", "motif_family", "cardioid_cluster_95", "strict_overlap",
       "hit_coefficient", "hit_correlation"]
K = ["variant_id", "model", "motif_family", "cardioid_cluster_95", "allele"]
parts, n = [], 0
for ch in pd.read_csv(res / "hits_long.tsv.gz", sep="\t", usecols=use, chunksize=a.chunksize,
                      dtype={"model": "category", "variant_id": "string", "allele": "category", "motif_family": "category",
                             "cardioid_cluster_95": "category", "source": "category", "strict_overlap": "string"}):
    n += len(ch)
    ch = ch[ch.strict_overlap.str.lower().isin(["true", "1"])]
    ch = ch.sort_values("hit_coefficient", ascending=False).drop_duplicates(K)
    parts.append(ch.drop(columns="strict_overlap"))
    log(f"  {n:,} hits read")
h = pd.concat(parts, ignore_index=True)
for c in ("model", "source", "motif_family", "cardioid_cluster_95"):
    h[c] = h[c].astype(str)
# HLHS hits without a cardioid family name (combined_cluster#N): use the Ci family that shares their
# cardioid_cluster_95 key, so the same motif is grouped across both sources
ci = h[(h.source != "HLHS") & ~h.motif_family.str.startswith("combined_cluster")]
fam_of = ci.groupby("cardioid_cluster_95").motif_family.agg(lambda x: x.value_counts().index[0])
fam_of = fam_of[~fam_of.index.str.startswith("combined_cluster") & (fam_of.index != "nan")]
un = h.motif_family.str.startswith("combined_cluster")
h.loc[un, "motif_family"] = h.loc[un, "cardioid_cluster_95"].map(fam_of).fillna(h.loc[un, "motif_family"])
log(f"{int(un.sum()):,} unnamed HLHS hits, {int((un & ~h.motif_family.str.startswith('combined_cluster')).sum()):,} renamed via cardioid_cluster_95")
h = h.sort_values("hit_coefficient", ascending=False).drop_duplicates(["variant_id", "model", "motif_family", "allele"])
for c in ("model", "motif_family"):
    h[c] = h[c].astype(str).str.replace(r"[|;,:]", "_", regex=True)
log(f"{len(h):,} variant x model x family x allele maxima")

ref = h[h.allele.astype(str) == "ref"].set_index(["variant_id", "model", "motif_family"])
alt = h[h.allele.astype(str) == "alt"].set_index(["variant_id", "model", "motif_family"])
t = ref[["hit_coefficient"]].rename(columns={"hit_coefficient": "ref"}).join(
    alt[["hit_coefficient", "hit_correlation"]].rename(columns={"hit_coefficient": "alt", "hit_correlation": "alt_corr"}),
    how="outer").reset_index()
del h, ref, alt
r, al, cr = t.ref.to_numpy(float), t.alt.to_numpy(float), t.alt_corr.to_numpy(float)
hasr, hasa = ~np.isnan(r) & (r > 0), ~np.isnan(al) & (al > 0)
with np.errstate(all="ignore"):
    l2 = np.log2(al / r)
okc = cr >= a.gain_min_corr
t["status"] = np.select(
    [hasr & ~hasa, hasr & hasa & (l2 <= -a.min_log2), ~hasr & hasa & okc, hasr & hasa & (l2 >= a.min_log2) & okc],
    ["lost", "weakened", "gained", "strengthened"], "stable")
log("calls: " + ", ".join(f"{k} {v:,}" for k, v in t.status.value_counts().items()))

# ---- 2) per variant
t["loss"] = t.status.isin(["lost", "weakened"])
t["gain"] = t.status.isin(["gained", "strengthened"])
fmt = lambda x: "" if x != x else f"{x:.3g}"
t["entry"] = (t.model + ":" + t.status + ":" + t.ref.map(fmt) + ":" + t.alt.map(fmt) + ":" + t.alt_corr.map(fmt))

keys = ["variant_id", "motif_family"]
nl = t[t.loss].groupby("variant_id").model.nunique()
ng = t[t.gain].groupby("variant_id").model.nunique()

def fam_list(flag):
    s = t[t[flag]].groupby(keys).model.nunique().rename("k").reset_index()
    s = s.sort_values(["variant_id", "k"], ascending=[True, False])
    return s.groupby("variant_id").motif_family.agg(",".join)

g = t.groupby(keys).agg(nm=("model", "nunique"), lo=("loss", "sum"), ga=("gain", "sum"), e=("entry", ",".join)).reset_index()
g = g.sort_values(["variant_id", "lo", "ga", "nm"], ascending=[True, False, False, False])
g["s"] = g.motif_family + "|" + g.e
out = pd.DataFrame({"FINEMO_DETAIL": g.groupby("variant_id").s.agg(";".join)})
out["FINEMO_N_LOSS_MODELS"] = nl.reindex(out.index).fillna(0).astype(int)
out["FINEMO_N_GAIN_MODELS"] = ng.reindex(out.index).fillna(0).astype(int)
out["FINEMO_LOST"] = fam_list("loss").reindex(out.index).fillna("")
out["FINEMO_GAINED"] = fam_list("gain").reindex(out.index).fillna("")
L, G = out.FINEMO_N_LOSS_MODELS > 0, out.FINEMO_N_GAIN_MODELS > 0
out["FINEMO_CHANGE"] = np.select([L & G, L, G], ["loss+gain", "loss", "gain"], "none")
out = out.reset_index()[["variant_id", "FINEMO_CHANGE", "FINEMO_N_LOSS_MODELS", "FINEMO_N_GAIN_MODELS",
                         "FINEMO_LOST", "FINEMO_GAINED", "FINEMO_DETAIL"]]

# ---- 3) every scored variant (with or without hits)
wide = pd.read_csv(res / "variant_summary_wide.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
mcols = [c for c in wide.columns if c.endswith("__ref") or c.endswith("__alt")]
scored = (wide[mcols] != "NA").any(axis=1)
allv = pd.DataFrame({"variant_id": wide.loc[scored, "variant_id"].values, "FINEMO_TESTED": "yes"})
out = allv.merge(out, on="variant_id", how="left")
out["FINEMO_CHANGE"] = out.FINEMO_CHANGE.fillna("none")
for c in ("FINEMO_N_LOSS_MODELS", "FINEMO_N_GAIN_MODELS"):
    out[c] = out[c].fillna(0).astype(int)
out = out.fillna("")
out.to_csv(a.out, sep="\t", index=False, compression="gzip")
log(f"{len(out):,} scored variants -> {a.out}; change: " +
    ", ".join(f"{k} {v:,}" for k, v in out.FINEMO_CHANGE.value_counts().items()))
