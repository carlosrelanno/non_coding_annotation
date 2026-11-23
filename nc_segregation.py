#!/usr/bin/env python3
"""
Step 1 of the non-coding pipeline: per-family segregation.

Walks the annotated VCF of one family (<FAM>.nc.annot.vcf.gz from step 0b), counts carriers
and non-carriers among affected and unaffected members and applies the same loose cap as
the SNV pipeline. Writes one row per variant with the counts, the genotypes and the
non-coding annotations (region, promoter, ChromBPNet, scE2G, PromoterAI).

Usage:
  nc_segregation.py --family H558 --vcf H558.nc.annot.vcf.gz --samples S.tsv --out H558.nc.segregation.tsv.gz

Definitions (per variant and group), identical to snv_pipeline/segregation.py:
  carrier        carries the ALT allele and the genotype passes GQ and DP
  carrier_lowq   carries the ALT allele but fails GQ or DP
  noncarrier     homozygous reference and passes GQ and DP
  uncalled       homozygous reference failing GQ or DP, or no genotype
  n_discordant   n_affected_noncarrier + n_unaffected_carrier

Segregation cap (the only filter of this step):
  affected carriers (carrier + carrier_lowq) >= max(n_affected - k, min(floor, n_affected))
"""

import argparse
import gzip
import json
import re
import sys
import time
from pathlib import Path

AFFECTED_LABEL = "HCM"
UNAFFECTED_LABEL = "Control"
HOM_REF, HET, UNKNOWN, HOM_ALT = 0, 1, 2, 3

# INFO tags copied to the table (those missing from the VCF are reported and skipped)
INFO_TAGS = """
ATAC_PEAK E2G_GENE E2G_SET E2G_LINK PROX_UP PROX_DOWN PROX_E2G PROM_GENE PROM_LINK
N_FAM FAMILIES CBP_SCORED CBP_PRIO CBP_N_PRIO CBP_N_PRIO_CARDIAC
CBP_LOGFC_ANY CBP_JSD_ANY CBP_AAQ_ANY CBP_MODEL_ANY
CBP_LOGFC_CARDIAC CBP_JSD_CARDIAC CBP_AAQ_CARDIAC CBP_MODEL_CARDIAC
CBP_MAX_ABS_LOGFC CBP_PRIO_MODELS CBP_NEAREST
CBP_E2G_GENE CBP_E2G_FETAL CBP_E2G_CARDIOID CBP_E2G_HCA CBP_E2G_N_CELLTYPES
PAI_SCORED PAI_MIN PAI_MAX PAI_DETAIL
QD VQSLOD
""".split()

# VEP fields summarised per variant (maximum over the CSQ entries; first non-empty for text)
CSQ_NUM = ["gnomADv4_AF_grpmax_joint", "gnomADv4_AF_joint", "CADD_phred", "phyloP100way_vertebrate"]
CSQ_TXT = ["gnomADv4_grpmax_joint", "Existing_variation"]

COUNT_COLUMNS = [
    "n_affected", "n_affected_carrier", "n_affected_carrier_lowq", "n_affected_hom",
    "n_affected_noncarrier", "n_affected_uncalled",
    "n_unaffected", "n_unaffected_carrier", "n_unaffected_carrier_lowq", "n_unaffected_hom",
    "n_unaffected_noncarrier", "n_unaffected_uncalled",
    "n_discordant",
]


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def short_name(vcf_name):
    m = re.match(r"(Sample_s\d+)", vcf_name)
    return m.group(1) if m else vcf_name


def read_samples(path, family):
    roles = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for col in ("Family", "code_vcf", "Condition"):
            if col not in header:
                sys.exit(f"ERROR: column '{col}' missing from {path}")
        i_fam, i_code, i_cond = (header.index(c) for c in ("Family", "code_vcf", "Condition"))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_fam, i_code, i_cond) and f[i_fam] == family:
                roles[f[i_code]] = f[i_cond]
    if not roles:
        sys.exit(f"ERROR: family {family} not found in {path}")
    return roles


def gt_string(g):
    alleles = ["." if a < 0 else str(a) for a in g[:-1]]
    return ("|" if g[-1] else "/").join(alleles)


def fmt(x):
    if x is None:
        return ""
    if isinstance(x, bool):
        return "1" if x else "0"
    if isinstance(x, float):
        return f"{x:.4g}"
    if isinstance(x, (tuple, list)):
        return ",".join(fmt(v) for v in x)
    return str(x)


def to_float(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--family", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-affected-noncarrier", type=int, default=3, metavar="K")
    ap.add_argument("--min-affected-carriers", type=int, default=2)
    ap.add_argument("--min-gq", type=int, default=20)
    ap.add_argument("--min-dp", type=int, default=8)
    args = ap.parse_args()

    import numpy as np
    from cyvcf2 import VCF

    t0 = time.time()
    roles = read_samples(args.samples, args.family)
    vcf = VCF(args.vcf)
    missing = [s for s in roles if s not in vcf.samples]
    extra = [s for s in vcf.samples if s not in roles]
    if missing or extra:
        sys.exit(f"ERROR: samples do not match.\n  In the sample sheet but not in the VCF: {missing}\n"
                 f"  In the VCF but not in the sample sheet: {extra}")

    sample_role = []
    for s in vcf.samples:
        cond = roles[s]
        role = {AFFECTED_LABEL: "affected", UNAFFECTED_LABEL: "unaffected"}.get(cond, "excluded")
        sample_role.append({"sample": short_name(s), "vcf_name": s, "condition": cond, "role": role})
    aff = np.array([i for i, r in enumerate(sample_role) if r["role"] == "affected"], dtype=int)
    una = np.array([i for i, r in enumerate(sample_role) if r["role"] == "unaffected"], dtype=int)
    n_aff = len(aff)
    if n_aff == 0:
        sys.exit(f"ERROR: family {args.family} has no '{AFFECTED_LABEL}' samples")
    need = max(n_aff - args.max_affected_noncarrier, min(args.min_affected_carriers, n_aff))
    log(f"Family {args.family}: {n_aff} affected, {len(una)} unaffected; cap: >= {need} affected carriers "
        f"(k={args.max_affected_noncarrier}, floor={args.min_affected_carriers}); GQ>={args.min_gq}, DP>={args.min_dp}")
    for r in sample_role:
        log(f"  {r['sample']:<14} {r['condition']:<10} -> {r['role']}")

    hdr_info = {h.info().get("ID") for h in vcf.header_iter() if h["HeaderType"] == "INFO"}
    tags = [t for t in INFO_TAGS if t in hdr_info]
    absent = [t for t in INFO_TAGS if t not in hdr_info]
    if absent:
        log(f"WARNING: INFO tags not in the VCF, skipped: {absent}")
    flags = {h.info().get("ID") for h in vcf.header_iter()
             if h["HeaderType"] == "INFO" and h.info().get("Type") == "Flag"}

    csq_idx = {}
    if "CSQ" in hdr_info:
        names = vcf.get_header_type("CSQ")["Description"].split("Format: ")[1].strip('"').split("|")
        for i, n in enumerate(names):
            csq_idx.setdefault(n, i)
    csq_num = [f for f in CSQ_NUM if f in csq_idx]
    csq_txt = [f for f in CSQ_TXT if f in csq_idx]

    names = [r["sample"] for r in sample_role]
    header = (["variant_id", "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"] + COUNT_COLUMNS + tags
              + csq_num + csq_txt + [f"{n}_{x}" for n in names for x in ("GT", "AD", "GQ")])

    stats = {"records": 0, "skipped_star": 0, "variants_kept": 0}
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_name(out_path.name + ".tmp")
    with gzip.open(tmp, "wt", compresslevel=4) as out:
        out.write("\t".join(header) + "\n")
        for v in vcf:
            stats["records"] += 1
            alt = v.ALT[0] if v.ALT else "."
            if alt == "*":
                stats["skipped_star"] += 1
                continue
            gt = v.gt_types
            has_alt = (gt == HET) | (gt == HOM_ALT)
            if int(has_alt[aff].sum()) < need:
                continue
            good = (v.gt_quals >= args.min_gq) & (v.gt_depths >= args.min_dp)
            ref = gt == HOM_REF

            def counts(idx):
                n = len(idx)
                car = int((has_alt[idx] & good[idx]).sum())
                car_lq = int((has_alt[idx] & ~good[idx]).sum())
                hom = int((gt[idx] == HOM_ALT).sum())
                non = int((ref[idx] & good[idx]).sum())
                return [n, car, car_lq, hom, non, n - car - car_lq - non]

            ca, cu = counts(aff), counts(una)
            info = []
            for t in tags:
                x = v.INFO.get(t)
                info.append(("1" if x else "0") if t in flags else fmt(x))

            num_vals = {f: None for f in csq_num}
            txt_vals = {f: "" for f in csq_txt}
            csq = v.INFO.get("CSQ")
            if csq:
                for e in csq.split(","):
                    p = e.split("|")
                    for f in csq_num:
                        i = csq_idx[f]
                        for s in (p[i].split("&") if i < len(p) else []):
                            x = to_float(s)
                            if x is not None and (num_vals[f] is None or x > num_vals[f]):
                                num_vals[f] = x
                    for f in csq_txt:
                        i = csq_idx[f]
                        if not txt_vals[f] and i < len(p) and p[i]:
                            txt_vals[f] = p[i]

            geno = v.genotypes
            rd, ad, gq = v.gt_ref_depths, v.gt_alt_depths, v.gt_quals
            per_sample = []
            for i in range(len(names)):
                per_sample += [gt_string(geno[i]),
                               f"{rd[i]},{ad[i]}" if rd[i] >= 0 and ad[i] >= 0 else "",
                               str(int(gq[i])) if gq[i] >= 0 else ""]
            row = ([f"{v.CHROM}:{v.POS}:{v.REF}:{alt}", v.CHROM, str(v.POS), v.ID or ".", v.REF, alt,
                    fmt(v.QUAL), v.FILTER or "PASS"] + [str(x) for x in ca + cu + [ca[4] + cu[1]]]
                   + info + [fmt(num_vals[f]) for f in csq_num] + [txt_vals[f] for f in csq_txt] + per_sample)
            out.write("\t".join(row) + "\n")
            stats["variants_kept"] += 1
    tmp.rename(out_path)

    meta = {"family": args.family, "vcf": str(args.vcf), "samples_file": str(args.samples),
            "params": {"max_affected_noncarrier": args.max_affected_noncarrier,
                       "min_affected_carriers": args.min_affected_carriers,
                       "min_affected_carriers_applied": need, "min_gq": args.min_gq, "min_dp": args.min_dp},
            "samples": sample_role, "info_tags": tags, "csq_fields": csq_num + csq_txt, "stats": stats,
            "runtime_s": round(time.time() - t0, 1)}
    Path(str(out_path).replace(".tsv.gz", "") + ".meta.json").write_text(json.dumps(meta, indent=2))
    log(f"Done: {stats['variants_kept']} of {stats['records']} variants pass the cap in {meta['runtime_s']} s -> {out_path}")


if __name__ == "__main__":
    main()
