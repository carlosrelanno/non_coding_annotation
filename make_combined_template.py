#!/usr/bin/env python3
"""Build combined_report_template.html (coding + non-coding variants in one table) from the SNV report
template (snv_report_template.html), so the combined report keeps every feature of the SNV report.

Usage: python3 make_combined_template.py $SNV_PIPE_DIR/snv_report_template.html combined_report_template.html

Rerun it whenever the SNV template changes. It stops with an error if a piece it replaces is no longer found.
Rows carry source = "coding" or "noncoding"; non-coding rows have var_class = their gene link
(promoter, scE2G, promoter+scE2G, proximity, nearest).
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
with open(src) as fh:
    s = fh.read()


def rep(old, new, count=1):
    global s
    n = s.count(old)
    if n != count:
        sys.exit(f"pattern found {n} times (expected {count}): {old[:90]!r}")
    s = s.replace(old, new)


# ---- classes: coding, then non-coding gene links
rep('''const CLASS = {"LoF":"LoF","splicing":"Splicing","missense_inframe":"Missense / inframe","5UTR":"5′UTR","3UTR":"3′UTR","regulatory":"Regulatory","other":"Other (intronic, synonymous…)"};
const CLASS_ORDER = ["LoF","splicing","missense_inframe","5UTR","3UTR","regulatory","other"];''',
'''const CLASS = {"LoF":"LoF","splicing":"Splicing","missense_inframe":"Missense / inframe","5UTR":"5′UTR","3UTR":"3′UTR","regulatory":"Regulatory (VEP)","other":"Other (intronic, synonymous…)",
  "promoter+scE2G":"Promoter + scE2G","promoter":"Promoter","scE2G":"scE2G element","proximity":"Within 10 kb","nearest":"Nearest gene only"};
const CLASS_ORDER = ["LoF","splicing","missense_inframe","5UTR","3UTR","regulatory","other","promoter+scE2G","promoter","scE2G","proximity","nearest"];
const NC_CLASSES = new Set(["promoter+scE2G","promoter","scE2G","proximity","nearest"]);
const isNC = r => r.source === "noncoding";''')
rep('''const CLASS_COL = {"LoF":"var(--c-lof)","splicing":"var(--c-spl)","missense_inframe":"var(--c-mis)","5UTR":"var(--c-u5)","3UTR":"var(--c-u3)","regulatory":"var(--c-reg)","other":"var(--faint)"};''',
    '''const CLASS_COL = {"LoF":"var(--c-lof)","splicing":"var(--c-spl)","missense_inframe":"var(--c-mis)","5UTR":"var(--c-u5)","3UTR":"var(--c-u3)","regulatory":"var(--c-reg)","other":"var(--faint)",
  "promoter+scE2G":"#7A4A1E","promoter":"#B83A6E","scE2G":"#D9A521","proximity":"#C9A3B6","nearest":"#bdbbb4"};''')

rep('>SNVs and indels · family</div>', '>Coding and non-coding variants · family</div>')
rep('const RKEY = "snvreview:"', 'const RKEY = "combinedreview:"')

# ---- toolbar: source filter and "genes with both"
rep('''<select id="fclass" aria-label="Variant class"><option value="">All classes</option></select>''',
    '''<select id="fsrc" aria-label="Variant type"><option value="">Coding + non-coding</option><option value="coding">Coding only</option><option value="noncoding">Non-coding only</option></select>
      <select id="fclass" aria-label="Variant class"><option value="">All classes</option></select>
      <label class="chk"><input type="checkbox" id="fboth"> genes with coding and non-coding</label>''')
rep('''  if (fh === "enriched") rs = rs.filter(r => truthy(r.heart_enriched));''',
    '''  if (fh === "enriched") rs = rs.filter(r => truthy(r.heart_enriched));
  const fsrc = $("#fsrc").value;
  if (fsrc) rs = rs.filter(r => r.source === fsrc);
  if ($("#fboth").checked) {
    const kinds = {};
    rs.forEach(r => { if (r.SYMBOL) (kinds[r.SYMBOL] = kinds[r.SYMBOL] || new Set()).add(r.source); });
    rs = rs.filter(r => kinds[r.SYMBOL] && kinds[r.SYMBOL].size > 1);
  }''')
rep('''["#q","#fknown","#fmaf","#fseg","#fheart","#funa","#frev","#fmendel"].forEach''',
    '''["#q","#fsrc","#fboth","#fknown","#fmaf","#fseg","#fheart","#funa","#frev","#fmendel"].forEach''')
rep('''if (q) rs = rs.filter(r => [r.variant_id, r.SYMBOL, r.HGVSc, r.HGVSp, r.Consequence, r.Existing_variation, r.var_evidence].join(" ").toLowerCase().includes(q));''',
    '''if (q) rs = rs.filter(r => [r.variant_id, r.SYMBOL, r.HGVSc, r.HGVSp, r.Consequence, r.Existing_variation, r.var_evidence,
                               r.gene_links, r.CBP_PRIO_MODELS, r.gene_e2g_links, r.PAI_DETAIL].join(" ").toLowerCase().includes(q));''')

# ---- matrix: hide empty rare classes, line between coding and non-coding
rep('''    if (c === "other" && !tot.size) return "";
    return `<tr><th class="rl">''',
    '''    if (!tot.size && ["other","regulatory","proximity","nearest"].includes(c)) return "";
    return `<tr${c === "promoter+scE2G" ? ' class="ncfirst"' : ""}><th class="rl">''')
rep('</style>', '''tr.ncfirst th, tr.ncfirst td{border-top:2px solid var(--line)}
details.dd summary{cursor:pointer;color:var(--accent)}
details.dd ul{margin:4px 0 0;padding-left:16px;max-height:240px;overflow:auto}
details.dd li{margin:1px 0}
.srcnote{font-size:11px;color:var(--muted)}
.ftabs{display:flex;gap:4px;margin:0 0 12px;border-bottom:1px solid var(--line)}
.ftab{font:inherit;font-size:13px;background:none;border:0;border-bottom:2px solid transparent;padding:6px 10px;color:var(--muted);cursor:pointer;margin-bottom:-1px}
.ftab[aria-selected="true"]{color:var(--fg);border-bottom-color:var(--accent);font-weight:600}
</style>''')

# ---- table columns
rep('["class","Consequence",', '["class","Class",')
rep('''<span class="hgvs" title="${esc(r.HGVSp || r.HGVSc || r.Consequence)}">${esc(hgvsShort(r))}</span>`''',
    '''<span class="hgvs" title="${esc(isNC(r) ? (r.gene_e2g_links || r.gene_links || "") : (r.HGVSp || r.HGVSc || r.Consequence))}">${esc(isNC(r) ? linkNote(r) : hgvsShort(r))}</span>`''')
rep('''  ["aff","Affected",''', '''  ["pred","Predictors", r => predCell(r), r => predSort(r), "num"],
  ["aff","Affected",''')
rep('''function hgvsShort(r){
  const p''', '''const nE2G = r => new Set((r.gene_e2g_links || "").split(";").filter(Boolean).map(x => x.split(":").pop())).size;
function linkNote(r){
  const o = (r.gene_links || "").split(",").filter(l => l && !r.var_class.split("+").includes(l)).map(l => (CLASS[l] || l).toLowerCase());
  const n = nE2G(r);
  return [n ? `${n} cell type${n > 1 ? "s" : ""}` : "", o.length ? "also " + o.join(", ") : ""].filter(Boolean).join(" · ");
}
const fmt2 = v => (v >= 0 ? "+" : "") + (+v).toFixed(2);
function predSort(r){
  if (isNC(r)) return Math.max(Math.abs(+r.PAI_gene_score || 0), Math.abs(+r.CBP_LOGFC_CARDIAC || 0));
  return Math.max(+r.REVEL || 0, +(String(r.am_pathogenicity || "").split("&")[0]) || 0, +r.max_SpliceAI || 0);
}
function predCell(r){
  const p = [], it = (lab, v, t) => p.push(`<div title="${esc(t)}"><span class="faint">${lab}</span> ${esc(v)}</div>`);
  if (isNC(r)) {
    if (r.PAI_gene_score !== undefined) it("PAI", fmt2(r.PAI_gene_score), "PromoterAI score of this gene (max |score| over strands)");
    if (r.CBP_LOGFC_CARDIAC !== undefined) it("CBP", `${fmt2(r.CBP_LOGFC_CARDIAC)} ${r.CBP_N_PRIO_CARDIAC || 0}/${r.CBP_N_PRIO || 0}`,
        `ChromBPNet logFC in ${r.CBP_MODEL_CARDIAC || ""}; prioritized by ${r.CBP_N_PRIO_CARDIAC || 0} cardiac of ${r.CBP_N_PRIO || 0} models`);
    else if (r.CBP_LOGFC_ANY !== undefined) it("CBP", fmt2(r.CBP_LOGFC_ANY) + " (non-cardiac)", r.CBP_MODEL_ANY || "");
  } else {
    if (r.REVEL) it("REVEL", (+r.REVEL).toFixed(2), "REVEL");
    if (r.am_pathogenicity) it("AM", (+String(r.am_pathogenicity).split("&")[0]).toFixed(2), "AlphaMissense " + (r.am_class || ""));
    if (r.max_SpliceAI && +r.max_SpliceAI >= 0.1) it("SpliceAI", (+r.max_SpliceAI).toFixed(2), "max SpliceAI delta score");
  }
  return p.join("") || `<span class="faint">—</span>`;
}
function hgvsShort(r){
  if (isNC(r)) return CLASS[r.var_class] || r.var_class || "";
  const p''')
rep('''  return c || r.Consequence.replace(/_variant/g,"").replace(/&/g,", ");''',
    '''  return c || (r.Consequence || "").replace(/_variant/g,"").replace(/&/g,", ");''')

# ---- flags
rep('''  if (truthy(r.predictors_disagree)) f.push''',
    '''  if (isNC(r)) {
    if (r.predictors_agree === "no") f.push(["soft", "predictors disagree", `PromoterAI ${r.PAI_gene_score || "–"} vs ChromBPNet logFC ${r.CBP_logfc_level_set || "–"}`]);
    if (Math.abs((r.REF || "").length - (r.ALT || "").length) > 10) f.push(["soft", "long indel", "ChromBPNet scores of long indels are less reliable"]);
    if (+r.N_FAM >= 4) f.push(["soft", `${r.N_FAM} families`, "Carried by members of " + (r.FAMILIES || "").replace(/,/g, ", ")]);
    else if (+r.N_FAM >= 2) f.push(["", `${r.N_FAM} families`, (r.FAMILIES || "").replace(/,/g, ", ")]);
  }
  if (r.also_in) f.push(["", "also " + r.also_in, "The same variant is also a " + r.also_in + " candidate (other row)"]);
  if (!isNC(r) && truthy(r.predictors_disagree)) f.push''')

# ---- detail: kv values may be HTML ({html}); non-coding rows get their own variant blocks
rep('''.map(([k,v]) => `<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join("");''',
    '''.map(([k,v]) => `<dt>${esc(k)}</dt><dd>${v && v.html ? v.html : esc(v)}</dd>`).join("");''')
rep('''  const left = kvBlock("Variant", [''', '''  const left = (isNC(r) ? ncBlocks(r) : kvBlock("Variant", [''')
rep(''']) + kvBlock("Family", [''', '''])) + kvBlock("Family", [''')
rep('''function detail(r){''', '''function ncBlocks(r){
  const drop = (items, label) => items.length ? {html: `<details class="dd"><summary>${esc(label)}</summary><ul>${items.map(x => `<li>${esc(x)}</li>`).join("")}</ul></details>`} : "";
  const SETN = {scE2G_fetal: "Fetal heart", scE2G_cardioid: "Cardioid"};
  const e2g = (r.gene_e2g_links || "").split(";").filter(Boolean).map(x => { const i = x.indexOf(":"); return i < 0 ? ["", x] : [x.slice(0, i), x.slice(i + 1)]; })
      .sort((a, b) => a[0].localeCompare(b[0]) || a[1].localeCompare(b[1], undefined, {numeric: true}));
  const bySet = {}; e2g.forEach(([st]) => bySet[st] = (bySet[st] || 0) + 1);
  const mods = (r.CBP_PRIO_MODELS || "").split(",").filter(Boolean).map(x => { const i = x.lastIndexOf(":"); return `${x.slice(0, i)}  ${fmt2(x.slice(i + 1))}`; });
  const eg = (r.CBP_E2G_GENE || "").split(",").filter(Boolean);
  return kvBlock("Variant (non-coding)", [
      ["Locus", `${r.CHROM}:${fmtInt(r.POS)} ${r.REF}>${r.ALT}`], ["ID", r.Existing_variation], ["Site filter", r.FILTER], ["QUAL", r.QUAL],
      ["Evidence", `${LEVEL[lvl(r)]} · ${r.var_evidence || "no predictor"}`],
      ["gnomAD v4 AF (grpmax)", r.MAF === undefined || +r.MAF === 0 ? "absent" : fmtAF(+r.MAF) + (r.gnomADv4_grpmax_joint ? " · " + r.gnomADv4_grpmax_joint : "")],
      ["Families in the cohort", r.N_FAM ? `${r.N_FAM} · ${(r.FAMILIES || "").replace(/,/g, ", ")}` : ""],
      ["CADD / phyloP 100way", [r.CADD_phred, r.phyloP100way_vertebrate].map(v => v || "–").join(" / ")],
    ]) + kvBlock("Link to " + (r.SYMBOL || "the gene"), [
      ["Link types", (r.gene_links || "").split(",").map(l => CLASS[l] || l).join(", ")],
      ["scE2G links", drop(e2g.map(([st, ct]) => `${SETN[st] || st} · ${ct}`), `${e2g.length} cell type${e2g.length === 1 ? "" : "s"} (` +
          Object.entries(bySet).map(([st, n]) => `${(SETN[st] || st).toLowerCase()} ${n}`).join(", ") + ")")],
      ["Promoter (gene:strand)", r.PROM_LINK],
      ["Within 10 kb", [r.PROX_UP && "upstream of " + r.PROX_UP, r.PROX_DOWN && "downstream of " + r.PROX_DOWN].filter(Boolean).join("; ")],
      ["Nearest genes", r.CBP_NEAREST], ["ATAC peak (LV consensus)", r.ATAC_PEAK === "1" ? "yes" : ""],
    ]) + kvBlock("PromoterAI", [
      ["Score for this gene", r.PAI_gene_score !== undefined ? `${fmt2(r.PAI_gene_score)} (${r.PAI_level})` : ""],
      ["All genes (gene:strand:score)", (r.PAI_DETAIL || "").replace(/,/g, ", ")],
    ]) + kvBlock("ChromBPNet", [
      ["Level", r.CBP_level && r.CBP_level !== "none" ? `${r.CBP_level} (from ${r.CBP_model_level_set}, logFC ${fmt2(r.CBP_logfc_level_set)})` : ""],
      ["Models prioritizing it", r.CBP_N_PRIO !== undefined ? `${r.CBP_N_PRIO} of all, ${r.CBP_N_PRIO_CARDIAC} cardiac` : ""],
      ["Top cardiac model", r.CBP_MODEL_CARDIAC ? `${r.CBP_MODEL_CARDIAC} · logFC ${fmt2(r.CBP_LOGFC_CARDIAC)}` : ""],
      ["Top model (any)", r.CBP_MODEL_ANY ? `${r.CBP_MODEL_ANY} · logFC ${fmt2(r.CBP_LOGFC_ANY)} · JSD ${r.CBP_JSD_ANY || "–"} · active allele quantile ${r.CBP_AAQ_ANY || "–"}` : ""],
      ["Prioritizing models", drop(mods, `${mods.length} models (${r.CBP_N_PRIO_CARDIAC || 0} cardiac), by |logFC|`)],
      ["scE2G genes of the element", drop(eg, `${eg.length} gene${eg.length === 1 ? "" : "s"}`)],
    ]);
}
function detail(r){''')
# same variant other gene / same gene other variants (any type)
rep('''  const oth = others.length ? `<div class="others">Same variant, other gene: ${others.map(o => `<a data-open="${esc(o.uid)}">${esc(o.SYMBOL)} (${esc(CLASS[o.var_class])}, ${LEVEL[lvl(o)].toLowerCase()})</a>`).join(", ")}</div>` : "";''',
    '''  const sameGene = r.SYMBOL ? (inHcm(r) ? HCM : D.rows).filter(o => o.SYMBOL === r.SYMBOL && o.variant_id !== r.variant_id) : [];
  const oth = (others.length ? `<div class="others">Same variant, other gene: ${others.map(o => `<a data-open="${esc(o.uid)}">${esc(o.SYMBOL)} (${esc(CLASS[o.var_class])}, ${LEVEL[lvl(o)].toLowerCase()})</a>`).join(", ")}</div>` : "")
    + (sameGene.length ? `<div class="others">Same gene, other variants: ${sameGene.map(o => `<a data-open="${esc(o.uid)}">${esc(varLabel(o))} (${esc(CLASS[o.var_class])}, ${LEVEL[lvl(o)].toLowerCase()})</a>`).join(", ")}</div>` : "");''')

# ---- links: non-coding rows also get TF-binding / regulation links
rep('''  L.push(["UCSC", `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.CHROM}:${Math.max(1, +r.POS - 50)}-${+r.POS + 50}`]);''',
    '''  L.push(["UCSC", `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.CHROM}:${Math.max(1, +r.POS - 50)}-${+r.POS + 50}`]);
  if (isNC(r)) {
    const REFSEQ = {"1":"NC_000001.11","2":"NC_000002.12","3":"NC_000003.12","4":"NC_000004.12","5":"NC_000005.10","6":"NC_000006.12",
      "7":"NC_000007.14","8":"NC_000008.11","9":"NC_000009.12","10":"NC_000010.11","11":"NC_000011.10","12":"NC_000012.12",
      "13":"NC_000013.11","14":"NC_000014.9","15":"NC_000015.10","16":"NC_000016.10","17":"NC_000017.11","18":"NC_000018.10",
      "19":"NC_000019.10","20":"NC_000020.11","21":"NC_000021.9","22":"NC_000022.11","X":"NC_000023.11","Y":"NC_000024.10"};
    const acc = REFSEQ[r.CHROM.replace("chr","")];
    if (acc) L.push(["RegulomeDB", `https://regulomedb.org/search?regions=${acc}:${+r.POS - 1}:${r.REF}:${r.ALT}&genome=GRCh38`]);
    L.push(["UCSC + JASPAR TFBS", `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.CHROM}:${Math.max(1, +r.POS - 25)}-${+r.POS + 25}&hubUrl=${encodeURIComponent("https://mencius-pub.uio.no/JASPAR/JASPAR_familial_binding_sites/2026/hub.txt")}`]);
    L.push(["Ensembl regulation", `https://www.ensembl.org/Homo_sapiens/Location/View?r=${r.CHROM.replace("chr","")}:${Math.max(1, +r.POS - 50)}-${+r.POS + 50}`]);
  }''')

# ---- plot: non-coding points are diamonds
rep('''    o.push(p.star ? `<path d="${starPath(p.px, p.py, p.rad * 1.45)}" ${attrs}><title>${esc(tip)}</title></path>`
                  : `<circle''', '''    const dia = (x, y, R) => `M${x},${y - R}L${x + R},${y}L${x},${y + R}L${x - R},${y}Z`;
    o.push(p.star ? `<path d="${starPath(p.px, p.py, p.rad * 1.45)}" ${attrs}><title>${esc(tip)}</title></path>`
                  : isNC(r) ? `<path d="${dia(p.px, p.py, p.rad * 1.3)}" ${attrs}><title>${esc(tip)}</title></path>`
                  : `<circle''')

# ---- tiles: split coding / non-coding
rep('''    [fmtInt(uniq(pass)), `PASS candidates, all affected carriers, AF < ${DEFAF}`''',
    '''    [fmtInt(uniq(pass)), `PASS candidates, all affected carriers, AF < ${DEFAF} (${uniq(pass.filter(r => !isNC(r)))} coding · ${uniq(pass.filter(isNC))} non-coding)`''')

# ---- funnel: one per pipeline
rep('''  $("#funnel").innerHTML = steps.map(''', '''  const NCLAB = {"variants": "Pass the segregation cap (annotated non-coding VCF)", "not_LowQual": "Not LowQual",
    "segregation": FUNNEL_LAB.segregation, "unaffected_carriers": FUNNEL_LAB.unaffected_carriers, "frequency": FUNNEL_LAB.frequency,
    "with_target_gene": "Linked to a gene (promoter, scE2G, within 10 kb or nearest)", "heart_expression": "Gene detected in heart (or in a cardiac panel)",
    "min_level": "Variant evidence ≥ supporting (PromoterAI or ChromBPNet)"};
  const nsteps = Object.entries(D.funnel_nc || {}).filter(([k]) => k !== "not_LowQual");
  const ncHtml = nsteps.length ? `<div class="fpane" data-pane="nc" hidden>` + nsteps.map(([k,n]) => `<div class="row">
      <div><div class="lab">${esc(NCLAB[k] || k)}</div><div class="bar" style="width:${w(+n)}%"></div></div>
      <div class="n">${fmtInt(n)}</div></div>`).join("")
      + `<div class="note">Distinct variants left after each filter and all above it. The first rows come from the segregation step, which reads the annotated non-coding VCF (only variants with a ChromBPNet or PromoterAI score). Bar lengths on a log scale.</div></div>` : "";
  const ftabs = `<div class="ftabs" role="tablist"><button class="ftab" role="tab" data-pane="c" aria-selected="true">Coding</button>`
    + (nsteps.length ? `<button class="ftab" role="tab" data-pane="nc" aria-selected="false">Non-coding</button>` : "") + `</div>`;
  $("#funnel").innerHTML = ftabs + `<div class="fpane" data-pane="c">` + steps.map(''')
rep('''frequency is applied afterwards. Bar lengths on a log scale.</div>`;''',
    '''frequency is applied afterwards. Bar lengths on a log scale.</div></div>` + ncHtml;
  $("#funnel").addEventListener("click", e => {
    const b = e.target.closest(".ftab"); if (!b) return;
    $("#funnel").querySelectorAll(".ftab").forEach(x => x.setAttribute("aria-selected", x === b));
    $("#funnel").querySelectorAll(".fpane").forEach(p => p.hidden = p.dataset.pane !== b.dataset.pane);
  });
  if (D.params_nc) $("#params").insertAdjacentHTML("afterend", `<table>${Object.entries(D.params_nc).map(([k,v]) => `<tr><td>non-coding: ${esc(k)}</td><td class="mono">${esc(v)}</td></tr>`).join("")}</table>`);''')

rep('''    ? "Ordered by variant evidence, gene evidence, plausibility and frequency. One row per variant and gene. Click a row for genotypes, annotation and the pedigree."''',
    '''    ? "Coding and non-coding candidates together (the class says which). Ordered by variant evidence, gene evidence, plausibility and frequency. One row per variant and gene. Click a row for genotypes, annotation and the pedigree."''')

# ---- cardioid TF motifs, row counters (shared with the non-coding report)
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import add_motif_features
s = add_motif_features.patch(s)

with open(dst, "w") as fh:
    fh.write(s)
print("ok", len(s))
