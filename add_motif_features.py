#!/usr/bin/env python3
"""Add the cardioid TF motif features and the row counters to a report template.

Works on nc_report_template.html (non-coding report) and combined_report_template.html (coding + non-coding).
  python3 add_motif_features.py nc_report_template.html            # patches the file in place
  python3 add_motif_features.py in.html out.html
make_combined_template.py calls patch() itself; after regenerating nc_report_template.html with
make_nc_template.py, run this script on it again. Running it twice on the same file does nothing.

Adds:
  * "Cardioid TF motifs" block in the variant detail: motifs grouped by name, sorted by number of cell types,
    each one a drop-down with its sites (coordinates, strand, score, motif positions hit or deleted) and,
    inside, the cell types (cardioid clusters) where the site is called; JASPAR search links per TF name
  * a "motif ×N" flag, and the motif names in the search box
  * toolbar checkbox "only non-coding with a TF motif" (coding rows are kept)
  * "X of Y variants shown (Z rows)" next to the toolbar, updated with every filter
  * number of variants shown next to the plot title and inside the plot (so it is in the SVG/PNG export)
Rows need the MOTIF_* columns of nc_filter_score.py and D.motif_clusters ({"C7": "Ventricular CM", ...}).
"""
import sys

MARK = "/* motif-features */"

CSS = """
.rowcount{font-size:13px;color:var(--muted);white-space:nowrap;font-variant-numeric:tabular-nums}
.plotcount{font-size:13px;color:var(--muted);font-weight:500}
details.mot{margin:3px 0}
details.mot > summary{cursor:pointer}
details.mot ul{margin:3px 0 4px;padding-left:18px;max-height:320px;overflow:auto}
details.mot li{margin:2px 0}
.motlinks{font-size:12px;margin:2px 0 2px 16px;color:var(--muted)}
.motlinks a{margin-right:6px;color:var(--accent);font-weight:600;text-decoration:none}
</style>"""

JS_DEFS = MARK + """
// ---- cardioid TF motifs (step 2: variants in a promoter or prioritized by ChromBPNet) ----
const MOTIF_CT = D.motif_clusters || {};
const hasMotifData = Object.keys(MOTIF_CT).length > 0;
const isNCrow = r => !r.source || r.source === "noncoding";
const motifTerms = fam => fam.split("/").map(t => t.replace(/\\+.*$/, "").trim())
  .filter(t => t && !/unknown/i.test(t) && !/content$/i.test(t));
function parseMotifs(r){
  return (r.MOTIF_DETAIL || "").split(";").filter(Boolean).map(x => {
    const [fam, pats, s, e, strand, score, eff, cl] = x.split("|");
    return {fam, pats: pats ? pats.split(",") : [], s: +s, e: +e, strand, score: score === "" ? NaN : +score, eff,
            cl: (cl || "").split(",").filter(Boolean)};
  });
}
const ctName = c => MOTIF_CT[c] ? `${c} · ${MOTIF_CT[c]}` : c;
const clSort = (a, b) => a.localeCompare(b, undefined, {numeric: true});
function motifBlock(r){
  if (!isNCrow(r) || !r.MOTIF_HIT) return "";
  if (r.MOTIF_HIT !== "yes") return kvBlock("Cardioid TF motifs", [["Overlap", "none (tested: in a promoter or prioritized by ChromBPNet)"]]);
  const sites = parseMotifs(r), byFam = {};
  sites.forEach(x => (byFam[x.fam] = byFam[x.fam] || []).push(x));
  const fams = Object.entries(byFam).map(([fam, xs]) => ({fam, xs, cl: new Set(xs.flatMap(x => x.cl)),
      best: Math.max(...xs.map(x => isNaN(x.score) ? -1 : x.score))}))
    .sort((a, b) => b.cl.size - a.cl.size || b.best - a.best);
  const allCl = new Set(sites.flatMap(x => x.cl)), nCt = Object.keys(MOTIF_CT).length;
  const html = fams.map(F => {
    const terms = motifTerms(F.fam);
    const jl = terms.map(t => `<a href="https://jaspar.elixir.no/search?q=${encodeURIComponent(t)}&tax_group=vertebrates" target="_blank" rel="noopener">${esc(t)}</a>`).join("");
    const siteHtml = F.xs.slice().sort((a, b) => b.cl.length - a.cl.length || (b.score || 0) - (a.score || 0)).map(x => {
      const cts = x.cl.slice().sort(clSort);
      return `<li><span class="mono">${esc(r.CHROM)}:${fmtInt(x.s)}-${fmtInt(x.e)} (${esc(x.strand)})</span> · ${esc(x.eff)}`
        + (isNaN(x.score) ? "" : ` · score ${x.score.toFixed(0)}`) + (x.pats.length ? ` <span class="faint">${esc(x.pats.join(", "))}</span>` : "")
        + `<details class="mot"><summary>${cts.length} cell type${cts.length === 1 ? "" : "s"}</summary><ul>${cts.map(c => `<li>${esc(ctName(c))}</li>`).join("")}</ul></details></li>`;
    }).join("");
    return `<details class="mot"><summary><b>${esc(F.fam)}</b> · ${F.xs.length} site${F.xs.length === 1 ? "" : "s"} · ${F.cl.size} cell type${F.cl.size === 1 ? "" : "s"}</summary>`
      + `<div class="motlinks">${jl ? "JASPAR: " + jl : "no TF name to look up"}</div><ul>${siteHtml}</ul></details>`;
  }).join("");
  return kvBlock("Cardioid TF motifs", [
    ["Overlap", `${fams.length} motif${fams.length === 1 ? "" : "s"} · ${sites.length} site${sites.length === 1 ? "" : "s"} · ${allCl.size}${nCt ? " of " + nCt : ""} cell types`],
    ["Motifs (most cell types first)", {html}],
  ]);
}
function renderCount(rs){
  const all = tab === "hcm" ? HCM : D.rows.filter(r => tab === "pass" ? isPass(r) : !isPass(r));
  const uv = xs => new Set(xs.map(r => r.variant_id)).size;
  let t = `${fmtInt(uv(rs))} of ${fmtInt(uv(all))} variants shown (${fmtInt(rs.length)} rows)`;
  if (rs.some(r => r.source === "coding") && rs.some(r => r.source === "noncoding"))
    t += ` · ${fmtInt(uv(rs.filter(r => r.source === "coding")))} coding, ${fmtInt(uv(rs.filter(r => r.source === "noncoding")))} non-coding`;
  $("#rowcount").textContent = t;
}
"""


def patch(s):
    if MARK in s:
        return s

    def rep(old, new, count=1):
        nonlocal s
        n = s.count(old)
        if n != count:
            sys.exit(f"add_motif_features: pattern found {n} times (expected {count}): {old[:90]!r}")
        s = s.replace(old, new)

    rep("</style>", CSS)
    # toolbar: motif checkbox and row counter
    rep('''<label class="chk" id="fmendel-wrap" hidden><input type="checkbox" id="fmendel"> hide Mendelian errors</label>''',
        '''<label class="chk" id="fmendel-wrap" hidden><input type="checkbox" id="fmendel"> hide Mendelian errors</label>
      <label class="chk" id="fmotif-wrap" hidden title="Hide non-coding variants that do not overlap a cardioid TF motif (coding variants stay)"><input type="checkbox" id="fmotif"> only non-coding with a TF motif</label>''')
    rep('''<span class="spacer"></span>
      <button class="btn" id="export">''', '''<span class="spacer"></span>
      <span class="rowcount" id="rowcount" aria-live="polite"></span>
      <button class="btn" id="export">''')
    # definitions early in the script (after the helpers)
    rep("const DEFAF = ", JS_DEFS + "const DEFAF = ")
    # filters and search
    rep('''  if ($("#fmendel").checked)''', '''  if ($("#fmotif").checked) rs = rs.filter(r => !isNCrow(r) || r.MOTIF_HIT === "yes");
  if ($("#fmendel").checked)''')
    rep('''if (q) rs = rs.filter(r => [''', '''if (q) rs = rs.filter(r => [r.MOTIF_NAMES, ''')
    rep('''$("#morebtn").addEventListener("click", () => { shown += PAGE; renderBody(); });''',
        '''$("#morebtn").addEventListener("click", () => { shown += PAGE; renderBody(); });
$("#fmotif-wrap").hidden = !hasMotifData;
$("#fmotif").addEventListener("input", () => { shown = PAGE; renderMatrix(); renderBody(); });''')
    # counters
    rep('''function renderBody(){
  const rs = rows();''', '''function renderBody(){
  const rs = rows();
  renderCount(rs);''')
    rep('''<div class="plothead"><h2>Candidate variants</h2>''',
        '''<div class="plothead"><h2>Candidate variants <span class="plotcount" id="plotcount"></span></h2>''')
    rep('''  $("#plotnote").textContent = `${fmtInt(pts.length)} variants (best gene per variant)''',
        '''  $("#plotcount").textContent = `· ${fmtInt(pts.length)} variants shown`;
  $("#plotnote").textContent = `${fmtInt(pts.length)} variants (best gene per variant)''')
    rep('''  $("#plot").innerHTML = pts.length
    ? `<svg''', '''  o.push(`<text x="${W - m.r}" y="11" text-anchor="end" font-size="12" fill="var(--muted)">n = ${fmtInt(pts.length)} variants</text>`);
  $("#plot").innerHTML = pts.length
    ? `<svg''')
    # flag
    rep('''function flagList(r){
  const f = [];''', '''function flagList(r){
  const f = [];
  if (isNCrow(r) && r.MOTIF_HIT === "yes") f.push(["good", `motif ×${r.MOTIF_N}`,
      `Overlaps ${r.MOTIF_N} cardioid TF motif${+r.MOTIF_N === 1 ? "" : "s"} (${r.MOTIF_N_SITES} sites, ${r.MOTIF_N_CELLTYPES} cell types): ${(r.MOTIF_NAMES || "").replace(/,/g, ", ")}`]);''')
    # detail block: non-coding report (inline ChromBPNet block) or combined report (ncBlocks)
    a = '''      ["scE2G genes of the element", geneDrop],
]) + kvBlock("Family", ['''
    b = '''    ]);
}
function detail(r){'''
    if s.count(a) == 1:
        s = s.replace(a, '''      ["scE2G genes of the element", geneDrop],
]) + motifBlock(r) + kvBlock("Family", [''')
    elif s.count(b) == 1:
        s = s.replace(b, '''    ]) + motifBlock(r);
}
function detail(r){''')
    else:
        sys.exit("add_motif_features: place for the motif block in the variant detail not found")
    return s


if __name__ == "__main__":
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else src
    s = open(src).read()
    out = patch(s)
    open(dst, "w").write(out)
    print("already patched" if out is s else f"ok: {dst}")
