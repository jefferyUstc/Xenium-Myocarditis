"""
Build the static site (docs/index.html) from the tables and figures written by qc_report.py
and the files in metadata/. Standard library only; the page loads no external resources.

Usage:
  python qc/build_page.py --docs docs --metadata metadata
"""
import argparse
import csv
import html
import os

GROUP_COLOR = {"ICIM": "#D7191C", "ICI-noM": "#FFAB4C", "Control": "#2C7BB6",
               "Pre-ICI": "#2C7BB6", "Post-ICI": "#D7191C"}

# (id, nav label, heading, text, [(figure file, width class)], caption)
SECTIONS = [
    ("Data quality", [
        ("per-cell", "Per-cell metrics", "Per-cell QC metrics",
         "Transcripts per cell, genes per cell, cell area and nucleus area are comparable across specimens. "
         "P1 heart and P1 pre-ICI tumor have the lowest sequencing depth.",
         [("qc_distributions", "")],
         "Distributions per specimen on a log scale; horizontal bars mark the median."),
        ("negative-controls", "Negative controls", "Negative controls",
         "Negative control probes and negative control codewords estimate non-specific signal. "
         "Both are below 0.02% of gene transcripts in every specimen.",
         [("qc_negative_controls", "")],
         "Counts of negative control probes and negative control codewords as a percentage of gene transcripts "
         "assigned to cells."),
        ("spatial-transcripts", "Transcripts per cell in situ", "Spatial distribution of transcripts per cell",
         "Transcript detection is shown in tissue coordinates to reveal regional differences within a section.",
         [("spatial_transcripts_heart", ""), ("spatial_transcripts_tumor", "")],
         "Each dot is a cell at its centroid, colored by the number of transcripts detected (log scale). "
         "Top, heart specimens; bottom, tumor specimens. Scale bars, 1 mm."),
    ]),
    ("Heart", [
        ("heart-umap", "UMAP", "Heart: UMAP",
         "137,764 heart cells from nine specimens were integrated with Harmony and clustered with the Leiden "
         "algorithm. Cells from all specimens and groups are represented across clusters.",
         [("umap_heart", "")],
         "UMAP colored by cell type, specimen and group."),
        ("heart-markers", "Marker genes", "Heart: marker genes",
         "Cell types were annotated by canonical marker genes.",
         [("markers_heart", "")],
         "Mean log-normalized expression (color) and fraction of expressing cells (dot size) in each cell type."),
        ("heart-composition", "Cell type composition", "Heart: cell type composition",
         "CXCL9/10+ macrophages and CD8+ T cells are most abundant in the ICIM hearts P1 and P2.",
         [("cell_type_composition_heart", "narrow")],
         "Proportion of each cell type per specimen. Specimen labels are colored by group."),
        ("heart-spatial", "Cell types in situ", "Heart: spatial distribution of cell types",
         "Cell type maps of all nine heart specimens.",
         [("spatial_cell_types_heart", "")],
         "Each dot is a cell at its centroid, colored by cell type. Scale bars, 1 mm."),
        ("heart-reference", "Comparison with scRNA-seq", "Heart: comparison with an scRNA-seq reference",
         "As an independent check of the annotation, Xenium heart cells were mapped onto a human heart "
         "scRNA-seq reference (GSE228597) by label transfer. Immune, endothelial, fibroblast and mural "
         "populations agree with the reference. Cardiomyocytes are rare in the dissociated-cell reference, "
         "so CM-like cells are assigned other labels.",
         [("label_transfer_heart", "narrow")],
         "Rows are the Xenium annotation and columns the transferred label; each row sums to 100%."),
    ]),
    ("Tumor", [
        ("tumor-umap", "UMAP", "Tumor: UMAP",
         "316,693 tumor cells from four specimens were integrated with Harmony and clustered with the Leiden "
         "algorithm.",
         [("umap_tumor", "")],
         "UMAP colored by cell type, specimen and time point."),
        ("tumor-markers", "Marker genes", "Tumor: marker genes",
         "Cell types were annotated by canonical marker genes.",
         [("markers_tumor", "")],
         "Mean log-normalized expression (color) and fraction of expressing cells (dot size) in each cell type."),
        ("tumor-composition", "Cell type composition", "Tumor: cell type composition",
         "Cell type proportions differ between tumors of different origin and between the paired pre-ICI and "
         "post-ICI specimens of P1.",
         [("cell_type_composition_tumor", "narrow")],
         "Proportion of each cell type per specimen. Specimen labels are colored by time point."),
        ("tumor-spatial", "Cell types in situ", "Tumor: spatial distribution of cell types",
         "Cell type maps of the four tumor specimens.",
         [("spatial_cell_types_tumor", "")],
         "Each dot is a cell at its centroid, colored by cell type. Scale bars, 1 mm."),
    ]),
]

CSS = """
:root {
  --ink: #1f2328; --muted: #667085; --faint: #98a2b3; --rule: #e6e4df; --paper: #ffffff; --side: #f7f6f2;
  --accent: #b2182b; --side-w: 264px;
}
* { box-sizing: border-box; }
html { scroll-behavior: smooth; scroll-padding-top: 24px; }
body { margin: 0; background: var(--paper); color: var(--ink);
  font: 16px/1.65 -apple-system, BlinkMacSystemFont, "Segoe UI", "Helvetica Neue", Arial, sans-serif;
  -webkit-font-smoothing: antialiased; }
a { color: var(--accent); }

/* sidebar */
.side { position: fixed; inset: 0 auto 0 0; width: var(--side-w); background: var(--side);
  border-right: 1px solid var(--rule); padding: 32px 0 32px; overflow-y: auto; }
.brand { padding: 0 28px 22px; border-bottom: 1px solid var(--rule); margin-bottom: 18px; }
.brand .kicker { font-size: 11px; letter-spacing: .09em; text-transform: uppercase; color: var(--accent); font-weight: 600; }
.brand .name { font-size: 17px; font-weight: 650; line-height: 1.3; color: var(--accent); }
.side h4 { margin: 20px 28px 6px; font-size: 11px; letter-spacing: .09em; text-transform: uppercase;
  color: var(--faint); font-weight: 600; }
.side a { display: block; padding: 5px 28px 5px 25px; font-size: 14px; line-height: 1.45; color: #475467;
  text-decoration: none; border-left: 3px solid transparent; }
.side a:hover { color: var(--ink); }
.side a.active { color: var(--ink); font-weight: 600; border-left-color: var(--accent); background: #efede7; }

/* main */
main { margin-left: var(--side-w); }
.wrap { max-width: 980px; margin: 0 auto; padding: 56px 56px 96px; }
.hero .kicker { font-size: 12px; letter-spacing: .09em; text-transform: uppercase; color: var(--accent); font-weight: 600; }
h1 { font-size: 34px; line-height: 1.2; font-weight: 680; letter-spacing: -.01em; margin: 0 0 16px; max-width: 760px; }
.lede { font-size: 17px; color: #475467; max-width: 720px; margin: 0; }
.groups { display: flex; flex-wrap: wrap; gap: 8px 22px; margin: 22px 0 0; font-size: 13.5px; color: #475467; }
.dot { display: inline-block; width: 9px; height: 9px; border-radius: 50%; margin-right: 7px; vertical-align: 0; }

section { padding-top: 56px; }
.eyebrow { font-size: 11px; letter-spacing: .09em; text-transform: uppercase; color: var(--faint); font-weight: 600; }
h2 { font-size: 23px; line-height: 1.3; font-weight: 650; margin: 6px 0 10px; }
section > p { max-width: 720px; margin: 0 0 20px; color: #344054; }
.card { border: 1px solid var(--rule); border-radius: 8px; padding: 22px 24px 16px; background: #fff; }
.card img { display: block; width: 100%; height: auto; margin: 0 auto; }
.card img + img { margin-top: 18px; padding-top: 18px; border-top: 1px solid var(--rule); }
.card img.narrow { max-width: 620px; }
.cap { display: flex; justify-content: space-between; gap: 24px; align-items: baseline; margin-top: 16px;
  padding-top: 12px; border-top: 1px solid var(--rule); font-size: 13.5px; color: var(--muted); }
.cap p { margin: 0; max-width: 640px; }
.dl { white-space: nowrap; }
.dl a { text-decoration: none; margin-left: 12px; font-weight: 500; }
.dl a:hover { text-decoration: underline; }

/* tables */
.table-wrap { overflow-x: auto; border: 1px solid var(--rule); border-radius: 8px; }
table { border-collapse: collapse; width: 100%; font-size: 13px; font-variant-numeric: tabular-nums; }
th, td { padding: 9px 11px; text-align: right; border-bottom: 1px solid var(--rule); white-space: nowrap; }
tbody tr:last-child td { border-bottom: 0; }
tbody tr:hover { background: #faf9f6; }
th { font-size: 12px; font-weight: 600; color: #475467; background: var(--side); white-space: normal;
  vertical-align: bottom; line-height: 1.35; }
table.left th, table.left td, th.l, td.l { text-align: left; }
tr.sep td { border-top: 1.5px solid #cfcbc2; }
.note { font-size: 13.5px; color: var(--muted); margin: 12px 0 0; max-width: 720px; }

/* gene panel */
.filter { display: flex; align-items: center; gap: 14px; margin-bottom: 14px; }
.filter input { font: inherit; font-size: 14px; padding: 8px 12px; width: 260px; border: 1px solid #cfcbc2;
  border-radius: 6px; outline: none; background: #fff; color: var(--ink); }
.filter input:focus { border-color: var(--accent); }
.filter span { font-size: 13px; color: var(--muted); }
.genes { display: grid; grid-template-columns: repeat(auto-fill, minmax(92px, 1fr)); gap: 2px 10px;
  border: 1px solid var(--rule); border-radius: 8px; padding: 16px 20px; max-height: 300px; overflow-y: auto; }
.genes i { font-size: 13px; color: #344054; }
.genes i.hide { display: none; }

footer { margin-top: 72px; padding-top: 18px; border-top: 1px solid var(--rule); color: var(--muted); font-size: 13px; }
code { font: 12.5px ui-monospace, SFMono-Regular, Menlo, monospace; background: var(--side); padding: 1px 5px; border-radius: 4px; }

@media (max-width: 900px) {
  .side { position: static; width: auto; border-right: 0; border-bottom: 1px solid var(--rule); padding: 20px 0 12px; }
  main { margin-left: 0; }
  .wrap { padding: 32px 20px 64px; }
  h1 { font-size: 27px; }
  .cap { flex-direction: column; gap: 6px; }
  .dl a { margin: 0 12px 0 0; }
}
"""

JS = """
const links = [...document.querySelectorAll('.side a')];
const byId = Object.fromEntries(links.map(a => [a.getAttribute('href').slice(1), a]));
const io = new IntersectionObserver(es => {
  es.forEach(e => { if (e.isIntersecting) { links.forEach(a => a.classList.remove('active'));
    const a = byId[e.target.id]; if (a) a.classList.add('active'); } });
}, { rootMargin: '-10% 0px -75% 0px' });
document.querySelectorAll('section[id], .hero[id]').forEach(s => io.observe(s));
const q = document.getElementById('gene-q'), n = document.getElementById('gene-n');
const genes = [...document.querySelectorAll('.genes i')];
q.addEventListener('input', () => { const v = q.value.trim().toUpperCase(); let k = 0;
  genes.forEach(g => { const hit = g.textContent.toUpperCase().includes(v); g.classList.toggle('hide', !hit); k += hit; });
  n.textContent = v ? k + ' of ' + genes.length + ' genes' : genes.length + ' genes'; });
"""


def esc(s):
    return html.escape(s, quote=True)


def read_tsv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.reader(f, delimiter="\t"))


def dot(group):
    return f'<span class="dot" style="background:{GROUP_COLOR[group]}"></span>'


def fmt_metric(col, val):
    x = float(val)
    if col == "Cells":
        return f"{int(x):,}"
    if "rate" in col:
        return f"{x:.3f}"
    return f"{x:.0f}"


def cohort_table(rows):
    head, body = rows[0], rows[1:]
    th = "".join(f"<th>{esc(h)}</th>" for h in head)
    trs, prev = [], None
    for r in body:
        cells = []
        for h, v in zip(head, r):
            cells.append(f"<td>{dot(v) + esc(v) if h == 'Group' else esc(v)}</td>")
        cls = ' class="sep"' if prev is not None and r[1] != prev else ""
        prev = r[1]
        trs.append(f"<tr{cls}>{''.join(cells)}</tr>")
    return f'<div class="table-wrap"><table class="left"><thead><tr>{th}</tr></thead><tbody>{"".join(trs)}</tbody></table></div>'


def metrics_table(rows):
    head, body = rows[0], rows[1:]
    th = "".join(f'<th{" class=l" if i < 3 else ""}>{esc(h.replace("um2", "µm²"))}</th>' for i, h in enumerate(head))
    trs, prev = [], None
    for r in body:
        cells = []
        for i, (h, v) in enumerate(zip(head, r)):
            if i < 3:
                cells.append(f'<td class="l">{dot(v) + esc(v) if h == "Group" else esc(v)}</td>')
            else:
                cells.append(f"<td>{fmt_metric(h, v)}</td>")
        cls = ' class="sep"' if prev is not None and r[1] != prev else ""
        prev = r[1]
        trs.append(f"<tr{cls}>{''.join(cells)}</tr>")
    return f'<div class="table-wrap"><table><thead><tr>{th}</tr></thead><tbody>{"".join(trs)}</tbody></table></div>'


def figure_section(group, sid, heading, text, figs, caption):
    imgs = "".join(f'<img class="{cls}" src="qc/figures/{name}.png" alt="{esc(heading)}" loading="lazy">' for name, cls in figs)
    dls = "".join(f'<a href="qc/figures/{name}.pdf">PDF</a>' for name, _ in figs)
    return f"""
<section id="{sid}">
  <div class="eyebrow">{esc(group)}</div>
  <h2>{esc(heading)}</h2>
  <p>{esc(text)}</p>
  <div class="card">{imgs}
    <div class="cap"><p>{esc(caption)}</p><div class="dl">{dls}</div></div>
  </div>
</section>"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--docs", default="docs")
    ap.add_argument("--metadata", default="metadata")
    args = ap.parse_args()

    metrics = read_tsv(os.path.join(args.docs, "qc", "tables", "qc_metrics_per_specimen.tsv"))
    cohort = read_tsv(os.path.join(args.metadata, "cohort.tsv"))
    with open(os.path.join(args.metadata, "gene_panel.txt")) as f:
        genes = [g.strip() for g in f if g.strip()]
    os.makedirs(os.path.join(args.docs, "metadata"), exist_ok=True)
    for name in ("cohort.tsv", "gene_panel.txt"):
        with open(os.path.join(args.metadata, name), encoding="utf-8") as src, \
                open(os.path.join(args.docs, "metadata", name), "w", encoding="utf-8") as dst:
            dst.write(src.read())

    nav = ['<a href="#overview">Overview</a>', "<h4>Study design</h4>", '<a href="#cohort">Patients and specimens</a>',
           '<a href="#panel">Gene panel</a>', "<h4>Data quality</h4>", '<a href="#metrics">QC metrics per specimen</a>']
    body = []
    for group, items in SECTIONS:
        if group != "Data quality":
            nav.append(f"<h4>{esc(group)}</h4>")
        for sid, label, heading, text, figs, caption in items:
            nav.append(f'<a href="#{sid}">{esc(label)}</a>')
            body.append(figure_section(group, sid, heading, text, figs, caption))

    page = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Xenium spatial transcriptomics of ICI myocarditis: data quality</title>
<style>{CSS}</style>
</head>
<body>
<aside class="side">
  <div class="brand"><div class="name">Xenium ST, ICI-associated myocarditis Atlas</div></div>
  <nav>{''.join(nav)}</nav>
</aside>
<main><div class="wrap">

<div class="hero" id="overview">
  <h1>Single-cell spatial transcriptomics of human hearts and matched tumors in ICI-associated myocarditis</h1>
  <p class="lede">Heart specimens from patients with immune checkpoint inhibitor (ICI)-associated myocarditis
  (ICIM), ICI-treated patients without myocarditis (ICI-noM) and non-ICI cancer controls without myocarditis
  (Control), together with tumor specimens
  from the ICIM patients, were profiled with a custom 427-gene Xenium panel. This site describes the cohort, the
  gene panel, data quality and cell type annotation for every specimen.</p>
  <div class="groups">
    <span>{dot('ICIM')}ICIM, ICI-associated myocarditis</span>
    <span>{dot('ICI-noM')}ICI-noM, ICI-treated without myocarditis</span>
    <span>{dot('Control')}Control, non-ICI cancer patients without myocarditis</span>
  </div>
</div>

<section id="cohort">
  <div class="eyebrow">Study design</div>
  <h2>Patients and specimens</h2>
  <p>One heart specimen was profiled from each of the nine patients. Tumor specimens were available from the three ICIM
  patients, including a paired pre-ICI and post-ICI tumor from P1.</p>
  {cohort_table(cohort)}
  <p class="note">Age is given in 10-year bands. <a href="metadata/cohort.tsv">Download table (TSV)</a></p>
</section>

<section id="panel">
  <div class="eyebrow">Study design</div>
  <h2>Gene panel</h2>
  <p>The custom Xenium panel targets {len(genes)} genes covering immune, stromal, endothelial, cardiac and
  epithelial lineages and inflammatory signaling. Genes not on the panel cannot be assessed in this dataset.</p>
  <div class="filter"><input id="gene-q" type="search" placeholder="Search for a gene" autocomplete="off">
  <span id="gene-n">{len(genes)} genes</span></div>
  <div class="genes">{''.join(f'<i>{esc(g)}</i>' for g in genes)}</div>
  <p class="note"><a href="metadata/gene_panel.txt">Download gene list</a></p>
</section>

<section id="metrics">
  <div class="eyebrow">Data quality</div>
  <h2>QC metrics per specimen</h2>
  <p>Metrics were computed on segmented cells after removal of cells with fewer than 10 transcripts.</p>
  {metrics_table(metrics)}
  <p class="note">Negative control rates are counts of negative control probes or codewords as a percentage of
  gene transcripts assigned to cells. <a href="qc/tables/qc_metrics_per_specimen.tsv">Download table (TSV)</a></p>
</section>
{''.join(body)}

</div></main>
<script>{JS}</script>
</body>
</html>
"""
    out = os.path.join(args.docs, "index.html")
    with open(out, "w", encoding="utf-8") as f:
        f.write(page)
    print("wrote", out)


if __name__ == "__main__":
    main()
