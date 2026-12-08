"""
Quality control of the Xenium spatial transcriptomics data (9 heart and 4 tumor specimens).

Computes per-specimen QC metrics and draws the QC figures from the processed AnnData
objects. All metrics are computed on segmented cells that passed the upstream filter
(at least 10 transcripts per cell).

Inputs (in --data-dir):
  adata_annotated.h5ad   all 13 specimens; raw counts in layers['counts'], Xenium per-cell metrics in obs
  adata_heart_v2.h5ad    heart cells with cell type annotation (obs['ct']) and UMAP
  adata_tumor.h5ad       tumor cells with cell type annotation (obs['ct']) and UMAP
Optional (--label-transfer): row-normalized confusion matrix from label transfer onto GSE228597

Outputs (in --out-dir):
  tables/qc_metrics_per_specimen.tsv
  tables/cell_type_composition.tsv
  figures/*.png and *.pdf

Usage:
  python qc/qc_report.py --data-dir /path/to/data --out-dir docs/qc
"""
import argparse
import os
import warnings

import anndata as ad
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

warnings.filterwarnings("ignore")
sc.settings.verbosity = 0

mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
    "axes.unicode_minus": False, "savefig.dpi": 300, "figure.dpi": 100,
})
PLUS = r"$^{+}$"

# ---------------------------------------------------------------- specimens, groups, colors (as in the manuscript)
SPECIMENS = [  # sample id in the data, specimen label, tissue, group
    ("1_heart_post_ICI_myo", "P1", "Heart", "ICIM"),
    ("2_heart_post_ICI_myo", "P2", "Heart", "ICIM"),
    ("3_heart_post_ICI_myo", "P3", "Heart", "ICIM"),
    ("8_heart_post_ICI_no_myo", "P4", "Heart", "ICI-noM"),
    ("9_heart_post_ICI_no_myo", "P5", "Heart", "ICI-noM"),
    ("10_heart_post_ICI_no_myo", "P6", "Heart", "ICI-noM"),
    ("11_heart_post_ICI_no_myo", "P7", "Heart", "ICI-noM"),
    ("12_normal_heart", "P8", "Heart", "Control"),
    ("13_normal_heart", "P9", "Heart", "Control"),
    ("1_tumor_pre_ICI", "P1 pre-ICI", "Tumor", "Pre-ICI"),
    ("1_tumor_post_ICI", "P1 post-ICI", "Tumor", "Post-ICI"),
    ("2_tumor_pre_ICI", "P2 pre-ICI", "Tumor", "Pre-ICI"),
    ("3_tumor_pre_ICI", "P3 pre-ICI", "Tumor", "Pre-ICI"),
]
GROUP_COLOR = {"Control": "#2C7BB6", "ICI-noM": "#FFAB4C", "ICIM": "#D7191C",
               "Pre-ICI": "#2C7BB6", "Post-ICI": "#D7191C"}
HEART_CT = {  # name in the data -> (display name, color)
    "CXCL9+ Macro": ("CXCL9/10" + PLUS + " Mac", "#1f77b4"),
    "LYVE1+ Macro": ("LYVE1" + PLUS + " Mac", "#ff7f0e"),
    "CD8 T": ("CD8" + PLUS + " T", "#E31A1C"),
    "Endo": ("Endo", "#ff9896"),
    "Fib": ("Fib", "#8c564b"),
    "vSMC": ("vSMC", "#e377c2"),
    "perivascular stromal": ("Perivascular stromal", "#9edae5"),
    "CM-like": ("CM-like", "#dbdb8d"),
    "unknown": ("Unknown", "#c7c7c7"),
}
TUMOR_CT = {
    "Macro": ("Macro", "#1f77b4"), "αβT": ("αβ T", "#aec7e8"), "B": ("B", "#ff7f0e"),
    "Plasma B": ("Plasma B", "#2ca02c"), "Endo": ("Endo", "#98df8a"),
    "Activated CAF": ("Activated CAF", "#ff9896"), "Inflammed stromal": ("Inflamed stromal", "#9467bd"),
    "Pericyte/vascular": ("Pericyte/vascular", "#8c564b"), "SMC": ("SMC", "#c49c94"),
    "Tumor enterocyte": ("Tumor enterocyte", "#e377c2"), "Tumor Epi": ("Tumor Epi", "#17becf"),
    "Tumor Prolif": ("Tumor Prolif", "#9edae5"), "Tumor invasive": ("Tumor invasive", "#dbdb8d"),
    "doublets": ("Doublets", "#7f7f7f"), "Necrotic": ("Necrotic", "#c7c7c7"),
}
HEART_MARKERS = ["CD163", "CD68", "CXCL9", "LYVE1", "TRAC", "PECAM1", "VWF", "FBN1", "PDGFRA", "VCAN",
                 "MYH11", "MYLK", "PDGFRB", "EDNRB", "FHL2", "S100A1"]
TUMOR_MARKERS = ["CD68", "CD163", "TRAC", "MS4A1", "CD79A", "MZB1", "PECAM1", "VWF", "COL5A2", "THBS2",
                 "MYH11", "EPCAM", "KRT20", "SLC26A3", "HMGCS2", "CLCA1", "MKI67", "CDK1", "VCAN", "ADAMTS1"]
SEED = 2026


def save(fig, out_dir, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out_dir, "figures", f"{name}.{ext}"), bbox_inches="tight",
                    dpi=200 if ext == "png" else 300)
    plt.close(fig)
    print("saved", name)


def scale_bar(ax, length_um=1000, label="1 mm"):
    """Scale bar under the lower-left corner of the tissue (x in data units, y in axes fraction)."""
    xs = min(ax.get_xlim())
    tr = ax.get_xaxis_transform()
    ax.plot([xs, xs + length_um], [-0.03, -0.03], color="black", lw=1.2, solid_capstyle="butt", transform=tr,
            clip_on=False)
    ax.text(xs + length_um / 2, -0.06, label, ha="center", va="top", fontsize=6.5, transform=tr)


# ---------------------------------------------------------------- data
def load(data_dir):
    a = ad.read_h5ad(os.path.join(data_dir, "adata_annotated.h5ad"))
    obs = a.obs.copy()
    meta = pd.DataFrame(SPECIMENS, columns=["sample", "specimen", "tissue", "group"]).set_index("sample")
    for c in ["specimen", "tissue", "group"]:
        obs[c] = obs["sample"].astype(str).map(meta[c]).values
    obs["x"], obs["y"] = a.obsm["spatial"][:, 0], a.obsm["spatial"][:, 1]
    counts = a.layers["counts"]
    obs["transcripts"] = np.asarray(counts.sum(axis=1)).ravel()
    obs["genes"] = np.asarray((counts > 0).sum(axis=1)).ravel()
    obs["ct"] = None
    obs["umap1"], obs["umap2"] = np.nan, np.nan
    annotated = {}
    for tissue, fn in [("Heart", "adata_heart_v2.h5ad"), ("Tumor", "adata_tumor.h5ad")]:
        t = ad.read_h5ad(os.path.join(data_dir, fn))
        obs.loc[t.obs_names, "ct"] = t.obs["ct"].astype(str).values
        obs.loc[t.obs_names, ["umap1", "umap2"]] = t.obsm["X_umap"]
        annotated[tissue] = t
    return obs, annotated


# ---------------------------------------------------------------- table
def metrics_table(obs, out_dir):
    rows = []
    for sample, label, tissue, group in SPECIMENS:
        o = obs[obs["sample"] == sample]
        tx = o["transcripts"].sum()
        rows.append({
            "Specimen": label, "Tissue": tissue, "Group": group, "Cells": len(o),
            "Median transcripts per cell": float(o["transcripts"].median()),
            "Median genes per cell": float(o["genes"].median()),
            "Negative control probe rate (%)": 100 * o["control_probe_counts"].sum() / tx,
            "Negative control codeword rate (%)": 100 * o["control_codeword_counts"].sum() / tx,
            "Unassigned codeword rate (%)": 100 * o["unassigned_codeword_counts"].sum() / tx,
            "Median cell area (um2)": float(o["cell_area"].median()),
            "Median nucleus area (um2)": float(o["nucleus_area"].median()),
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, "tables", "qc_metrics_per_specimen.tsv"), sep="\t", index=False,
              float_format="%.4g")
    print(df.to_string(index=False))
    return df


# ---------------------------------------------------------------- figures
def fig_distributions(obs, out_dir):
    rng = np.random.default_rng(SEED)
    panels = [("transcripts", "Transcripts per cell", True), ("genes", "Genes per cell", True),
              ("cell_area", "Cell area (µm²)", True), ("nucleus_area", "Nucleus area (µm²)", True)]
    pos = list(range(9)) + [10, 11, 12, 13]  # gap between heart and tumor
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.6), sharex=True)
    for ax, (col, ylab, log) in zip(axes.ravel(), panels):
        for p, (sample, label, tissue, group) in zip(pos, SPECIMENS):
            v = obs.loc[obs["sample"] == sample, col].values.astype(float)
            v = v[np.isfinite(v) & (v > 0)]
            sub = rng.choice(v, min(len(v), 8000), replace=False)
            parts = ax.violinplot([np.log10(sub)], positions=[p], widths=0.8, showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(GROUP_COLOR[group]); b.set_edgecolor("black"); b.set_linewidth(0.4); b.set_alpha(0.8)
            ax.plot([p - 0.25, p + 0.25], [np.log10(np.median(v))] * 2, color="black", lw=1.0)
        lo, hi = ax.get_ylim()
        ticks = [t for t in [1, 3, 10, 30, 100, 300, 1000, 3000] if lo <= np.log10(t) <= hi]
        ax.set_yticks(np.log10(ticks)); ax.set_yticklabels([str(t) for t in ticks])
        ax.set_ylabel(ylab)
        ax.set_xticks(pos); ax.set_xticklabels([s[1] for s in SPECIMENS], rotation=45, ha="right")
        ax.axvline(9, color="#BBBBBB", lw=0.6, ls=":")
    for ax in axes[0]:
        ax.text(4, 1.02, "Heart", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
        ax.text(11.5, 1.02, "Tumor", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
    handles = [Patch(facecolor=GROUP_COLOR[g], edgecolor="black", lw=0.4, label=g) for g in ["ICIM", "ICI-noM", "Control"]]
    handles += [Patch(facecolor=GROUP_COLOR["Pre-ICI"], edgecolor="black", lw=0.4, label="Tumor, pre-ICI"),
                Patch(facecolor=GROUP_COLOR["Post-ICI"], edgecolor="black", lw=0.4, label="Tumor, post-ICI"),
                Line2D([0], [0], color="black", lw=1.0, label="Median")]
    fig.legend(handles=handles, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout()
    save(fig, out_dir, "qc_distributions")


def fig_negative_controls(df, out_dir):
    cols = ["Negative control probe rate (%)", "Negative control codeword rate (%)"]
    pos = list(range(9)) + [10, 11, 12, 13]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.3))
    for ax, c in zip(axes, cols):
        ax.bar(pos, df[c], color=[GROUP_COLOR[g] for g in df["Group"]], edgecolor="black", lw=0.4, width=0.7)
        ax.set_ylabel(c.replace(" (%)", "\n(% of gene transcripts)"))
        ax.set_xticks(pos); ax.set_xticklabels(df["Specimen"], rotation=45, ha="right")
        ax.axvline(9, color="#BBBBBB", lw=0.6, ls=":")
        ax.set_ylim(0, max(0.02, df[cols].values.max() * 1.25))
    fig.tight_layout()
    save(fig, out_dir, "qc_negative_controls")


def spatial_grid(obs, tissue, out_dir, name, color_by):
    specs = [s for s in SPECIMENS if s[2] == tissue]
    ncol = 5 if tissue == "Heart" else 4
    nrow = int(np.ceil(len(specs) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.2, 1.75 * nrow + 0.5))
    axes = np.atleast_2d(axes)
    cmap = sns.color_palette("rocket", as_cmap=True)
    norm = LogNorm(vmin=10, vmax=400)
    ct_map = HEART_CT if tissue == "Heart" else TUMOR_CT
    rng = np.random.default_rng(SEED)
    sc_last = None
    for ax, (sample, label, _, group) in zip(axes.ravel(), specs):
        o = obs[obs["sample"] == sample]
        o = o.iloc[rng.permutation(len(o))]
        size = float(np.clip(1.5e4 / len(o), 0.05, 0.8))
        if color_by == "transcripts":
            sc_last = ax.scatter(o["x"], o["y"], c=o["transcripts"].clip(10, 400), cmap=cmap, norm=norm, s=size,
                                 linewidths=0, rasterized=True)
        else:
            ax.scatter(o["x"], o["y"], c=o["ct"].map({k: v[1] for k, v in ct_map.items()}).values, s=size,
                       linewidths=0, rasterized=True)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
        ax.set_title(f"{label} ({group})" if tissue == "Heart" else label, fontsize=8, color=GROUP_COLOR[group])
        scale_bar(ax)
    for ax in axes.ravel()[len(specs):]:
        ax.axis("off")
    if color_by == "transcripts":
        cax = fig.add_axes([0.92, 0.3, 0.012, 0.4])
        cb = fig.colorbar(sc_last, cax=cax, ticks=[10, 30, 100, 300])
        cb.ax.set_yticklabels(["10", "30", "100", "300"]); cb.set_label("Transcripts per cell"); cb.outline.set_linewidth(0.4)
        fig.subplots_adjust(right=0.9, wspace=0.05, hspace=0.4)
    else:
        handles = [Line2D([0], [0], marker="o", ls="", markersize=5, markerfacecolor=c, markeredgewidth=0, label=n)
                   for n, c in ct_map.values()]
        fig.legend(handles=handles, loc="center left", bbox_to_anchor=(0.88, 0.5), frameon=False, fontsize=7)
        fig.subplots_adjust(right=0.87, wspace=0.05, hspace=0.4)
    save(fig, out_dir, name)


def fig_umap(obs, tissue, out_dir):
    o = obs[(obs["tissue"] == tissue) & obs["umap1"].notna()]
    o = o.iloc[np.random.default_rng(SEED).permutation(len(o))]
    ct_map = HEART_CT if tissue == "Heart" else TUMOR_CT
    specs = [s for s in SPECIMENS if s[2] == tissue]
    spec_pal = dict(zip([s[1] for s in specs], sns.color_palette("tab10", len(specs)).as_hex()))
    groups = ["ICIM", "ICI-noM", "Control"] if tissue == "Heart" else ["Pre-ICI", "Post-ICI"]
    layers = [("Cell type", o["ct"].map({k: v[1] for k, v in ct_map.items()}), [(n, c) for n, c in ct_map.values()]),
              ("Specimen", o["specimen"].map(spec_pal), list(spec_pal.items())),
              ("Group" if tissue == "Heart" else "Time point", o["group"].map(GROUP_COLOR), [(g, GROUP_COLOR[g]) for g in groups])]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.3))
    for ax, (title, colors, legend) in zip(axes, layers):
        ax.scatter(o["umap1"], o["umap2"], c=colors.values, s=0.15, linewidths=0, rasterized=True)
        ax.set_title(title); ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
        handles = [Line2D([0], [0], marker="o", ls="", markersize=4.5, markerfacecolor=c, markeredgewidth=0, label=n)
                   for n, c in legend]
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2 if len(legend) > 3 else 3,
                  frameon=False, fontsize=6.5, handletextpad=0.2, columnspacing=0.8)
    fig.tight_layout()
    save(fig, out_dir, f"umap_{tissue.lower()}")


def fig_composition(obs, out_dir):
    rows = []
    for tissue in ["Heart", "Tumor"]:
        ct_map = HEART_CT if tissue == "Heart" else TUMOR_CT
        specs = [s for s in SPECIMENS if s[2] == tissue]
        fig, ax = plt.subplots(figsize=(0.42 * len(specs) + 2.6, 2.9))
        bottom = np.zeros(len(specs))
        frac = {}
        for sample, label, _, group in specs:
            vc = obs.loc[obs["sample"] == sample, "ct"].value_counts()
            frac[label] = (vc / vc.sum()).reindex(list(ct_map)).fillna(0)
            for k in ct_map:
                rows.append({"Tissue": tissue, "Specimen": label, "Group": group,
                             "Cell type": ct_map[k][0].replace(PLUS, "+"),
                             "Cells": int(vc.get(k, 0)), "Percent": round(100 * frac[label][k], 3)})
        for k, (name, color) in ct_map.items():
            vals = np.array([100 * frac[s[1]][k] for s in specs])
            ax.bar(range(len(specs)), vals, bottom=bottom, color=color, width=0.75, label=name, lw=0)
            bottom += vals
        ax.set_xticks(range(len(specs))); ax.set_xticklabels([s[1] for s in specs], rotation=45, ha="right")
        for tick, s in zip(ax.get_xticklabels(), specs):
            tick.set_color(GROUP_COLOR[s[3]])
        ax.set_ylim(0, 100); ax.set_ylabel("Cells (%)")
        h, l = ax.get_legend_handles_labels()
        ax.legend(h[::-1], l[::-1], loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=6.5,
                  handlelength=1.0, handleheight=0.9, labelspacing=0.25)
        save(fig, out_dir, f"cell_type_composition_{tissue.lower()}")
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "tables", "cell_type_composition.tsv"), sep="\t", index=False)


def fig_markers(annotated, out_dir):
    for tissue, markers, ct_map in [("Heart", HEART_MARKERS, HEART_CT), ("Tumor", TUMOR_MARKERS, TUMOR_CT)]:
        t = annotated[tissue]
        t.obs["Cell type"] = pd.Categorical(t.obs["ct"].astype(str).map({k: v[0] for k, v in ct_map.items()}),
                                            categories=[v[0] for v in ct_map.values()])
        dp = sc.pl.dotplot(t, var_names=markers, groupby="Cell type", return_fig=True,
                           figsize=(0.33 * len(markers) + 2.6, 0.26 * len(ct_map) + 1.0))
        dp.style(cmap="Reds", dot_edge_lw=0.3).legend(colorbar_title="Mean expression\nin group",
                                                       size_title="Fraction of cells\nin group (%)")
        dp.make_figure()
        for lab in dp.get_axes()["mainplot_ax"].get_xticklabels():
            lab.set_fontstyle("italic")
        save(dp.fig, out_dir, f"markers_{tissue.lower()}")


def fig_label_transfer(path, out_dir):
    m = pd.read_csv(path, sep="\t", index_col=0)
    m.index = [HEART_CT[i][0] for i in m.index]
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    sns.heatmap(100 * m, ax=ax, cmap="Reds", vmin=0, vmax=100, annot=True, fmt=".0f", annot_kws={"fontsize": 6},
                linewidths=0.4, linecolor="white", cbar_kws={"label": "Cells (%)", "shrink": 0.8})
    ax.set_xlabel("Label transferred from heart scRNA-seq reference (GSE228597)")
    ax.set_ylabel("Xenium cell type annotation")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    ax.tick_params(length=0)
    save(fig, out_dir, "label_transfer_heart")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", default="docs/qc")
    ap.add_argument("--label-transfer", default=None)
    args = ap.parse_args()
    for d in ("tables", "figures"):
        os.makedirs(os.path.join(args.out_dir, d), exist_ok=True)

    obs, annotated = load(args.data_dir)
    df = metrics_table(obs, args.out_dir)
    fig_distributions(obs, args.out_dir)
    fig_negative_controls(df, args.out_dir)
    for tissue in ["Heart", "Tumor"]:
        spatial_grid(obs, tissue, args.out_dir, f"spatial_transcripts_{tissue.lower()}", "transcripts")
        spatial_grid(obs, tissue, args.out_dir, f"spatial_cell_types_{tissue.lower()}", "ct")
        fig_umap(obs, tissue, args.out_dir)
    fig_composition(obs, args.out_dir)
    fig_markers(annotated, args.out_dir)
    if args.label_transfer:
        fig_label_transfer(args.label_transfer, args.out_dir)


if __name__ == "__main__":
    main()
