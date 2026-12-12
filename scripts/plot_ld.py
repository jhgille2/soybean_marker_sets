"""Figures for docs/LD.md from the tables in data/ld/ (no genotype file needed).

    python scripts/plot_ld.py
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import DATA, ROOT

LD = DATA / "ld"
FIG = ROOT / "figures"
MAX, SOJA = "#257de0", "#f47230"          # categorical slots 1 and 2
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "legend.frameon": False})


def kb(x, _=None):
    return f"{x / 1e3:g} kb" if x < 1e6 else f"{x / 1e6:g} Mb"


def bins(name):
    b = pd.read_csv(LD / "ld_decay_bins.tsv", sep="\t")
    b = b[(b.set == name) & (b.region == "all") & b.mean_r2.notna()]
    mid = np.sqrt(np.maximum(b.bin_start_bp, 250) * b.bin_end_bp)
    return mid.to_numpy(), b.mean_r2.to_numpy()


def spacing_lines(ax, sp, ymax):
    g = sp[sp.chromosome == "Genome"].set_index("array")
    for arr, ls in (("SoySNP50K", "-"), ("SoySNP6K", "--")):
        x = g.loc[arr, "mean_gap_bp"]
        ax.axvline(x, color=INK2, lw=1, ls=ls, zorder=0)
        ax.text(x * 1.06, ymax * 0.97, f"{arr}\nmean spacing\n{x / 1e3:.0f} kb", color=INK2, fontsize=8, va="top")


def fig_decay():
    cv = pd.read_csv(LD / "ld_decay_curves.tsv.gz", sep="\t")
    S = pd.read_csv(LD / "ld_decay_summary.tsv", sep="\t").set_index("set")
    sp = pd.read_csv(LD / "marker_spacing.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    for ax, (pref, title) in zip(axes, (("collection", "USDA collection, SoySNP50K (1,000 accessions each)"),
                                        ("n100", "USDA collection, 100 accessions each"))):
        for sp_, col, lab in (("max", MAX, "G. max"), ("soja", SOJA, "G. soja")):
            name = f"{pref}_{sp_}" if pref == "collection" else f"collection_{sp_}_{pref}"
            x, y = bins(name)
            ax.plot(x, y, "o", ms=4.5, color=col, mec="white", mew=1, zorder=3)
            ax.plot(cv.distance_bp, cv[name], color=col, lw=2, zorder=2)
            hd = S.loc[name, "half_decay_bp"]
            yy = np.interp(hd, cv.distance_bp, cv[name])
            ax.plot([hd], [yy], "D", ms=6, color=col, mec="white", mew=1.2, zorder=4)
            ax.annotate(f"{lab}\nhalf-decay {hd / 1e3:.0f} kb" if hd >= 1e4 else f"{lab}\nhalf-decay {hd / 1e3:.1f} kb",
                        (hd, yy), xytext=(10, 10) if sp_ == "max" else (-12, -10), ha="left" if sp_ == "max" else "right",
                        va="bottom" if sp_ == "max" else "top", textcoords="offset points", fontsize=9, color=INK)
        spacing_lines(ax, sp, 0.85)
        ax.set_xscale("log")
        ax.set_xlim(200, 3e6)
        ax.set_ylim(0, 0.85)
        ax.xaxis.set_major_formatter(plt.FuncFormatter(kb))
        ax.set_xlabel("Distance between SNPs (Wm82.a4)")
        ax.set_title(title, fontsize=10, color=INK, loc="left")
    axes[0].set_ylabel("Mean r²")
    h = [plt.Line2D([], [], color=MAX, marker="o", lw=2, label="G. max"),
         plt.Line2D([], [], color=SOJA, marker="o", lw=2, label="G. soja"),
         plt.Line2D([], [], color=INK2, marker="D", lw=0, label="half-decay distance")]
    fig.legend(handles=h, loc="lower center", ncol=3, fontsize=9, bbox_to_anchor=(0.5, 0.045))
    fig.text(0.01, 0.01, "Points: binned mean r² of SNP pairs; lines: monotone smooth of the bins; diamond: r² halfway between the shortest bin and unlinked pairs. Source: data/ld/ld_decay_bins.tsv, "
             "ld_decay_curves.tsv.gz", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(FIG / "ld_decay_max_vs_soja.png", dpi=150)
    plt.close(fig)


def fig_region():
    cv = pd.read_csv(LD / "ld_decay_curves.tsv.gz", sep="\t")
    sp = pd.read_csv(LD / "marker_spacing.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    for sp_, col in (("max", MAX), ("soja", SOJA)):
        for reg, ls in (("euchromatic", "-"), ("pericentromeric", ":")):
            k = f"collection_{sp_}|{reg}"
            ax.plot(cv.distance_bp, cv[k], color=col, lw=2, ls=ls)
            i = np.searchsorted(cv.distance_bp, {"max": 6e5, "soja": 350}[sp_] if reg == "pericentromeric" else {"max": 2.5e4, "soja": 1.2e4}[sp_])
            ax.text(cv.distance_bp.iloc[i], cv[k].iloc[i] + 0.015, f"G. {sp_}, {reg}", fontsize=8.5, color=INK)
    spacing_lines(ax, sp, 0.85)
    ax.set_xscale("log"); ax.set_xlim(300, 3e6); ax.set_ylim(0, 0.85)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(kb))
    ax.set_xlabel("Distance between SNPs (Wm82.a4)"); ax.set_ylabel("Mean r² (smoothed)")
    ax.set_title("LD decay in euchromatic arms vs pericentromeric regions (USDA collection)", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "ld_decay_by_region.png", dpi=150)
    plt.close(fig)


def fig_tagging():
    T = pd.read_csv(LD / "array_tagging.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    rows = [(a, s) for a in ("SoySNP50K", "SoySNP6K") for s in ("max", "soja")]
    y = np.arange(len(rows))[::-1]
    for ax, (reg, title) in zip(axes, (("genome", "Whole genome"), ("euchromatic", "Euchromatic arms (47%)"),
                                       ("pericentromeric", "Pericentromeric (53%)"))):
        for yi, (a, s) in zip(y, rows):
            t = T[(T.array == a) & (T.set == f"collection_{s}") & (T.region == reg)].iloc[0]
            v = 100 * t.frac_within_half_decay
            ax.barh(yi, v, height=0.55, color=MAX if s == "max" else SOJA)
            ax.text(v + 2, yi, f"{v:.0f}%", va="center", fontsize=9, color=INK)
        ax.set_xlim(0, 118); ax.set_xticks([0, 50, 100])
        ax.grid(axis="y", visible=False)
        ax.set_title(title, fontsize=10, loc="left")
    axes[0].set_yticks(y, [f"{a}, G. {s}" for a, s in rows])
    fig.supxlabel("% of 1-kb grid points within the half-decay distance (that region's curve) of an array SNP",
                  fontsize=9.5, color=INK)
    fig.tight_layout()
    fig.savefig(FIG / "array_tagging.png", dpi=150)
    plt.close(fig)


def fig_pca():
    g = pd.read_csv(LD / "accession_groups.tsv.gz", sep="\t")
    fig, ax = plt.subplots(figsize=(6.5, 5))
    for grp, col, z in (("G. max", MAX, 1), ("G. soja", SOJA, 2), ("intermediate", INK2, 3)):
        q = g[g.group == grp]
        ax.scatter(q.pc1, q.pc2, s=4 if grp != "intermediate" else 10, color=col, alpha=0.6 if grp == "G. max" else 0.9,
                   lw=0, label=f"{grp} ({len(q):,})", zorder=z)
    lab = g[g.label_used.fillna("") != ""]
    ax.scatter(lab.pc1, lab.pc2, s=10, facecolor="none", edgecolor=INK, lw=0.5, label=f"GRIN taxonomy labels ({len(lab):,})", zorder=4)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
    ax.legend(loc="best", fontsize=8.5, markerscale=2)
    ax.set_title("SoySNP50K, 20,087 USDA accessions: species groups used for LD", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "accession_groups_pca.png", dpi=150)
    plt.close(fig)


def fig_cross_species():
    """Share of each accession painted as the other species, and where in the genome that happens."""
    a = pd.read_csv(LD / "cross_species_ancestry.tsv.gz", sep="\t")
    w = pd.read_csv(LD / "cross_species_windows.tsv.gz", sep="\t")
    fig, ax = plt.subplots(figsize=(6.5, 4.4))
    for grp, col, lab in (("G. soja", SOJA, "G. soja: max-like share"), ("G. max", MAX, "G. max: soja-like share")):
        f = np.sort(a.loc[a.group == grp, "foreign_pct"].dropna().to_numpy())
        y = 1 - np.arange(len(f)) / len(f)
        ax.step(f, y, where="post", color=col, lw=2, label=f"{lab} (n = {len(f):,})")
        if grp == "G. max":
            r = np.sort(a.loc[a.group == grp, "foreign_rare_pct"].dropna().to_numpy())
            ax.step(r, 1 - np.arange(len(r)) / len(r), where="post", color=col, lw=2, ls="--",
                    label="G. max: rare soja-like windows only")
    for t in (5, 10, 25):
        ax.axvline(t, color=INK2, lw=0.8, ls=":", zorder=0)
    ax.set_xlim(0, 60); ax.set_ylim(0, 1)
    ax.set_xlabel("% of called genome painted as the other species")
    ax.set_ylabel("fraction of accessions with at least this share")
    ax.legend(loc="upper right", fontsize=8.5)
    ax.set_title("Cross-species segments in the USDA collection (SoySNP50K)", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "cross_species_share.png", dpi=150)
    plt.close(fig)

    chroms = pd.read_csv(DATA / "raw" / "reference" / "chromosomes.tsv", sep="\t")
    off = dict(zip(chroms.iloc[:, 0], np.concatenate([[0], np.cumsum(chroms.length_gnm4.to_numpy())[:-1]])))
    w["x"] = w.chrom.map(off) + (w.start_bp + w.end_bp) / 2
    fig, ax = plt.subplots(figsize=(11, 3.6))
    for c in w.chrom.unique():
        q = w[w.chrom == c]
        ax.plot(q.x / 1e6, 100 * q.soja_max_like_frac, color=SOJA, lw=1.6)
        ax.plot(q.x / 1e6, 100 * q.max_soja_like_frac, color=MAX, lw=1.6)
    for i, c in enumerate(chroms.iloc[:, 0]):
        if i % 2:
            ax.axvspan(off[c] / 1e6, (off[c] + chroms.length_gnm4.iloc[i]) / 1e6, color=GRID, alpha=0.5, lw=0, zorder=0)
    ax.set_xticks([(off[c] + L / 2) / 1e6 for c, L in zip(chroms.iloc[:, 0], chroms.length_gnm4)])
    ax.set_xticklabels([c.replace("Gm", "") for c in chroms.iloc[:, 0]])
    ax.grid(axis="x", visible=False)
    ax.axhline(10, color=INK2, lw=0.8, ls=":", zorder=1)
    ax.text(5, 10.4, "shared above 10%", color=INK2, fontsize=8)
    ax.set_xlim(0, (off[chroms.iloc[-1, 0]] + chroms.length_gnm4.iloc[-1]) / 1e6)
    ax.set_xlabel("chromosome (Wm82.a4)"); ax.set_ylabel("% of accessions")
    ax.plot([], [], color=SOJA, lw=1.6, label="G. soja accessions with a max-like window")
    ax.plot([], [], color=MAX, lw=1.6, label="G. max accessions with a soja-like window")
    ax.legend(loc="upper left", fontsize=8.5, ncol=2)
    ax.set_title("Windows of 25 diagnostic SNPs painted as the other species", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "cross_species_windows.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    fig_decay(); fig_region(); fig_tagging(); fig_pca()
    if (LD / "cross_species_ancestry.tsv.gz").exists():
        fig_cross_species()
    print("  wrote figures/*.png")
