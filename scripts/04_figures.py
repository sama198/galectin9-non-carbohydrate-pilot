#!/usr/bin/env python3
"""
STEP 4 - Figures for steps 2 and 3.

Figure 1  selectivity map: which Gal-9 pocket residues are conserved in Gal-1
          and Gal-3, and which are not.
Figure 2  pocket landscape: volume versus distance to the sugar, coloured by
          hydrophobicity. Top-right and warm is where we want to be.

Output
------
results/figures/fig1_selectivity_map.png
results/figures/fig2_pocket_landscape.png
"""

from __future__ import annotations

import pathlib

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

ROOT = pathlib.Path(__file__).resolve().parent.parent
TABLEDIR = ROOT / "results" / "tables"
FIGDIR = ROOT / "results" / "figures"

PALETTE = {
    "conserved": "#9aa5b1",
    "divergent": "#d1495b",
    "unresolved": "#f0c674",
    "canonical": "#2a628f",
    "adjacent": "#e07a5f",
}

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "-": "-",
}


def figure_selectivity() -> None:
    frame = pd.read_csv(TABLEDIR / "selectivity_map.csv")
    columns = ["gal9_n_residue", "gal9_ccrd", "gal1", "gal3_crd"]
    labels = ["Gal-9\nN-CRD", "Gal-9\nC-CRD", "Gal-1", "Gal-3"]

    n_rows = len(frame)
    fig, ax = plt.subplots(figsize=(7.2, 0.42 * n_rows + 1.8))

    for row_index, (_, row) in enumerate(frame.iterrows()):
        y = n_rows - row_index - 1
        status = row["status"]
        divergent = status == "DIVERGENT"
        unresolved = status == "unresolved"
        band = (PALETTE["divergent"] if divergent
                else PALETTE["unresolved"] if unresolved
                else PALETTE["conserved"])

        ax.add_patch(plt.Rectangle((-0.5, y - 0.5), len(columns) + 0.5, 1.0,
                                   color=band, alpha=0.13, lw=0))

        for col_index, column in enumerate(columns):
            value = str(row.get(column, "-"))
            letter = AA3_TO_1.get(value, "?")
            reference = str(row["gal9_n_residue"])
            same = value == reference
            ax.text(col_index, y, letter,
                    ha="center", va="center",
                    fontsize=12,
                    fontweight="normal" if same else "bold",
                    color="#3d4852" if same else PALETTE["divergent"],
                    family="monospace")

        ax.text(-1.15, y, f"{AA3_TO_1.get(row['gal9_n_residue'], '?')}{row['gal9_n_resnum']}",
                ha="right", va="center", fontsize=10, family="monospace",
                color=PALETTE["divergent"] if divergent else "#3d4852",
                fontweight="bold" if divergent else "normal")

    for col_index, label in enumerate(labels):
        ax.text(col_index, n_rows - 0.35, label, ha="center", va="bottom",
                fontsize=9.5, fontweight="bold", color="#3d4852")

    n_divergent = int((frame["status"] == "DIVERGENT").sum())
    n_conserved = int((frame["status"] == "conserved").sum())
    n_unresolved = int((frame["status"] == "unresolved").sum())

    ax.set_xlim(-2.6, len(columns) - 0.2)
    ax.set_ylim(-0.8, n_rows + 0.9)
    ax.axis("off")
    ax.set_title(
        "Galectin-9 N-CRD pocket residues compared with Gal-1 and Gal-3\n"
        f"{n_conserved} conserved (grey) · {n_divergent} divergent (red) · "
        f"{n_unresolved} unresolved (amber)",
        fontsize=11, pad=16, color="#1f2933")
    ax.text(-2.5, -0.65,
            "Conserved = they hold the sugar; no selectivity to be gained there.\n"
            "Divergent = the selectivity handle for Gal-9.",
            fontsize=8.5, va="top", color="#616e7c")

    fig.tight_layout()
    path = FIGDIR / "fig1_selectivity_map.png"
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  {path.relative_to(ROOT)}")


def figure_pockets() -> None:
    frames = []
    for pdb_id, label in (("2ZHN", "Gal-9 N-CRD"), ("3NV3", "Gal-9 C-CRD")):
        frame = pd.read_csv(TABLEDIR / f"pockets_{pdb_id}.csv")
        frame["label"] = label
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.0), sharey=True)
    norm = TwoSlopeNorm(vmin=-2.0, vcenter=0.0, vmax=1.5)

    for ax, (label, group) in zip(axes, data.groupby("label", sort=False)):
        scatter = ax.scatter(
            group["dist_to_sugar_A"], group["volume_A3"],
            c=group["mean_hydrophobicity_KD"], cmap="coolwarm", norm=norm,
            s=70, edgecolor="#3d4852", linewidth=0.7, zorder=3)

        ax.axvspan(-1, 2, color=PALETTE["canonical"], alpha=0.10, zorder=0)
        ax.axvspan(2, 8, color=PALETTE["adjacent"], alpha=0.10, zorder=0)
        ax.text(0.5, ax.get_ylim()[1], "canonical", fontsize=8,
                color=PALETTE["canonical"], rotation=90, va="top", ha="center")
        ax.text(5.0, ax.get_ylim()[1], "adjacent", fontsize=8,
                color=PALETTE["adjacent"], rotation=90, va="top", ha="center")

        # label the relevant pockets: canonical and adjacent ones
        for _, row in group.iterrows():
            if row["dist_to_sugar_A"] <= 8.0:
                ax.annotate(f"P{int(row['pocket_id'])}",
                            (row["dist_to_sugar_A"], row["volume_A3"]),
                            textcoords="offset points", xytext=(7, 5),
                            fontsize=8.5, color="#1f2933", fontweight="bold")

        ax.set_title(label, fontsize=11, color="#1f2933")
        ax.set_xlabel("distance to the crystallised sugar (A)", fontsize=9.5)
        ax.grid(alpha=0.25, linestyle=":", zorder=0)
        ax.set_axisbelow(True)

    axes[0].set_ylabel("pocket volume (A$^3$)", fontsize=9.5)
    colorbar = fig.colorbar(scatter, ax=axes, pad=0.015, fraction=0.035)
    colorbar.set_label("mean hydrophobicity of the lining\n"
                       "(Kyte-Doolittle; + = lipophilic)", fontsize=8.5)

    fig.suptitle("Pocket landscape of the two galectin-9 CRDs",
                 fontsize=12.5, color="#1f2933", y=1.0)
    path = FIGDIR / "fig2_pocket_landscape.png"
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  {path.relative_to(ROOT)}")


def main() -> int:
    FIGDIR.mkdir(parents=True, exist_ok=True)
    print("Generating figures:")
    figure_selectivity()
    figure_pockets()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
