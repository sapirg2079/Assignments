from __future__ import annotations

import csv
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from matplotlib.figure import Figure
import numpy as np

from .alignment import AlignmentOutput
from .analyzer import STANDARD_AAS, ProteinProperties


def _short_label(label: str, max_len: int = 18) -> str:
    if len(label) <= max_len:
        return label
    return label[: max_len - 1] + "…"


def build_properties_figure(props: list[ProteinProperties]) -> Figure:
    fig = Figure(figsize=(9.5, 4.2), dpi=100)
    if not props:
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, "No analyzed sequences to plot", ha="center", va="center")
        ax.set_axis_off()
        fig.tight_layout()
        return fig

    labels = [
        _short_label(f"{p.record_id}{'*' if p.is_approximate else ''}")
        for p in props
    ]
    x = np.arange(len(props))

    mw_vals = [p.molecular_weight_kda if p.molecular_weight_kda is not None else 0.0 for p in props]
    pi_vals = [p.isoelectric_point if p.isoelectric_point is not None else 0.0 for p in props]
    gravy_vals = [p.gravy if p.gravy is not None else 0.0 for p in props]

    ax1 = fig.add_subplot(131)
    ax1.bar(x, mw_vals, color="#4C72B0")
    ax1.set_title("Molecular Weight (kDa)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
    ax1.grid(axis="y", linestyle="--", alpha=0.4)

    ax2 = fig.add_subplot(132)
    ax2.bar(x, pi_vals, color="#55A868")
    ax2.set_title("Isoelectric Point (pI)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
    ax2.grid(axis="y", linestyle="--", alpha=0.4)

    ax3 = fig.add_subplot(133)
    ax3.bar(x, gravy_vals, color="#C44E52")
    ax3.axhline(0.0, color="black", linewidth=0.8)
    ax3.set_title("GRAVY Hydropathy")
    ax3.set_xticks(x)
    ax3.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
    ax3.grid(axis="y", linestyle="--", alpha=0.4)

    if any(p.is_approximate for p in props):
        fig.suptitle("Physicochemical Properties (* = approximate after filtering non-standard residues)", fontsize=10)
    else:
        fig.suptitle("Physicochemical Properties", fontsize=10)

    fig.tight_layout()
    return fig


def build_aa_composition_figure(props: list[ProteinProperties]) -> Figure:
    fig = Figure(figsize=(8.5, 4.0), dpi=100)
    ax = fig.add_subplot(111)

    if not props:
        ax.text(0.5, 0.5, "No sequences for amino acid composition", ha="center", va="center")
        ax.set_axis_off()
        fig.tight_layout()
        return fig

    aa_list = list(STANDARD_AAS)
    x = np.arange(len(aa_list))
    mean_pct = [
        round(float(np.mean([p.aa_percentages.get(aa, 0.0) for p in props])), 2)
        for aa in aa_list
    ]

    ax.bar(x, mean_pct, color="#3B6998")
    ax.set_title("Mean Amino Acid Composition (%) Across Analyzed Sequences")
    ax.set_xlabel("Standard Amino Acid")
    ax.set_ylabel("Mean Percentage (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(aa_list, fontsize=9)
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    fig.tight_layout()
    return fig


def build_identity_matrix_figure(alignment_out: AlignmentOutput) -> Figure:
    fig = Figure(figsize=(6.2, 5.2), dpi=100)
    ax = fig.add_subplot(111)

    matrix = alignment_out.identity_matrix
    labels = alignment_out.labels

    if not matrix or not labels:
        ax.text(0.5, 0.5, "No sequence comparison matrix available", ha="center", va="center")
        ax.set_axis_off()
        fig.tight_layout()
        return fig

    arr = np.array(matrix, dtype=float)
    im = ax.imshow(arr, vmin=0.0, vmax=100.0, cmap="YlGnBu")

    short_labels = [_short_label(lbl, max_len=16) for lbl in labels]
    ax.set_xticks(np.arange(len(short_labels)))
    ax.set_yticks(np.arange(len(short_labels)))
    ax.set_xticklabels(short_labels, rotation=35, ha="right", fontsize=8)
    ax.set_yticklabels(short_labels, fontsize=8)

    if arr.shape[0] <= 15:
        for i in range(arr.shape[0]):
            for j in range(arr.shape[1]):
                val = arr[i, j]
                text_color = "white" if val >= 65.0 else "black"
                ax.text(j, i, f"{val:.1f}%", ha="center", va="center", color=text_color, fontsize=7.5)

    ax.set_title(f"Sequence Identity ({alignment_out.method_used})", fontsize=9.5)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Identity (%)", fontsize=8.5)

    fig.tight_layout()
    return fig


def export_properties_csv(props: list[ProteinProperties], out_path: str | Path) -> Path:
    target = Path(out_path)
    target.parent.mkdir(parents=True, exist_ok=True)

    base_fields = [
        "record_id",
        "description",
        "length",
        "molecular_weight_da",
        "molecular_weight_kda",
        "isoelectric_point",
        "gravy",
        "is_approximate",
        "ambiguous_count",
    ]
    aa_fields = [f"pct_{aa}" for aa in STANDARD_AAS]
    fieldnames = base_fields + aa_fields

    with target.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for p in props:
            row: dict[str, object] = {
                "record_id": p.record_id,
                "description": p.description,
                "length": p.length,
                "molecular_weight_da": p.molecular_weight_da,
                "molecular_weight_kda": p.molecular_weight_kda,
                "isoelectric_point": p.isoelectric_point,
                "gravy": p.gravy,
                "is_approximate": p.is_approximate,
                "ambiguous_count": p.ambiguous_count,
            }
            for aa in STANDARD_AAS:
                row[f"pct_{aa}"] = p.aa_percentages.get(aa, 0.0)
            writer.writerow(row)

    return target


def export_fasta(records: list[SeqRecord], out_path: str | Path) -> Path:
    target = Path(out_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, target, "fasta")
    return target


def save_figure_png(fig: Figure, out_path: str | Path) -> Path:
    target = Path(out_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, dpi=200, bbox_inches="tight")
    return target