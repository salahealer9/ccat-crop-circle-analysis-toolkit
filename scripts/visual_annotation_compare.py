#!/usr/bin/env python3
"""
CCAT visual-vs-metric class comparison.

This script compares two different classification layers:

1. Metric radius classes:
   computed from measured radii in the digitized geometry CSV.

2. Visual classes:
   supplied by a human annotation CSV, e.g. red/blue/yellow/etc.

The goal is not to decide which one is "right", but to quantify whether the
visual classification tracks numerical radius, or whether it captures another
visual/functional layer.

Expected geometry CSV:
    id,x,y,radius

Expected visual annotation CSV:
    id,visual_class
    1,red
    2,yellow
    ...

Usage
-----
Create a template to fill manually:

    python scripts/visual_annotation_compare.py data/circles_drag_60.csv \
      --make_template data/visual_classes_template.csv

After filling the template:

    python scripts/visual_annotation_compare.py data/circles_drag_60.csv \
      --visual_csv data/visual_classes_template.csv \
      --out output/visual_metric_compare_60 \
      --radius_classes 5

Outputs
-------
- visual_metric_comparison_report.md
- visual_metric_merged.csv
- confusion_matrix_counts.csv
- confusion_matrix_row_fraction.csv
- visual_class_summary.csv
- radius_class_summary.csv
- confusion_heatmap.png
- radius_by_visual_class.png
- visual_overlay.png
- metric_overlay.png
"""

from __future__ import annotations

import argparse
from pathlib import Path
import math
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


SYMBOLS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    lower = {c.lower().strip(): c for c in df.columns}

    def pick(*names: str) -> str:
        for n in names:
            if n in lower:
                return lower[n]
        raise ValueError(f"Missing one of required columns {names}; found {list(df.columns)}")

    xcol = pick("x", "cx", "center_x")
    ycol = pick("y", "cy", "center_y")
    rcol = pick("radius", "r", "rad")

    out = pd.DataFrame()
    if "id" in lower:
        ids = pd.to_numeric(df[lower["id"]], errors="coerce")
        fallback = pd.Series(np.arange(1, len(df) + 1), index=df.index)
        out["id"] = ids.fillna(fallback).astype(int)
    else:
        out["id"] = np.arange(1, len(df) + 1)

    out["x"] = pd.to_numeric(df[xcol], errors="coerce")
    out["y"] = pd.to_numeric(df[ycol], errors="coerce")
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")
    out = out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)
    return out


def normalize_visual(df: pd.DataFrame) -> pd.DataFrame:
    lower = {c.lower().strip(): c for c in df.columns}
    if "id" not in lower:
        raise ValueError(f"Visual CSV must contain an id column. Found {list(df.columns)}")

    class_col = None
    for candidate in ["visual_class", "visual", "class", "colour", "color", "label", "visual_label"]:
        if candidate in lower:
            class_col = lower[candidate]
            break

    if class_col is None:
        raise ValueError(
            "Visual CSV must contain one of: visual_class, visual, class, colour, color, label, visual_label"
        )

    out = pd.DataFrame()
    out["id"] = pd.to_numeric(df[lower["id"]], errors="coerce").astype("Int64")
    out["visual_class"] = df[class_col].astype(str).str.strip().str.lower()
    out = out.dropna(subset=["id"]).copy()
    out["id"] = out["id"].astype(int)
    out = out[out["visual_class"].ne("") & out["visual_class"].ne("nan")]
    return out


def kmeans_1d(values: np.ndarray, k: int, iters: int = 100) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float)
    if len(values) < k:
        raise ValueError(f"Cannot cluster {len(values)} values into k={k} classes.")

    # Stable deterministic initialization using quantiles.
    centres = np.quantile(values, np.linspace(0, 1, k + 2)[1:-1])

    for _ in range(iters):
        labels = np.argmin(np.abs(values[:, None] - centres[None, :]), axis=1)
        new_centres = centres.copy()
        for j in range(k):
            if np.any(labels == j):
                new_centres[j] = values[labels == j].mean()
        if np.allclose(new_centres, centres):
            break
        centres = new_centres

    order = np.argsort(centres)
    remap = {old: new for new, old in enumerate(order)}
    labels_sorted = np.array([remap[int(l)] for l in labels], dtype=int)
    centres_sorted = centres[order]
    return labels_sorted, centres_sorted


def cramers_v_from_table(table: pd.DataFrame) -> float:
    # Cramer's V without scipy.
    observed = table.to_numpy(dtype=float)
    n = observed.sum()
    if n == 0:
        return float("nan")
    row_sum = observed.sum(axis=1, keepdims=True)
    col_sum = observed.sum(axis=0, keepdims=True)
    expected = row_sum @ col_sum / n
    mask = expected > 0
    chi2 = np.sum((observed[mask] - expected[mask]) ** 2 / expected[mask])
    r, c = observed.shape
    denom = n * max(1, min(r - 1, c - 1))
    return float(math.sqrt(chi2 / denom)) if denom > 0 else float("nan")


def purity_by_visual(table: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for visual_class, row in table.iterrows():
        total = row.sum()
        if total == 0:
            continue
        dominant_metric = row.idxmax()
        dominant_count = int(row.max())
        rows.append({
            "visual_class": visual_class,
            "count": int(total),
            "dominant_metric_class": dominant_metric,
            "dominant_count": dominant_count,
            "purity": dominant_count / total,
        })
    return pd.DataFrame(rows).sort_values(["purity", "count"], ascending=[False, False])


def make_template(geom: pd.DataFrame, outpath: Path) -> None:
    template = geom[["id", "x", "y", "radius"]].copy()
    template["visual_class"] = ""
    template["notes"] = ""
    template.to_csv(outpath, index=False)


def color_for_label(label: str, fallback_index: int):
    """
    Use actual colour names if Matplotlib recognizes them, otherwise use the
    default categorical cycle. This lets labels like red/blue/yellow appear as expected.
    """
    label_clean = str(label).lower().strip()
    simple = re.sub(r"[^a-z0-9_#]", "", label_clean)
    # Try direct named colour first.
    try:
        import matplotlib.colors as mcolors
        if simple in mcolors.CSS4_COLORS or simple in mcolors.BASE_COLORS or simple.startswith("#"):
            return simple
    except Exception:
        pass

    cycle = plt.rcParams["axes.prop_cycle"].by_key().get("color", [])
    if not cycle:
        return None
    return cycle[fallback_index % len(cycle)]


def plot_overlay(df: pd.DataFrame, label_col: str, title: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 9))
    labels = sorted(df[label_col].dropna().unique())
    color_map = {lab: color_for_label(str(lab), i) for i, lab in enumerate(labels)}

    for _, row in df.iterrows():
        c = color_map.get(row[label_col], None)
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=True, alpha=0.35, color=c))
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=1.0))
        text = str(row[label_col])
        ax.text(row.x, row.y, f"{int(row.id)}\n{text}", ha="center", va="center", fontsize=6)

    ax.set_aspect("equal", adjustable="box")
    margin = 100
    ax.set_xlim(df.x.min() - df.radius.max() - margin, df.x.max() + df.radius.max() + margin)
    ax.set_ylim(df.y.max() + df.radius.max() + margin, df.y.min() - df.radius.max() - margin)
    ax.set_title(title)
    ax.set_xlabel("x [px]")
    ax.set_ylabel("y [px]")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_confusion_heatmap(table: pd.DataFrame, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, max(4, 0.45 * len(table))))
    im = ax.imshow(table.to_numpy(dtype=float), aspect="auto")
    ax.set_xticks(np.arange(table.shape[1]))
    ax.set_xticklabels(table.columns, rotation=45, ha="right")
    ax.set_yticks(np.arange(table.shape[0]))
    ax.set_yticklabels(table.index)
    ax.set_xlabel("Metric radius class")
    ax.set_ylabel("Visual class")
    ax.set_title("Visual class vs metric radius class")
    for i in range(table.shape[0]):
        for j in range(table.shape[1]):
            ax.text(j, i, int(table.iloc[i, j]), ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_radius_by_visual(merged: pd.DataFrame, outpath: Path) -> None:
    labels = sorted(merged["visual_class"].unique())
    data = [merged.loc[merged.visual_class == lab, "radius"].to_numpy() for lab in labels]
    fig, ax = plt.subplots(figsize=(max(8, 0.7 * len(labels)), 5))
    ax.boxplot(data, labels=labels, showmeans=True)
    ax.set_xlabel("Visual class")
    ax.set_ylabel("Measured radius [px]")
    ax.set_title("Measured radius distribution by visual class")
    ax.tick_params(axis="x", rotation=45)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("geometry_csv", help="Circle geometry CSV, usually data/circles_drag_60.csv")
    ap.add_argument("--visual_csv", default=None, help="Manual visual annotation CSV with id,visual_class")
    ap.add_argument("--make_template", default=None, help="Write a visual annotation template CSV and exit")
    ap.add_argument("--out", default="output/visual_metric_compare", help="Output folder")
    ap.add_argument("--radius_classes", type=int, default=5, help="Number of metric radius classes")
    args = ap.parse_args()

    geom = normalize_columns(pd.read_csv(args.geometry_csv))

    if args.make_template:
        outpath = Path(args.make_template)
        outpath.parent.mkdir(parents=True, exist_ok=True)
        make_template(geom, outpath)
        print(f"Wrote template: {outpath}")
        print("Fill the visual_class column, then rerun with --visual_csv.")
        return

    if not args.visual_csv:
        raise SystemExit("Please provide --visual_csv, or use --make_template to create one.")

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    labels, centres = kmeans_1d(geom["radius"].to_numpy(), args.radius_classes)
    geom["radius_class"] = labels + 1
    geom["metric_symbol"] = [SYMBOLS[i] for i in labels]
    geom["metric_class"] = geom["metric_symbol"]

    visual = normalize_visual(pd.read_csv(args.visual_csv))
    merged = geom.merge(visual[["id", "visual_class"]], on="id", how="left")
    missing = merged["visual_class"].isna().sum()
    merged = merged.dropna(subset=["visual_class"]).copy()

    if len(merged) == 0:
        raise SystemExit("No matching visual annotations found.")

    table = pd.crosstab(merged["visual_class"], merged["metric_class"])
    row_fraction = table.div(table.sum(axis=1), axis=0)

    radius_summary = (
        geom.groupby(["metric_class", "radius_class"])
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .reset_index()
        .sort_values("radius_class")
    )

    visual_summary = (
        merged.groupby("visual_class")
        .agg(
            count=("id", "count"),
            mean_radius=("radius", "mean"),
            min_radius=("radius", "min"),
            max_radius=("radius", "max"),
            std_radius=("radius", "std"),
            metric_classes=("metric_class", lambda s: "".join(sorted(set(s)))),
        )
        .reset_index()
        .sort_values(["count", "visual_class"], ascending=[False, True])
    )

    purity = purity_by_visual(table)
    v = cramers_v_from_table(table)

    merged.to_csv(outdir / "visual_metric_merged.csv", index=False)
    table.to_csv(outdir / "confusion_matrix_counts.csv")
    row_fraction.to_csv(outdir / "confusion_matrix_row_fraction.csv")
    radius_summary.to_csv(outdir / "radius_class_summary.csv", index=False)
    visual_summary.to_csv(outdir / "visual_class_summary.csv", index=False)
    purity.to_csv(outdir / "visual_class_purity.csv", index=False)

    plot_confusion_heatmap(table, outdir / "confusion_heatmap.png")
    plot_radius_by_visual(merged, outdir / "radius_by_visual_class.png")
    plot_overlay(merged, "visual_class", "Visual annotation classes", outdir / "visual_overlay.png")
    plot_overlay(merged, "metric_class", "Metric radius classes A–E", outdir / "metric_overlay.png")

    report = []
    report.append("# CCAT Visual-vs-Metric Classification Comparison\n\n")
    report.append(f"Geometry input: `{Path(args.geometry_csv).name}`\n\n")
    report.append(f"Visual annotation input: `{Path(args.visual_csv).name}`\n\n")
    report.append(f"Geometry circles: **{len(geom)}**\n\n")
    report.append(f"Annotated circles matched: **{len(merged)}**\n\n")
    report.append(f"Unannotated/missing circles: **{missing}**\n\n")
    report.append(f"Metric radius classes requested: **{args.radius_classes}**\n\n")

    report.append("## Metric radius classes\n\n")
    report.append(radius_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Visual class summary\n\n")
    report.append(visual_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Confusion matrix: visual class × metric radius class\n\n")
    report.append(table.to_markdown())
    report.append("\n\n")

    report.append("## Row-normalized confusion matrix\n\n")
    report.append(row_fraction.to_markdown(floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Visual class purity\n\n")
    report.append(purity.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Association strength\n\n")
    report.append(f"Cramer's V between visual class and metric radius class: **{v:.3f}**\n\n")
    report.append(
        "Interpretation: Cramer's V near 0 means the visual classes and metric radius classes are mostly independent. "
        "Values closer to 1 mean the visual grouping strongly tracks measured radius class.\n\n"
    )

    report.append("## Interpretation guide\n\n")
    report.append(
        "- If each visual class maps mostly to one metric class, the visual grouping is largely a radius classification.\n"
        "- If each visual class spans several metric classes, the visual grouping is probably capturing another layer: position, boundary role, local density, or perceived function.\n"
        "- This comparison does not decide which classification is better; it separates metric geometry from perceptual/functional annotation.\n\n"
    )

    report.append("## Outputs\n\n")
    for name in [
        "visual_metric_merged.csv",
        "confusion_matrix_counts.csv",
        "confusion_matrix_row_fraction.csv",
        "visual_class_summary.csv",
        "radius_class_summary.csv",
        "visual_class_purity.csv",
        "confusion_heatmap.png",
        "radius_by_visual_class.png",
        "visual_overlay.png",
        "metric_overlay.png",
    ]:
        report.append(f"- `{name}`\n")

    (outdir / "visual_metric_comparison_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'visual_metric_comparison_report.md'}")
    print(f"Best check: cat {outdir / 'visual_metric_comparison_report.md'}")


if __name__ == "__main__":
    main()
