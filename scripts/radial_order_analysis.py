#!/usr/bin/env python3
"""
CCAT small radial-order analysis

Input:
    circles CSV with columns: id,x,y,radius
    Optional: class / radius_class if already classified.

Outputs:
    circles_radial.csv
    ring_summary.csv
    polar_sequence_all.txt
    polar_sequence_by_ring.txt
    radial_order_overlay.png
    rings_overlay.png
    theta_rho_plot.png
    summary_radial.md

Example:
    python scripts/radial_order_analysis.py data/circles_drag.csv --out output/radial_order
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def one_d_kmeans(values: np.ndarray, k: int, max_iter: int = 200, seed: int = 7):
    """Small deterministic 1D k-means, returns labels 1..k and sorted centers."""
    values = np.asarray(values, dtype=float)
    if len(values) == 0:
        raise ValueError("No values provided.")
    if k <= 0:
        raise ValueError("k must be positive.")
    k = min(k, len(values))

    qs = np.linspace(0, 100, k + 2)[1:-1]
    centers = np.percentile(values, qs)
    # If duplicate centers happen, spread them.
    if len(np.unique(np.round(centers, 10))) < k:
        centers = np.linspace(values.min(), values.max(), k)

    for _ in range(max_iter):
        d = np.abs(values[:, None] - centers[None, :])
        labels0 = np.argmin(d, axis=1)
        new_centers = centers.copy()
        for j in range(k):
            if np.any(labels0 == j):
                new_centers[j] = values[labels0 == j].mean()
        if np.allclose(new_centers, centers, rtol=0, atol=1e-8):
            centers = new_centers
            break
        centers = new_centers

    # Sort classes by increasing center.
    order = np.argsort(centers)
    remap = {old: new + 1 for new, old in enumerate(order)}
    labels = np.array([remap[int(l)] for l in labels0], dtype=int)
    centers_sorted = centers[order]
    return labels, centers_sorted


def within_sse(values: np.ndarray, labels: np.ndarray, centers: np.ndarray) -> float:
    sse = 0.0
    for lab, c in enumerate(centers, start=1):
        v = values[labels == lab]
        if len(v):
            sse += float(((v - c) ** 2).sum())
    return sse


def auto_k_elbow(values: np.ndarray, k_min: int = 2, k_max: int = 8) -> int:
    """
    Choose k by distance-to-line elbow on log(SSE).
    Simple and dependency-free. Works decently for exploratory ring finding.
    """
    values = np.asarray(values, dtype=float)
    n = len(values)
    k_max = min(k_max, max(k_min, n - 1))
    ks, sses = [], []
    for k in range(k_min, k_max + 1):
        labels, centers = one_d_kmeans(values, k)
        sse = max(within_sse(values, labels, centers), 1e-9)
        ks.append(k)
        sses.append(math.log10(sse))

    if len(ks) <= 2:
        return ks[0]

    x = np.array(ks, dtype=float)
    y = np.array(sses, dtype=float)

    # Distance from each point to the line between first and last.
    p1 = np.array([x[0], y[0]])
    p2 = np.array([x[-1], y[-1]])
    line = p2 - p1
    denom = np.linalg.norm(line)
    if denom == 0:
        return int(ks[0])
    distances = []
    for xi, yi in zip(x, y):
        p = np.array([xi, yi])
        distances.append(abs(np.cross(line, p - p1)) / denom)
    return int(ks[int(np.argmax(distances))])


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    cols = {c.lower().strip(): c for c in df.columns}

    required = ["x", "y"]
    for c in required:
        if c not in cols:
            raise ValueError(f"Input CSV must contain column '{c}'. Found: {list(df.columns)}")

    if "radius" not in cols and "r" not in cols:
        raise ValueError("Input CSV must contain column 'radius' or 'r'.")

    if cols["x"] != "x":
        df = df.rename(columns={cols["x"]: "x"})
    if cols["y"] != "y":
        df = df.rename(columns={cols["y"]: "y"})
    if "radius" in cols and cols["radius"] != "radius":
        df = df.rename(columns={cols["radius"]: "radius"})
    elif "r" in cols:
        df = df.rename(columns={cols["r"]: "radius"})

    if "id" not in [c.lower() for c in df.columns]:
        df.insert(0, "id", np.arange(1, len(df) + 1, dtype=int))
    else:
        # normalize ID column name
        for c in df.columns:
            if c.lower() == "id" and c != "id":
                df = df.rename(columns={c: "id"})
                break
    return df


def add_radius_classes(df: pd.DataFrame, k: int = 5) -> pd.DataFrame:
    df = df.copy()
    existing = None
    for c in df.columns:
        if c.lower() in {"class", "radius_class"}:
            existing = c
            break
    if existing is not None:
        df["radius_class"] = df[existing].astype(int)
        return df

    labels, centers = one_d_kmeans(df["radius"].to_numpy(), k)
    df["radius_class"] = labels
    return df


def draw_circles(ax, df, color_by: str, title: str, label_col: Optional[str] = None):
    vals = df[color_by].to_numpy()
    unique = sorted(pd.unique(vals))
    cmap = plt.get_cmap("tab10", max(len(unique), 1))
    color_lookup = {v: cmap(i % 10) for i, v in enumerate(unique)}

    for _, row in df.iterrows():
        c = color_lookup[row[color_by]]
        patch = Circle((row["x"], row["y"]), row["radius"],
                       fill=False, linewidth=1.8, edgecolor=c)
        ax.add_patch(patch)
        if label_col:
            ax.text(row["x"], row["y"], str(row[label_col]),
                    ha="center", va="center", fontsize=7)

    pad = float(df["radius"].max()) + 35.0
    ax.set_xlim(df["x"].min() - pad, df["x"].max() + pad)
    ax.set_ylim(df["y"].max() + pad, df["y"].min() - pad)  # image-style y down
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.2)
    ax.set_title(title)
    ax.set_xlabel("x [px]")
    ax.set_ylabel("y [px]")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="Input circles CSV: id,x,y,radius")
    ap.add_argument("--out", default="output/radial_order", help="Output folder")
    ap.add_argument("--radius_classes", type=int, default=5, help="Number of radius classes if not already present")
    ap.add_argument("--ring_count", default="auto", help="'auto' or integer number of radial rings")
    ap.add_argument("--center", default="mean", help="'mean' or 'median' or explicit 'x,y'")
    ap.add_argument("--clockwise", action="store_true", help="Use clockwise theta order instead of mathematical CCW")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.csv)
    df = normalize_columns(df)
    df = add_radius_classes(df, args.radius_classes)

    # Estimate global centre.
    if args.center == "mean":
        cx, cy = float(df["x"].mean()), float(df["y"].mean())
    elif args.center == "median":
        cx, cy = float(df["x"].median()), float(df["y"].median())
    elif "," in args.center:
        a, b = args.center.split(",", 1)
        cx, cy = float(a), float(b)
    else:
        raise ValueError("--center must be 'mean', 'median', or 'x,y'")

    dx = df["x"].to_numpy(dtype=float) - cx
    dy_img = df["y"].to_numpy(dtype=float) - cy
    # For image coordinates, y increases downward. Convert to math y upward:
    dy_math = -dy_img

    rho = np.sqrt(dx**2 + dy_img**2)
    theta = (np.degrees(np.arctan2(dy_math, dx)) + 360.0) % 360.0
    if args.clockwise:
        theta_order_value = (360.0 - theta) % 360.0
    else:
        theta_order_value = theta

    df["rho"] = rho
    df["theta_deg"] = theta
    df["theta_order_value"] = theta_order_value

    # Ring clustering by rho.
    if str(args.ring_count).lower() == "auto":
        ring_k = auto_k_elbow(df["rho"].to_numpy(), 2, min(9, len(df)-1))
        ring_mode = f"auto → {ring_k}"
    else:
        ring_k = int(args.ring_count)
        ring_mode = str(ring_k)

    ring_labels, ring_centers = one_d_kmeans(df["rho"].to_numpy(), ring_k)
    df["ring"] = ring_labels

    # Ordering columns.
    df = df.sort_values(["theta_order_value", "rho"]).reset_index(drop=True)
    df["polar_order_all"] = np.arange(1, len(df) + 1)

    df = df.sort_values(["ring", "theta_order_value"]).reset_index(drop=True)
    df["order_within_ring"] = df.groupby("ring").cumcount() + 1

    # A simple outward spiral: ring first, then angle.
    df["spiral_order"] = df.sort_values(["ring", "theta_order_value"]).reset_index().index + 1
    df = df.sort_values("id").reset_index(drop=True)

    # Save enriched CSV.
    df.to_csv(out / "circles_radial.csv", index=False)

    ring_summary = (
        df.groupby("ring")
          .agg(count=("id", "count"),
               mean_rho=("rho", "mean"),
               min_rho=("rho", "min"),
               max_rho=("rho", "max"),
               mean_radius=("radius", "mean"),
               radius_classes=("radius_class", lambda s: ",".join(map(str, sorted(set(map(int, s)))))))
          .reset_index()
    )
    ring_summary.to_csv(out / "ring_summary.csv", index=False)

    # Text sequences.
    all_seq = df.sort_values("theta_order_value")
    with open(out / "polar_sequence_all.txt", "w", encoding="utf-8") as f:
        f.write("# All circles sorted by polar angle\n")
        f.write("# Format: id:radius_class(ring)\n")
        f.write(" ".join(f"{int(r.id)}:{int(r.radius_class)}({int(r.ring)})" for _, r in all_seq.iterrows()))
        f.write("\n\n# Radius-class sequence only\n")
        f.write("".join(str(int(r.radius_class)) for _, r in all_seq.iterrows()) + "\n")

    with open(out / "polar_sequence_by_ring.txt", "w", encoding="utf-8") as f:
        f.write("# Circles sorted clockwise/CCW within each radial ring\n")
        for ring in sorted(df["ring"].unique()):
            sub = df[df["ring"] == ring].sort_values("theta_order_value")
            f.write(f"\nRing {int(ring)} | n={len(sub)} | mean_rho={sub['rho'].mean():.2f}\n")
            f.write("ids: " + " ".join(str(int(v)) for v in sub["id"]) + "\n")
            f.write("classes: " + "".join(str(int(v)) for v in sub["radius_class"]) + "\n")

    # Figures.
    fig, ax = plt.subplots(figsize=(11, 11))
    draw_circles(ax, df, "ring", "Radial rings overlay", label_col="ring")
    ax.scatter([cx], [cy], marker="+", s=120, linewidths=2)
    fig.tight_layout()
    fig.savefig(out / "rings_overlay.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 11))
    draw_circles(ax, df, "radius_class", "Radius classes with polar order", label_col="polar_order_all")
    ax.scatter([cx], [cy], marker="+", s=120, linewidths=2)
    fig.tight_layout()
    fig.savefig(out / "radial_order_overlay.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5.5))
    for ring in sorted(df["ring"].unique()):
        sub = df[df["ring"] == ring]
        ax.scatter(sub["theta_deg"], sub["rho"], label=f"ring {int(ring)}", s=45)
    ax.set_xlabel("theta [deg]")
    ax.set_ylabel("rho [px]")
    ax.set_title("Polar decomposition: angle vs distance from centre")
    ax.grid(True, alpha=0.25)
    ax.legend(ncol=2, fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "theta_rho_plot.png", dpi=180)
    plt.close(fig)

    # Summary.
    with open(out / "summary_radial.md", "w", encoding="utf-8") as f:
        f.write("# CCAT Radial Order Report\n\n")
        f.write(f"Input: `{Path(args.csv).name}`\n\n")
        f.write(f"Number of circles: **{len(df)}**\n\n")
        f.write(f"Estimated centre: **({cx:.2f}, {cy:.2f}) px**\n\n")
        f.write(f"Ring count: **{ring_mode}**\n\n")
        f.write("## Ring summary\n\n")
        f.write("| ring | count | mean rho | min rho | max rho | mean radius | radius classes |\n")
        f.write("|---:|---:|---:|---:|---:|---:|---|\n")
        for _, r in ring_summary.iterrows():
            f.write(
                f"| {int(r['ring'])} | {int(r['count'])} | {r['mean_rho']:.2f} | "
                f"{r['min_rho']:.2f} | {r['max_rho']:.2f} | {r['mean_radius']:.2f} | {r['radius_classes']} |\n"
            )
        f.write("\n## Outputs\n\n")
        for name in [
            "circles_radial.csv",
            "ring_summary.csv",
            "polar_sequence_all.txt",
            "polar_sequence_by_ring.txt",
            "rings_overlay.png",
            "radial_order_overlay.png",
            "theta_rho_plot.png",
        ]:
            f.write(f"- `{name}`\n")

    print(f"Wrote radial-order analysis to: {out}")


if __name__ == "__main__":
    main()
