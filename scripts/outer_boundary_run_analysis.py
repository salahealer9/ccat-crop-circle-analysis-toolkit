#!/usr/bin/env python3
"""
CCAT - Outer Boundary / Run Analysis

Purpose
-------
Localize the strongest signal seen in the 5-ring × C12 candidate system:
- the outer boundary / outer radial band
- the clockwise radius-symbol sequence around that boundary
- the longest circular run of equal radius-class symbols

Input CSV must contain at least x, y, and radius/r columns. An id column is optional.

Example
-------
python scripts/outer_boundary_run_analysis.py data/circles_drag_60.csv \
  --out output/outer_boundary_60 \
  --rings 5 --radius_classes 5 --sectors 12 --phase 27.091

Outputs
-------
outer_boundary_report.md
circles_outer_annotated.csv
outer_boundary_circles.csv
outer_boundary_sequence.txt
outer_boundary_overlay.png
outer_boundary_theta_gaps.png
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


SYMBOLS = list("ABCDEFGHIJKLMNOPQRSTUVWXYZ")


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    lower = {c.lower().strip(): c for c in df.columns}
    def pick(*names: str) -> Optional[str]:
        for name in names:
            if name in lower:
                return lower[name]
        return None

    xcol = pick("x", "cx", "center_x")
    ycol = pick("y", "cy", "center_y")
    rcol = pick("radius", "r", "rad")
    idcol = pick("id", "circle_id")

    missing = [name for name, col in [("x", xcol), ("y", ycol), ("radius", rcol)] if col is None]
    if missing:
        raise ValueError(f"Missing required columns: {missing}. Found columns: {list(df.columns)}")

    out = pd.DataFrame()
    if idcol is not None:
        ids = pd.to_numeric(df[idcol], errors="coerce")
        fallback = pd.Series(np.arange(1, len(df) + 1), index=df.index)
        out["id"] = ids.fillna(fallback).astype(int)
    else:
        out["id"] = np.arange(1, len(df) + 1, dtype=int)

    out["x"] = pd.to_numeric(df[xcol], errors="coerce")
    out["y"] = pd.to_numeric(df[ycol], errors="coerce")
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")
    out = out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)
    out["id"] = out["id"].astype(int)
    return out


def kmeans_1d(values: np.ndarray, k: int, n_iter: int = 100) -> Tuple[np.ndarray, np.ndarray]:
    """Simple deterministic 1D k-means. Returns labels 0..k-1 and centers."""
    values = np.asarray(values, dtype=float)
    if len(values) < k:
        raise ValueError(f"Need at least k={k} points; got {len(values)}")

    # Quantile initialization is stable for this kind of small geometry dataset.
    qs = np.linspace(0, 1, k + 2)[1:-1]
    centers = np.quantile(values, qs)

    for _ in range(n_iter):
        distances = np.abs(values[:, None] - centers[None, :])
        labels = np.argmin(distances, axis=1)
        new_centers = centers.copy()
        for j in range(k):
            mask = labels == j
            if mask.any():
                new_centers[j] = values[mask].mean()
        if np.allclose(new_centers, centers):
            break
        centers = new_centers

    # Sort labels by center value so class/ring numbers have meaning.
    order = np.argsort(centers)
    remap = {old: new for new, old in enumerate(order)}
    labels_sorted = np.array([remap[l] for l in labels], dtype=int)
    centers_sorted = centers[order]
    return labels_sorted, centers_sorted


def estimate_center(df: pd.DataFrame, override: Optional[str] = None) -> Tuple[float, float]:
    if override:
        try:
            x_str, y_str = override.split(",")
            return float(x_str), float(y_str)
        except Exception as exc:
            raise ValueError("--center must be formatted like '774.44,760.70'") from exc
    # For hand-digitized crop-circle data, a simple centroid is usually sufficient.
    return float(df["x"].mean()), float(df["y"].mean())


def circular_longest_run(symbols: List[str]) -> Tuple[int, int, str, int]:
    """
    Find the longest run of identical symbols in a circular sequence.
    Returns start_index, length, symbol, end_index, where indices are modulo n.
    """
    n = len(symbols)
    if n == 0:
        return 0, 0, "", 0
    if n == 1:
        return 0, 1, symbols[0], 0

    doubled = symbols + symbols
    best_start = 0
    best_len = 1
    best_sym = symbols[0]
    i = 0
    # Only starts in the first n positions are allowed; max length capped at n.
    while i < n:
        sym = doubled[i]
        j = i + 1
        while j < i + n and doubled[j] == sym:
            j += 1
        run_len = j - i
        if run_len > best_len:
            best_start = i
            best_len = run_len
            best_sym = sym
        i = max(j, i + 1)
    end_index = (best_start + best_len - 1) % n
    return best_start, best_len, best_sym, end_index


def angular_gap_degrees(theta_sorted: np.ndarray) -> np.ndarray:
    if len(theta_sorted) == 0:
        return np.array([])
    theta = np.sort(theta_sorted)
    gaps = np.diff(np.r_[theta, theta[0] + 360.0])
    return gaps


def sector_index(theta_deg: np.ndarray, sectors: int, phase_deg: float) -> np.ndarray:
    # 1-based sector index after subtracting phase.
    width = 360.0 / sectors
    return (np.floor(((theta_deg - phase_deg) % 360.0) / width).astype(int) + 1)


def write_report(
    path: Path,
    csv_name: str,
    df: pd.DataFrame,
    outer: pd.DataFrame,
    ring_centers: np.ndarray,
    radius_centers: np.ndarray,
    sequence: str,
    run_start: int,
    run_len: int,
    run_symbol: str,
    run_end: int,
    gaps: np.ndarray,
    rings: int,
    sectors: int,
    phase: float,
    center: Tuple[float, float],
) -> None:
    radius_vocab = (
        df.groupby(["symbol", "radius_class"], as_index=False)
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .sort_values("radius_class")
    )
    ring_summary = (
        df.groupby("ring", as_index=False)
        .agg(count=("id", "count"), mean_rho=("rho", "mean"), min_rho=("rho", "min"), max_rho=("rho", "max"), symbols=("symbol", lambda s: "".join(sorted(set(s)))))
    )

    outer_ids = " ".join(str(int(v)) for v in outer["id"].to_numpy())
    run_rows = outer[outer["in_longest_run"]].copy()
    run_ids = " ".join(str(int(v)) for v in run_rows["id"].to_numpy())

    md = []
    md.append("# CCAT Outer Boundary / Run Report\n")
    md.append(f"Input: `{csv_name}`\n")
    md.append(f"Number of circles: **{len(df)}**\n")
    md.append(f"Estimated centre: **({center[0]:.3f}, {center[1]:.3f}) px**\n")
    md.append(f"Coordinate scaffold: **{rings} rings × C{sectors} sectors**\n")
    md.append(f"Angular phase: **{phase:.3f}°**\n")
    md.append("\n## Radius vocabulary\n")
    md.append(radius_vocab.to_markdown(index=False, floatfmt=".3f"))
    md.append("\n\n## Ring summary\n")
    md.append(ring_summary.to_markdown(index=False, floatfmt=".3f"))
    md.append("\n\n## Outer boundary / outer radial band\n")
    md.append(f"Outer band selected as ring **{rings}**.\n")
    md.append(f"Outer-band circle count: **{len(outer)}**\n")
    md.append(f"Outer-band sequence clockwise: `{sequence}`\n")
    md.append(f"Outer-band IDs in clockwise order: `{outer_ids}`\n")
    md.append("\n### Longest same-symbol circular run\n")
    md.append(f"Run symbol: **{run_symbol}**\n")
    md.append(f"Run length: **{run_len}** of {len(outer)} outer-band circles\n")
    md.append(f"Run starts at outer order **{run_start + 1}** and ends at outer order **{run_end + 1}**.\n")
    md.append(f"Run circle IDs: `{run_ids}`\n")

    if len(gaps):
        md.append("\n## Outer angular gaps\n")
        md.append(f"Mean gap: **{float(np.mean(gaps)):.3f}°**\n")
        md.append(f"Min gap: **{float(np.min(gaps)):.3f}°**\n")
        md.append(f"Max gap: **{float(np.max(gaps)):.3f}°**\n")
        md.append(f"Gap std: **{float(np.std(gaps)):.3f}°**\n")

    md.append("\n## Interpretation\n")
    md.append("This report localizes the strongest structure found by the null test. ")
    md.append("A long same-symbol run in the outer radial band is evidence for a construction rule or boundary grammar, not by itself evidence for textual encoding. ")
    md.append("The next check is visual: confirm that the highlighted run corresponds to a real continuous boundary arc in the original image.\n")

    md.append("\n## Outputs\n")
    md.append("- `circles_outer_annotated.csv`\n")
    md.append("- `outer_boundary_circles.csv`\n")
    md.append("- `outer_boundary_sequence.txt`\n")
    md.append("- `outer_boundary_overlay.png`\n")
    md.append("- `outer_boundary_theta_gaps.png`\n")

    path.write_text("".join(md), encoding="utf-8")


def plot_outer_overlay(path: Path, df: pd.DataFrame, outer: pd.DataFrame, center: Tuple[float, float], rings: int, sectors: int, phase: float) -> None:
    fig, ax = plt.subplots(figsize=(9, 9))

    # All circles faint outlines.
    for _, row in df.iterrows():
        circ = Circle((row.x, row.y), row.radius, fill=False, linewidth=0.8, alpha=0.25)
        ax.add_patch(circ)

    # Outer ring bold; longest run even bolder.
    for _, row in outer.iterrows():
        lw = 3.0 if row.in_longest_run else 1.8
        alpha = 1.0 if row.in_longest_run else 0.65
        circ = Circle((row.x, row.y), row.radius, fill=False, linewidth=lw, alpha=alpha)
        ax.add_patch(circ)
        ax.text(row.x, row.y, f"{int(row.id)}\n{row.symbol}", ha="center", va="center", fontsize=8)

    cx, cy = center
    ax.plot([cx], [cy], marker="+", markersize=12)

    # Draw sector rays lightly using current plot extent after setting bounds below.
    xmin = float((df.x - df.radius).min()) - 40
    xmax = float((df.x + df.radius).max()) + 40
    ymin = float((df.y - df.radius).min()) - 40
    ymax = float((df.y + df.radius).max()) + 40
    R = max(xmax - xmin, ymax - ymin) * 0.7
    for k in range(sectors):
        ang = math.radians((phase + k * 360.0 / sectors) % 360.0)
        ax.plot([cx, cx + R * math.cos(ang)], [cy, cy + R * math.sin(ang)], linewidth=0.4, alpha=0.25)

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)  # image-like orientation
    ax.set_aspect("equal", adjustable="box")
    ax.set_title("Outer boundary / longest run overlay")
    ax.set_xlabel("x px")
    ax.set_ylabel("y px")
    fig.tight_layout()
    fig.savefig(path, dpi=220)
    plt.close(fig)


def plot_gaps(path: Path, outer: pd.DataFrame, gaps: np.ndarray) -> None:
    fig, ax = plt.subplots(figsize=(10, 4))
    x = np.arange(1, len(gaps) + 1)
    ax.bar(x, gaps)
    ax.set_xlabel("Outer boundary interval, clockwise order")
    ax.set_ylabel("Angular gap to next circle (degrees)")
    ax.set_title("Outer boundary angular gaps")
    ax.set_xticks(x)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze the outer boundary and longest same-symbol run in a crop-circle geometry CSV.")
    parser.add_argument("csv", help="Input circle CSV with id,x,y,radius columns")
    parser.add_argument("--out", default="output/outer_boundary", help="Output directory")
    parser.add_argument("--rings", type=int, default=5, help="Number of radial rings/bands")
    parser.add_argument("--radius_classes", type=int, default=5, help="Number of radius classes")
    parser.add_argument("--sectors", type=int, default=12, help="Number of angular sectors for annotation")
    parser.add_argument("--phase", type=float, default=0.0, help="Angular phase in degrees for sector indexing")
    parser.add_argument("--center", default=None, help="Optional fixed centre, formatted x,y")
    args = parser.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = normalize_columns(pd.read_csv(args.csv))
    cx, cy = estimate_center(df, args.center)

    df["dx"] = df["x"] - cx
    df["dy"] = df["y"] - cy
    df["rho"] = np.hypot(df["dx"], df["dy"])
    # Image coordinates have y downward, so use -dy for mathematical polar angle.
    df["theta_deg"] = (np.degrees(np.arctan2(-df["dy"], df["dx"])) + 360.0) % 360.0

    r_labels, r_centers = kmeans_1d(df["radius"].to_numpy(), args.radius_classes)
    df["radius_class"] = r_labels + 1
    df["symbol"] = [SYMBOLS[i] for i in r_labels]

    ring_labels, ring_centers = kmeans_1d(df["rho"].to_numpy(), args.rings)
    df["ring"] = ring_labels + 1
    df["sector"] = sector_index(df["theta_deg"].to_numpy(), args.sectors, args.phase)

    # Outer ring/band by largest radial class.
    outer = df[df["ring"] == args.rings].copy().sort_values("theta_deg").reset_index(drop=True)
    outer["outer_order"] = np.arange(1, len(outer) + 1)
    sequence = "".join(outer["symbol"].tolist())

    run_start, run_len, run_symbol, run_end = circular_longest_run(outer["symbol"].tolist())
    in_run = np.zeros(len(outer), dtype=bool)
    for j in range(run_len):
        in_run[(run_start + j) % len(outer)] = True
    outer["in_longest_run"] = in_run

    df = df.merge(outer[["id", "outer_order", "in_longest_run"]], on="id", how="left")
    df["outer_order"] = df["outer_order"].fillna(0).astype(int)
    df["in_longest_run"] = df["in_longest_run"].fillna(False).astype(bool)

    gaps = angular_gap_degrees(outer["theta_deg"].to_numpy())

    df.to_csv(outdir / "circles_outer_annotated.csv", index=False)
    outer.to_csv(outdir / "outer_boundary_circles.csv", index=False)
    (outdir / "outer_boundary_sequence.txt").write_text(
        f"outer_sequence_clockwise={sequence}\n"
        f"longest_run_symbol={run_symbol}\n"
        f"longest_run_length={run_len}\n"
        f"longest_run_start_order={run_start + 1}\n"
        f"longest_run_end_order={run_end + 1}\n",
        encoding="utf-8",
    )

    plot_outer_overlay(outdir / "outer_boundary_overlay.png", df, outer, (cx, cy), args.rings, args.sectors, args.phase)
    plot_gaps(outdir / "outer_boundary_theta_gaps.png", outer, gaps)

    write_report(
        outdir / "outer_boundary_report.md",
        Path(args.csv).name,
        df,
        outer,
        ring_centers,
        r_centers,
        sequence,
        run_start,
        run_len,
        run_symbol,
        run_end,
        gaps,
        args.rings,
        args.sectors,
        args.phase,
        (cx, cy),
    )

    print(f"Wrote {outdir / 'outer_boundary_report.md'}")
    print(f"Best check: cat {outdir / 'outer_boundary_report.md'}")


if __name__ == "__main__":
    main()
