#!/usr/bin/env python3
"""
CCAT stability probe.

Purpose
-------
Given a digitized crop-circle geometry CSV with columns id,x,y,radius, test whether
candidate ring/sector coordinate systems remain stable when the estimated centre
and angular phase are perturbed.

This does NOT decode the crop circle. It ranks coordinate systems by robustness:
- ring stability
- sector stability
- ring+sector cell stability
- collision rate in ring/sector cells
- occupancy fraction

Example
-------
python scripts/stability_probe_analysis.py data/circles_drag.csv \
  --out output/stability_probe \
  --n_values 7,11,12,13,19,20 \
  --ring_counts 5,6,7,8 \
  --trials 300
"""

from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


SYMBOLS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def read_circles(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    cols = {c.lower(): c for c in df.columns}
    required = ["x", "y"]
    for c in required:
        if c not in cols:
            raise ValueError(f"Missing required column: {c}. Found columns: {list(df.columns)}")
    if "radius" in cols:
        rcol = cols["radius"]
    elif "r" in cols:
        rcol = cols["r"]
    else:
        raise ValueError(f"Missing radius column. Expected 'radius' or 'r'. Found columns: {list(df.columns)}")
    out = pd.DataFrame()
    out["id"] = df[cols["id"]] if "id" in cols else np.arange(1, len(df) + 1)
    out["x"] = df[cols["x"]].astype(float)
    out["y"] = df[cols["y"]].astype(float)
    out["radius"] = df[rcol].astype(float)
    return out.sort_values("id").reset_index(drop=True)


def kmeans_1d(values: np.ndarray, k: int, n_iter: int = 100) -> Tuple[np.ndarray, np.ndarray]:
    """Small deterministic 1D k-means; returns labels 0..k-1 ordered by centroid."""
    values = np.asarray(values, dtype=float)
    if len(values) < k:
        raise ValueError(f"Cannot cluster {len(values)} values into k={k} groups")
    # percentile initial centers are stable for 1D geometry data
    qs = np.linspace(0, 100, k + 2)[1:-1]
    centers = np.percentile(values, qs)
    for _ in range(n_iter):
        dist = np.abs(values[:, None] - centers[None, :])
        labels = dist.argmin(axis=1)
        new_centers = centers.copy()
        for j in range(k):
            if np.any(labels == j):
                new_centers[j] = values[labels == j].mean()
        if np.allclose(new_centers, centers):
            break
        centers = new_centers
    order = np.argsort(centers)
    remap = {old: new for new, old in enumerate(order)}
    labels_ordered = np.array([remap[int(l)] for l in labels], dtype=int)
    centers_ordered = centers[order]
    return labels_ordered, centers_ordered


def add_radius_symbols(df: pd.DataFrame, k: int = 5) -> Tuple[pd.DataFrame, pd.DataFrame]:
    labels, centers = kmeans_1d(df["radius"].values, k)
    out = df.copy()
    out["radius_class"] = labels + 1
    out["symbol"] = [SYMBOLS[i] for i in labels]
    vocab = []
    for i in range(k):
        mask = labels == i
        vocab.append({
            "symbol": SYMBOLS[i],
            "radius_class": i + 1,
            "count": int(mask.sum()),
            "mean_radius": float(df.loc[mask, "radius"].mean()),
            "min_radius": float(df.loc[mask, "radius"].min()),
            "max_radius": float(df.loc[mask, "radius"].max()),
        })
    return out, pd.DataFrame(vocab)


def polar(df: pd.DataFrame, cx: float, cy: float) -> Tuple[np.ndarray, np.ndarray]:
    dx = df["x"].values - cx
    dy = df["y"].values - cy
    rho = np.hypot(dx, dy)
    theta = (np.degrees(np.arctan2(dy, dx)) + 360.0) % 360.0
    return rho, theta


def assign_rings(rho: np.ndarray, ring_count: int) -> Tuple[np.ndarray, np.ndarray]:
    labels, centers = kmeans_1d(rho, ring_count)
    return labels + 1, centers


def assign_sectors(theta: np.ndarray, n: int, start_angle_deg: float) -> np.ndarray:
    rel = (theta - start_angle_deg) % 360.0
    sector = np.floor(rel / (360.0 / n)).astype(int) + 1
    sector = np.clip(sector, 1, n)
    return sector


def cell_quality(rings: np.ndarray, sectors: np.ndarray, ring_count: int, n: int) -> Dict[str, float]:
    cells: Dict[Tuple[int, int], int] = {}
    for r, s in zip(rings, sectors):
        cells[(int(r), int(s))] = cells.get((int(r), int(s)), 0) + 1
    occupied = len(cells)
    multi = sum(1 for v in cells.values() if v > 1)
    total = ring_count * n
    return {
        "cells": total,
        "occupied_cells": occupied,
        "empty_cells": total - occupied,
        "multi_circle_cells": multi,
        "single_circle_cells": sum(1 for v in cells.values() if v == 1),
        "occupancy_fraction": occupied / total if total else 0.0,
        "multi_fraction_of_occupied": multi / occupied if occupied else 0.0,
    }


def sequence_for(df: pd.DataFrame, rings: np.ndarray, sectors: np.ndarray, ring_count: int, n: int) -> str:
    temp = df.copy()
    temp["ring"] = rings
    temp["sector"] = sectors
    temp = temp.sort_values(["ring", "sector", "rho", "id"] if "rho" in temp.columns else ["ring", "sector", "id"])
    return "".join(temp["symbol"].astype(str).tolist())


def run_stability(
    df: pd.DataFrame,
    n_values: List[int],
    ring_counts: List[int],
    trials: int,
    center_jitter_px: float,
    phase_jitter_deg: float,
    seed: int,
) -> Tuple[pd.DataFrame, Dict[Tuple[int, int], pd.DataFrame]]:
    rng = np.random.default_rng(seed)
    base_cx = float(df["x"].mean())
    base_cy = float(df["y"].mean())
    rows = []
    detail: Dict[Tuple[int, int], pd.DataFrame] = {}

    for ring_count in ring_counts:
        base_rho, base_theta = polar(df, base_cx, base_cy)
        base_rings, base_ring_centers = assign_rings(base_rho, ring_count)
        base_start = float(base_theta.min())

        for n in n_values:
            base_sectors = assign_sectors(base_theta, n, base_start)
            base_quality = cell_quality(base_rings, base_sectors, ring_count, n)
            trial_rows = []

            for t in range(trials):
                # Uniform jitter inside a disk for centre; angular phase is independent.
                angle = rng.uniform(0, 2 * math.pi)
                rad = center_jitter_px * math.sqrt(rng.uniform(0, 1))
                cx = base_cx + rad * math.cos(angle)
                cy = base_cy + rad * math.sin(angle)
                phase = rng.uniform(-phase_jitter_deg, phase_jitter_deg)

                rho, theta = polar(df, cx, cy)
                rings, _ = assign_rings(rho, ring_count)
                sectors = assign_sectors(theta, n, base_start + phase)
                q = cell_quality(rings, sectors, ring_count, n)

                ring_stab = float(np.mean(rings == base_rings))
                sector_stab = float(np.mean(sectors == base_sectors))
                cell_stab = float(np.mean((rings == base_rings) & (sectors == base_sectors)))
                trial_rows.append({
                    "trial": t,
                    "n": n,
                    "ring_count": ring_count,
                    "center_dx": cx - base_cx,
                    "center_dy": cy - base_cy,
                    "phase_deg": phase,
                    "ring_stability": ring_stab,
                    "sector_stability": sector_stab,
                    "cell_stability": cell_stab,
                    **q,
                })

            dtr = pd.DataFrame(trial_rows)
            detail[(ring_count, n)] = dtr
            rows.append({
                "ring_count": ring_count,
                "n": n,
                "base_start_angle_deg": base_start,
                "base_occupied_cells": base_quality["occupied_cells"],
                "base_empty_cells": base_quality["empty_cells"],
                "base_multi_circle_cells": base_quality["multi_circle_cells"],
                "base_occupancy_fraction": base_quality["occupancy_fraction"],
                "base_multi_fraction_of_occupied": base_quality["multi_fraction_of_occupied"],
                "mean_ring_stability": dtr["ring_stability"].mean(),
                "std_ring_stability": dtr["ring_stability"].std(),
                "mean_sector_stability": dtr["sector_stability"].mean(),
                "std_sector_stability": dtr["sector_stability"].std(),
                "mean_cell_stability": dtr["cell_stability"].mean(),
                "std_cell_stability": dtr["cell_stability"].std(),
                "mean_occupancy_fraction": dtr["occupancy_fraction"].mean(),
                "mean_multi_fraction_of_occupied": dtr["multi_fraction_of_occupied"].mean(),
            })

    scores = pd.DataFrame(rows)
    # Balanced score: robust cell assignment, low collisions, but not too sparse.
    scores["balanced_score"] = (
        scores["mean_cell_stability"]
        * (1.0 - scores["mean_multi_fraction_of_occupied"])
        * np.sqrt(scores["mean_occupancy_fraction"].clip(lower=1e-9))
    )
    scores = scores.sort_values("balanced_score", ascending=False).reset_index(drop=True)
    return scores, detail


def make_heatmap(scores: pd.DataFrame, value: str, outpath: Path, title: str) -> None:
    piv = scores.pivot(index="ring_count", columns="n", values=value).sort_index()
    fig, ax = plt.subplots(figsize=(9, 5))
    im = ax.imshow(piv.values, aspect="auto", origin="lower")
    ax.set_xticks(np.arange(len(piv.columns)))
    ax.set_xticklabels([str(c) for c in piv.columns])
    ax.set_yticks(np.arange(len(piv.index)))
    ax.set_yticklabels([str(i) for i in piv.index])
    ax.set_xlabel("sector count n")
    ax.set_ylabel("ring count")
    ax.set_title(title)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            val = piv.values[i, j]
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, label=value)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def make_best_overlay(df: pd.DataFrame, ring_count: int, n: int, outpath: Path) -> pd.DataFrame:
    cx = float(df["x"].mean())
    cy = float(df["y"].mean())
    rho, theta = polar(df, cx, cy)
    rings, ring_centers = assign_rings(rho, ring_count)
    start = float(theta.min())
    sectors = assign_sectors(theta, n, start)
    out = df.copy()
    out["rho"] = rho
    out["theta"] = theta
    out["ring"] = rings
    out["sector"] = sectors
    out["cell"] = [f"R{r:02d}S{s:02d}" for r, s in zip(rings, sectors)]

    xmin = float((df["x"] - df["radius"]).min() - 30)
    xmax = float((df["x"] + df["radius"]).max() + 30)
    ymin = float((df["y"] - df["radius"]).min() - 30)
    ymax = float((df["y"] + df["radius"]).max() + 30)

    fig, ax = plt.subplots(figsize=(10, 10))
    for _, row in out.iterrows():
        circ = Circle((row.x, row.y), row.radius, fill=False, linewidth=1.2)
        ax.add_patch(circ)
        ax.text(row.x, row.y, f"{int(row.id)}\n{row.symbol}{int(row.ring)}.{int(row.sector)}", ha="center", va="center", fontsize=6)

    # ring boundaries halfway between sorted ring centres
    rc = np.sort(ring_centers)
    boundaries = []
    for a, b in zip(rc[:-1], rc[1:]):
        boundaries.append((a + b) / 2)
    for rr in boundaries:
        ax.add_patch(Circle((cx, cy), rr, fill=False, linestyle="--", linewidth=0.8, alpha=0.8))

    # sector rays
    maxr = max(xmax - xmin, ymax - ymin)
    for k in range(n):
        ang = math.radians(start + k * 360.0 / n)
        ax.plot([cx, cx + maxr * math.cos(ang)], [cy, cy + maxr * math.sin(ang)], linewidth=0.5, alpha=0.6)

    ax.scatter([cx], [cy], marker="+", s=80)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)  # image coordinates
    ax.set_title(f"Best candidate ring/sector grid: rings={ring_count}, C{n}")
    fig.tight_layout()
    fig.savefig(outpath, dpi=220)
    plt.close(fig)
    return out


def make_summary(path: Path, args: argparse.Namespace, scores: pd.DataFrame, vocab: pd.DataFrame) -> None:
    best = scores.iloc[0]
    lines = []
    lines.append("# CCAT Stability Probe Report\n")
    lines.append(f"Input: `{Path(args.input_csv).name}`\n")
    lines.append(f"Trials per candidate: **{args.trials}**\n")
    lines.append(f"Centre jitter radius: **±{args.center_jitter_px:.1f} px**\n")
    lines.append(f"Angular phase jitter: **±{args.phase_jitter_deg:.1f}°**\n")
    lines.append("## Radius vocabulary\n")
    lines.append(vocab.to_markdown(index=False, floatfmt=".3f"))
    lines.append("\n\n## Best coordinate-system candidates\n")
    show_cols = [
        "rank", "ring_count", "n", "balanced_score", "mean_cell_stability",
        "mean_ring_stability", "mean_sector_stability", "mean_occupancy_fraction",
        "mean_multi_fraction_of_occupied", "base_occupied_cells", "base_multi_circle_cells",
    ]
    temp = scores.copy().head(args.top).reset_index(drop=True)
    temp.insert(0, "rank", np.arange(1, len(temp) + 1))
    lines.append(temp[show_cols].to_markdown(index=False, floatfmt=".3f"))
    lines.append("\n\n## Current verdict\n")
    lines.append(
        f"The highest balanced score is for **{int(best.ring_count)} rings with C{int(best.n)} sectors**. "
        "This does not prove a decoding; it means that this ring/sector coordinate system is currently the most stable compromise between cell robustness, cell occupancy, and avoiding collisions.\n"
    )
    lines.append("\n## Output files\n")
    lines.append("- `stability_scores.csv`\n")
    lines.append("- `radius_vocabulary.csv`\n")
    lines.append("- `best_candidate_circles.csv`\n")
    lines.append("- `best_candidate_overlay.png`\n")
    lines.append("- `balanced_score_heatmap.png`\n")
    lines.append("- `cell_stability_heatmap.png`\n")
    lines.append("- `collision_fraction_heatmap.png`\n")
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_ints(s: str) -> List[int]:
    return [int(x.strip()) for x in s.split(",") if x.strip()]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("input_csv")
    ap.add_argument("--out", default="output/stability_probe")
    ap.add_argument("--n_values", default="7,11,12,13,19,20")
    ap.add_argument("--ring_counts", default="5,6,7,8")
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--trials", type=int, default=300)
    ap.add_argument("--center_jitter_px", type=float, default=15.0)
    ap.add_argument("--phase_jitter_deg", type=float, default=8.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--top", type=int, default=12)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    df = read_circles(args.input_csv)
    df, vocab = add_radius_symbols(df, args.radius_classes)
    n_values = parse_ints(args.n_values)
    ring_counts = parse_ints(args.ring_counts)

    scores, detail = run_stability(
        df=df,
        n_values=n_values,
        ring_counts=ring_counts,
        trials=args.trials,
        center_jitter_px=args.center_jitter_px,
        phase_jitter_deg=args.phase_jitter_deg,
        seed=args.seed,
    )

    scores.to_csv(outdir / "stability_scores.csv", index=False)
    vocab.to_csv(outdir / "radius_vocabulary.csv", index=False)
    best = scores.iloc[0]
    best_circles = make_best_overlay(df, int(best.ring_count), int(best.n), outdir / "best_candidate_overlay.png")
    best_circles.to_csv(outdir / "best_candidate_circles.csv", index=False)

    make_heatmap(scores, "balanced_score", outdir / "balanced_score_heatmap.png", "Balanced stability score")
    make_heatmap(scores, "mean_cell_stability", outdir / "cell_stability_heatmap.png", "Mean ring+sector cell stability")
    make_heatmap(scores, "mean_multi_fraction_of_occupied", outdir / "collision_fraction_heatmap.png", "Mean multi-circle cell fraction")

    # Write details for the best candidate only, to avoid clutter.
    detail[(int(best.ring_count), int(best.n))].to_csv(outdir / "best_candidate_trials.csv", index=False)
    make_summary(outdir / "summary_stability.md", args, scores, vocab)
    print(f"Wrote stability probe outputs to {outdir}")
    print(f"Best candidate: rings={int(best.ring_count)}, C{int(best.n)}, balanced_score={best.balanced_score:.3f}")


if __name__ == "__main__":
    main()
