#!/usr/bin/env python3
"""
CCAT candidate coordinate report.

Given digitized crop-circle circles (id,x,y,radius), freeze a candidate
ring/sector coordinate system and export symbolic matrices/sequences.

This is a focused follow-up after the stability probe. It does not claim a
message; it produces the clean symbolic surface needed for later decoding.

Example:
  python scripts/candidate_coordinate_report.py data/circles_drag.csv \
    --out output/candidate_5x12 --rings 5 --sectors 12 --phase auto
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Tuple

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

SYMBOLS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def read_circles(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    cols = {c.lower().strip(): c for c in df.columns}
    for name in ["x", "y"]:
        if name not in cols:
            raise ValueError(f"Missing required column '{name}'. Found {list(df.columns)}")
    if "id" not in cols:
        df["id"] = np.arange(1, len(df) + 1)
        cols["id"] = "id"
    rcol = None
    for name in ["radius", "r", "rad"]:
        if name in cols:
            rcol = cols[name]
            break
    if rcol is None:
        raise ValueError(f"Missing radius column: expected radius/r/rad. Found {list(df.columns)}")
    out = pd.DataFrame({
        "id": df[cols["id"]].astype(int),
        "x": df[cols["x"]].astype(float),
        "y": df[cols["y"]].astype(float),
        "radius": df[rcol].astype(float),
    })
    return out.sort_values("id").reset_index(drop=True)


def kmeans_1d(values: np.ndarray, k: int, n_iter: int = 200) -> Tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float)
    if k < 1:
        raise ValueError("k must be >= 1")
    if k > len(values):
        k = len(values)
    if k == 1:
        return np.zeros(len(values), dtype=int), np.array([float(np.mean(values))])

    # deterministic quantile initialization
    centers = np.percentile(values, np.linspace(0, 100, k + 2)[1:-1])
    for _ in range(n_iter):
        d = np.abs(values[:, None] - centers[None, :])
        labels = d.argmin(axis=1)
        new = centers.copy()
        for j in range(k):
            if np.any(labels == j):
                new[j] = values[labels == j].mean()
            else:
                new[j] = values[d.min(axis=1).argmax()]
        if np.allclose(new, centers):
            break
        centers = new

    order = np.argsort(centers)
    inv = np.zeros_like(order)
    inv[order] = np.arange(len(order))
    return inv[labels], centers[order]


def weighted_center(df: pd.DataFrame) -> Tuple[float, float]:
    w = np.maximum(df["radius"].to_numpy(), 1e-9)
    return float(np.average(df["x"], weights=w)), float(np.average(df["y"], weights=w))


def add_polar(df: pd.DataFrame, cx: float, cy: float) -> pd.DataFrame:
    out = df.copy()
    dx = out["x"].to_numpy() - cx
    dy = out["y"].to_numpy() - cy
    out["rho"] = np.sqrt(dx * dx + dy * dy)
    # Image coordinates: y increases downward. This still gives a consistent clockwise map.
    out["theta_deg"] = (np.degrees(np.arctan2(dy, dx)) + 360.0) % 360.0
    return out


def classify_radii(df: pd.DataFrame, k: int = 5) -> Tuple[pd.DataFrame, pd.DataFrame]:
    labels, centers = kmeans_1d(df["radius"].to_numpy(), k)
    out = df.copy()
    out["radius_class"] = labels + 1
    out["symbol"] = [SYMBOLS[i] for i in labels]
    vocab = []
    for j in range(k):
        sub = out[out["radius_class"] == j + 1]
        vocab.append({
            "symbol": SYMBOLS[j],
            "radius_class": j + 1,
            "count": int(len(sub)),
            "mean_radius": float(sub["radius"].mean()),
            "min_radius": float(sub["radius"].min()),
            "max_radius": float(sub["radius"].max()),
        })
    return out, pd.DataFrame(vocab)


def assign_rings(df: pd.DataFrame, rings: int) -> Tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    labels, centers = kmeans_1d(df["rho"].to_numpy(), rings)
    out = df.copy()
    out["ring"] = labels + 1

    # boundaries half-way between ring centroids for plotting
    boundaries = []
    for a, b in zip(centers[:-1], centers[1:]):
        boundaries.append((a + b) / 2.0)

    rows = []
    for r in range(1, rings + 1):
        sub = out[out["ring"] == r]
        rows.append({
            "ring": r,
            "count": int(len(sub)),
            "mean_rho": float(sub["rho"].mean()),
            "min_rho": float(sub["rho"].min()),
            "max_rho": float(sub["rho"].max()),
            "symbols": "".join(sorted(set(sub["symbol"].tolist()))),
        })
    return out, pd.DataFrame(rows), np.asarray(boundaries)


def sector_stats(df: pd.DataFrame, sectors: int, phase: float) -> dict:
    width = 360.0 / sectors
    s = np.floor(((df["theta_deg"].to_numpy() - phase) % 360.0) / width).astype(int)
    tmp = df.copy()
    tmp["sector"] = s + 1
    counts = tmp.groupby(["ring", "sector"]).size()
    occupied = int((counts > 0).sum())
    multi = int((counts > 1).sum())
    cells = int(tmp["ring"].nunique() * sectors)
    return {
        "phase": phase,
        "cells": cells,
        "occupied_cells": occupied,
        "empty_cells": cells - occupied,
        "multi_circle_cells": multi,
        "single_circle_cells": occupied - multi,
        "occupancy_fraction": occupied / cells if cells else 0.0,
        "multi_fraction_of_occupied": multi / occupied if occupied else 0.0,
    }


def choose_phase(df: pd.DataFrame, sectors: int, mode: str) -> float:
    if mode != "auto":
        return float(mode) % 360.0
    width = 360.0 / sectors
    phases = np.linspace(0.0, width, 361, endpoint=False)
    best = None
    for p in phases:
        st = sector_stats(df, sectors, p)
        # prefer no collisions, then many occupied cells; tiny deterministic phase penalty
        score = (st["single_circle_cells"] * 3.0 + st["occupied_cells"] * 0.5
                 - st["multi_circle_cells"] * 4.0 - 0.0001 * p)
        if best is None or score > best[0]:
            best = (score, p, st)
    return float(best[1])


def assign_sectors(df: pd.DataFrame, sectors: int, phase: float) -> pd.DataFrame:
    out = df.copy()
    width = 360.0 / sectors
    out["sector"] = np.floor(((out["theta_deg"] - phase) % 360.0) / width).astype(int) + 1
    out["sector_angle0_deg"] = phase + (out["sector"] - 1) * width
    return out


def build_matrices(df: pd.DataFrame, rings: int, sectors: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sym = pd.DataFrame(".", index=[f"ring_{r}" for r in range(1, rings + 1)], columns=[f"S{s:02d}" for s in range(1, sectors + 1)])
    ids = pd.DataFrame(".", index=sym.index, columns=sym.columns)
    counts = pd.DataFrame(0, index=sym.index, columns=sym.columns)
    for (r, s), sub in df.groupby(["ring", "sector"]):
        row = f"ring_{int(r)}"
        col = f"S{int(s):02d}"
        sub = sub.sort_values("theta_deg")
        sym.loc[row, col] = "".join(sub["symbol"].tolist())
        ids.loc[row, col] = ";".join(str(int(v)) for v in sub["id"].tolist())
        counts.loc[row, col] = len(sub)
    return sym, ids, counts


def sequences(df: pd.DataFrame, rings: int, sectors: int) -> dict:
    seqs = {}
    # global clockwise, by theta
    seqs["global_clockwise"] = "".join(df.sort_values("theta_deg")["symbol"])
    seqs["global_counterclockwise"] = "".join(df.sort_values("theta_deg", ascending=False)["symbol"])
    # rings inward-out, each clockwise
    parts = []
    for r in range(1, rings + 1):
        parts.append("".join(df[df["ring"] == r].sort_values("theta_deg")["symbol"]))
    seqs["rings_inward_clockwise"] = "|".join(parts)
    seqs["rings_inward_clockwise_contiguous"] = "".join(parts)
    # sectors around, outward
    parts = []
    for s in range(1, sectors + 1):
        parts.append("".join(df[df["sector"] == s].sort_values("ring")["symbol"]))
    seqs["sectors_clockwise_outward"] = "|".join(parts)
    seqs["sectors_clockwise_outward_contiguous"] = "".join(parts)
    # sectors around, inward
    parts = []
    for s in range(1, sectors + 1):
        parts.append("".join(df[df["sector"] == s].sort_values("ring", ascending=False)["symbol"]))
    seqs["sectors_clockwise_inward"] = "|".join(parts)
    seqs["sectors_clockwise_inward_contiguous"] = "".join(parts)
    return seqs


def entropy(s: str) -> float:
    s = "".join(ch for ch in s if ch in SYMBOLS)
    if not s:
        return 0.0
    vals, counts = np.unique(list(s), return_counts=True)
    p = counts / counts.sum()
    h = float(-(p * np.log2(p)).sum())
    return h / math.log2(len(vals)) if len(vals) > 1 else 0.0


def plot_overlay(df: pd.DataFrame, cx: float, cy: float, boundaries: np.ndarray, sectors: int, phase: float, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 10))
    # sector rays
    max_extent = float(max((df["rho"] + df["radius"]).max() * 1.08, 1.0))
    width = 360.0 / sectors
    for s in range(sectors):
        ang = math.radians(phase + s * width)
        ax.plot([cx, cx + max_extent * math.cos(ang)], [cy, cy + max_extent * math.sin(ang)], lw=0.7, alpha=0.35)
    # ring boundaries
    for b in boundaries:
        ax.add_patch(Circle((cx, cy), b, fill=False, lw=0.8, ls="--", alpha=0.5))
    # circles + labels
    for _, row in df.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, lw=1.4))
        ax.text(row.x, row.y, f"{int(row.ring)}.{int(row.sector)}\n{row.symbol}{int(row.id)}", ha="center", va="center", fontsize=6)
    ax.scatter([cx], [cy], marker="+", s=80)
    xmin = float((df["x"] - df["radius"]).min() - 40)
    xmax = float((df["x"] + df["radius"]).max() + 40)
    ymin = float((df["y"] - df["radius"]).min() - 40)
    ymax = float((df["y"] + df["radius"]).max() + 40)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)  # image-style orientation
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(f"Candidate coordinate system: {len(boundaries)+1} rings × C{sectors}, phase={phase:.2f}°")
    ax.set_xlabel("x [px]")
    ax.set_ylabel("y [px]")
    fig.tight_layout()
    fig.savefig(outpath, dpi=200)
    plt.close(fig)


def plot_matrix(counts: pd.DataFrame, symbols: pd.DataFrame, outpath: Path) -> None:
    arr = counts.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(12, 4.8))
    im = ax.imshow(arr, aspect="auto")
    ax.set_xticks(range(symbols.shape[1]))
    ax.set_xticklabels(symbols.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(symbols.shape[0]))
    ax.set_yticklabels(symbols.index, fontsize=8)
    for i in range(symbols.shape[0]):
        for j in range(symbols.shape[1]):
            ax.text(j, i, symbols.iat[i, j], ha="center", va="center", fontsize=7)
    ax.set_title("Symbolic ring/sector matrix; color = number of circles in cell")
    fig.colorbar(im, ax=ax, shrink=0.8)
    fig.tight_layout()
    fig.savefig(outpath, dpi=200)
    plt.close(fig)


def write_report(outdir: Path, input_path: str, df: pd.DataFrame, vocab: pd.DataFrame, ring_summary: pd.DataFrame,
                 stats: dict, symbols: pd.DataFrame, seqs: dict, rings: int, sectors: int, phase: float) -> None:
    lines = []
    lines.append("# CCAT Candidate Coordinate Report")
    lines.append("")
    lines.append(f"Input: `{Path(input_path).name}`")
    lines.append("")
    lines.append(f"Candidate coordinate system: **{rings} rings × C{sectors} sectors**")
    lines.append(f"Angular phase: **{phase:.3f}°**")
    lines.append(f"Number of circles: **{len(df)}**")
    lines.append("")
    lines.append("## Why this candidate")
    lines.append("")
    lines.append("This report is intended for the coordinate system selected by the stability probe. It freezes the coordinate system and exports the symbolic surface used for later decoding tests.")
    lines.append("")
    lines.append("## Radius vocabulary")
    lines.append("")
    lines.append(vocab.to_markdown(index=False, floatfmt=".3f"))
    lines.append("")
    lines.append("## Ring summary")
    lines.append("")
    lines.append(ring_summary.to_markdown(index=False, floatfmt=".3f"))
    lines.append("")
    lines.append("## Cell statistics")
    lines.append("")
    for k in ["cells", "occupied_cells", "empty_cells", "multi_circle_cells", "single_circle_cells", "occupancy_fraction", "multi_fraction_of_occupied"]:
        v = stats[k]
        if isinstance(v, float):
            lines.append(f"- {k}: **{v:.3f}**")
        else:
            lines.append(f"- {k}: **{v}**")
    lines.append("")
    lines.append("## Symbolic matrix")
    lines.append("")
    lines.append(symbols.to_markdown())
    lines.append("")
    lines.append("## Main candidate sequences")
    lines.append("")
    for name, seq in seqs.items():
        clean = "".join(ch for ch in seq if ch in SYMBOLS)
        lines.append(f"### {name}")
        lines.append("")
        lines.append(f"Length: **{len(clean)}**, normalized entropy: **{entropy(clean):.3f}**")
        lines.append("")
        lines.append("```text")
        lines.append(seq)
        lines.append("```")
        lines.append("")
    lines.append("## Output files")
    lines.append("")
    for p in ["candidate_circles.csv", "radius_vocabulary.csv", "ring_summary.csv", f"symbol_matrix_C{sectors}.csv", f"id_matrix_C{sectors}.csv", f"count_matrix_C{sectors}.csv", "candidate_sequences.txt", "candidate_overlay.png", "symbolic_matrix.png", "candidate_signature.json"]:
        lines.append(f"- `{p}`")
    lines.append("")
    lines.append("## Next gate")
    lines.append("")
    lines.append("If this matrix remains visually and numerically coherent, the next step is not ASCII decoding yet; it is to test whether the same ring/sector grammar is stable under small changes to circle measurements and whether any sequence is more structured than shuffled controls with the same radius vocabulary.")
    (outdir / "candidate_report.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="Input CSV with id,x,y,radius")
    ap.add_argument("--out", default="output/candidate_coordinate", help="Output folder")
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--sectors", type=int, default=12)
    ap.add_argument("--phase", default="auto", help="Angular phase in degrees, or 'auto'")
    ap.add_argument("--radius_classes", type=int, default=5)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = read_circles(args.csv)
    cx, cy = weighted_center(df)
    df = add_polar(df, cx, cy)
    df, vocab = classify_radii(df, args.radius_classes)
    df, ring_summary, boundaries = assign_rings(df, args.rings)
    phase = choose_phase(df, args.sectors, args.phase)
    df = assign_sectors(df, args.sectors, phase)
    stats = sector_stats(df, args.sectors, phase)
    sym, ids, counts = build_matrices(df, args.rings, args.sectors)
    seqs = sequences(df, args.rings, args.sectors)

    df.to_csv(outdir / "candidate_circles.csv", index=False)
    vocab.to_csv(outdir / "radius_vocabulary.csv", index=False)
    ring_summary.to_csv(outdir / "ring_summary.csv", index=False)
    sym.to_csv(outdir / f"symbol_matrix_C{args.sectors}.csv")
    ids.to_csv(outdir / f"id_matrix_C{args.sectors}.csv")
    counts.to_csv(outdir / f"count_matrix_C{args.sectors}.csv")
    with (outdir / "candidate_sequences.txt").open("w", encoding="utf-8") as f:
        for name, seq in seqs.items():
            clean = "".join(ch for ch in seq if ch in SYMBOLS)
            f.write(f"## {name}\n")
            f.write(f"length={len(clean)} normalized_entropy={entropy(clean):.6f}\n")
            f.write(seq + "\n\n")
    signature = {
        "input": str(args.csv),
        "n_circles": int(len(df)),
        "center_x": cx,
        "center_y": cy,
        "rings": args.rings,
        "sectors": args.sectors,
        "phase_deg": phase,
        "cell_stats": stats,
        "radius_vocabulary": vocab.to_dict(orient="records"),
        "ring_summary": ring_summary.to_dict(orient="records"),
    }
    (outdir / "candidate_signature.json").write_text(json.dumps(signature, indent=2), encoding="utf-8")

    plot_overlay(df, cx, cy, boundaries, args.sectors, phase, outdir / "candidate_overlay.png")
    plot_matrix(counts, sym, outdir / "symbolic_matrix.png")
    write_report(outdir, args.csv, df, vocab, ring_summary, stats, sym, seqs, args.rings, args.sectors, phase)
    print(f"Wrote candidate coordinate report to: {outdir}")
    print(f"Open: {outdir / 'candidate_report.md'}")


if __name__ == "__main__":
    main()
