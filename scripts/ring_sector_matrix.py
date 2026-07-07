#!/usr/bin/env python3
"""
CCAT small module: ring + sector symbolic matrix.

Input: a circle geometry CSV with columns:
    id,x,y,radius

Outputs, for each requested sector count N:
    ring_sector_matrix_C{N}.csv
    ring_sector_long_C{N}.csv
    sector_summary_C{N}.csv
    ring_sequences_C{N}.txt
    sector_sequences_C{N}.txt
    spiral_sequences_C{N}.txt
    matrix_overlay_C{N}.png

Plus global:
    circles_ring_sector.csv
    ring_summary.csv
    summary_ring_sector.md

This is intentionally simple and reproducible: it converts measured geometry into
symbolic sequences without claiming a decoding.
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


# -----------------------------
# Small numerical helpers
# -----------------------------


def ensure_columns(df: pd.DataFrame) -> pd.DataFrame:
    cols = {c.lower().strip(): c for c in df.columns}
    required = ["id", "x", "y"]
    for c in required:
        if c not in cols:
            raise ValueError(f"Input CSV must contain column '{c}'. Found: {list(df.columns)}")

    # Accept radius, r, rad
    radius_col = None
    for name in ["radius", "r", "rad"]:
        if name in cols:
            radius_col = cols[name]
            break
    if radius_col is None:
        raise ValueError("Input CSV must contain a radius column named radius, r, or rad.")

    out = pd.DataFrame()
    out["id"] = df[cols["id"]].astype(int)
    out["x"] = df[cols["x"]].astype(float)
    out["y"] = df[cols["y"]].astype(float)
    out["radius"] = df[radius_col].astype(float)
    return out.sort_values("id").reset_index(drop=True)


def weighted_center(df: pd.DataFrame, mode: str = "radius") -> Tuple[float, float]:
    if mode == "mean":
        return float(df["x"].mean()), float(df["y"].mean())
    if mode == "area":
        w = np.maximum(df["radius"].to_numpy(), 1e-9) ** 2
    else:
        w = np.maximum(df["radius"].to_numpy(), 1e-9)
    x = float(np.average(df["x"].to_numpy(), weights=w))
    y = float(np.average(df["y"].to_numpy(), weights=w))
    return x, y


def kmeans_1d(values: np.ndarray, k: int, n_iter: int = 100) -> Tuple[np.ndarray, np.ndarray]:
    """Tiny deterministic 1D k-means. Returns labels 0..k-1 and sorted centers."""
    values = np.asarray(values, dtype=float)
    if k <= 1:
        return np.zeros(len(values), dtype=int), np.array([values.mean()])
    if k > len(values):
        k = len(values)

    # deterministic quantile initialization
    qs = np.linspace(0, 1, k + 2)[1:-1]
    centers = np.quantile(values, qs)

    for _ in range(n_iter):
        d = np.abs(values[:, None] - centers[None, :])
        labels = d.argmin(axis=1)
        new_centers = centers.copy()
        for j in range(k):
            if np.any(labels == j):
                new_centers[j] = values[labels == j].mean()
            else:
                # empty cluster: re-seed at a value farthest from current centers
                nearest = d.min(axis=1)
                new_centers[j] = values[nearest.argmax()]
        if np.allclose(new_centers, centers):
            break
        centers = new_centers

    # sort centers and relabel accordingly
    order = np.argsort(centers)
    inv = np.zeros_like(order)
    inv[order] = np.arange(len(order))
    labels_sorted = inv[labels]
    centers_sorted = centers[order]
    return labels_sorted, centers_sorted


def silhouette_1d(values: np.ndarray, labels: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels)
    unique = np.unique(labels)
    if len(unique) < 2 or len(unique) >= len(values):
        return -1.0
    score = []
    for i, v in enumerate(values):
        same = values[labels == labels[i]]
        if len(same) <= 1:
            a = 0.0
        else:
            a = float(np.mean(np.abs(same[same != v] - v))) if np.any(same != v) else 0.0
        b_vals = []
        for lab in unique:
            if lab == labels[i]:
                continue
            other = values[labels == lab]
            if len(other):
                b_vals.append(float(np.mean(np.abs(other - v))))
        b = min(b_vals) if b_vals else 0.0
        denom = max(a, b)
        score.append(0.0 if denom == 0 else (b - a) / denom)
    return float(np.mean(score))


def auto_ring_count(rho: np.ndarray, k_min: int = 3, k_max: int = 9) -> int:
    n = len(rho)
    k_max = min(k_max, max(k_min, n - 1))
    best_k, best_s = k_min, -999.0
    # mild penalty prevents over-fragmentation when scores are close
    for k in range(k_min, k_max + 1):
        labels, _ = kmeans_1d(rho, k)
        s = silhouette_1d(rho, labels) - 0.015 * k
        if s > best_s:
            best_k, best_s = k, s
    return best_k


def class_letters(n: int) -> Dict[int, str]:
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    return {i + 1: letters[i] if i < len(letters) else f"C{i+1}" for i in range(n)}


def angular_gap_start(theta: np.ndarray) -> float:
    """Return a boundary angle placed in the largest empty angular gap."""
    th = np.sort(theta % 360.0)
    if len(th) == 0:
        return 0.0
    gaps = np.diff(np.r_[th, th[0] + 360.0])
    i = int(np.argmax(gaps))
    # start/boundary halfway through the largest gap
    return float((th[i] + gaps[i] / 2.0) % 360.0)


def assign_sector(theta: np.ndarray, n: int, theta_start: float) -> np.ndarray:
    width = 360.0 / n
    rel = (theta - theta_start) % 360.0
    return np.floor(rel / width).astype(int) + 1


def sector_center_angle(sector: int, n: int, theta_start: float) -> float:
    width = 360.0 / n
    return (theta_start + (sector - 0.5) * width) % 360.0


# -----------------------------
# Matrix/sequences
# -----------------------------


def make_long_table(df: pd.DataFrame, n_sectors: int, theta_start: float) -> pd.DataFrame:
    d = df.copy()
    d["sector"] = assign_sector(d["theta"].to_numpy(), n_sectors, theta_start)
    d["sector_theta_center"] = [sector_center_angle(s, n_sectors, theta_start) for s in d["sector"]]
    return d.sort_values(["ring", "sector", "theta", "rho", "id"]).reset_index(drop=True)


def cell_symbol(group: pd.DataFrame) -> str:
    if len(group) == 0:
        return "."
    # Sort by theta inside cell; use radius-class letters. If multiple, concatenate.
    g = group.sort_values(["theta", "rho", "id"])
    return "".join(g["radius_symbol"].astype(str).tolist())


def cell_ids(group: pd.DataFrame) -> str:
    if len(group) == 0:
        return ""
    g = group.sort_values(["theta", "rho", "id"])
    return ";".join(str(int(i)) for i in g["id"])


def create_matrix_tables(d: pd.DataFrame, n_sectors: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    rings = list(range(1, int(d["ring"].max()) + 1))
    sectors = list(range(1, n_sectors + 1))

    symbol_mat = pd.DataFrame(index=rings, columns=sectors, dtype=str)
    id_mat = pd.DataFrame(index=rings, columns=sectors, dtype=str)
    long_rows = []

    for ring in rings:
        for sec in sectors:
            g = d[(d["ring"] == ring) & (d["sector"] == sec)]
            sym = cell_symbol(g)
            ids = cell_ids(g)
            symbol_mat.loc[ring, sec] = sym
            id_mat.loc[ring, sec] = ids
            long_rows.append({
                "ring": ring,
                "sector": sec,
                "count": len(g),
                "symbol": sym,
                "ids": ids,
                "radius_classes": ";".join(str(int(c)) for c in g.sort_values(["theta", "rho", "id"])["radius_class"].tolist()),
                "mean_rho": float(g["rho"].mean()) if len(g) else np.nan,
                "mean_radius": float(g["radius"].mean()) if len(g) else np.nan,
            })

    symbol_mat.index.name = "ring"
    symbol_mat.columns = [f"sector_{c}" for c in symbol_mat.columns]
    id_mat.index.name = "ring"
    id_mat.columns = [f"sector_{c}" for c in id_mat.columns]
    long_df = pd.DataFrame(long_rows)
    return symbol_mat, id_mat, long_df


def write_sequences(symbol_mat: pd.DataFrame, outdir: Path, n: int) -> None:
    rings = list(symbol_mat.index)
    sectors = list(symbol_mat.columns)

    # ring-wise clockwise sequence
    lines = []
    for ring in rings:
        seq = " ".join(str(symbol_mat.loc[ring, c]) for c in sectors)
        compact = "".join(str(symbol_mat.loc[ring, c]).replace(".", "") for c in sectors)
        lines.append(f"Ring {ring}: {seq}\nRing {ring} compact: {compact if compact else '.'}\n")
    (outdir / f"ring_sequences_C{n}.txt").write_text("\n".join(lines), encoding="utf-8")

    # sector-wise outward sequence
    lines = []
    for c in sectors:
        seq = " ".join(str(symbol_mat.loc[ring, c]) for ring in rings)
        compact = "".join(str(symbol_mat.loc[ring, c]).replace(".", "") for ring in rings)
        lines.append(f"{c}: {seq}\n{c} compact: {compact if compact else '.'}\n")
    (outdir / f"sector_sequences_C{n}.txt").write_text("\n".join(lines), encoding="utf-8")

    # simple spirals: ring-by-ring outward and inward
    outward = []
    for ring in rings:
        outward.extend(str(symbol_mat.loc[ring, c]).replace(".", "") for c in sectors)
    inward = []
    for ring in reversed(rings):
        inward.extend(str(symbol_mat.loc[ring, c]).replace(".", "") for c in sectors)
    out_compact = "".join(outward) or "."
    in_compact = "".join(inward) or "."
    text = []
    text.append(f"C{n} spiral/ringwise outward compact:\n{out_compact}\n")
    text.append(f"C{n} spiral/ringwise inward compact:\n{in_compact}\n")
    (outdir / f"spiral_sequences_C{n}.txt").write_text("\n".join(text), encoding="utf-8")


def sector_summary(d: pd.DataFrame, n: int) -> pd.DataFrame:
    rows = []
    for sec in range(1, n + 1):
        g = d[d["sector"] == sec]
        rows.append({
            "sector": sec,
            "count": len(g),
            "ids": ";".join(str(int(i)) for i in g.sort_values(["ring", "rho", "theta", "id"])["id"]),
            "symbols_outward": "".join(g.sort_values(["ring", "rho", "theta", "id"])["radius_symbol"].astype(str)),
            "mean_rho": float(g["rho"].mean()) if len(g) else np.nan,
            "mean_radius": float(g["radius"].mean()) if len(g) else np.nan,
        })
    return pd.DataFrame(rows)


# -----------------------------
# Plots
# -----------------------------


def plot_matrix_overlay(d: pd.DataFrame, ring_centers: np.ndarray, n: int, theta_start: float, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(11, 11))

    xmin = float((d["x"] - d["radius"]).min()) - 50
    xmax = float((d["x"] + d["radius"]).max()) + 50
    ymin = float((d["y"] - d["radius"]).min()) - 50
    ymax = float((d["y"] + d["radius"]).max()) + 50

    cx = float(d["cx"].iloc[0])
    cy = float(d["cy"].iloc[0])

    # light ring guide circles: use ring centers in rho-space.
    for rc in ring_centers:
        ax.add_patch(Circle((cx, cy), float(rc), fill=False, lw=0.8, alpha=0.25, linestyle="--"))

    # sector boundaries
    rmax = max(xmax - xmin, ymax - ymin) * 0.75
    for j in range(n):
        ang = math.radians(theta_start + j * 360.0 / n)
        x2 = cx + rmax * math.cos(ang)
        y2 = cy + rmax * math.sin(ang)
        ax.plot([cx, x2], [cy, y2], lw=0.8, alpha=0.28)

    # actual circles, colored by radius class
    classes = sorted(d["radius_class"].unique())
    cmap = plt.get_cmap("tab10")
    color_map = {c: cmap((int(c)-1) % 10) for c in classes}
    for _, row in d.iterrows():
        color = color_map[row["radius_class"]]
        ax.add_patch(Circle((row["x"], row["y"]), row["radius"], fill=False, lw=2.0, edgecolor=color))
        ax.text(row["x"], row["y"], f"{int(row['ring'])}.{int(row['sector'])}\n{row['radius_symbol']}",
                ha="center", va="center", fontsize=7)

    ax.plot(cx, cy, marker="+", markersize=12, mew=2)
    ax.set_title(f"Ring-sector matrix overlay: C{n} sectors")
    ax.set_xlabel("x [px]")
    ax.set_ylabel("y [px]")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)  # image coordinates
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.18)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_matrix_heatmap(symbol_mat: pd.DataFrame, outpath: Path, title: str) -> None:
    counts = symbol_mat.map(lambda s: 0 if s == "." else len(str(s)))
    fig, ax = plt.subplots(figsize=(max(8, counts.shape[1] * 0.45), max(4, counts.shape[0] * 0.55)))
    im = ax.imshow(counts.to_numpy(dtype=float), aspect="auto")
    ax.set_title(title)
    ax.set_xlabel("sector")
    ax.set_ylabel("ring")
    ax.set_xticks(np.arange(counts.shape[1]))
    ax.set_xticklabels([c.replace("sector_", "") for c in counts.columns], fontsize=7)
    ax.set_yticks(np.arange(counts.shape[0]))
    ax.set_yticklabels(counts.index)
    for i in range(counts.shape[0]):
        for j in range(counts.shape[1]):
            txt = str(symbol_mat.iloc[i, j])
            ax.text(j, i, txt, ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax, label="circles per cell")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


# -----------------------------
# Main
# -----------------------------


def parse_n_values(s: str) -> List[int]:
    vals = []
    for part in s.split(","):
        part = part.strip()
        if not part:
            continue
        v = int(part)
        if v < 2:
            raise ValueError("Sector counts must be >= 2")
        vals.append(v)
    return vals


def main() -> None:
    ap = argparse.ArgumentParser(description="CCAT: ring-sector matrix and first symbolic sequences.")
    ap.add_argument("input_csv", help="Circle CSV with id,x,y,radius columns")
    ap.add_argument("--out", default="output/ring_sector_matrix", help="Output folder")
    ap.add_argument("--n_values", default="7,11,12,13,19,20", help="Comma-separated sector counts")
    ap.add_argument("--ring_count", default="7", help="Number of radial rings, or auto")
    ap.add_argument("--radius_classes", type=int, default=5, help="Number of radius classes")
    ap.add_argument("--center", choices=["radius", "area", "mean"], default="radius", help="Centre estimator")
    ap.add_argument("--theta_start", default="auto", help="Sector boundary angle in degrees, or auto")
    args = ap.parse_args()

    input_path = Path(args.input_csv)
    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df0 = pd.read_csv(input_path)
    df = ensure_columns(df0)

    cx, cy = weighted_center(df, args.center)
    dx = df["x"].to_numpy() - cx
    dy = df["y"].to_numpy() - cy
    rho = np.hypot(dx, dy)
    theta = (np.degrees(np.arctan2(dy, dx)) + 360.0) % 360.0

    df["cx"] = cx
    df["cy"] = cy
    df["rho"] = rho
    df["theta"] = theta

    # Radius class vocabulary, smallest radius = A.
    r_labels, r_centers = kmeans_1d(df["radius"].to_numpy(), args.radius_classes)
    df["radius_class"] = r_labels + 1
    cmap_letters = class_letters(args.radius_classes)
    df["radius_symbol"] = df["radius_class"].map(cmap_letters)

    # Rings by rho.
    if args.ring_count == "auto":
        ring_count = auto_ring_count(rho, 3, 9)
        ring_label = f"auto → {ring_count}"
    else:
        ring_count = int(args.ring_count)
        ring_label = str(ring_count)
    ring_labels, ring_centers = kmeans_1d(rho, ring_count)
    df["ring"] = ring_labels + 1

    # Ring summary.
    ring_rows = []
    for ring in range(1, ring_count + 1):
        g = df[df["ring"] == ring]
        ring_rows.append({
            "ring": ring,
            "count": len(g),
            "mean_rho": float(g["rho"].mean()),
            "min_rho": float(g["rho"].min()),
            "max_rho": float(g["rho"].max()),
            "mean_radius": float(g["radius"].mean()),
            "radius_symbols": ",".join(sorted(g["radius_symbol"].unique())),
            "ids_clockwise": ";".join(str(int(i)) for i in g.sort_values("theta")["id"]),
        })
    ring_summary_df = pd.DataFrame(ring_rows)

    # Sector start.
    if args.theta_start == "auto":
        theta_start = angular_gap_start(theta)
        theta_start_label = f"auto/largest-gap → {theta_start:.2f}°"
    else:
        theta_start = float(args.theta_start) % 360.0
        theta_start_label = f"{theta_start:.2f}°"

    # Save global circle table (sector assignment for first N added later too)
    df_base = df.sort_values(["ring", "theta", "rho", "id"]).reset_index(drop=True)
    df_base.to_csv(outdir / "circles_ring_sector_base.csv", index=False)
    ring_summary_df.to_csv(outdir / "ring_summary.csv", index=False)

    n_values = parse_n_values(args.n_values)
    summary_lines = []
    summary_lines.append("# CCAT Ring-Sector Matrix Report\n")
    summary_lines.append(f"Input: `{input_path.name}`\n")
    summary_lines.append(f"Number of circles: **{len(df)}**\n")
    summary_lines.append(f"Estimated centre: **({cx:.2f}, {cy:.2f}) px** using `{args.center}` weighting\n")
    summary_lines.append(f"Radius classes: **{args.radius_classes}**\n")
    summary_lines.append(f"Ring count: **{ring_label}**\n")
    summary_lines.append(f"Sector boundary start: **{theta_start_label}**\n")

    summary_lines.append("## Radius vocabulary\n")
    summary_lines.append("| symbol | class | mean radius | min radius | max radius | count |\n")
    summary_lines.append("|---:|---:|---:|---:|---:|---:|\n")
    for c in range(1, args.radius_classes + 1):
        g = df[df["radius_class"] == c]
        summary_lines.append(
            f"| {cmap_letters[c]} | {c} | {g['radius'].mean():.2f} | {g['radius'].min():.2f} | {g['radius'].max():.2f} | {len(g)} |\n"
        )

    summary_lines.append("\n## Ring summary\n")
    summary_lines.append(ring_summary_df.to_markdown(index=False))
    summary_lines.append("\n\n")

    # For each sector count, produce tables/plots.
    first_augmented_saved = False
    for n in n_values:
        d = make_long_table(df, n, theta_start)
        if not first_augmented_saved:
            d.sort_values(["ring", "sector", "theta", "rho", "id"]).to_csv(outdir / "circles_ring_sector.csv", index=False)
            first_augmented_saved = True

        symbol_mat, id_mat, long_df = create_matrix_tables(d, n)
        sec_summary = sector_summary(d, n)

        symbol_mat.to_csv(outdir / f"ring_sector_matrix_C{n}.csv")
        id_mat.to_csv(outdir / f"ring_sector_ids_C{n}.csv")
        long_df.to_csv(outdir / f"ring_sector_long_C{n}.csv", index=False)
        sec_summary.to_csv(outdir / f"sector_summary_C{n}.csv", index=False)
        write_sequences(symbol_mat, outdir, n)
        plot_matrix_overlay(d, ring_centers, n, theta_start, outdir / f"matrix_overlay_C{n}.png")
        plot_matrix_heatmap(symbol_mat, outdir / f"matrix_heatmap_C{n}.png", f"Ring-sector symbolic matrix C{n}")

        occupied = int((long_df["count"] > 0).sum())
        multi = int((long_df["count"] > 1).sum())
        empty = int((long_df["count"] == 0).sum())
        summary_lines.append(f"## C{n} sector matrix\n")
        summary_lines.append(f"Cells: **{ring_count*n}**; occupied: **{occupied}**; empty: **{empty}**; multi-circle cells: **{multi}**.\n\n")
        summary_lines.append("Outputs:\n")
        summary_lines.append(f"- `ring_sector_matrix_C{n}.csv`\n")
        summary_lines.append(f"- `ring_sector_ids_C{n}.csv`\n")
        summary_lines.append(f"- `ring_sequences_C{n}.txt`\n")
        summary_lines.append(f"- `sector_sequences_C{n}.txt`\n")
        summary_lines.append(f"- `matrix_overlay_C{n}.png`\n")
        summary_lines.append(f"- `matrix_heatmap_C{n}.png`\n\n")

    summary_lines.append("## Interpretation note\n\n")
    summary_lines.append(
        "This module does **not** claim a decoding. It creates candidate symbolic surfaces: "
        "radius symbols A–E, radial rings, and equal angular sectors. A meaningful decoding should be tested "
        "against multiple sector counts and reading orders, and should remain stable under small changes in centre, "
        "ring count, and sector phase.\n"
    )

    (outdir / "summary_ring_sector.md").write_text("".join(summary_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
