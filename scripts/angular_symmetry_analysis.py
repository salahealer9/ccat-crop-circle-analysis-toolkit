#!/usr/bin/env python3
"""
CCAT small module: angular symmetry and sector-order analysis.

Reads a circle geometry CSV with columns:
    id,x,y,radius
or
    id,x,y,r

Optional existing columns are preserved; if `class`, `radius_class`, or `ring`
exist, they are reused. Otherwise radius classes and radial rings are estimated.

Outputs:
    rotational_scores.csv
    angular_sequence.txt
    sector_summary_C<N>.csv for selected N values
    ring_sector_matrix_C<N>.csv for selected N values
    angular_histogram.png
    symmetry_overlay_C<N>.png
    summary_symmetry.md
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Iterable, List, Tuple

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def load_circles(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    cols = {c.lower(): c for c in df.columns}
    required = {"x", "y"}
    if not required.issubset(cols):
        raise ValueError(f"CSV must contain x,y columns. Found: {list(df.columns)}")
    if "radius" not in cols and "r" not in cols:
        raise ValueError(f"CSV must contain radius or r column. Found: {list(df.columns)}")

    out = pd.DataFrame()
    out["id"] = df[cols.get("id", df.columns[0])] if "id" in cols else np.arange(1, len(df) + 1)
    out["x"] = pd.to_numeric(df[cols["x"]], errors="coerce")
    out["y"] = pd.to_numeric(df[cols["y"]], errors="coerce")
    rcol = cols.get("radius", cols.get("r"))
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")

    # Preserve possible earlier CCAT fields.
    for name in ["class", "radius_class", "ring", "rho", "theta"]:
        if name in cols:
            out[name] = df[cols[name]]

    out = out.dropna(subset=["x", "y", "radius"]).copy()
    out["id"] = out["id"].astype(int)
    return out


def kmeans_1d(values: np.ndarray, k: int, max_iter: int = 100) -> Tuple[np.ndarray, np.ndarray]:
    """Small deterministic 1D k-means. Returns labels 1..k ordered by centre."""
    values = np.asarray(values, dtype=float)
    if len(values) == 0:
        return np.array([], dtype=int), np.array([])
    k = int(max(1, min(k, len(values))))
    # Quantile initialization is stable for radii/rho bands.
    qs = np.linspace(0, 100, k + 2)[1:-1]
    centers = np.percentile(values, qs)
    if len(np.unique(centers)) < k:
        centers = np.linspace(values.min(), values.max(), k)

    labels = np.zeros(len(values), dtype=int)
    for _ in range(max_iter):
        d = np.abs(values[:, None] - centers[None, :])
        new_labels = np.argmin(d, axis=1)
        new_centers = centers.copy()
        for j in range(k):
            mask = new_labels == j
            if mask.any():
                new_centers[j] = values[mask].mean()
        if np.array_equal(labels, new_labels) and np.allclose(centers, new_centers):
            break
        labels = new_labels
        centers = new_centers

    order = np.argsort(centers)
    remap = {old: new + 1 for new, old in enumerate(order)}
    ordered_labels = np.array([remap[i] for i in labels], dtype=int)
    ordered_centers = centers[order]
    return ordered_labels, ordered_centers


def parse_center(s: str | None, df: pd.DataFrame) -> Tuple[float, float]:
    if s:
        parts = [p.strip() for p in s.split(",")]
        if len(parts) != 2:
            raise ValueError("--center must be given as 'x,y'")
        return float(parts[0]), float(parts[1])
    # Area-weighted centre is a little more stable for annular packed designs.
    w = np.maximum(df["radius"].to_numpy(dtype=float), 1.0) ** 2
    cx = float(np.average(df["x"], weights=w))
    cy = float(np.average(df["y"], weights=w))
    return cx, cy


def prepare_geometry(df: pd.DataFrame, center: Tuple[float, float], radius_classes: int, ring_count: int) -> pd.DataFrame:
    cx, cy = center
    out = df.copy()
    dx = out["x"].to_numpy(float) - cx
    dy = out["y"].to_numpy(float) - cy
    out["rho"] = np.hypot(dx, dy)
    # Mathematical angle in degrees, clockwise because image y increases downward.
    # 0 deg points right/east on the image.
    out["theta_deg"] = (np.degrees(np.arctan2(dy, dx)) + 360.0) % 360.0

    if "radius_class" in out.columns:
        out["radius_class"] = out["radius_class"].astype(int)
    elif "class" in out.columns:
        out["radius_class"] = out["class"].astype(int)
    else:
        labels, _ = kmeans_1d(out["radius"].to_numpy(float), radius_classes)
        out["radius_class"] = labels

    if "ring" in out.columns:
        out["ring"] = out["ring"].astype(int)
    else:
        labels, _ = kmeans_1d(out["rho"].to_numpy(float), ring_count)
        out["ring"] = labels

    out = out.sort_values("theta_deg").reset_index(drop=True)
    out["polar_order"] = np.arange(1, len(out) + 1)
    return out


def circular_entropy(counts: np.ndarray) -> float:
    total = counts.sum()
    if total <= 0:
        return 0.0
    p = counts[counts > 0] / total
    h = -np.sum(p * np.log(p))
    return float(h / np.log(len(counts))) if len(counts) > 1 else 0.0


def rotational_scores(df: pd.DataFrame, max_n: int) -> pd.DataFrame:
    theta = np.deg2rad(df["theta_deg"].to_numpy(float))
    weights = np.maximum(df["radius"].to_numpy(float), 1.0) ** 2
    rows = []
    for n in range(2, max_n + 1):
        z = np.exp(1j * n * theta)
        harmonic = abs(z.mean())
        harmonic_w = abs(np.sum(weights * z) / np.sum(weights))
        sectors = np.floor((df["theta_deg"].to_numpy(float) % 360) / (360.0 / n)).astype(int)
        counts = np.bincount(sectors, minlength=n)
        entropy = circular_entropy(counts)
        cv = float(counts.std() / counts.mean()) if counts.mean() > 0 else 0.0
        rows.append({
            "n": n,
            "harmonic_strength": harmonic,
            "area_weighted_strength": harmonic_w,
            "sector_entropy": entropy,
            "sector_count_cv": cv,
            "nonempty_sectors": int(np.sum(counts > 0)),
            "min_sector_count": int(counts.min()),
            "max_sector_count": int(counts.max()),
        })
    return pd.DataFrame(rows)


def choose_n_values(scores: pd.DataFrame, explicit: str | None, top: int) -> List[int]:
    selected: List[int] = []
    if explicit:
        for item in explicit.split(","):
            item = item.strip()
            if item:
                selected.append(int(item))
    top_ns = scores.sort_values("area_weighted_strength", ascending=False)["n"].head(top).tolist()
    for n in top_ns:
        if n not in selected:
            selected.append(int(n))
    # Keep common low symmetries visible for crop-circle geometry.
    for n in [4, 5, 6, 7, 8, 10, 12]:
        if n in scores["n"].values and n not in selected:
            selected.append(n)
        if len(selected) >= max(top + 7, 10):
            break
    return selected


def sector_summary(df: pd.DataFrame, n: int) -> Tuple[pd.DataFrame, pd.DataFrame]:
    sector_width = 360.0 / n
    tmp = df.copy()
    tmp["sector"] = np.floor((tmp["theta_deg"] % 360.0) / sector_width).astype(int) + 1
    tmp = tmp.sort_values(["sector", "theta_deg", "rho"])

    rows = []
    for sector, g in tmp.groupby("sector"):
        rows.append({
            "sector": int(sector),
            "count": int(len(g)),
            "ids_clockwise": " ".join(map(str, g["id"].astype(int).tolist())),
            "radius_classes": "".join(map(str, g["radius_class"].astype(int).tolist())),
            "rings": "".join(map(str, g["ring"].astype(int).tolist())),
            "mean_rho": float(g["rho"].mean()),
        })
    summary = pd.DataFrame(rows)

    # Ring x sector count matrix.
    matrix = pd.crosstab(tmp["ring"], tmp["sector"])
    for s in range(1, n + 1):
        if s not in matrix.columns:
            matrix[s] = 0
    matrix = matrix[sorted(matrix.columns)].sort_index()
    matrix.index.name = "ring"
    return summary, matrix.reset_index()


def plot_angular_histogram(df: pd.DataFrame, out: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.hist(df["theta_deg"], bins=36, edgecolor="black")
    ax.set_xlabel("theta [degrees]")
    ax.set_ylabel("circle count")
    ax.set_title("Angular distribution of circle centres")
    ax.set_xlim(0, 360)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "angular_histogram.png", dpi=180)
    plt.close(fig)


def plot_overlay(df: pd.DataFrame, center: Tuple[float, float], n: int, out: Path) -> None:
    cx, cy = center
    margin = 60
    xmin = float((df["x"] - df["radius"]).min() - margin)
    xmax = float((df["x"] + df["radius"]).max() + margin)
    ymin = float((df["y"] - df["radius"]).min() - margin)
    ymax = float((df["y"] + df["radius"]).max() + margin)
    R = max(xmax - xmin, ymax - ymin) * 0.55

    fig, ax = plt.subplots(figsize=(10, 10))
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)  # image coordinates
    ax.grid(alpha=0.18)
    ax.set_xlabel("x [px]")
    ax.set_ylabel("y [px]")
    ax.set_title(f"Candidate C{n} sector overlay")

    # Rays.
    for k in range(n):
        a = math.radians(k * 360.0 / n)
        x2 = cx + R * math.cos(a)
        y2 = cy + R * math.sin(a)
        ax.plot([cx, x2], [cy, y2], linewidth=1.0, alpha=0.55)
        xt = cx + (R + 18) * math.cos(a + math.radians(360.0 / n / 2.0))
        yt = cy + (R + 18) * math.sin(a + math.radians(360.0 / n / 2.0))
        ax.text(xt, yt, str(k + 1), ha="center", va="center", fontsize=8)

    # Circles and labels.
    for _, row in df.iterrows():
        circ = Circle((row["x"], row["y"]), row["radius"], fill=False, linewidth=1.8)
        ax.add_patch(circ)
        ax.text(row["x"], row["y"], f"{int(row['id'])}\nC{int(row['radius_class'])}",
                ha="center", va="center", fontsize=6)

    ax.plot([cx], [cy], marker="+", markersize=12, mew=2)
    fig.tight_layout()
    fig.savefig(out / f"symmetry_overlay_C{n}.png", dpi=180)
    plt.close(fig)


def write_sequence(df: pd.DataFrame, out: Path) -> None:
    ordered = df.sort_values("theta_deg")
    with open(out / "angular_sequence.txt", "w", encoding="utf-8") as f:
        f.write("# All circles sorted clockwise by polar angle\n")
        f.write("# format: order: id(class,ring,rho,theta)\n\n")
        for _, r in ordered.iterrows():
            f.write(
                f"{int(r['polar_order']):02d}: "
                f"id={int(r['id'])} "
                f"class={int(r['radius_class'])} "
                f"ring={int(r['ring'])} "
                f"rho={r['rho']:.2f} "
                f"theta={r['theta_deg']:.2f}\n"
            )
        f.write("\n# Compact radius-class sequence:\n")
        f.write("".join(map(str, ordered["radius_class"].astype(int).tolist())) + "\n")
        f.write("\n# Compact ring sequence:\n")
        f.write("".join(map(str, ordered["ring"].astype(int).tolist())) + "\n")


def write_summary(
    out: Path,
    input_path: Path,
    df: pd.DataFrame,
    center: Tuple[float, float],
    scores: pd.DataFrame,
    selected: Iterable[int],
) -> None:
    top = scores.sort_values("area_weighted_strength", ascending=False).head(10)
    with open(out / "summary_symmetry.md", "w", encoding="utf-8") as f:
        f.write("# CCAT Angular / Symmetry Report\n\n")
        f.write(f"Input: `{input_path.name}`\n\n")
        f.write(f"Number of circles: **{len(df)}**\n\n")
        f.write(f"Estimated centre: **({center[0]:.2f}, {center[1]:.2f}) px**\n\n")
        f.write("## Top rotational harmonic candidates\n\n")
        f.write("| n | area-weighted strength | unweighted strength | entropy | nonempty sectors | sector count range |\n")
        f.write("|---:|---:|---:|---:|---:|---|\n")
        for _, r in top.iterrows():
            f.write(
                f"| {int(r['n'])} | {r['area_weighted_strength']:.4f} | "
                f"{r['harmonic_strength']:.4f} | {r['sector_entropy']:.4f} | "
                f"{int(r['nonempty_sectors'])} | {int(r['min_sector_count'])}–{int(r['max_sector_count'])} |\n"
            )
        f.write("\n")
        f.write("Interpretation note: high harmonic strength means the circle centres have angular concentration compatible with that n-fold division. It is a clue, not proof of true symmetry. Harmonics can be inflated by uneven sampling or by lower-order symmetries.\n\n")
        f.write("## Selected overlays / sector tables\n\n")
        for n in selected:
            f.write(f"- `symmetry_overlay_C{n}.png`\n")
            f.write(f"- `sector_summary_C{n}.csv`\n")
            f.write(f"- `ring_sector_matrix_C{n}.csv`\n")
        f.write("\n## Other outputs\n\n")
        f.write("- `rotational_scores.csv`\n")
        f.write("- `circles_angular.csv`\n")
        f.write("- `angular_sequence.txt`\n")
        f.write("- `angular_histogram.png`\n")


def main() -> None:
    ap = argparse.ArgumentParser(description="CCAT angular symmetry and sector-order analysis")
    ap.add_argument("csv", type=Path, help="Input circle CSV: id,x,y,radius")
    ap.add_argument("--out", type=Path, default=Path("output/angular_symmetry"), help="Output directory")
    ap.add_argument("--center", default=None, help="Optional fixed centre as x,y")
    ap.add_argument("--radius_classes", type=int, default=5, help="Radius classes if not already present")
    ap.add_argument("--rings", type=int, default=7, help="Radial rings if not already present")
    ap.add_argument("--max_n", type=int, default=24, help="Maximum n for harmonic scan")
    ap.add_argument("--n_values", default=None, help="Comma-separated n overlays to force, e.g. 6,7,8,12")
    ap.add_argument("--top", type=int, default=5, help="Number of top harmonic n values to overlay")
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    raw = load_circles(args.csv)
    center = parse_center(args.center, raw)
    df = prepare_geometry(raw, center, args.radius_classes, args.rings)
    df.to_csv(args.out / "circles_angular.csv", index=False)

    scores = rotational_scores(df, args.max_n)
    scores.to_csv(args.out / "rotational_scores.csv", index=False)
    selected = choose_n_values(scores, args.n_values, args.top)

    write_sequence(df, args.out)
    plot_angular_histogram(df, args.out)

    for n in selected:
        sec, mat = sector_summary(df, n)
        sec.to_csv(args.out / f"sector_summary_C{n}.csv", index=False)
        mat.to_csv(args.out / f"ring_sector_matrix_C{n}.csv", index=False)
        plot_overlay(df, center, n, args.out)

    write_summary(args.out, args.csv, df, center, scores, selected)
    print(f"Wrote angular/symmetry analysis to {args.out}")


if __name__ == "__main__":
    main()
