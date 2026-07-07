#!/usr/bin/env python3
"""
CCAT small analysis: robust circle reconstruction from a digitized CSV.

Input CSV columns supported:
  id,x,y,radius
  id,x,y,r

Outputs:
  - circles_classified.csv
  - contacts.csv
  - contact_degrees.csv
  - summary.md
  - reconstruction_outlines.png
  - reconstruction_filled.png
  - contact_overlay.png
  - reconstruction.svg
  - radius_histogram.png

Optional:
  --scan_tolerances 25,30,35,40,45,50,60,70
  writes contact_tolerance_scan.csv and contact_tolerance_scan.png
"""

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def kmeans_1d(values, k=5, max_iter=100):
    v = np.asarray(values, dtype=float)
    if len(v) < k:
        raise ValueError(f"Need at least k={k} radii; got {len(v)}")
    qs = np.linspace(0, 100, k + 2)[1:-1]
    centers = np.percentile(v, qs)
    labels = np.zeros(len(v), dtype=int)
    for _ in range(max_iter):
        labels = np.argmin(np.abs(v[:, None] - centers[None, :]), axis=1)
        new = np.array([
            v[labels == j].mean() if np.any(labels == j) else centers[j]
            for j in range(k)
        ])
        if np.allclose(new, centers):
            centers = new
            break
        centers = new
    order = np.argsort(centers)
    remap = {old: new for new, old in enumerate(order)}
    labels = np.array([remap[int(x)] for x in labels], dtype=int)
    centers = centers[order]
    return labels, centers


def load_circles(csv_path):
    df = pd.read_csv(csv_path)
    if "radius" not in df.columns and "r" in df.columns:
        df = df.rename(columns={"r": "radius"})
    required = {"id", "x", "y", "radius"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}. Found columns: {list(df.columns)}")
    df = df.copy()
    for col in ["id", "x", "y", "radius"]:
        df[col] = pd.to_numeric(df[col], errors="raise")
    return df


def compute_geometry(df, k):
    labels, centers = kmeans_1d(df["radius"], k=k)
    df = df.copy()
    df["radius_class"] = labels + 1
    df["class_radius_mean"] = [centers[i] for i in labels]

    # Radius-weighted centroid: useful starting point for polar/ring analysis.
    w = df["radius"].to_numpy()
    cx = float(np.average(df["x"], weights=w))
    cy = float(np.average(df["y"], weights=w))
    dx = df["x"].to_numpy() - cx
    dy = df["y"].to_numpy() - cy
    df["rho"] = np.sqrt(dx * dx + dy * dy)
    df["theta_deg"] = (np.degrees(np.arctan2(dy, dx)) + 360.0) % 360.0
    return df, centers, cx, cy


def build_contacts(df, contact_tol_px):
    rows = []
    arr = df[["id", "x", "y", "radius"]].to_numpy()
    for i in range(len(arr)):
        id1, x1, y1, r1 = arr[i]
        for j in range(i + 1, len(arr)):
            id2, x2, y2, r2 = arr[j]
            d = math.hypot(x2 - x1, y2 - y1)
            gap = d - (r1 + r2)
            # External tangency/contact candidate only.
            if abs(gap) <= contact_tol_px:
                rows.append({
                    "id_a": int(id1),
                    "id_b": int(id2),
                    "center_distance": d,
                    "gap_px": gap,
                    "abs_gap_px": abs(gap),
                })
    if rows:
        return pd.DataFrame(rows).sort_values(["abs_gap_px", "id_a", "id_b"]).reset_index(drop=True)
    return pd.DataFrame(columns=["id_a", "id_b", "center_distance", "gap_px", "abs_gap_px"])


def contact_degrees(df, contacts):
    ids = [int(x) for x in df["id"].to_list()]
    deg = {i: 0 for i in ids}
    for _, row in contacts.iterrows():
        deg[int(row.id_a)] += 1
        deg[int(row.id_b)] += 1
    out = df[["id", "x", "y", "radius", "radius_class", "rho", "theta_deg"]].copy()
    out["degree"] = out["id"].map(deg).astype(int)
    return out.sort_values(["degree", "rho"], ascending=[False, True]).reset_index(drop=True)


def circle_limits(df, pad_fraction=0.06):
    xmin = float((df["x"] - df["radius"]).min())
    xmax = float((df["x"] + df["radius"]).max())
    ymin = float((df["y"] - df["radius"]).min())
    ymax = float((df["y"] + df["radius"]).max())
    width = xmax - xmin
    height = ymax - ymin
    pad = max(width, height) * pad_fraction
    return xmin - pad, xmax + pad, ymin - pad, ymax + pad


def setup_axes(df, title=None):
    xmin, xmax, ymin, ymax = circle_limits(df)
    fig_w = 9
    fig_h = 9 * (ymax - ymin) / max(1e-9, xmax - xmin)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)  # invert image y-axis while keeping explicit limits
    ax.set_aspect("equal", adjustable="box")
    if title:
        ax.set_title(title)
    ax.set_xlabel("x [px]")
    ax.set_ylabel("y [px]")
    ax.grid(True, linewidth=0.25, alpha=0.3)
    return fig, ax


def draw_reconstruction(df, out_path, filled=False, show_ids=True, title=None):
    fig, ax = setup_axes(df, title or ("Filled crop-circle reconstruction" if filled else "Outline crop-circle reconstruction"))

    classes = sorted(df["radius_class"].unique())
    gray_levels = np.linspace(0.92, 0.50, len(classes))
    gray_by_class = {c: str(g) for c, g in zip(classes, gray_levels)}

    for _, row in df.iterrows():
        if filled:
            circ = Circle((row.x, row.y), row.radius,
                          facecolor=gray_by_class[row.radius_class], edgecolor="black",
                          linewidth=1.3, alpha=0.85)
        else:
            circ = Circle((row.x, row.y), row.radius,
                          facecolor="none", edgecolor="black", linewidth=1.8)
        ax.add_patch(circ)
        if show_ids:
            ax.text(row.x, row.y, str(int(row.id)), ha="center", va="center", fontsize=6)

    plt.tight_layout()
    fig.savefig(out_path, dpi=220)
    plt.close(fig)


def draw_contact_overlay(df, contacts, out_path, show_ids=True, title=None):
    fig, ax = setup_axes(df, title or f"Contact overlay: {len(contacts)} candidate contacts")
    lookup = {int(r.id): r for _, r in df.iterrows()}

    # Draw contacts first, behind the circle outlines.
    for _, row in contacts.iterrows():
        a = lookup[int(row.id_a)]
        b = lookup[int(row.id_b)]
        ax.plot([a.x, b.x], [a.y, b.y], linewidth=0.8, alpha=0.55)

    for _, row in df.iterrows():
        circ = Circle((row.x, row.y), row.radius, facecolor="none", edgecolor="black", linewidth=1.5)
        ax.add_patch(circ)
        if show_ids:
            ax.text(row.x, row.y, str(int(row.id)), ha="center", va="center", fontsize=6)

    plt.tight_layout()
    fig.savefig(out_path, dpi=220)
    plt.close(fig)


def write_svg(df, out_path):
    xmin, xmax, ymin, ymax = circle_limits(df)
    width = xmax - xmin
    height = ymax - ymin
    parts = []
    parts.append(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{xmin:.3f} {ymin:.3f} {width:.3f} {height:.3f}">')
    parts.append('<rect x="{:.3f}" y="{:.3f}" width="{:.3f}" height="{:.3f}" fill="white"/>'.format(xmin, ymin, width, height))
    for _, row in df.iterrows():
        parts.append(
            f'<circle cx="{row.x:.6f}" cy="{row.y:.6f}" r="{row.radius:.6f}" '
            f'fill="none" stroke="black" stroke-width="2"/>'
        )
        parts.append(
            f'<text x="{row.x:.6f}" y="{row.y:.6f}" font-size="12" text-anchor="middle" '
            f'dominant-baseline="middle" fill="black">{int(row.id)}</text>'
        )
    parts.append('</svg>')
    Path(out_path).write_text("\n".join(parts), encoding="utf-8")


def plot_histogram(df, centers, out_path):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(df["radius"], bins=18, edgecolor="black")
    for i, c in enumerate(centers, start=1):
        ax.axvline(c, linestyle="--", linewidth=1)
        ax.text(c, ax.get_ylim()[1] * 0.92, f"C{i}", rotation=90, va="top", ha="right", fontsize=8)
    ax.set_title("Radius distribution and class centres")
    ax.set_xlabel("radius [px]")
    ax.set_ylabel("count")
    plt.tight_layout()
    fig.savefig(out_path, dpi=220)
    plt.close(fig)


def scan_tolerances(df, tolerances, out_dir):
    rows = []
    for t in tolerances:
        contacts = build_contacts(df, t)
        avg_degree = (2 * len(contacts) / len(df)) if len(df) else 0.0
        rows.append({"contact_tol_px": t, "contacts": len(contacts), "avg_degree": avg_degree})
    scan = pd.DataFrame(rows)
    scan.to_csv(Path(out_dir) / "contact_tolerance_scan.csv", index=False)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(scan["contact_tol_px"], scan["contacts"], marker="o")
    ax.set_title("Contact count versus tangency tolerance")
    ax.set_xlabel("contact tolerance [px]")
    ax.set_ylabel("detected contacts")
    ax.grid(True, linewidth=0.25, alpha=0.3)
    plt.tight_layout()
    fig.savefig(Path(out_dir) / "contact_tolerance_scan.png", dpi=220)
    plt.close(fig)
    return scan


def analyze(csv_path, out_dir, k=5, contact_tol_px=45.0, scan_tolerances_arg=None):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    raw = load_circles(csv_path)
    df, centers, cx, cy = compute_geometry(raw, k=k)
    df_sorted = df.sort_values(["rho", "theta_deg"]).copy()
    df_sorted.to_csv(out / "circles_classified.csv", index=False)

    contacts = build_contacts(df_sorted, contact_tol_px=contact_tol_px)
    contacts.to_csv(out / "contacts.csv", index=False)

    degrees = contact_degrees(df_sorted, contacts)
    degrees.to_csv(out / "contact_degrees.csv", index=False)

    draw_reconstruction(df_sorted, out / "reconstruction_outlines.png", filled=False, show_ids=True)
    draw_reconstruction(df_sorted, out / "reconstruction_filled.png", filled=True, show_ids=True)
    draw_contact_overlay(df_sorted, contacts, out / "contact_overlay.png", show_ids=True)
    write_svg(df_sorted, out / "reconstruction.svg")
    plot_histogram(df_sorted, centers, out / "radius_histogram.png")

    scan = None
    if scan_tolerances_arg:
        tolerances = [float(x.strip()) for x in scan_tolerances_arg.split(",") if x.strip()]
        scan = scan_tolerances(df_sorted, tolerances, out)

    class_counts = df_sorted.groupby("radius_class").agg(
        count=("id", "count"),
        mean_radius=("radius", "mean"),
        min_radius=("radius", "min"),
        max_radius=("radius", "max"),
    ).reset_index()

    degree_summary = degrees["degree"].describe()

    summary = []
    summary.append("# CCAT Small Analysis Report\n\n")
    summary.append(f"Input: `{Path(csv_path).name}`\n\n")
    summary.append(f"Number of circles: **{len(df_sorted)}**\n\n")
    summary.append(f"Estimated centre: **({cx:.2f}, {cy:.2f}) px**\n\n")
    summary.append(f"Radius classes requested: **{k}**\n\n")
    summary.append("## Radius classes\n\n")
    summary.append("| class | count | mean r | min r | max r |\n|---:|---:|---:|---:|---:|\n")
    for _, r in class_counts.iterrows():
        summary.append(f"| {int(r.radius_class)} | {int(r['count'])} | {r.mean_radius:.2f} | {r.min_radius:.2f} | {r.max_radius:.2f} |\n")

    summary.append("\n## Contact graph\n\n")
    summary.append(f"Tangency tolerance: **±{contact_tol_px:.1f} px**\n\n")
    summary.append(f"Detected contacts: **{len(contacts)}**\n\n")
    summary.append(f"Average degree: **{(2 * len(contacts) / len(df_sorted)):.2f}**\n\n")
    summary.append(f"Max degree: **{int(degrees['degree'].max()) if len(degrees) else 0}**\n\n")
    summary.append("Highest-degree circles:\n\n")
    summary.append("| id | degree | radius | class | rho | theta |\n|---:|---:|---:|---:|---:|---:|\n")
    for _, r in degrees.head(10).iterrows():
        summary.append(f"| {int(r.id)} | {int(r.degree)} | {r.radius:.2f} | {int(r.radius_class)} | {r.rho:.1f} | {r.theta_deg:.1f} |\n")

    if scan is not None:
        summary.append("\n## Tolerance scan\n\n")
        summary.append("| tol px | contacts | avg degree |\n|---:|---:|---:|\n")
        for _, r in scan.iterrows():
            summary.append(f"| {r.contact_tol_px:.1f} | {int(r.contacts)} | {r.avg_degree:.2f} |\n")

    summary.append("\n## Visual outputs\n\n")
    summary.append("- `reconstruction_outlines.png`\n")
    summary.append("- `reconstruction_filled.png`\n")
    summary.append("- `contact_overlay.png`\n")
    summary.append("- `reconstruction.svg`\n")
    summary.append("- `radius_histogram.png`\n")
    if scan is not None:
        summary.append("- `contact_tolerance_scan.png`\n")
    (out / "summary.md").write_text("".join(summary), encoding="utf-8")

    print(f"Wrote outputs to: {out}")
    print(f"Detected contacts: {len(contacts)} at tolerance ±{contact_tol_px:.1f}px")
    print("Main visual checks:")
    print(f"  {out / 'reconstruction_outlines.png'}")
    print(f"  {out / 'contact_overlay.png'}")
    if scan is not None:
        print(f"  {out / 'contact_tolerance_scan.csv'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default="output/ccat_small_output")
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--contact_tol_px", type=float, default=45.0)
    ap.add_argument("--scan_tolerances", default=None,
                    help="Comma-separated tolerance values, e.g. 25,30,35,40,45,50,60,70")
    args = ap.parse_args()
    analyze(args.csv, args.out, args.k, args.contact_tol_px, args.scan_tolerances)
