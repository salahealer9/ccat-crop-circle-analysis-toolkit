#!/usr/bin/env python3
"""
CCAT v0.2 starter: Interior-vs-Boundary Scaffold Analysis.

This script uses the frozen 17-circle outer boundary as a scaffold and tests
whether the 43 interior circles align to its spokes or gaps.

Usage:
python scripts/interior_boundary_scaffold_analysis.py data/circles_drag_60.csv \
  --out output/interior_boundary_scaffold_60 \
  --outer_count 17 --radius_classes 5 --rings 5 --align_tol_deg 5 --trials 10000
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

SYMBOLS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    cols = {c.lower().strip(): c for c in df.columns}
    def pick(*names):
        for n in names:
            if n in cols:
                return cols[n]
        raise ValueError(f"Missing column among {names}; found {list(df.columns)}")
    xcol, ycol, rcol = pick("x", "cx", "center_x"), pick("y", "cy", "center_y"), pick("radius", "r", "rad")
    out = pd.DataFrame()
    if "id" in cols:
        ids = pd.to_numeric(df[cols["id"]], errors="coerce")
        out["id"] = ids.fillna(pd.Series(np.arange(1, len(df)+1), index=df.index)).astype(int)
    else:
        out["id"] = np.arange(1, len(df)+1)
    out["x"] = pd.to_numeric(df[xcol], errors="coerce")
    out["y"] = pd.to_numeric(df[ycol], errors="coerce")
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")
    return out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)


def kmeans_1d(values, k, iters=100):
    values = np.asarray(values, dtype=float)
    centres = np.quantile(values, np.linspace(0, 1, k+2)[1:-1])
    for _ in range(iters):
        labels = np.argmin(np.abs(values[:, None] - centres[None, :]), axis=1)
        new = centres.copy()
        for j in range(k):
            if np.any(labels == j):
                new[j] = values[labels == j].mean()
        if np.allclose(new, centres):
            break
        centres = new
    order = np.argsort(centres)
    remap = {old: new for new, old in enumerate(order)}
    return np.array([remap[int(x)] for x in labels]), centres[order]


def fit_circle(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    M = np.column_stack([x, y, np.ones_like(x)])
    b = -(x*x + y*y)
    A, B, C = np.linalg.lstsq(M, b, rcond=None)[0]
    cx, cy = -A/2, -B/2
    R = math.sqrt(max(0, cx*cx + cy*cy - C))
    d = np.sqrt((x-cx)**2 + (y-cy)**2)
    return cx, cy, R, d - R


def theta_deg(x, y, cx, cy):
    return (np.degrees(np.arctan2(cy - y, x - cx)) + 360) % 360


def wrap_deg(a):
    return ((np.asarray(a) + 180) % 360) - 180


def circular_gaps(theta):
    t = np.sort(theta % 360)
    return np.diff(np.r_[t, t[0]+360])


def fit_regular_phase(theta, n):
    theta = np.sort(theta % 360)
    step = 360 / n
    best = None
    for shift in range(n):
        obs = np.roll(theta, -shift).copy()
        for i in range(1, n):
            while obs[i] < obs[i-1]:
                obs[i] += 360
        ideal = np.arange(n) * step
        phase = np.mean(obs - ideal)
        resid = wrap_deg(obs - (phase + ideal))
        rmse = float(np.sqrt(np.mean(resid**2)))
        if best is None or rmse < best[0]:
            best = (rmse, phase % 360, resid, shift)
    return best[1], best[2], best[0]


def nearest_scaffold(theta, phase, n, offset=0.0):
    step = 360 / n
    coord = ((theta - phase) / step - offset) % n
    idx = np.rint(coord).astype(int) % n
    target = (phase + (idx + offset) * step) % 360
    resid = wrap_deg(theta - target)
    return idx + 1, resid


def null_alignment(n_items, n_spokes, tol, trials, seed=12345):
    rng = np.random.default_rng(seed)
    vertex = np.empty(trials, dtype=int)
    gap = np.empty(trials, dtype=int)
    either = np.empty(trials, dtype=int)
    for t in range(trials):
        th = rng.uniform(0, 360, n_items)
        _, rv = nearest_scaffold(th, 0, n_spokes, 0.0)
        _, rg = nearest_scaffold(th, 0, n_spokes, 0.5)
        v = np.abs(rv) <= tol
        g = np.abs(rg) <= tol
        vertex[t] = int(v.sum())
        gap[t] = int(g.sum())
        either[t] = int((v | g).sum())
    return pd.DataFrame({"vertex_count": vertex, "gap_count": gap, "either_count": either})


def empirical(real, values, direction="high"):
    values = np.asarray(values)
    if direction == "high":
        p = (np.sum(values >= real) + 1) / (len(values) + 1)
    else:
        p = (np.sum(values <= real) + 1) / (len(values) + 1)
    std = values.std(ddof=1)
    return {
        "real": real,
        "null_mean": float(values.mean()),
        "null_std": float(std),
        "z": float((real - values.mean()) / (std + 1e-12)),
        "p_empirical": float(p),
        "direction": direction,
    }


def phase_scan(theta, n, tol, phase0, steps=720):
    step = 360 / n
    rows = []
    for off in np.linspace(0, step, steps, endpoint=False):
        phase = (phase0 + off) % 360
        _, rv = nearest_scaffold(theta, phase, n, 0.0)
        _, rg = nearest_scaffold(theta, phase, n, 0.5)
        v = np.abs(rv) <= tol
        g = np.abs(rg) <= tol
        rows.append({
            "phase_offset_deg": off,
            "phase_deg": phase,
            "vertex_count": int(v.sum()),
            "gap_count": int(g.sum()),
            "either_count": int((v | g).sum()),
            "mean_abs_vertex_residual": float(np.mean(np.abs(rv))),
            "mean_abs_gap_residual": float(np.mean(np.abs(rg))),
        })
    return pd.DataFrame(rows)


def plot_scaffold(df, outer, cx, cy, R, phase, n, outpath):
    fig, ax = plt.subplots(figsize=(10, 10))
    for _, row in df.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=0.8, alpha=0.35))
        ax.text(row.x, row.y, f"{int(row.id)}\n{row.symbol}", ha="center", va="center", fontsize=6)
    for _, row in outer.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=2.2))
    ax.add_patch(Circle((cx, cy), R, fill=False, linewidth=1.4, linestyle="--"))
    ang = np.deg2rad(phase + np.arange(n) * 360 / n)
    vx = cx + R * np.cos(ang)
    vy = cy - R * np.sin(ang)
    ax.plot(np.r_[vx, vx[0]], np.r_[vy, vy[0]], marker="o", linewidth=1.0)
    for x2, y2 in zip(vx, vy):
        ax.plot([cx, x2], [cy, y2], linewidth=0.6, alpha=0.45)
    ax.scatter([cx], [cy], marker="+", s=80)
    ax.set_aspect("equal", adjustable="box")
    margin = 120
    ax.set_xlim(df.x.min()-df.radius.max()-margin, df.x.max()+df.radius.max()+margin)
    ax.set_ylim(df.y.max()+df.radius.max()+margin, df.y.min()-df.radius.max()-margin)
    ax.set_title(f"Boundary scaffold: fitted outer circle + C{n} spokes")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_alignment(df, interior, cx, cy, R, phase, n, tol, outpath):
    fig, ax = plt.subplots(figsize=(10, 10))
    for _, row in df.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=0.7, alpha=0.2))
    for _, row in interior.iterrows():
        near_v = abs(row.vertex_residual_deg) <= tol
        near_g = abs(row.gap_residual_deg) <= tol
        lw = 2.4 if (near_v or near_g) else 1.0
        tag = "V" if near_v else ("G" if near_g else "-")
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=lw))
        ax.text(row.x, row.y, f"{int(row.id)}\n{row.symbol}{tag}", ha="center", va="center", fontsize=6)
    ax.add_patch(Circle((cx, cy), R, fill=False, linewidth=1.2, linestyle="--"))
    ang = np.deg2rad(phase + np.arange(n) * 360 / n)
    vx = cx + R*np.cos(ang)
    vy = cy - R*np.sin(ang)
    for x2, y2 in zip(vx, vy):
        ax.plot([cx, x2], [cy, y2], linewidth=0.6, alpha=0.35)
    ax.scatter([cx], [cy], marker="+", s=80)
    ax.set_aspect("equal", adjustable="box")
    margin = 120
    ax.set_xlim(df.x.min()-df.radius.max()-margin, df.x.max()+df.radius.max()+margin)
    ax.set_ylim(df.y.max()+df.radius.max()+margin, df.y.min()-df.radius.max()-margin)
    ax.set_title(f"Interior alignment: V=spoke, G=gap, tol={tol:g}°")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_residual_hist(interior, tol, outpath):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(np.abs(interior.vertex_residual_deg), bins=20, alpha=0.65, label="to nearest spoke")
    ax.hist(np.abs(interior.gap_residual_deg), bins=20, alpha=0.45, label="to nearest gap")
    ax.axvline(tol, linestyle="--", linewidth=1.3)
    ax.set_xlabel("absolute angular residual [deg]")
    ax.set_ylabel("circle count")
    ax.set_title("Interior angular residuals to C17 scaffold")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_phase_scan(scan, outpath):
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(scan.phase_offset_deg, scan.vertex_count, label="spoke count")
    ax.plot(scan.phase_offset_deg, scan.gap_count, label="gap count")
    ax.plot(scan.phase_offset_deg, scan.either_count, label="either count")
    ax.axvline(0, linestyle="--", linewidth=1.2)
    ax.set_xlabel("phase offset from fitted boundary scaffold [deg]")
    ax.set_ylabel("interior circles within tolerance")
    ax.set_title("Phase scan: is the boundary phase special?")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_heatmap(matrix, title, outpath):
    fig, ax = plt.subplots(figsize=(11, 4.8))
    im = ax.imshow(matrix.to_numpy(dtype=float), aspect="auto")
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels(matrix.columns)
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels(matrix.index)
    ax.set_xlabel("C17 boundary spoke")
    ax.set_ylabel("radial ring")
    ax.set_title(title)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            val = int(matrix.iloc[i, j])
            if val:
                ax.text(j, i, str(val), ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default="output/interior_boundary_scaffold")
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--align_tol_deg", type=float, default=5.0)
    ap.add_argument("--trials", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = normalize_columns(pd.read_csv(args.csv))

    # Select outer boundary as farthest N circles from the raw centroid.
    gx, gy = float(df.x.mean()), float(df.y.mean())
    df["rho_global"] = np.sqrt((df.x-gx)**2 + (df.y-gy)**2)
    outer_ids = set(df.sort_values("rho_global", ascending=False).head(args.outer_count).id.astype(int))
    df["is_outer_boundary"] = df.id.astype(int).isin(outer_ids)

    # Fit boundary circle and scaffold.
    outer0 = df[df.is_outer_boundary].copy()
    cx, cy, R, outer_resid = fit_circle(outer0.x.to_numpy(), outer0.y.to_numpy())
    df["rho"] = np.sqrt((df.x-cx)**2 + (df.y-cy)**2)
    df["theta_deg"] = theta_deg(df.x.to_numpy(), df.y.to_numpy(), cx, cy)
    outer = df[df.is_outer_boundary].sort_values("theta_deg").reset_index(drop=True)

    phase, phase_resid, phase_rmse = fit_regular_phase(outer.theta_deg.to_numpy(), args.outer_count)

    # Radius and ring classes.
    rlabels, rcentres = kmeans_1d(df.radius.to_numpy(), args.radius_classes)
    df["radius_class"] = rlabels + 1
    df["symbol"] = [SYMBOLS[i] for i in rlabels]

    ring_labels, ring_centres = kmeans_1d(df.rho.to_numpy(), args.rings)
    df["ring"] = ring_labels + 1

    # Scaffold coordinates.
    spoke, vres = nearest_scaffold(df.theta_deg.to_numpy(), phase, args.outer_count, 0.0)
    gap, gres = nearest_scaffold(df.theta_deg.to_numpy(), phase, args.outer_count, 0.5)
    df["boundary_spoke"] = spoke
    df["vertex_residual_deg"] = vres
    df["boundary_gap"] = gap
    df["gap_residual_deg"] = gres
    df["abs_vertex_residual_deg"] = np.abs(vres)
    df["abs_gap_residual_deg"] = np.abs(gres)
    df["nearest_scaffold_type"] = np.where(df.abs_vertex_residual_deg <= df.abs_gap_residual_deg, "spoke", "gap")
    df["nearest_scaffold_abs_residual_deg"] = np.minimum(df.abs_vertex_residual_deg, df.abs_gap_residual_deg)

    # Refresh outer/interior subsets after adding symbol, ring, and scaffold columns.
    # The earlier `outer` copy was made before these annotations existed.
    outer = df[df.is_outer_boundary].sort_values("theta_deg").reset_index(drop=True).copy()
    interior = df[~df.is_outer_boundary].copy()

    tol = args.align_tol_deg
    real_vertex = int((interior.abs_vertex_residual_deg <= tol).sum())
    real_gap = int((interior.abs_gap_residual_deg <= tol).sum())
    real_either = int(((interior.abs_vertex_residual_deg <= tol) | (interior.abs_gap_residual_deg <= tol)).sum())

    null = null_alignment(len(interior), args.outer_count, tol, args.trials, args.seed)
    null_results = pd.DataFrame([
        {"metric": "interior_spoke_aligned_count", **empirical(real_vertex, null.vertex_count, "high")},
        {"metric": "interior_gap_aligned_count", **empirical(real_gap, null.gap_count, "high")},
        {"metric": "interior_spoke_or_gap_aligned_count", **empirical(real_either, null.either_count, "high")},
    ])

    scan = phase_scan(interior.theta_deg.to_numpy(), args.outer_count, tol, phase)
    best_phase_row = scan.sort_values("either_count", ascending=False).iloc[0]
    boundary_phase_rank = int((scan.either_count > real_either).sum() + 1)

    # Matrices.
    count_matrix = pd.crosstab(df.ring, df.boundary_spoke)
    count_matrix = count_matrix.reindex(index=range(1, args.rings+1), columns=range(1, args.outer_count+1), fill_value=0)
    count_matrix.index = [f"R{i}" for i in count_matrix.index]
    count_matrix.columns = [f"S{j:02d}" for j in count_matrix.columns]

    symbol_matrix = (
        df.sort_values(["ring", "boundary_spoke", "rho"])
        .groupby(["ring", "boundary_spoke"])["symbol"].apply(lambda s: "".join(s))
        .unstack(fill_value=".")
        .reindex(index=range(1, args.rings+1), columns=range(1, args.outer_count+1), fill_value=".")
    )
    symbol_matrix.index = [f"R{i}" for i in symbol_matrix.index]
    symbol_matrix.columns = [f"S{j:02d}" for j in symbol_matrix.columns]

    radius_summary = (
        df.groupby(["symbol", "radius_class"])
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .reset_index().sort_values("radius_class")
    )
    ring_summary = (
        df.groupby("ring")
        .agg(count=("id", "count"), mean_rho=("rho", "mean"), min_rho=("rho", "min"), max_rho=("rho", "max"), symbols=("symbol", lambda s: "".join(sorted(set(s)))))
        .reset_index()
    )
    spoke_summary = (
        df.groupby("boundary_spoke")
        .agg(count=("id", "count"), interior_count=("is_outer_boundary", lambda s: int((~s).sum())), symbols=("symbol", lambda s: "".join(sorted(set(s)))))
        .reset_index().rename(columns={"boundary_spoke": "spoke"})
    )

    # Export.
    df.sort_values("id").to_csv(outdir / "circles_boundary_scaffold_annotated.csv", index=False)
    interior.sort_values(["boundary_spoke", "ring", "rho"]).to_csv(outdir / "interior_circles_scaffold.csv", index=False)
    outer.sort_values("theta_deg").to_csv(outdir / "outer_boundary_scaffold.csv", index=False)
    radius_summary.to_csv(outdir / "radius_summary.csv", index=False)
    ring_summary.to_csv(outdir / "ring_summary.csv", index=False)
    spoke_summary.to_csv(outdir / "boundary_spoke_summary.csv", index=False)
    null.to_csv(outdir / "null_alignment_trials.csv", index=False)
    null_results.to_csv(outdir / "null_alignment_results.csv", index=False)
    scan.to_csv(outdir / "phase_scan.csv", index=False)
    count_matrix.to_csv(outdir / "ring_by_spoke_count_matrix.csv")
    symbol_matrix.to_csv(outdir / "ring_by_spoke_symbol_matrix.csv")

    # Plots.
    plot_scaffold(df, outer, cx, cy, R, phase, args.outer_count, outdir / "boundary_scaffold_overlay.png")
    plot_alignment(df, interior, cx, cy, R, phase, args.outer_count, tol, outdir / "interior_alignment_overlay.png")
    plot_residual_hist(interior, tol, outdir / "interior_residual_histogram.png")
    plot_phase_scan(scan, outdir / "phase_scan_alignment.png")
    plot_heatmap(count_matrix, "Circle count by radial ring and C17 boundary spoke", outdir / "ring_by_spoke_count_heatmap.png")

    gap_values = circular_gaps(outer.theta_deg.to_numpy())
    outer_sequence = "".join(outer.sort_values("theta_deg")["symbol"].tolist())

    report = []
    report.append("# CCAT Interior-vs-Boundary Scaffold Analysis\n\n")
    report.append(f"Input: `{Path(args.csv).name}`\n\n")
    report.append(f"Number of circles: **{len(df)}**\n\n")
    report.append(f"Outer boundary count: **{args.outer_count}**\n\n")
    report.append(f"Interior circle count: **{len(interior)}**\n\n")
    report.append(f"Fitted boundary centre: **({cx:.3f}, {cy:.3f}) px**\n\n")
    report.append(f"Fitted boundary radius: **{R:.3f} px**\n\n")
    report.append(f"Boundary phase: **{phase:.3f}°**\n\n")
    report.append(f"Boundary regular-{args.outer_count} angular RMSE: **{phase_rmse:.3f}°**\n\n")
    report.append(f"Outer angular gap mean/std: **{gap_values.mean():.3f}° / {gap_values.std(ddof=0):.3f}°**\n\n")
    report.append(f"Outer boundary symbol sequence: `{outer_sequence}`\n\n")

    report.append("## Radius vocabulary\n\n")
    report.append(radius_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Radial ring summary\n\n")
    report.append(ring_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Boundary spoke summary\n\n")
    report.append(spoke_summary.to_markdown(index=False))
    report.append("\n\n")

    report.append("## Interior alignment metrics\n\n")
    report.append(f"Alignment tolerance: **±{tol:.3f}°**\n\n")
    report.append(f"- Interior circles near C17 spokes: **{real_vertex} / {len(interior)}**\n")
    report.append(f"- Interior circles near C17 gaps: **{real_gap} / {len(interior)}**\n")
    report.append(f"- Interior circles near either spoke or gap: **{real_either} / {len(interior)}**\n")
    report.append(f"- Mean absolute spoke residual: **{interior.abs_vertex_residual_deg.mean():.3f}°**\n")
    report.append(f"- Mean absolute gap residual: **{interior.abs_gap_residual_deg.mean():.3f}°**\n")
    report.append(f"- Mean nearest scaffold residual: **{interior.nearest_scaffold_abs_residual_deg.mean():.3f}°**\n\n")

    report.append("## Null alignment test\n\n")
    report.append(null_results.to_markdown(index=False, floatfmt=".4f"))
    report.append("\n\n")

    report.append("## Phase-scan check\n\n")
    report.append("The phase scan asks whether the fitted boundary phase is close to the best interior-alignment phase.\n\n")
    report.append(f"- Best phase offset for either-alignment count: **{best_phase_row.phase_offset_deg:.3f}°**\n")
    report.append(f"- Best either-alignment count: **{int(best_phase_row.either_count)} / {len(interior)}**\n")
    report.append(f"- Boundary-phase either-alignment count: **{real_either} / {len(interior)}**\n")
    report.append(f"- Boundary-phase rank by either-count: **{boundary_phase_rank}** among {len(scan)} tested offsets\n\n")

    report.append("## Ring × boundary-spoke symbol matrix\n\n")
    report.append(symbol_matrix.to_markdown())
    report.append("\n\n")

    report.append("## Interpretation guide\n\n")
    report.append("- Significant spoke/gap alignment suggests the interior is constructed relative to the 17-boundary scaffold.\n")
    report.append("- Weak alignment suggests the 17-cycle may be mainly a boundary grammar, not the interior coordinate system.\n")
    report.append("- The phase scan checks whether the outer-boundary phase is special for the interior.\n")
    report.append("- This is a construction-grammar test, not a text-decoding claim.\n\n")

    report.append("## Outputs\n\n")
    for name in [
        "circles_boundary_scaffold_annotated.csv",
        "interior_circles_scaffold.csv",
        "outer_boundary_scaffold.csv",
        "ring_by_spoke_symbol_matrix.csv",
        "ring_by_spoke_count_matrix.csv",
        "null_alignment_results.csv",
        "phase_scan.csv",
        "boundary_scaffold_overlay.png",
        "interior_alignment_overlay.png",
        "interior_residual_histogram.png",
        "phase_scan_alignment.png",
        "ring_by_spoke_count_heatmap.png",
    ]:
        report.append(f"- `{name}`\n")

    (outdir / "interior_boundary_scaffold_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'interior_boundary_scaffold_report.md'}")
    print(f"Best check: cat {outdir / 'interior_boundary_scaffold_report.md'}")


if __name__ == "__main__":
    main()
