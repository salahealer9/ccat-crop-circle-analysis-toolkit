#!/usr/bin/env python3
"""
CCAT outer-boundary geometry test.

Purpose
-------
Given a circle-geometry CSV, localize the outer radial band and test whether its
centres behave like a coherent 17-circle boundary cycle.

Outputs
-------
- outer_boundary_geometry_report.md
- outer_boundary_geometry.csv
- angular_gaps.csv
- null_results.csv
- boundary_17gon_overlay.png
- angular_gap_bar.png
- run_sequence_strip.png
- null_gap_std_hist.png
- null_outer_run_hist.png

Example
-------
python scripts/outer_boundary_geometry_test.py data/circles_drag_60.csv \
  --out output/outer_boundary_geometry_60 \
  --rings 5 \
  --radius_classes 5 \
  --trials 10000
"""

from __future__ import annotations

import argparse
import math
import zlib
from pathlib import Path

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
        raise ValueError(f"Missing one of columns {names}; found {list(df.columns)}")

    xcol = pick("x", "cx", "center_x")
    ycol = pick("y", "cy", "center_y")
    rcol = pick("radius", "r", "rad")
    out = pd.DataFrame()
    if "id" in lower:
        out["id"] = pd.to_numeric(df[lower["id"]], errors="coerce")
    else:
        out["id"] = np.arange(1, len(df) + 1)
    out["id"] = out["id"].fillna(pd.Series(np.arange(1, len(out) + 1), index=out.index)).astype(int)
    out["x"] = pd.to_numeric(df[xcol], errors="coerce")
    out["y"] = pd.to_numeric(df[ycol], errors="coerce")
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")
    out = out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)
    out["id"] = np.arange(1, len(out) + 1) if out["id"].duplicated().any() else out["id"].astype(int)
    return out


def kmeans_1d(values: np.ndarray, k: int, iters: int = 100) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float)
    if len(values) < k:
        raise ValueError(f"Cannot cluster {len(values)} values into k={k} classes.")
    # Quantile-based initial centres are stable and deterministic.
    qs = np.linspace(0, 1, k + 2)[1:-1]
    centres = np.quantile(values, qs)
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


def circular_gaps(theta_deg: np.ndarray) -> np.ndarray:
    t = np.sort(np.asarray(theta_deg, dtype=float) % 360.0)
    return np.diff(np.r_[t, t[0] + 360.0])


def circ_wrap_deg(a: np.ndarray | float) -> np.ndarray | float:
    return ((np.asarray(a) + 180.0) % 360.0) - 180.0


def fit_circle_least_squares(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, np.ndarray]:
    """
    Algebraic circle fit:
        x^2 + y^2 + A x + B y + C = 0
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    M = np.column_stack([x, y, np.ones_like(x)])
    b = -(x * x + y * y)
    A, B, C = np.linalg.lstsq(M, b, rcond=None)[0]
    cx = -A / 2.0
    cy = -B / 2.0
    R_sq = max(0.0, cx * cx + cy * cy - C)
    R = math.sqrt(R_sq)
    d = np.sqrt((x - cx) ** 2 + (y - cy) ** 2)
    residuals = d - R
    return cx, cy, R, residuals


def ideal_polygon_residual(theta_deg: np.ndarray, n: int) -> tuple[float, np.ndarray, float]:
    """
    Fit an n-gon angular scaffold to sorted angles.
    Returns:
      phase_deg, residuals_deg, rmse_deg

    We sort the observed angles and assign them to consecutive polygon vertices.
    This tests whether the boundary behaves like a near-regular n-cycle.
    """
    theta = np.sort(np.asarray(theta_deg, dtype=float) % 360.0)
    step = 360.0 / n

    best = None
    # Try all rotations of the ordered assignment.
    for shift in range(n):
        assigned = np.arange(n) * step
        if len(theta) != n:
            raise ValueError("ideal_polygon_residual currently expects len(theta) == n.")
        # circularly shift observed sequence
        obs = np.roll(theta, -shift)
        # unwrap to be close to assigned
        obs_unwrapped = obs.copy()
        for i in range(1, n):
            while obs_unwrapped[i] < obs_unwrapped[i - 1]:
                obs_unwrapped[i] += 360.0
        phase = np.mean(obs_unwrapped - assigned)
        pred = phase + assigned
        resid = circ_wrap_deg(obs_unwrapped - pred)
        rmse = float(np.sqrt(np.mean(resid ** 2)))
        cand = (rmse, phase % 360.0, resid, shift)
        if best is None or cand[0] < best[0]:
            best = cand

    rmse, phase, resid, shift = best
    return phase, resid, rmse


def longest_circular_run(seq: list[str]) -> tuple[str, int, int, int]:
    """
    Returns symbol, length, start_index, end_index for longest run in a circular sequence.
    Indices are 0-based in the original sequence.
    """
    n = len(seq)
    if n == 0:
        return "", 0, -1, -1
    doubled = seq + seq
    best_symbol, best_len, best_start = seq[0], 1, 0
    cur_symbol, cur_len, cur_start = doubled[0], 1, 0

    for i in range(1, 2 * n):
        if doubled[i] == cur_symbol and cur_len < n:
            cur_len += 1
        else:
            if cur_len > best_len and cur_start < n:
                best_symbol, best_len, best_start = cur_symbol, cur_len, cur_start
            cur_symbol, cur_len, cur_start = doubled[i], 1, i

    if cur_len > best_len and cur_start < n:
        best_symbol, best_len, best_start = cur_symbol, cur_len, cur_start

    start = best_start % n
    end = (start + best_len - 1) % n
    return best_symbol, int(best_len), int(start), int(end)


def compression_ratio(seq: str) -> float:
    if not seq:
        return float("nan")
    raw = seq.encode("utf-8")
    return len(zlib.compress(raw)) / max(1, len(raw))


def plot_boundary_overlay(df: pd.DataFrame, outer: pd.DataFrame, fit: tuple[float, float, float], poly_phase: float, outpath: Path) -> None:
    cx, cy, R = fit
    fig, ax = plt.subplots(figsize=(9, 9))

    # All circles faint.
    for _, row in df.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=0.7, alpha=0.25))

    # Outer circles by symbol.
    for _, row in outer.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=2.0))
        ax.text(row.x, row.y, f"{int(row.id)}\n{row.symbol}", ha="center", va="center", fontsize=8)

    # Fitted boundary circle.
    ax.add_patch(Circle((cx, cy), R, fill=False, linewidth=1.5, linestyle="--"))

    # Ideal 17-gon vertices on fitted circle.
    n = len(outer)
    theta = np.deg2rad(poly_phase + np.arange(n) * 360.0 / n)
    vx = cx + R * np.cos(theta)
    vy = cy - R * np.sin(theta)  # image y-axis downward
    ax.plot(np.r_[vx, vx[0]], np.r_[vy, vy[0]], marker="o", linewidth=1.0, alpha=0.75)

    ax.scatter([cx], [cy], s=60, marker="+")
    ax.set_aspect("equal", adjustable="box")
    margin = 120
    xmin = min(df.x.min() - df.radius.max(), cx - R) - margin
    xmax = max(df.x.max() + df.radius.max(), cx + R) + margin
    ymin = min(df.y.min() - df.radius.max(), cy - R) - margin
    ymax = max(df.y.max() + df.radius.max(), cy + R) + margin
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)
    ax.set_title("Outer boundary: fitted circle and ideal 17-cycle scaffold")
    ax.set_xlabel("x px")
    ax.set_ylabel("y px")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_gap_bar(gaps: np.ndarray, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.bar(np.arange(1, len(gaps) + 1), gaps)
    ax.axhline(360.0 / len(gaps), linestyle="--", linewidth=1.2)
    ax.set_xlabel("clockwise boundary gap index")
    ax.set_ylabel("angular gap (deg)")
    ax.set_title("Outer boundary angular gaps")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_run_strip(seq: list[str], ids: list[int], run_start: int, run_len: int, outpath: Path) -> None:
    n = len(seq)
    fig, ax = plt.subplots(figsize=(11, 2.6))
    y = 0
    for i, (sym, cid) in enumerate(zip(seq, ids)):
        in_run = ((i - run_start) % n) < run_len
        rect = plt.Rectangle((i, y), 1, 1, fill=True, alpha=0.85 if in_run else 0.25)
        ax.add_patch(rect)
        ax.text(i + 0.5, y + 0.62, sym, ha="center", va="center", fontsize=12, fontweight="bold")
        ax.text(i + 0.5, y + 0.24, str(cid), ha="center", va="center", fontsize=8)
    ax.set_xlim(0, n)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xticks(np.arange(n) + 0.5)
    ax.set_xticklabels([str(i + 1) for i in range(n)], fontsize=8)
    ax.set_title("Outer boundary sequence; highlighted = longest same-symbol circular run")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_hist(values: np.ndarray, real: float, title: str, xlabel: str, outpath: Path, direction: str) -> None:
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(values, bins=40, alpha=0.85)
    ax.axvline(real, linewidth=2.0, linestyle="--")
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("null count")
    if direction == "low":
        label = "p = P(null ≤ real)"
    else:
        label = "p = P(null ≥ real)"
    ax.text(0.02, 0.95, label, transform=ax.transAxes, va="top")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="Circle geometry CSV with id,x,y,radius columns")
    ap.add_argument("--out", default="output/outer_boundary_geometry", help="Output folder")
    ap.add_argument("--rings", type=int, default=5, help="Number of radial bands for outer-ring selection")
    ap.add_argument("--radius_classes", type=int, default=5, help="Number of radius classes/symbols")
    ap.add_argument("--trials", type=int, default=10000, help="Null trials")
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(args.seed)

    df = normalize_columns(pd.read_csv(args.csv))
    cx0 = float(df.x.mean())
    cy0 = float(df.y.mean())
    df["rho"] = np.sqrt((df.x - cx0) ** 2 + (df.y - cy0) ** 2)
    df["theta_deg"] = (np.degrees(np.arctan2(cy0 - df.y, df.x - cx0)) + 360.0) % 360.0

    rlabels, rcentres = kmeans_1d(df.radius.to_numpy(), args.radius_classes)
    df["radius_class"] = rlabels + 1
    df["symbol"] = [SYMBOLS[i] for i in rlabels]

    ring_labels, ring_centres = kmeans_1d(df.rho.to_numpy(), args.rings)
    df["ring"] = ring_labels + 1

    outer = df[df.ring == args.rings].copy()
    outer = outer.sort_values("theta_deg").reset_index(drop=True)
    n_outer = len(outer)
    if n_outer < 3:
        raise ValueError("Outer band has fewer than 3 circles; cannot analyze boundary.")

    seq = outer.symbol.tolist()
    ids = outer.id.astype(int).tolist()

    gaps = circular_gaps(outer.theta_deg.to_numpy())
    gap_mean = float(gaps.mean())
    gap_std = float(gaps.std(ddof=0))
    gap_cv = gap_std / gap_mean if gap_mean else float("nan")

    fit_cx, fit_cy, fit_R, fit_resid = fit_circle_least_squares(outer.x.to_numpy(), outer.y.to_numpy())
    fit_rmse = float(np.sqrt(np.mean(fit_resid ** 2)))
    fit_mae = float(np.mean(np.abs(fit_resid)))
    fit_resid_norm = fit_rmse / fit_R if fit_R else float("nan")

    poly_phase, poly_resid, poly_rmse = ideal_polygon_residual(outer.theta_deg.to_numpy(), n_outer)
    poly_max_abs = float(np.max(np.abs(poly_resid)))

    run_symbol, run_len, run_start, run_end = longest_circular_run(seq)
    run_ids = [ids[(run_start + i) % n_outer] for i in range(run_len)]

    # Null 1: random uniform angular positions, testing gap regularity.
    null_gap_std = np.empty(args.trials)
    null_poly_rmse = np.empty(args.trials)
    for t in range(args.trials):
        theta = rng.uniform(0, 360, n_outer)
        null_gap_std[t] = circular_gaps(theta).std(ddof=0)
        _, _, null_poly_rmse[t] = ideal_polygon_residual(theta, n_outer)

    p_gap_std_low = (np.sum(null_gap_std <= gap_std) + 1) / (args.trials + 1)
    p_poly_rmse_low = (np.sum(null_poly_rmse <= poly_rmse) + 1) / (args.trials + 1)

    # Null 2: random circular permutations of the same outer symbols, testing long run.
    null_run = np.empty(args.trials)
    null_comp = np.empty(args.trials)
    for t in range(args.trials):
        perm = rng.permutation(seq).tolist()
        _, l, _, _ = longest_circular_run(perm)
        null_run[t] = l
        null_comp[t] = compression_ratio("".join(perm))

    real_comp = compression_ratio("".join(seq))
    p_run_high = (np.sum(null_run >= run_len) + 1) / (args.trials + 1)
    p_comp_low = (np.sum(null_comp <= real_comp) + 1) / (args.trials + 1)

    null_results = pd.DataFrame(
        [
            {
                "test": "uniform_angles_gap_std",
                "direction": "low",
                "real": gap_std,
                "null_mean": null_gap_std.mean(),
                "null_std": null_gap_std.std(ddof=1),
                "z": (gap_std - null_gap_std.mean()) / (null_gap_std.std(ddof=1) + 1e-12),
                "p_empirical": p_gap_std_low,
            },
            {
                "test": "uniform_angles_polygon_rmse",
                "direction": "low",
                "real": poly_rmse,
                "null_mean": null_poly_rmse.mean(),
                "null_std": null_poly_rmse.std(ddof=1),
                "z": (poly_rmse - null_poly_rmse.mean()) / (null_poly_rmse.std(ddof=1) + 1e-12),
                "p_empirical": p_poly_rmse_low,
            },
            {
                "test": "symbol_permutation_longest_run",
                "direction": "high",
                "real": run_len,
                "null_mean": null_run.mean(),
                "null_std": null_run.std(ddof=1),
                "z": (run_len - null_run.mean()) / (null_run.std(ddof=1) + 1e-12),
                "p_empirical": p_run_high,
            },
            {
                "test": "symbol_permutation_compression",
                "direction": "low",
                "real": real_comp,
                "null_mean": null_comp.mean(),
                "null_std": null_comp.std(ddof=1),
                "z": (real_comp - null_comp.mean()) / (null_comp.std(ddof=1) + 1e-12),
                "p_empirical": p_comp_low,
            },
        ]
    )

    df.to_csv(outdir / "circles_outer_geometry_annotated.csv", index=False)
    outer.to_csv(outdir / "outer_boundary_geometry.csv", index=False)
    pd.DataFrame(
        {
            "gap_index": np.arange(1, n_outer + 1),
            "gap_deg": gaps,
            "ideal_gap_deg": 360.0 / n_outer,
        }
    ).to_csv(outdir / "angular_gaps.csv", index=False)
    null_results.to_csv(outdir / "null_results.csv", index=False)

    plot_boundary_overlay(df, outer, (fit_cx, fit_cy, fit_R), poly_phase, outdir / "boundary_17gon_overlay.png")
    plot_gap_bar(gaps, outdir / "angular_gap_bar.png")
    plot_run_strip(seq, ids, run_start, run_len, outdir / "run_sequence_strip.png")
    plot_hist(null_gap_std, gap_std, "Null: angular gap standard deviation", "gap std (deg)", outdir / "null_gap_std_hist.png", "low")
    plot_hist(null_run, run_len, "Null: longest same-symbol circular run", "longest run length", outdir / "null_outer_run_hist.png", "high")

    vocab = (
        df.groupby(["symbol", "radius_class"])
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .reset_index()
        .sort_values("radius_class")
    )

    report = []
    report.append("# CCAT Outer Boundary Geometry Test\n")
    report.append(f"Input: `{Path(args.csv).name}`\n")
    report.append(f"Number of circles: **{len(df)}**\n")
    report.append(f"Estimated global centre: **({cx0:.3f}, {cy0:.3f}) px**\n")
    report.append(f"Outer band selected as ring: **{args.rings} of {args.rings}**\n")
    report.append(f"Outer-band circle count: **{n_outer}**\n")
    report.append(f"Outer sequence clockwise by angle: `{''.join(seq)}`\n")
    report.append(f"Outer IDs clockwise: `{' '.join(map(str, ids))}`\n\n")

    report.append("## Radius vocabulary\n")
    report.append(vocab.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Boundary angular geometry\n")
    report.append(f"- Ideal regular-{n_outer} angular gap: **{360.0 / n_outer:.3f}°**\n")
    report.append(f"- Observed mean gap: **{gap_mean:.3f}°**\n")
    report.append(f"- Observed gap std: **{gap_std:.3f}°**\n")
    report.append(f"- Gap coefficient of variation: **{gap_cv:.3f}**\n")
    report.append(f"- Min / max gap: **{gaps.min():.3f}° / {gaps.max():.3f}°**\n")
    report.append(f"- Best-fit regular-{n_outer} angular RMSE: **{poly_rmse:.3f}°**\n")
    report.append(f"- Best-fit regular-{n_outer} max abs angular residual: **{poly_max_abs:.3f}°**\n\n")

    report.append("## Fitted circle through outer centres\n")
    report.append(f"- Fitted centre: **({fit_cx:.3f}, {fit_cy:.3f}) px**\n")
    report.append(f"- Fitted centre-ring radius: **{fit_R:.3f} px**\n")
    report.append(f"- Radial residual RMSE: **{fit_rmse:.3f} px**\n")
    report.append(f"- Radial residual MAE: **{fit_mae:.3f} px**\n")
    report.append(f"- Normalized radial RMSE: **{fit_resid_norm:.4f}**\n\n")

    report.append("## Longest same-symbol boundary run\n")
    report.append(f"- Run symbol: **{run_symbol}**\n")
    report.append(f"- Run length: **{run_len} of {n_outer}**\n")
    report.append(f"- Run start/end order: **{run_start + 1} → {run_end + 1}**\n")
    report.append(f"- Run circle IDs: `{' '.join(map(str, run_ids))}`\n")
    report.append(f"- Outer sequence compression ratio: **{real_comp:.4f}**\n\n")

    report.append("## Focused null tests\n")
    report.append(null_results.to_markdown(index=False, floatfmt=".4f"))
    report.append("\n\n")

    report.append("## Interpretation\n")
    report.append(
        "This test asks whether the reported 17-circle external boundary behaves like a coherent "
        "geometric cycle and whether the long D-run is exceptional under a symbol-order shuffle. "
        "A low p-value for angular gap regularity supports a boundary scaffold; a low p-value for "
        "the longest run supports a deliberate boundary grammar. Neither result proves text encoding.\n\n"
    )

    report.append("## Outputs\n")
    for name in [
        "outer_boundary_geometry.csv",
        "angular_gaps.csv",
        "null_results.csv",
        "boundary_17gon_overlay.png",
        "angular_gap_bar.png",
        "run_sequence_strip.png",
        "null_gap_std_hist.png",
        "null_outer_run_hist.png",
    ]:
        report.append(f"- `{name}`\n")

    (outdir / "outer_boundary_geometry_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'outer_boundary_geometry_report.md'}")
    print(f"Best check: cat {outdir / 'outer_boundary_geometry_report.md'}")


if __name__ == "__main__":
    main()
