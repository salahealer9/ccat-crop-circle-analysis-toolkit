#!/usr/bin/env python3
"""
CCAT phase-optimized angular null test.

Purpose
-------
Test whether the interior circles prefer a candidate angular scaffold more than
would be expected by chance, while treating the phase search fairly.

Important point
---------------
If we optimize the scaffold phase for the real data, we must also optimize the
phase for every null trial. Otherwise the p-values are too optimistic.

This script tests candidate sector counts n by:

1. Excluding the outer boundary circles.
2. Computing interior circle angles.
3. For each n:
   - scan phase for the real data,
   - record the best score,
   - generate random angular null trials,
   - scan phase for each null trial too,
   - compare best-real score to best-null scores.

Supported scores
----------------
- nearest_mean_deg: lower is better
- gap_count: higher is better
- spoke_count: higher is better
- either_count: higher is better
- gap_mean_abs_deg: lower is better
- spoke_mean_abs_deg: lower is better

Recommended first run
---------------------
python scripts/phase_optimized_sector_null.py data/circles_drag_60.csv \
  --out output/phase_optimized_sector_null_60 \
  --n_values 5,6,7,8,9,10,11,12,13,17,19,20 \
  --outer_count 17 \
  --align_tol_deg 5 \
  --trials 2000 \
  --phase_steps 360

For a final report, increase:
  --trials 10000 --phase_steps 720
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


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
        ids = pd.to_numeric(df[lower["id"]], errors="coerce")
        fallback = pd.Series(np.arange(1, len(df) + 1), index=df.index)
        out["id"] = ids.fillna(fallback).astype(int)
    else:
        out["id"] = np.arange(1, len(df) + 1)

    out["x"] = pd.to_numeric(df[xcol], errors="coerce")
    out["y"] = pd.to_numeric(df[ycol], errors="coerce")
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")
    return out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)


def theta_deg(x: np.ndarray, y: np.ndarray, cx: float, cy: float) -> np.ndarray:
    return (np.degrees(np.arctan2(cy - y, x - cx)) + 360.0) % 360.0


def wrap_deg(a: np.ndarray | float) -> np.ndarray | float:
    return ((np.asarray(a) + 180.0) % 360.0) - 180.0


def nearest_scaffold(theta: np.ndarray, n: int, phase: float, offset_fraction: float) -> np.ndarray:
    step = 360.0 / n
    coord = ((theta - phase) / step - offset_fraction) % n
    nearest = np.rint(coord).astype(int) % n
    target = (phase + (nearest + offset_fraction) * step) % 360.0
    return wrap_deg(theta - target)


def score_angles(theta: np.ndarray, n: int, phase: float, tol: float) -> dict:
    spoke_resid = nearest_scaffold(theta, n, phase, 0.0)
    gap_resid = nearest_scaffold(theta, n, phase, 0.5)

    abs_spoke = np.abs(spoke_resid)
    abs_gap = np.abs(gap_resid)
    nearest = np.minimum(abs_spoke, abs_gap)

    spoke_count = int((abs_spoke <= tol).sum())
    gap_count = int((abs_gap <= tol).sum())
    either_count = int(((abs_spoke <= tol) | (abs_gap <= tol)).sum())

    return {
        "spoke_count": spoke_count,
        "gap_count": gap_count,
        "either_count": either_count,
        "spoke_mean_abs_deg": float(abs_spoke.mean()),
        "gap_mean_abs_deg": float(abs_gap.mean()),
        "nearest_mean_deg": float(nearest.mean()),
        "spoke_median_abs_deg": float(np.median(abs_spoke)),
        "gap_median_abs_deg": float(np.median(abs_gap)),
        "nearest_median_deg": float(np.median(nearest)),
    }


def optimize_phase(theta: np.ndarray, n: int, tol: float, phase_steps: int, objective: str) -> dict:
    step = 360.0 / n
    phases = np.linspace(0.0, step, phase_steps, endpoint=False)

    best = None
    for phase in phases:
        metrics = score_angles(theta, n, phase, tol)
        metrics["phase_deg"] = float(phase)

        if objective in {"nearest_mean_deg", "gap_mean_abs_deg", "spoke_mean_abs_deg",
                         "nearest_median_deg", "gap_median_abs_deg", "spoke_median_abs_deg"}:
            key = -metrics[objective]  # maximize negative value
        else:
            key = metrics[objective]

        # deterministic tie-breakers: low nearest mean, then low phase
        tie = (-metrics["nearest_mean_deg"], -metrics["gap_mean_abs_deg"], -phase)
        candidate = (key, tie, metrics)

        if best is None or candidate[:2] > best[:2]:
            best = candidate

    return best[2]


def empirical_p(real: float, null_values: np.ndarray, direction: str) -> float:
    if direction == "high":
        return float((np.sum(null_values >= real) + 1) / (len(null_values) + 1))
    if direction == "low":
        return float((np.sum(null_values <= real) + 1) / (len(null_values) + 1))
    raise ValueError(direction)


def null_trials(theta_count: int, n: int, tol: float, trials: int, phase_steps: int, objective: str, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(trials):
        th = rng.uniform(0.0, 360.0, theta_count)
        best = optimize_phase(th, n, tol, phase_steps, objective)
        best["trial"] = i + 1
        rows.append(best)
    return pd.DataFrame(rows)


def plot_summary(results: pd.DataFrame, objective: str, outpath: Path) -> None:
    fig, ax1 = plt.subplots(figsize=(10, 5))

    x = results["n"].to_numpy()
    y = results["real_objective_value"].to_numpy()
    p = results["p_empirical"].to_numpy()

    ax1.plot(x, y, marker="o")
    ax1.set_xlabel("sector count n")
    ax1.set_ylabel(f"best real {objective}")
    ax1.set_title("Phase-optimized sector-null comparison")

    ax2 = ax1.twinx()
    ax2.plot(x, p, marker="s", linestyle="--")
    ax2.axhline(0.05, linewidth=1.0, linestyle=":")
    ax2.set_ylabel("empirical p-value")

    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_null_hist(null_df: pd.DataFrame, real_value: float, metric: str, direction: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(null_df[metric].to_numpy(), bins=40, alpha=0.85)
    ax.axvline(real_value, linewidth=2.0, linestyle="--")
    ax.set_xlabel(metric)
    ax.set_ylabel("null count")
    ax.set_title(f"Best null distribution for {metric}")
    if direction == "high":
        label = "p = P(null ≥ real)"
    else:
        label = "p = P(null ≤ real)"
    ax.text(0.02, 0.95, label, transform=ax.transAxes, va="top")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="Circle geometry CSV")
    ap.add_argument("--out", default="output/phase_optimized_sector_null", help="Output folder")
    ap.add_argument("--n_values", default="5,6,7,8,9,10,11,12,13,17,19,20")
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--align_tol_deg", type=float, default=5.0)
    ap.add_argument("--trials", type=int, default=2000)
    ap.add_argument("--phase_steps", type=int, default=360)
    ap.add_argument("--objective", default="nearest_mean_deg",
                    choices=[
                        "nearest_mean_deg",
                        "nearest_median_deg",
                        "gap_count",
                        "spoke_count",
                        "either_count",
                        "gap_mean_abs_deg",
                        "spoke_mean_abs_deg",
                        "gap_median_abs_deg",
                        "spoke_median_abs_deg",
                    ])
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = normalize_columns(pd.read_csv(args.csv))

    cx = float(df.x.mean())
    cy = float(df.y.mean())
    df["rho"] = np.sqrt((df.x - cx) ** 2 + (df.y - cy) ** 2)
    df["theta_deg"] = theta_deg(df.x.to_numpy(), df.y.to_numpy(), cx, cy)

    outer_ids = set(df.sort_values("rho", ascending=False).head(args.outer_count)["id"].astype(int))
    df["is_outer_boundary"] = df["id"].astype(int).isin(outer_ids)
    interior = df[~df.is_outer_boundary].copy()
    theta = interior.theta_deg.to_numpy()

    n_values = [int(x.strip()) for x in args.n_values.split(",") if x.strip()]

    if args.objective in {"nearest_mean_deg", "gap_mean_abs_deg", "spoke_mean_abs_deg",
                          "nearest_median_deg", "gap_median_abs_deg", "spoke_median_abs_deg"}:
        direction = "low"
    else:
        direction = "high"

    rows = []
    null_paths = []

    for n in n_values:
        print(f"Testing n={n} with {args.trials} phase-optimized null trials...")
        real_best = optimize_phase(theta, n, args.align_tol_deg, args.phase_steps, args.objective)

        null_df = null_trials(
            theta_count=len(theta),
            n=n,
            tol=args.align_tol_deg,
            trials=args.trials,
            phase_steps=args.phase_steps,
            objective=args.objective,
            seed=args.seed + 1000 * n,
        )

        metric = args.objective
        real_val = float(real_best[metric])
        null_vals = null_df[metric].to_numpy(dtype=float)
        p = empirical_p(real_val, null_vals, direction)
        z = float((real_val - null_vals.mean()) / (null_vals.std(ddof=1) + 1e-12))

        null_path = outdir / f"null_trials_n{n}.csv"
        null_df.to_csv(null_path, index=False)
        null_paths.append(null_path)

        rows.append({
            "n": n,
            "objective": args.objective,
            "direction": direction,
            "real_objective_value": real_val,
            "real_best_phase_deg": real_best["phase_deg"],
            "real_spoke_count": real_best["spoke_count"],
            "real_gap_count": real_best["gap_count"],
            "real_either_count": real_best["either_count"],
            "real_spoke_mean_abs_deg": real_best["spoke_mean_abs_deg"],
            "real_gap_mean_abs_deg": real_best["gap_mean_abs_deg"],
            "real_nearest_mean_deg": real_best["nearest_mean_deg"],
            "null_mean": float(null_vals.mean()),
            "null_std": float(null_vals.std(ddof=1)),
            "z": z,
            "p_empirical": p,
            "trials": args.trials,
            "phase_steps": args.phase_steps,
        })

        plot_null_hist(
            null_df,
            real_value=real_val,
            metric=metric,
            direction=direction,
            outpath=outdir / f"null_hist_n{n}_{metric}.png",
        )

    results = pd.DataFrame(rows).sort_values(["p_empirical", "n"])
    results.to_csv(outdir / "phase_optimized_sector_results.csv", index=False)

    df.to_csv(outdir / "circles_phase_null_annotated.csv", index=False)
    interior.to_csv(outdir / "interior_phase_null_circles.csv", index=False)

    plot_summary(results.sort_values("n"), args.objective, outdir / "phase_optimized_sector_summary.png")

    best_row = results.iloc[0]

    report = []
    report.append("# CCAT Phase-Optimized Sector Null Test\n\n")
    report.append(f"Input: `{Path(args.csv).name}`\n\n")
    report.append(f"Total circles: **{len(df)}**\n\n")
    report.append(f"Outer boundary excluded: **{args.outer_count}**\n\n")
    report.append(f"Interior circles tested: **{len(interior)}**\n\n")
    report.append(f"Candidate sector counts: **{', '.join(map(str, n_values))}**\n\n")
    report.append(f"Alignment tolerance: **±{args.align_tol_deg:.3f}°**\n\n")
    report.append(f"Trials per sector count: **{args.trials}**\n\n")
    report.append(f"Phase steps per optimization: **{args.phase_steps}**\n\n")
    report.append(f"Objective: **{args.objective}** ({direction} is better)\n\n")

    report.append("## Main result\n\n")
    report.append(
        "This test optimizes the angular phase for the real data and for every null trial. "
        "Therefore the p-values account for the look-elsewhere effect from phase searching.\n\n"
    )
    report.append(f"Best candidate by p-value: **C{int(best_row.n)}**\n\n")
    report.append(f"- Real objective value: **{best_row.real_objective_value:.4f}**\n")
    report.append(f"- Null mean: **{best_row.null_mean:.4f}**\n")
    report.append(f"- z-score: **{best_row.z:.4f}**\n")
    report.append(f"- empirical p-value: **{best_row.p_empirical:.4f}**\n\n")

    report.append("## Sector-count comparison\n\n")
    report.append(results.to_markdown(index=False, floatfmt=".4f"))
    report.append("\n\n")

    report.append("## Interpretation guide\n\n")
    report.append(
        "- A low p-value means that the interior angular layout fits that sector count better than phase-optimized random layouts.\n"
        "- If no p-value is low after phase optimization, then apparent angular fits are likely descriptive rather than constructional.\n"
        "- This test does not use radius symbols; it only tests angular scaffold geometry.\n"
        "- A positive result here would justify a later symbol-aware version.\n\n"
    )

    report.append("## Outputs\n\n")
    report.append("- `phase_optimized_sector_results.csv`\n")
    report.append("- `phase_optimized_sector_summary.png`\n")
    report.append("- `circles_phase_null_annotated.csv`\n")
    report.append("- `interior_phase_null_circles.csv`\n")
    report.append("- `null_trials_n*.csv`\n")
    report.append("- `null_hist_n*_<objective>.png`\n")

    (outdir / "phase_optimized_sector_null_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'phase_optimized_sector_null_report.md'}")
    print(f"Best check: cat {outdir / 'phase_optimized_sector_null_report.md'}")


if __name__ == "__main__":
    main()
