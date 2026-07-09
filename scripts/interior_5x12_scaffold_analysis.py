#!/usr/bin/env python3
"""
CCAT Interior 5x12 Scaffold Analysis.

Purpose
-------
Test whether the 43 interior circles are better described by the previously
stable 5-ring x C12 coordinate scaffold than by the C17 outer-boundary scaffold.

This script:
1. Computes metric radius classes A-E from measured radii.
2. Finds the outer boundary as the top-N radial-distance circles.
3. Builds a 5-ring x C12 coordinate grid.
4. Assigns interior circles to rings and sectors.
5. Tests C12 angular alignment of interior circles to sector centres/gaps.
6. Scans nearby candidate sector counts for comparison.
7. Exports matrices, overlays, null tests, and a Markdown report.

Usage
-----
python scripts/interior_5x12_scaffold_analysis.py data/circles_drag_60.csv \
  --out output/interior_5x12_scaffold_60 \
  --rings 5 \
  --sectors 12 \
  --phase 27.091 \
  --outer_count 17 \
  --radius_classes 5 \
  --align_tol_deg 7.5 \
  --trials 10000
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
    out = out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)
    return out


def kmeans_1d(values: np.ndarray, k: int, iters: int = 100) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float)
    if len(values) < k:
        raise ValueError(f"Cannot cluster {len(values)} values into k={k} classes.")
    centres = np.quantile(values, np.linspace(0, 1, k + 2)[1:-1])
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
    remap = {old: new_i for new_i, old in enumerate(order)}
    labels2 = np.array([remap[int(v)] for v in labels], dtype=int)
    return labels2, centres[order]


def theta_deg(x: np.ndarray, y: np.ndarray, cx: float, cy: float) -> np.ndarray:
    # Image coordinates: y increases downward, so use cy-y for mathematical angle.
    return (np.degrees(np.arctan2(cy - y, x - cx)) + 360.0) % 360.0


def wrap_deg(a: np.ndarray | float) -> np.ndarray | float:
    return ((np.asarray(a) + 180.0) % 360.0) - 180.0


def assign_sector(theta: np.ndarray, sectors: int, phase: float) -> tuple[np.ndarray, np.ndarray]:
    step = 360.0 / sectors
    sector = np.floor(((theta - phase) % 360.0) / step).astype(int) + 1
    centre_angle = (phase + (sector - 0.5) * step) % 360.0
    residual = wrap_deg(theta - centre_angle)
    return sector, residual


def nearest_scaffold(theta: np.ndarray, n: int, phase: float, offset_fraction: float) -> tuple[np.ndarray, np.ndarray]:
    step = 360.0 / n
    coord = ((theta - phase) / step - offset_fraction) % n
    nearest = np.rint(coord).astype(int) % n
    target = (phase + (nearest + offset_fraction) * step) % 360.0
    residual = wrap_deg(theta - target)
    return nearest + 1, residual


def compression_ratio(seq: str) -> float:
    import zlib
    if not seq:
        return float("nan")
    raw = seq.encode("utf-8")
    return len(zlib.compress(raw)) / max(1, len(raw))


def entropy_norm(seq: str) -> float:
    if not seq:
        return float("nan")
    vals, counts = np.unique(list(seq), return_counts=True)
    p = counts / counts.sum()
    H = -np.sum(p * np.log2(p))
    return float(H / np.log2(len(vals))) if len(vals) > 1 else 0.0


def matrix_stats(df: pd.DataFrame, rings: int, sectors: int) -> dict:
    grouped = df.groupby(["ring", "sector"]).size()
    cells = rings * sectors
    occupied = len(grouped)
    multi = int((grouped > 1).sum())
    single = int((grouped == 1).sum())
    empty = cells - occupied
    return {
        "cells": cells,
        "occupied_cells": occupied,
        "empty_cells": empty,
        "multi_circle_cells": multi,
        "single_circle_cells": single,
        "occupancy_fraction": occupied / cells if cells else float("nan"),
        "multi_fraction_of_occupied": multi / occupied if occupied else float("nan"),
    }


def run_null_alignment(n_items: int, sectors: int, tol: float, trials: int, seed: int = 12345) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    spoke_counts = np.empty(trials, dtype=int)
    gap_counts = np.empty(trials, dtype=int)
    either_counts = np.empty(trials, dtype=int)

    for i in range(trials):
        th = rng.uniform(0.0, 360.0, n_items)
        _, rs = nearest_scaffold(th, sectors, 0.0, 0.0)
        _, rg = nearest_scaffold(th, sectors, 0.0, 0.5)
        spoke = np.abs(rs) <= tol
        gap = np.abs(rg) <= tol
        spoke_counts[i] = spoke.sum()
        gap_counts[i] = gap.sum()
        either_counts[i] = (spoke | gap).sum()

    return pd.DataFrame({
        "spoke_count": spoke_counts,
        "gap_count": gap_counts,
        "either_count": either_counts,
    })


def empirical_high(real: int, null: np.ndarray) -> dict:
    p = (np.sum(null >= real) + 1) / (len(null) + 1)
    std = null.std(ddof=1)
    return {
        "real": int(real),
        "null_mean": float(null.mean()),
        "null_std": float(std),
        "z": float((real - null.mean()) / (std + 1e-12)),
        "p_empirical_high": float(p),
    }


def phase_scan(theta: np.ndarray, sectors: int, tol: float, phase0: float, steps: int = 720) -> pd.DataFrame:
    step = 360.0 / sectors
    offsets = np.linspace(0.0, step, steps, endpoint=False)
    rows = []
    for off in offsets:
        ph = (phase0 + off) % 360.0
        _, rs = nearest_scaffold(theta, sectors, ph, 0.0)
        _, rg = nearest_scaffold(theta, sectors, ph, 0.5)
        spoke = np.abs(rs) <= tol
        gap = np.abs(rg) <= tol
        rows.append({
            "phase_offset_deg": off,
            "phase_deg": ph,
            "spoke_count": int(spoke.sum()),
            "gap_count": int(gap.sum()),
            "either_count": int((spoke | gap).sum()),
            "mean_abs_spoke_residual": float(np.mean(np.abs(rs))),
            "mean_abs_gap_residual": float(np.mean(np.abs(rg))),
            "mean_nearest_residual": float(np.mean(np.minimum(np.abs(rs), np.abs(rg)))),
        })
    return pd.DataFrame(rows)


def sector_count_scan(theta: np.ndarray, n_values: list[int], tol: float, trials: int, seed: int = 12345) -> pd.DataFrame:
    rows = []
    for n in n_values:
        # Auto phase: choose phase in [0, step) that maximizes gap alignment first, then either alignment.
        base_phase = 0.0
        scan = phase_scan(theta, n, tol, base_phase, steps=720)
        best = scan.sort_values(["gap_count", "either_count", "mean_nearest_residual"], ascending=[False, False, True]).iloc[0]
        ph = float(best.phase_deg)

        _, rs = nearest_scaffold(theta, n, ph, 0.0)
        _, rg = nearest_scaffold(theta, n, ph, 0.5)
        real_spoke = int((np.abs(rs) <= tol).sum())
        real_gap = int((np.abs(rg) <= tol).sum())
        real_either = int(((np.abs(rs) <= tol) | (np.abs(rg) <= tol)).sum())

        null = run_null_alignment(len(theta), n, tol, trials, seed=seed + n)
        rows.append({
            "sectors": n,
            "auto_phase_deg": ph,
            "spoke_count": real_spoke,
            "gap_count": real_gap,
            "either_count": real_either,
            "mean_abs_spoke_residual": float(np.mean(np.abs(rs))),
            "mean_abs_gap_residual": float(np.mean(np.abs(rg))),
            "mean_nearest_residual": float(np.mean(np.minimum(np.abs(rs), np.abs(rg)))),
            "spoke_null_mean": float(null.spoke_count.mean()),
            "gap_null_mean": float(null.gap_count.mean()),
            "either_null_mean": float(null.either_count.mean()),
            "gap_p_high": float((np.sum(null.gap_count.to_numpy() >= real_gap) + 1) / (trials + 1)),
            "either_p_high": float((np.sum(null.either_count.to_numpy() >= real_either) + 1) / (trials + 1)),
        })
    return pd.DataFrame(rows).sort_values(["gap_p_high", "mean_nearest_residual", "sectors"])


def symbol_matrix(df: pd.DataFrame, rings: int, sectors: int) -> pd.DataFrame:
    mat = (
        df.sort_values(["ring", "sector", "rho"])
        .groupby(["ring", "sector"])["symbol"]
        .apply(lambda s: "".join(s))
        .unstack(fill_value=".")
        .reindex(index=range(1, rings + 1), columns=range(1, sectors + 1), fill_value=".")
    )
    mat.index = [f"R{i}" for i in mat.index]
    mat.columns = [f"S{j:02d}" for j in mat.columns]
    return mat


def count_matrix(df: pd.DataFrame, rings: int, sectors: int) -> pd.DataFrame:
    mat = (
        pd.crosstab(df.ring, df.sector)
        .reindex(index=range(1, rings + 1), columns=range(1, sectors + 1), fill_value=0)
    )
    mat.index = [f"R{i}" for i in mat.index]
    mat.columns = [f"S{j:02d}" for j in mat.columns]
    return mat


def plot_overlay(df: pd.DataFrame, interior: pd.DataFrame, cx: float, cy: float, phase: float, sectors: int, tol: float, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 10))

    for _, row in df.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=0.7, alpha=0.25))

    for _, row in interior.iterrows():
        near_spoke = abs(row.spoke_residual_deg) <= tol
        near_gap = abs(row.gap_residual_deg) <= tol
        tag = "S" if near_spoke else ("G" if near_gap else "-")
        lw = 2.3 if (near_spoke or near_gap) else 1.0
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, linewidth=lw))
        ax.text(row.x, row.y, f"{int(row.id)}\n{row.symbol}{tag}", ha="center", va="center", fontsize=6)

    maxrho = float(df.rho.max()) * 1.05
    for j in range(sectors):
        th = math.radians(phase + j * 360.0 / sectors)
        x2 = cx + maxrho * math.cos(th)
        y2 = cy - maxrho * math.sin(th)
        ax.plot([cx, x2], [cy, y2], linewidth=0.7, alpha=0.35)

    # Sector boundaries for 5x12 phase.
    for j in range(sectors):
        th = math.radians(phase + j * 360.0 / sectors)
        x2 = cx + maxrho * math.cos(th)
        y2 = cy - maxrho * math.sin(th)
        ax.plot([cx, x2], [cy, y2], linewidth=0.5, alpha=0.2)

    ax.scatter([cx], [cy], marker="+", s=80)
    ax.set_aspect("equal", adjustable="box")
    margin = 100
    ax.set_xlim(df.x.min() - df.radius.max() - margin, df.x.max() + df.radius.max() + margin)
    ax.set_ylim(df.y.max() + df.radius.max() + margin, df.y.min() - df.radius.max() - margin)
    ax.set_title(f"Interior alignment to C{sectors} scaffold: S=spoke, G=gap, tol={tol:g}°")
    ax.set_xlabel("x px")
    ax.set_ylabel("y px")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_heatmap(mat: pd.DataFrame, title: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 4.5))
    im = ax.imshow(mat.to_numpy(dtype=float), aspect="auto")
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels(mat.columns)
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels(mat.index)
    ax.set_xlabel("sector")
    ax.set_ylabel("ring")
    ax.set_title(title)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = int(mat.iloc[i, j])
            if val:
                ax.text(j, i, str(val), ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_phase_scan(scan: pd.DataFrame, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(scan.phase_offset_deg, scan.spoke_count, label="spoke count")
    ax.plot(scan.phase_offset_deg, scan.gap_count, label="gap count")
    ax.plot(scan.phase_offset_deg, scan.either_count, label="either count")
    ax.axvline(0, linestyle="--", linewidth=1.1)
    ax.set_xlabel("phase offset from selected C12 phase [deg]")
    ax.set_ylabel("interior circles within tolerance")
    ax.set_title("C12 phase scan")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_sector_scan(scan: pd.DataFrame, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(scan.sectors, scan.gap_count, marker="o", label="gap aligned")
    ax.plot(scan.sectors, scan.spoke_count, marker="o", label="spoke aligned")
    ax.plot(scan.sectors, scan.mean_nearest_residual, marker="o", label="mean nearest residual")
    ax.set_xlabel("candidate sector count")
    ax.set_title("Interior angular scaffold scan")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="Circle geometry CSV")
    ap.add_argument("--out", default="output/interior_5x12_scaffold", help="Output folder")
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--sectors", type=int, default=12)
    ap.add_argument("--phase", default="27.091", help="'auto' or phase angle in degrees")
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--align_tol_deg", type=float, default=7.5)
    ap.add_argument("--trials", type=int, default=10000)
    ap.add_argument("--n_values", default="7,11,12,13,17,19,20", help="Sector counts for comparison scan")
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = normalize_columns(pd.read_csv(args.csv))

    # Use the same simple global centre convention as the 5x12 candidate report.
    cx = float(df.x.mean())
    cy = float(df.y.mean())
    df["rho"] = np.sqrt((df.x - cx) ** 2 + (df.y - cy) ** 2)
    df["theta_deg"] = theta_deg(df.x.to_numpy(), df.y.to_numpy(), cx, cy)

    # Radius symbols.
    rlabels, rcentres = kmeans_1d(df.radius.to_numpy(), args.radius_classes)
    df["radius_class"] = rlabels + 1
    df["symbol"] = [SYMBOLS[i] for i in rlabels]

    # Rings.
    ring_labels, ring_centres = kmeans_1d(df.rho.to_numpy(), args.rings)
    df["ring"] = ring_labels + 1

    # Outer boundary: top-N rho from global centre.
    outer_ids = set(df.sort_values("rho", ascending=False).head(args.outer_count)["id"].astype(int))
    df["is_outer_boundary"] = df["id"].astype(int).isin(outer_ids)

    # Phase.
    if str(args.phase).strip().lower() == "auto":
        # Choose phase that maximizes occupied cells and minimizes collisions for all circles.
        best = None
        step = 360.0 / args.sectors
        for ph in np.linspace(0, step, 720, endpoint=False):
            sec, sec_resid = assign_sector(df.theta_deg.to_numpy(), args.sectors, ph)
            tmp = df.copy()
            tmp["sector"] = sec
            st = matrix_stats(tmp, args.rings, args.sectors)
            score = (st["occupied_cells"], -st["multi_circle_cells"], -abs(ph))
            if best is None or score > best[0]:
                best = (score, ph)
        phase = float(best[1])
    else:
        phase = float(args.phase)

    df["sector"], df["sector_residual_deg"] = assign_sector(df.theta_deg.to_numpy(), args.sectors, phase)
    df["spoke"], df["spoke_residual_deg"] = nearest_scaffold(df.theta_deg.to_numpy(), args.sectors, phase, 0.0)
    df["gap"], df["gap_residual_deg"] = nearest_scaffold(df.theta_deg.to_numpy(), args.sectors, phase, 0.5)
    df["abs_spoke_residual_deg"] = np.abs(df.spoke_residual_deg)
    df["abs_gap_residual_deg"] = np.abs(df.gap_residual_deg)
    df["nearest_scaffold_residual_deg"] = np.minimum(df.abs_spoke_residual_deg, df.abs_gap_residual_deg)

    interior = df[~df.is_outer_boundary].copy()
    outer = df[df.is_outer_boundary].copy().sort_values("theta_deg")

    tol = args.align_tol_deg
    real_spoke = int((interior.abs_spoke_residual_deg <= tol).sum())
    real_gap = int((interior.abs_gap_residual_deg <= tol).sum())
    real_either = int(((interior.abs_spoke_residual_deg <= tol) | (interior.abs_gap_residual_deg <= tol)).sum())

    null = run_null_alignment(len(interior), args.sectors, tol, args.trials, args.seed)
    null_results = pd.DataFrame([
        {"metric": "interior_C12_spoke_aligned", **empirical_high(real_spoke, null.spoke_count.to_numpy())},
        {"metric": "interior_C12_gap_aligned", **empirical_high(real_gap, null.gap_count.to_numpy())},
        {"metric": "interior_C12_spoke_or_gap_aligned", **empirical_high(real_either, null.either_count.to_numpy())},
    ])

    phase_scan_df = phase_scan(interior.theta_deg.to_numpy(), args.sectors, tol, phase, steps=720)
    n_values = [int(x.strip()) for x in args.n_values.split(",") if x.strip()]
    sector_scan_df = sector_count_scan(interior.theta_deg.to_numpy(), n_values, tol, max(1000, min(args.trials, 3000)), seed=args.seed)

    all_stats = matrix_stats(df, args.rings, args.sectors)
    interior_stats = matrix_stats(interior, args.rings, args.sectors)

    sym_all = symbol_matrix(df, args.rings, args.sectors)
    sym_int = symbol_matrix(interior, args.rings, args.sectors)
    cnt_all = count_matrix(df, args.rings, args.sectors)
    cnt_int = count_matrix(interior, args.rings, args.sectors)

    radius_summary = (
        df.groupby(["symbol", "radius_class"])
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .reset_index()
        .sort_values("radius_class")
    )

    ring_summary = (
        df.groupby("ring")
        .agg(count=("id", "count"), interior_count=("is_outer_boundary", lambda s: int((~s).sum())),
             mean_rho=("rho", "mean"), min_rho=("rho", "min"), max_rho=("rho", "max"),
             symbols=("symbol", lambda s: "".join(sorted(set(s)))))
        .reset_index()
    )

    sector_summary = (
        interior.groupby("sector")
        .agg(interior_count=("id", "count"), symbols=("symbol", lambda s: "".join(sorted(set(s)))))
        .reindex(range(1, args.sectors + 1), fill_value=0)
        .reset_index()
        .rename(columns={"sector": "sector"})
    )

    # Sequences.
    rings_seq = []
    for r in range(1, args.rings + 1):
        rings_seq.append("".join(interior[interior.ring == r].sort_values("theta_deg")["symbol"].tolist()))
    ring_sequence = "|".join(rings_seq)
    ring_contiguous = "".join(rings_seq)

    sectors_seq = []
    for s in range(1, args.sectors + 1):
        sectors_seq.append("".join(interior[interior.sector == s].sort_values("rho")["symbol"].tolist()))
    sector_sequence = "|".join(sectors_seq)
    sector_contiguous = "".join(sectors_seq)

    # Save.
    df.sort_values("id").to_csv(outdir / "circles_5x12_annotated.csv", index=False)
    interior.sort_values(["ring", "sector", "rho"]).to_csv(outdir / "interior_5x12_annotated.csv", index=False)
    outer.to_csv(outdir / "outer_boundary_from_5x12.csv", index=False)
    radius_summary.to_csv(outdir / "radius_summary.csv", index=False)
    ring_summary.to_csv(outdir / "ring_summary.csv", index=False)
    sector_summary.to_csv(outdir / "interior_sector_summary.csv", index=False)
    null.to_csv(outdir / "null_alignment_trials.csv", index=False)
    null_results.to_csv(outdir / "null_alignment_results.csv", index=False)
    phase_scan_df.to_csv(outdir / "phase_scan_C12.csv", index=False)
    sector_scan_df.to_csv(outdir / "sector_count_scan.csv", index=False)
    sym_all.to_csv(outdir / "symbol_matrix_5x12_all.csv")
    sym_int.to_csv(outdir / "symbol_matrix_5x12_interior.csv")
    cnt_all.to_csv(outdir / "count_matrix_5x12_all.csv")
    cnt_int.to_csv(outdir / "count_matrix_5x12_interior.csv")

    (outdir / "interior_sequences.txt").write_text(
        f"rings_clockwise={ring_sequence}\n"
        f"rings_clockwise_contiguous={ring_contiguous}\n"
        f"sectors_outward={sector_sequence}\n"
        f"sectors_outward_contiguous={sector_contiguous}\n",
        encoding="utf-8",
    )

    plot_overlay(df, interior, cx, cy, phase, args.sectors, tol, outdir / "interior_C12_alignment_overlay.png")
    plot_heatmap(cnt_all, "All circles: count matrix in 5x12 grid", outdir / "count_heatmap_5x12_all.png")
    plot_heatmap(cnt_int, "Interior circles: count matrix in 5x12 grid", outdir / "count_heatmap_5x12_interior.png")
    plot_phase_scan(phase_scan_df, outdir / "phase_scan_C12.png")
    plot_sector_scan(sector_scan_df, outdir / "sector_count_scan.png")

    best_phase = phase_scan_df.sort_values(["gap_count", "either_count", "mean_nearest_residual"], ascending=[False, False, True]).iloc[0]
    boundary_phase_rank_gap = int((phase_scan_df.gap_count > real_gap).sum() + 1)
    boundary_phase_rank_either = int((phase_scan_df.either_count > real_either).sum() + 1)

    # Report.
    report = []
    report.append("# CCAT Interior 5×12 Scaffold Analysis\n\n")
    report.append(f"Input: `{Path(args.csv).name}`\n\n")
    report.append(f"Number of circles: **{len(df)}**\n\n")
    report.append(f"Outer boundary excluded: **{args.outer_count} circles**\n\n")
    report.append(f"Interior circles tested: **{len(interior)}**\n\n")
    report.append(f"Coordinate centre: **({cx:.3f}, {cy:.3f}) px**\n\n")
    report.append(f"Candidate coordinate system: **{args.rings} rings × C{args.sectors} sectors**\n\n")
    report.append(f"Angular phase: **{phase:.3f}°**\n\n")

    report.append("## Radius vocabulary\n\n")
    report.append(radius_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Radial ring summary\n\n")
    report.append(ring_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## 5×12 cell statistics\n\n")
    report.append("### All circles\n\n")
    report.append(pd.DataFrame([all_stats]).to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")
    report.append("### Interior only\n\n")
    report.append(pd.DataFrame([interior_stats]).to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Interior C12 alignment metrics\n\n")
    report.append(f"Alignment tolerance: **±{tol:.3f}°**\n\n")
    report.append(f"- Interior circles near C12 spokes: **{real_spoke} / {len(interior)}**\n")
    report.append(f"- Interior circles near C12 gaps: **{real_gap} / {len(interior)}**\n")
    report.append(f"- Interior circles near either spoke or gap: **{real_either} / {len(interior)}**\n")
    report.append(f"- Mean absolute spoke residual: **{interior.abs_spoke_residual_deg.mean():.3f}°**\n")
    report.append(f"- Mean absolute gap residual: **{interior.abs_gap_residual_deg.mean():.3f}°**\n")
    report.append(f"- Mean nearest residual: **{interior.nearest_scaffold_residual_deg.mean():.3f}°**\n\n")

    report.append("## Null alignment test\n\n")
    report.append(null_results.to_markdown(index=False, floatfmt=".4f"))
    report.append("\n\n")

    report.append("## C12 phase scan\n\n")
    report.append(f"- Best phase offset for gap alignment: **{best_phase.phase_offset_deg:.3f}°**\n")
    report.append(f"- Best phase gap/either counts: **{int(best_phase.gap_count)} / {int(best_phase.either_count)}**\n")
    report.append(f"- Selected-phase gap/either counts: **{real_gap} / {real_either}**\n")
    report.append(f"- Selected-phase rank by gap-count: **{boundary_phase_rank_gap}** among {len(phase_scan_df)} offsets\n")
    report.append(f"- Selected-phase rank by either-count: **{boundary_phase_rank_either}** among {len(phase_scan_df)} offsets\n\n")

    report.append("## Sector-count scan for the interior\n\n")
    report.append(sector_scan_df.to_markdown(index=False, floatfmt=".4f"))
    report.append("\n\n")

    report.append("## Interior ring × sector symbol matrix\n\n")
    report.append(sym_int.to_markdown())
    report.append("\n\n")

    report.append("## Candidate interior sequences\n\n")
    report.append(f"- Rings clockwise: `{ring_sequence}`\n")
    report.append(f"- Rings clockwise contiguous: `{ring_contiguous}`\n")
    report.append(f"- Sectors outward: `{sector_sequence}`\n")
    report.append(f"- Sectors outward contiguous: `{sector_contiguous}`\n")
    report.append(f"- Ring-sequence entropy norm: **{entropy_norm(ring_contiguous):.3f}**\n")
    report.append(f"- Ring-sequence compression ratio: **{compression_ratio(ring_contiguous):.3f}**\n")
    report.append(f"- Sector-sequence entropy norm: **{entropy_norm(sector_contiguous):.3f}**\n")
    report.append(f"- Sector-sequence compression ratio: **{compression_ratio(sector_contiguous):.3f}**\n\n")

    report.append("## Interpretation guide\n\n")
    report.append(
        "- If C12 gives lower residuals and better cell organization than C17, the interior may use a 5×12 grammar while the exterior uses a 17-cycle boundary.\n"
        "- If the selected C12 phase is not near the best phase, the 5×12 grid may be descriptive but not constructional.\n"
        "- A significant gap/spoke alignment supports a real angular scaffold; cell statistics support a coordinate scaffold even when exact angular alignment is weak.\n"
        "- This remains a construction-grammar test, not a text-decoding claim.\n\n"
    )

    report.append("## Outputs\n\n")
    for name in [
        "circles_5x12_annotated.csv",
        "interior_5x12_annotated.csv",
        "symbol_matrix_5x12_all.csv",
        "symbol_matrix_5x12_interior.csv",
        "count_matrix_5x12_all.csv",
        "count_matrix_5x12_interior.csv",
        "null_alignment_results.csv",
        "phase_scan_C12.csv",
        "sector_count_scan.csv",
        "interior_C12_alignment_overlay.png",
        "count_heatmap_5x12_all.png",
        "count_heatmap_5x12_interior.png",
        "phase_scan_C12.png",
        "sector_count_scan.png",
    ]:
        report.append(f"- `{name}`\n")

    (outdir / "interior_5x12_scaffold_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'interior_5x12_scaffold_report.md'}")
    print(f"Best check: cat {outdir / 'interior_5x12_scaffold_report.md'}")


if __name__ == "__main__":
    main()
