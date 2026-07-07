#!/usr/bin/env python3
"""
CCAT null/shuffle test for a frozen ring-sector symbolic matrix.

Purpose
-------
Given a digitized crop-circle geometry (x,y,radius), build a candidate
ring x sector coordinate system, assign radius symbols A..E, and test whether
symbol placement has more structure than simple randomized controls.

Null controls
-------------
1) global_shuffle: shuffle all symbols across the existing circle positions.
   Preserves geometry/cell occupancy, destroys symbol-position relation.
2) ring_shuffle: shuffle symbols only within each ring.
   Preserves each ring's symbol vocabulary, destroys angular ordering.

The script is deliberately conservative: this is not a decoder. It tests
whether the symbolic surface has non-random ring/sector/adjacency structure.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


SYMBOLS = list("ABCDEFGHIJKLMNOPQRSTUVWXYZ")


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    cols = {c.lower().strip(): c for c in df.columns}
    xcol = cols.get("x")
    ycol = cols.get("y")
    rcol = cols.get("radius", cols.get("r"))
    idcol = cols.get("id")
    if xcol is None or ycol is None or rcol is None:
        raise ValueError("CSV must contain x, y, and radius/r columns")
    out = pd.DataFrame()
    if idcol is not None:
        ids = pd.to_numeric(df[idcol], errors="coerce")
        fallback = pd.Series(np.arange(1, len(df) + 1), index=df.index)
        out["id"] = ids.fillna(fallback).astype(int).to_numpy()
    else:
        out["id"] = np.arange(1, len(df) + 1)
    out["x"] = pd.to_numeric(df[xcol], errors="coerce")
    out["y"] = pd.to_numeric(df[ycol], errors="coerce")
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")
    out = out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)
    out["id"] = np.arange(1, len(out) + 1)
    return out


def kmeans_1d(values: np.ndarray, k: int, n_iter: int = 100) -> Tuple[np.ndarray, np.ndarray]:
    """Small dependency-free 1D k-means. Returns labels 0..k-1 ordered by centre."""
    values = np.asarray(values, dtype=float)
    if len(values) < k:
        raise ValueError("k cannot exceed number of values")
    # quantile initialization, robust for radius/rho bands
    centres = np.quantile(values, np.linspace(0, 1, k + 2)[1:-1])
    for _ in range(n_iter):
        d = np.abs(values[:, None] - centres[None, :])
        labels = np.argmin(d, axis=1)
        new_centres = centres.copy()
        for j in range(k):
            mask = labels == j
            if np.any(mask):
                new_centres[j] = values[mask].mean()
        if np.allclose(new_centres, centres):
            break
        centres = new_centres
    order = np.argsort(centres)
    rank = np.empty_like(order)
    rank[order] = np.arange(k)
    labels_ordered = rank[labels]
    centres_ordered = centres[order]
    return labels_ordered, centres_ordered


def entropy_norm(seq: Iterable[str]) -> float:
    arr = [s for s in seq if s and s != "."]
    if not arr:
        return float("nan")
    counts = pd.Series(arr).value_counts().to_numpy(dtype=float)
    p = counts / counts.sum()
    h = -np.sum(p * np.log2(p))
    hmax = math.log2(len(counts)) if len(counts) > 1 else 1.0
    return float(h / hmax) if hmax > 0 else 0.0


def compression_ratio(text: str) -> float:
    if not text:
        return float("nan")
    raw = text.encode("utf-8")
    return len(zlib.compress(raw, 9)) / max(1, len(raw))


def mutual_information_discrete(a: Iterable, b: Iterable) -> float:
    a = list(a)
    b = list(b)
    if len(a) != len(b) or not a:
        return float("nan")
    df = pd.DataFrame({"a": a, "b": b})
    joint = pd.crosstab(df["a"], df["b"], normalize=True)
    pa = joint.sum(axis=1)
    pb = joint.sum(axis=0)
    mi = 0.0
    for i in joint.index:
        for j in joint.columns:
            p = joint.loc[i, j]
            if p > 0:
                mi += p * math.log2(p / (pa.loc[i] * pb.loc[j]))
    return float(mi)


def cramers_v(a: Iterable, b: Iterable) -> float:
    """Cramer's V without scipy; useful scale-free association score."""
    df = pd.DataFrame({"a": list(a), "b": list(b)})
    tab = pd.crosstab(df["a"], df["b"])
    n = tab.to_numpy().sum()
    if n == 0:
        return float("nan")
    expected = np.outer(tab.sum(axis=1), tab.sum(axis=0)) / n
    observed = tab.to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        chi = np.nansum((observed - expected) ** 2 / expected)
    r, c = tab.shape
    denom = n * max(1, min(r - 1, c - 1))
    return float(math.sqrt(chi / denom)) if denom else 0.0


def assign_geometry(df: pd.DataFrame, rings: int, sectors: int, phase_deg: float | None) -> Tuple[pd.DataFrame, float, Tuple[float, float]]:
    out = df.copy()
    cx = float(np.average(out["x"], weights=out["radius"]))
    cy = float(np.average(out["y"], weights=out["radius"]))
    dx = out["x"].to_numpy() - cx
    dy = out["y"].to_numpy() - cy
    rho = np.sqrt(dx * dx + dy * dy)
    theta = (np.degrees(np.arctan2(dy, dx)) + 360.0) % 360.0
    out["rho"] = rho
    out["theta_deg"] = theta

    ring_labels, ring_centres = kmeans_1d(rho, rings)
    out["ring"] = ring_labels + 1

    r_labels, r_centres = kmeans_1d(out["radius"].to_numpy(), 5)
    out["radius_class"] = r_labels + 1
    out["symbol"] = [SYMBOLS[i] for i in r_labels]

    if phase_deg is None:
        phase_deg = auto_phase(out, sectors)
    out["sector"] = (((out["theta_deg"] - phase_deg) % 360.0) / (360.0 / sectors)).astype(int) + 1
    return out, float(phase_deg), (cx, cy)


def cell_stats(df: pd.DataFrame, rings: int, sectors: int) -> Dict[str, float]:
    counts = df.groupby(["ring", "sector"]).size()
    occupied = len(counts)
    multi = int((counts > 1).sum())
    cells = rings * sectors
    return {
        "cells": cells,
        "occupied_cells": occupied,
        "empty_cells": cells - occupied,
        "multi_circle_cells": multi,
        "single_circle_cells": int((counts == 1).sum()),
        "occupancy_fraction": occupied / cells,
        "multi_fraction_of_occupied": multi / occupied if occupied else float("nan"),
    }


def auto_phase(df: pd.DataFrame, sectors: int) -> float:
    """Choose phase that separates circles while keeping the grid compact."""
    best_phase = 0.0
    best_score = -1e9
    step = 0.25  # degrees
    phases = np.arange(0, 360.0 / sectors, step)
    tmp = df.copy()
    for phase in phases:
        tmp["sector"] = (((tmp["theta_deg"] - phase) % 360.0) / (360.0 / sectors)).astype(int) + 1
        stats = cell_stats(tmp, int(tmp["ring"].max()), sectors)
        # prefer occupancy, penalize collisions; mild preference for phase away from boundaries via stability proxy
        score = stats["occupied_cells"] - 2.0 * stats["multi_circle_cells"]
        if score > best_score:
            best_score = score
            best_phase = float(phase)
    return best_phase


def build_matrix(df: pd.DataFrame, rings: int, sectors: int, values: str = "symbol") -> pd.DataFrame:
    mat = pd.DataFrame(".", index=[f"ring_{i}" for i in range(1, rings + 1)], columns=[f"S{j:02d}" for j in range(1, sectors + 1)])
    for (ring, sector), g in df.sort_values(["ring", "sector", "theta_deg"]).groupby(["ring", "sector"]):
        text = "".join(g[values].astype(str).tolist())
        mat.loc[f"ring_{int(ring)}", f"S{int(sector):02d}"] = text
    return mat


def sequences_from_df(df: pd.DataFrame, rings: int, sectors: int) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    seqs["rings_inward_clockwise"] = "".join(df.sort_values(["ring", "sector", "rho"])["symbol"].tolist())
    seqs["rings_outward_clockwise"] = "".join(df.sort_values(["ring", "sector", "rho"], ascending=[False, True, True])["symbol"].tolist())
    seqs["sectors_clockwise_outward"] = "".join(df.sort_values(["sector", "ring", "rho"])["symbol"].tolist())
    seqs["sectors_clockwise_inward"] = "".join(df.sort_values(["sector", "ring", "rho"], ascending=[True, False, True])["symbol"].tolist())
    seqs["global_clockwise"] = "".join(df.sort_values("theta_deg")["symbol"].tolist())
    return seqs


def same_symbol_adjacency(df: pd.DataFrame, rings: int, sectors: int) -> Dict[str, float]:
    # Collapse multi-circle cells into concatenated symbols; for adjacency compare each cell's majority/mode symbol if any.
    grid = pd.DataFrame(None, index=range(1, rings + 1), columns=range(1, sectors + 1))
    for (ring, sector), g in df.groupby(["ring", "sector"]):
        mode = g["symbol"].mode().iloc[0]
        grid.loc[int(ring), int(sector)] = mode

    ring_edges = []
    for r in range(1, rings + 1):
        for s in range(1, sectors + 1):
            a = grid.loc[r, s]
            b = grid.loc[r, 1 + (s % sectors)]
            if a is not None and b is not None:
                ring_edges.append(a == b)

    radial_edges = []
    for r in range(1, rings):
        for s in range(1, sectors + 1):
            a = grid.loc[r, s]
            b = grid.loc[r + 1, s]
            if a is not None and b is not None:
                radial_edges.append(a == b)

    return {
        "same_symbol_ring_adj_rate": float(np.mean(ring_edges)) if ring_edges else float("nan"),
        "same_symbol_radial_adj_rate": float(np.mean(radial_edges)) if radial_edges else float("nan"),
        "ring_adj_pairs": len(ring_edges),
        "radial_adj_pairs": len(radial_edges),
    }


def run_lengths(text: str) -> Dict[str, float]:
    if not text:
        return {"max_run": 0, "mean_run": 0.0}
    runs = []
    current = text[0]
    n = 1
    for ch in text[1:]:
        if ch == current:
            n += 1
        else:
            runs.append(n)
            current = ch
            n = 1
    runs.append(n)
    return {"max_run": int(max(runs)), "mean_run": float(np.mean(runs))}


def metrics(df: pd.DataFrame, rings: int, sectors: int) -> Dict[str, float]:
    seqs = sequences_from_df(df, rings, sectors)
    primary = seqs["rings_inward_clockwise"]
    out: Dict[str, float] = {}
    out.update(cell_stats(df, rings, sectors))
    out["entropy_norm_rings_inward"] = entropy_norm(primary)
    out["compression_rings_inward"] = compression_ratio(primary)
    out["mi_symbol_ring_bits"] = mutual_information_discrete(df["symbol"], df["ring"])
    out["mi_symbol_sector_bits"] = mutual_information_discrete(df["symbol"], df["sector"])
    out["cramers_symbol_ring"] = cramers_v(df["symbol"], df["ring"])
    out["cramers_symbol_sector"] = cramers_v(df["symbol"], df["sector"])
    out.update(same_symbol_adjacency(df, rings, sectors))
    rl = run_lengths(primary)
    out.update({f"rings_inward_{k}": v for k, v in rl.items()})
    outer = "".join(df[df["ring"] == rings].sort_values(["sector", "theta_deg"])["symbol"].tolist())
    out["outer_ring_length"] = len(outer)
    out["outer_ring_entropy_norm"] = entropy_norm(outer)
    out["outer_ring_compression"] = compression_ratio(outer) if outer else float("nan")
    out["outer_ring_max_run"] = run_lengths(outer)["max_run"] if outer else 0
    return out


def shuffle_symbols_global(df: pd.DataFrame, rng: random.Random) -> pd.DataFrame:
    out = df.copy()
    symbols = out["symbol"].tolist()
    rng.shuffle(symbols)
    out["symbol"] = symbols
    return out


def shuffle_symbols_by_ring(df: pd.DataFrame, rng: random.Random) -> pd.DataFrame:
    out = df.copy()
    for ring, idx in out.groupby("ring").groups.items():
        idx = list(idx)
        symbols = out.loc[idx, "symbol"].tolist()
        rng.shuffle(symbols)
        out.loc[idx, "symbol"] = symbols
    return out


def p_values(real: Dict[str, float], null_df: pd.DataFrame, metrics_to_test: List[Tuple[str, str]]) -> pd.DataFrame:
    rows = []
    for key, direction in metrics_to_test:
        vals = pd.to_numeric(null_df[key], errors="coerce").dropna().to_numpy()
        rv = real.get(key, float("nan"))
        if len(vals) == 0 or not np.isfinite(rv):
            continue
        if direction == "high":
            p = (np.sum(vals >= rv) + 1) / (len(vals) + 1)
        elif direction == "low":
            p = (np.sum(vals <= rv) + 1) / (len(vals) + 1)
        else:
            med = np.median(vals)
            p = (np.sum(np.abs(vals - med) >= abs(rv - med)) + 1) / (len(vals) + 1)
        rows.append({
            "metric": key,
            "direction": direction,
            "real": rv,
            "null_mean": float(np.mean(vals)),
            "null_std": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
            "z": float((rv - np.mean(vals)) / (np.std(vals, ddof=1) if len(vals) > 1 and np.std(vals, ddof=1) > 0 else np.nan)),
            "p_empirical": float(p),
        })
    return pd.DataFrame(rows)


def plot_overlay(df: pd.DataFrame, out_path: Path, centre: Tuple[float, float], rings: int, sectors: int, phase: float) -> None:
    cx, cy = centre
    fig, ax = plt.subplots(figsize=(10, 10))
    for _, row in df.iterrows():
        ax.add_patch(Circle((row.x, row.y), row.radius, fill=False, lw=1.4))
        ax.text(row.x, row.y, str(row.symbol), ha="center", va="center", fontsize=9)
    # sector rays
    max_extent = float((np.sqrt((df.x - cx) ** 2 + (df.y - cy) ** 2) + df.radius).max() * 1.08)
    for s in range(sectors):
        ang = math.radians(phase + s * 360.0 / sectors)
        ax.plot([cx, cx + max_extent * math.cos(ang)], [cy, cy + max_extent * math.sin(ang)], lw=0.7, alpha=0.55)
    # approximate ring boundaries between sorted ring-centres
    ring_centres = df.groupby("ring")["rho"].mean().sort_index().to_numpy()
    boundaries = [(ring_centres[i] + ring_centres[i+1]) / 2 for i in range(len(ring_centres)-1)]
    for rr in boundaries:
        ax.add_patch(Circle((cx, cy), rr, fill=False, lw=0.7, ls="--", alpha=0.55))
    ax.scatter([cx], [cy], marker="+", s=80)
    xmin = float((df.x - df.radius).min() - 40)
    xmax = float((df.x + df.radius).max() + 40)
    ymin = float((df.y - df.radius).min() - 40)
    ymax = float((df.y + df.radius).max() + 40)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(f"Frozen candidate: {rings} rings × C{sectors}, phase={phase:.3f}°")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_null_hist(null_df: pd.DataFrame, real: Dict[str, float], metric: str, out_path: Path, title: str) -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    vals = pd.to_numeric(null_df[metric], errors="coerce").dropna()
    ax.hist(vals, bins=35)
    ax.axvline(real[metric], linestyle="--", linewidth=2)
    ax.set_title(title)
    ax.set_xlabel(metric)
    ax.set_ylabel("null count")
    fig.tight_layout()
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="CCAT null/shuffle test for a candidate ring-sector symbolic matrix")
    ap.add_argument("csv", type=Path, help="Input circles CSV with x,y,radius columns")
    ap.add_argument("--out", type=Path, default=Path("output/null_shuffle_5x12"))
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--sectors", type=int, default=12)
    ap.add_argument("--phase", default="auto", help="auto or a phase in degrees, e.g. 27.091")
    ap.add_argument("--trials", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    ensure_dir(args.out)
    df0 = normalize_columns(pd.read_csv(args.csv))
    phase_arg = None if str(args.phase).lower() == "auto" else float(args.phase)
    df, phase, centre = assign_geometry(df0, args.rings, args.sectors, phase_arg)

    real = metrics(df, args.rings, args.sectors)
    rng = random.Random(args.seed)
    global_rows = []
    ring_rows = []
    for _ in range(args.trials):
        global_rows.append(metrics(shuffle_symbols_global(df, rng), args.rings, args.sectors))
        ring_rows.append(metrics(shuffle_symbols_by_ring(df, rng), args.rings, args.sectors))
    global_null = pd.DataFrame(global_rows)
    ring_null = pd.DataFrame(ring_rows)

    # Save data products
    df.to_csv(args.out / "candidate_circles.csv", index=False)
    build_matrix(df, args.rings, args.sectors, "symbol").to_csv(args.out / f"symbol_matrix_C{args.sectors}.csv")
    build_matrix(df.assign(idstr=df["id"].astype(str)), args.rings, args.sectors, "idstr").to_csv(args.out / f"id_matrix_C{args.sectors}.csv")
    pd.DataFrame([real]).to_csv(args.out / "real_metrics.csv", index=False)
    global_null.to_csv(args.out / "null_global_shuffle_metrics.csv", index=False)
    ring_null.to_csv(args.out / "null_ring_shuffle_metrics.csv", index=False)

    metrics_to_test = [
        ("mi_symbol_ring_bits", "high"),
        ("mi_symbol_sector_bits", "high"),
        ("cramers_symbol_ring", "high"),
        ("cramers_symbol_sector", "high"),
        ("same_symbol_ring_adj_rate", "high"),
        ("same_symbol_radial_adj_rate", "high"),
        ("rings_inward_max_run", "high"),
        ("outer_ring_max_run", "high"),
        ("compression_rings_inward", "low"),
        ("outer_ring_compression", "low"),
        ("outer_ring_entropy_norm", "low"),
    ]
    p_global = p_values(real, global_null, metrics_to_test)
    p_global.insert(0, "null_model", "global_shuffle")
    p_ring = p_values(real, ring_null, metrics_to_test)
    p_ring.insert(0, "null_model", "ring_shuffle")
    p_all = pd.concat([p_global, p_ring], ignore_index=True)
    p_all.to_csv(args.out / "empirical_p_values.csv", index=False)

    # Visuals
    plot_overlay(df, args.out / "candidate_overlay.png", centre, args.rings, args.sectors, phase)
    for metric, title in [
        ("mi_symbol_ring_bits", "Symbol–ring mutual information vs global shuffle"),
        ("mi_symbol_sector_bits", "Symbol–sector mutual information vs global shuffle"),
        ("same_symbol_ring_adj_rate", "Same-symbol ring adjacency vs ring shuffle"),
        ("outer_ring_max_run", "Outer-ring max run vs ring shuffle"),
    ]:
        source = global_null if "mutual" in title or "global" in title else ring_null
        try:
            plot_null_hist(source, real, metric, args.out / f"hist_{metric}.png", title)
        except Exception:
            pass

    seqs = sequences_from_df(df, args.rings, args.sectors)
    with open(args.out / "candidate_sequences.txt", "w", encoding="utf-8") as f:
        for k, v in seqs.items():
            f.write(f"> {k}\n{v}\n\n")

    # Markdown report
    vocab = df.groupby(["symbol", "radius_class"]).agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max")).reset_index()
    ring_summary = df.groupby("ring").agg(count=("id", "count"), mean_rho=("rho", "mean"), min_rho=("rho", "min"), max_rho=("rho", "max"), symbols=("symbol", lambda s: "".join(sorted(set(s))))).reset_index()

    def md_table(d: pd.DataFrame, max_rows: int = 20) -> str:
        if d.empty:
            return "_(none)_"
        return d.head(max_rows).to_markdown(index=False, floatfmt=".4f")

    report = []
    report.append("# CCAT Null / Shuffle Test\n")
    report.append(f"Input: `{args.csv.name}`\n")
    report.append(f"Coordinate system: **{args.rings} rings × C{args.sectors} sectors**\n")
    report.append(f"Angular phase: **{phase:.3f}°**\n")
    report.append(f"Number of circles: **{len(df)}**\n")
    report.append(f"Trials per null model: **{args.trials}**\n")
    report.append("\n## Radius vocabulary\n")
    report.append(md_table(vocab.round(3)))
    report.append("\n\n## Ring summary\n")
    report.append(md_table(ring_summary.round(3)))
    report.append("\n\n## Real metrics\n")
    real_df = pd.DataFrame([real]).T.reset_index()
    real_df.columns = ["metric", "real_value"]
    report.append(md_table(real_df, max_rows=40))
    report.append("\n\n## Empirical null-test results\n")
    report.append(md_table(p_all.sort_values(["p_empirical", "null_model"]), max_rows=40))
    report.append("\n\n## Interpretation guide\n")
    report.append("- **global_shuffle** asks whether symbol placement is linked to ring/sector position at all.\n")
    report.append("- **ring_shuffle** is stricter for angular claims: it preserves each ring's symbol inventory and only destroys angular order.\n")
    report.append("- Low p-values under global shuffle often mean radius classes are radially organized; that is a construction signal, not automatically a code.\n")
    report.append("- Low p-values under ring shuffle are more interesting for possible angular ordering or sector-level encoding.\n")
    report.append("\n\n## Outputs\n")
    for name in [
        "candidate_circles.csv", f"symbol_matrix_C{args.sectors}.csv", f"id_matrix_C{args.sectors}.csv",
        "real_metrics.csv", "empirical_p_values.csv", "null_global_shuffle_metrics.csv", "null_ring_shuffle_metrics.csv",
        "candidate_sequences.txt", "candidate_overlay.png", "hist_mi_symbol_ring_bits.png", "hist_same_symbol_ring_adj_rate.png",
    ]:
        report.append(f"- `{name}`\n")

    with open(args.out / "null_shuffle_report.md", "w", encoding="utf-8") as f:
        f.write("".join(report))

    with open(args.out / "candidate_signature.json", "w", encoding="utf-8") as f:
        json.dump({"rings": args.rings, "sectors": args.sectors, "phase_deg": phase, "centre": centre, "real_metrics": real}, f, indent=2)

    print(f"Wrote {args.out / 'null_shuffle_report.md'}")
    print(f"Best check: cat {args.out / 'null_shuffle_report.md'}")


if __name__ == "__main__":
    main()
