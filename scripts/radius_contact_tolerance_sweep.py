#!/usr/bin/env python3
"""
CCAT radius-contact tolerance sweep.

Follow-up to radius_contact_grammar_null.py.

Tests whether the preliminary contact-grammar signals are stable across the
contact-tolerance choice.

For each tolerance, contacts are counted when:

    abs(distance_between_centres - (r_i + r_j)) <= tolerance_px

Null models:
1. global_shuffle: shuffle A-E labels over all circle positions.
2. ring_shuffle: shuffle A-E labels within each radial ring.

Pre-registered metrics:
- pair_AE: high is interesting
- pair_CE: high is interesting
- same_symbol_edges: low is interesting
- same_symbol_rate: low is interesting
- mean_abs_class_diff: high is interesting

Usage:
python scripts/radius_contact_tolerance_sweep.py data/circles_drag_60.csv \
  --out output/radius_contact_tolerance_sweep_60 \
  --rings 5 \
  --radius_classes 5 \
  --outer_count 17 \
  --tolerances 30,35,40,45,50,55,60 \
  --trials 5000
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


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
    return out.dropna(subset=["x", "y", "radius"]).reset_index(drop=True)


def kmeans_1d(values: np.ndarray, k: int, iters: int = 100) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float)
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
    return (np.degrees(np.arctan2(cy - y, x - cx)) + 360.0) % 360.0


def all_pair_gaps(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    arr = df.reset_index(drop=True)
    for i in range(len(arr)):
        xi, yi, ri = arr.loc[i, ["x", "y", "radius"]]
        for j in range(i + 1, len(arr)):
            xj, yj, rj = arr.loc[j, ["x", "y", "radius"]]
            dist = float(math.hypot(xj - xi, yj - yi))
            gap = float(dist - (ri + rj))
            rows.append({
                "u_index": i,
                "v_index": j,
                "u_id": int(arr.loc[i, "id"]),
                "v_id": int(arr.loc[j, "id"]),
                "distance_px": dist,
                "radius_sum_px": float(ri + rj),
                "tangent_gap_px": gap,
                "abs_tangent_gap_px": abs(gap),
            })
    return pd.DataFrame(rows)


def add_edge_annotations(edges: pd.DataFrame, nodes: pd.DataFrame) -> pd.DataFrame:
    if edges.empty:
        return edges.copy()

    n = nodes.reset_index(drop=True)
    e = edges.copy()

    for side, idx_col in [("u", "u_index"), ("v", "v_index")]:
        e[f"{side}_symbol"] = e[idx_col].map(n["symbol"])
        e[f"{side}_class"] = e[idx_col].map(n["radius_class"])
        e[f"{side}_ring"] = e[idx_col].map(n["ring"])
        e[f"{side}_is_outer_boundary"] = e[idx_col].map(n["is_outer_boundary"])

    pairs = []
    zones = []
    for _, row in e.iterrows():
        pairs.append("".join(sorted([str(row.u_symbol), str(row.v_symbol)])))
        uo = bool(row.u_is_outer_boundary)
        vo = bool(row.v_is_outer_boundary)
        if uo and vo:
            zones.append("outer_outer")
        elif (not uo) and (not vo):
            zones.append("interior_interior")
        else:
            zones.append("interior_outer")

    e["pair_symbol"] = pairs
    e["edge_zone"] = zones
    e["same_symbol"] = e["u_symbol"] == e["v_symbol"]
    e["abs_class_diff"] = (e["u_class"] - e["v_class"]).abs()
    return e


def edge_metrics(edges: pd.DataFrame, symbols: list[str]) -> dict:
    pairs = [a + b for i, a in enumerate(symbols) for b in symbols[i:]]
    if edges.empty:
        out = {
            "n_edges": 0,
            "same_symbol_edges": 0,
            "same_symbol_rate": np.nan,
            "mean_abs_class_diff": np.nan,
            "outer_outer_edges": 0,
            "interior_outer_edges": 0,
            "interior_interior_edges": 0,
        }
        for pair in pairs:
            out[f"pair_{pair}"] = 0
        return out

    counts = edges["pair_symbol"].value_counts()
    zones = edges["edge_zone"].value_counts()

    out = {
        "n_edges": int(len(edges)),
        "same_symbol_edges": int(edges["same_symbol"].sum()),
        "same_symbol_rate": float(edges["same_symbol"].mean()),
        "mean_abs_class_diff": float(edges["abs_class_diff"].mean()),
        "outer_outer_edges": int(zones.get("outer_outer", 0)),
        "interior_outer_edges": int(zones.get("interior_outer", 0)),
        "interior_interior_edges": int(zones.get("interior_interior", 0)),
    }
    for pair in pairs:
        out[f"pair_{pair}"] = int(counts.get(pair, 0))
    return out


def shuffle_nodes(nodes: pd.DataFrame, mode: str, rng: np.random.Generator) -> pd.DataFrame:
    out = nodes.copy()
    if mode == "global_shuffle":
        perm = rng.permutation(len(out))
        out["symbol"] = out["symbol"].to_numpy()[perm]
        out["radius_class"] = out["radius_class"].to_numpy()[perm]
        return out

    if mode == "ring_shuffle":
        symbols = out["symbol"].to_numpy().copy()
        classes = out["radius_class"].to_numpy().copy()
        base_symbols = out["symbol"].to_numpy()
        base_classes = out["radius_class"].to_numpy()
        rings = out["ring"].to_numpy()
        for ring in sorted(np.unique(rings)):
            idx = np.where(rings == ring)[0]
            perm_idx = rng.permutation(idx)
            symbols[idx] = base_symbols[perm_idx]
            classes[idx] = base_classes[perm_idx]
        out["symbol"] = symbols
        out["radius_class"] = classes
        return out

    raise ValueError(mode)


def null_metrics(nodes: pd.DataFrame, base_edges: pd.DataFrame, symbols: list[str],
                 mode: str, trials: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for t in range(trials):
        tmp_nodes = shuffle_nodes(nodes, mode, rng)
        tmp_edges = add_edge_annotations(base_edges, tmp_nodes)
        m = edge_metrics(tmp_edges, symbols)
        m["trial"] = t + 1
        rows.append(m)
    return pd.DataFrame(rows)


def empirical_p(real: float, vals: np.ndarray, direction: str) -> float:
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0 or not np.isfinite(real):
        return np.nan
    if direction == "high":
        return float((np.sum(vals >= real) + 1) / (len(vals) + 1))
    if direction == "low":
        return float((np.sum(vals <= real) + 1) / (len(vals) + 1))
    mu = vals.mean()
    return float((np.sum(np.abs(vals - mu) >= abs(real - mu)) + 1) / (len(vals) + 1))


def summarize_metric(metric: str, real_metrics: dict, null_df: pd.DataFrame, direction: str) -> dict:
    real = float(real_metrics.get(metric, np.nan))
    vals = null_df[metric].to_numpy(dtype=float)
    vals_f = vals[np.isfinite(vals)]
    mean = float(vals_f.mean()) if len(vals_f) else np.nan
    std = float(vals_f.std(ddof=1)) if len(vals_f) > 1 else np.nan
    z = float((real - mean) / (std + 1e-12)) if np.isfinite(real) and np.isfinite(std) else np.nan
    return {
        "metric": metric,
        "real": real,
        "null_mean": mean,
        "null_std": std,
        "z": z,
        "p_empirical": empirical_p(real, vals, direction),
        "direction": direction,
    }


def benjamini_hochberg(pvals: pd.Series) -> pd.Series:
    p = pvals.to_numpy(dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        val = p[idx] * n / rank
        prev = min(prev, val)
        q[idx] = min(prev, 1.0)
    return pd.Series(q, index=pvals.index)


def contact_matrix(edges: pd.DataFrame, symbols: list[str]) -> pd.DataFrame:
    mat = pd.DataFrame(0, index=symbols, columns=symbols, dtype=int)
    for pair, count in edges["pair_symbol"].value_counts().items():
        if len(pair) != 2:
            continue
        a, b = pair[0], pair[1]
        if a in symbols and b in symbols:
            mat.loc[a, b] += int(count)
            if a != b:
                mat.loc[b, a] += int(count)
    return mat


def plot_sweep_metric(df: pd.DataFrame, metric: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    for mode in ["global_shuffle", "ring_shuffle"]:
        sub = df[(df["null_model"] == mode) & (df["metric"] == metric)].sort_values("tolerance_px")
        if len(sub):
            ax.plot(sub["tolerance_px"], sub["p_empirical"], marker="o", label=f"{mode} p")
            ax.plot(sub["tolerance_px"], sub["q_bh"], marker="s", linestyle="--", label=f"{mode} q")
    ax.axhline(0.05, linestyle=":", linewidth=1.0)
    ax.set_xlabel("contact tolerance [px]")
    ax.set_ylabel("empirical p / BH q")
    ax.set_title(f"Tolerance sweep: {metric}")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_real_counts(df: pd.DataFrame, metrics: list[str], outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    base = df[df["null_model"] == "observed"].copy()
    for metric in metrics:
        sub = base[base["metric"] == metric].sort_values("tolerance_px")
        if len(sub):
            ax.plot(sub["tolerance_px"], sub["real"], marker="o", label=metric)
    ax.set_xlabel("contact tolerance [px]")
    ax.set_ylabel("observed value")
    ax.set_title("Observed contact metrics across tolerance")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="Circle geometry CSV")
    ap.add_argument("--out", default="output/radius_contact_tolerance_sweep", help="Output folder")
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--tolerances", default="30,35,40,45,50,55,60")
    ap.add_argument("--trials", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = normalize_columns(pd.read_csv(args.csv))

    cx = float(df.x.mean())
    cy = float(df.y.mean())
    df["rho"] = np.sqrt((df.x - cx) ** 2 + (df.y - cy) ** 2)
    df["theta_deg"] = theta_deg(df.x.to_numpy(), df.y.to_numpy(), cx, cy)

    rlabels, _ = kmeans_1d(df.radius.to_numpy(), args.radius_classes)
    df["radius_class"] = rlabels + 1
    df["symbol"] = [SYMBOLS[i] for i in rlabels]

    ring_labels, _ = kmeans_1d(df.rho.to_numpy(), args.rings)
    df["ring"] = ring_labels + 1

    outer_ids = set(df.sort_values("rho", ascending=False).head(args.outer_count)["id"].astype(int))
    df["is_outer_boundary"] = df["id"].astype(int).isin(outer_ids)

    symbols = [SYMBOLS[i] for i in range(args.radius_classes)]
    tolerances = [float(x.strip()) for x in args.tolerances.split(",") if x.strip()]

    all_gaps = all_pair_gaps(df)
    all_gaps.to_csv(outdir / "all_pair_tangent_gaps.csv", index=False)
    df.to_csv(outdir / "circles_contact_sweep_annotated.csv", index=False)

    pre_metrics = [
        ("pair_AE", "high"),
        ("pair_CE", "high"),
        ("same_symbol_edges", "low"),
        ("same_symbol_rate", "low"),
        ("mean_abs_class_diff", "high"),
    ]

    rows = []
    matrix_dir = outdir / "contact_matrices"
    matrix_dir.mkdir(exist_ok=True)

    for tol in tolerances:
        print(f"Tolerance {tol:g}px...")

        base_edges = all_gaps[all_gaps["abs_tangent_gap_px"] <= tol].copy().reset_index(drop=True)
        edges = add_edge_annotations(base_edges, df)
        real = edge_metrics(edges, symbols)

        mat = contact_matrix(edges, symbols)
        mat.to_csv(matrix_dir / f"contact_matrix_tol_{tol:g}.csv")

        for metric, direction in pre_metrics:
            rows.append({
                "tolerance_px": tol,
                "null_model": "observed",
                "metric": metric,
                "real": float(real.get(metric, np.nan)),
                "null_mean": np.nan,
                "null_std": np.nan,
                "z": np.nan,
                "p_empirical": np.nan,
                "direction": direction,
                "n_edges": real["n_edges"],
            })

        for mode, seed_offset in [("global_shuffle", 1000), ("ring_shuffle", 2000)]:
            null_df = null_metrics(df, base_edges, symbols, mode, args.trials, args.seed + seed_offset + int(tol * 10))
            null_df.to_csv(outdir / f"null_{mode}_tol_{tol:g}.csv", index=False)

            for metric, direction in pre_metrics:
                s = summarize_metric(metric, real, null_df, direction)
                s.update({
                    "tolerance_px": tol,
                    "null_model": mode,
                    "n_edges": real["n_edges"],
                })
                rows.append(s)

    summary = pd.DataFrame(rows)
    summary["q_bh"] = np.nan
    for mode in ["global_shuffle", "ring_shuffle"]:
        idx = summary.index[summary["null_model"] == mode].tolist()
        summary.loc[idx, "q_bh"] = benjamini_hochberg(summary.loc[idx, "p_empirical"])

    summary.to_csv(outdir / "radius_contact_tolerance_sweep_summary.csv", index=False)

    for metric, _ in pre_metrics:
        plot_sweep_metric(summary, metric, outdir / f"p_sweep_{metric}.png")
    plot_real_counts(summary, [m for m, _ in pre_metrics], outdir / "observed_metric_sweep.png")

    compact_rows = []
    for tol in tolerances:
        for mode in ["global_shuffle", "ring_shuffle"]:
            sub = summary[(summary.tolerance_px == tol) & (summary.null_model == mode)]
            rec = {"tolerance_px": tol, "null_model": mode}
            for metric, _ in pre_metrics:
                m = sub[sub.metric == metric]
                if len(m):
                    rec[f"{metric}_real"] = float(m.real.iloc[0])
                    rec[f"{metric}_p"] = float(m.p_empirical.iloc[0])
                    rec[f"{metric}_q"] = float(m.q_bh.iloc[0])
                    rec[f"{metric}_z"] = float(m.z.iloc[0])
            compact_rows.append(rec)
    compact = pd.DataFrame(compact_rows)
    compact.to_csv(outdir / "radius_contact_tolerance_sweep_compact.csv", index=False)

    radius_summary = (
        df.groupby(["symbol", "radius_class"])
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .reset_index()
        .sort_values("radius_class")
    )

    tol_str = ", ".join(str(int(t)) if float(t).is_integer() else str(t) for t in tolerances)

    report = []
    report.append("# CCAT Radius-Contact Tolerance Sweep\n\n")
    report.append(f"Input: `{Path(args.csv).name}`\n\n")
    report.append(f"Circles: **{len(df)}**\n\n")
    report.append(f"Radius classes: **{args.radius_classes}**\n\n")
    report.append(f"Rings: **{args.rings}**\n\n")
    report.append(f"Tolerances tested: **{tol_str} px**\n\n")
    report.append(f"Null trials per tolerance/model: **{args.trials}**\n\n")

    report.append("## Radius vocabulary\n\n")
    report.append(radius_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## Pre-registered metrics\n\n")
    report.append("- `pair_AE`: high is interesting\n")
    report.append("- `pair_CE`: high is interesting\n")
    report.append("- `same_symbol_edges`: low is interesting\n")
    report.append("- `same_symbol_rate`: low is interesting\n")
    report.append("- `mean_abs_class_diff`: high is interesting\n\n")

    report.append("## Compact tolerance summary\n\n")
    report.append(compact.to_markdown(index=False, floatfmt=".5f"))
    report.append("\n\n")

    report.append("## Interpretation guide\n\n")
    report.append(
        "- A signal is robust if it remains low-p or low-q across neighbouring tolerances.\n"
        "- The ring-shuffle null is stricter because it preserves radial layering.\n"
        "- `pair_AE` surviving ring-shuffle across tolerances supports a real A-E contact rule.\n"
        "- Same-symbol depletion and elevated class-difference support heterogeneous adjacency rather than same-radius clustering.\n"
        "- This remains a construction-grammar test, not a decoding claim.\n\n"
    )

    report.append("## Outputs\n\n")
    for name in [
        "radius_contact_tolerance_sweep_summary.csv",
        "radius_contact_tolerance_sweep_compact.csv",
        "all_pair_tangent_gaps.csv",
        "circles_contact_sweep_annotated.csv",
        "contact_matrices/",
        "null_global_shuffle_tol_*.csv",
        "null_ring_shuffle_tol_*.csv",
        "observed_metric_sweep.png",
        "p_sweep_pair_AE.png",
        "p_sweep_pair_CE.png",
        "p_sweep_same_symbol_edges.png",
        "p_sweep_same_symbol_rate.png",
        "p_sweep_mean_abs_class_diff.png",
    ]:
        report.append(f"- `{name}`\n")

    (outdir / "radius_contact_tolerance_sweep_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'radius_contact_tolerance_sweep_report.md'}")
    print(f"Best check: cat {outdir / 'radius_contact_tolerance_sweep_report.md'}")


if __name__ == "__main__":
    main()
