#!/usr/bin/env python3
"""
CCAT radius-neighbourhood motif null test.

v0.4.0 candidate script.

Tests whether the v0.3.0 A-E proximity signal is organized into repeated
local centred motifs such as A-E-A, A-E-B, and A-E-C.

Motif definition
----------------
For each centre circle X, take every unordered pair of neighbouring circles.
If the side symbols are A and B and the centre is E, the motif is A-E-B.
The side symbols are sorted, so B-E-A is also A-E-B.

Null models
-----------
1. global_shuffle: shuffle radius labels across all fixed positions.
2. ring_shuffle: shuffle radius labels only within each radial ring.

Usage
-----
python scripts/radius_neighbourhood_motif_null.py data/circles_drag_60.csv \
  --out output/radius_neighbourhood_motif_60 \
  --rings 5 \
  --radius_classes 5 \
  --outer_count 17 \
  --tolerances 45,50,55,60 \
  --trials 5000
"""

from __future__ import annotations

import argparse
import math
from collections import Counter, defaultdict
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
    arr = df.reset_index(drop=True)
    rows = []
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


def annotate_edges(edges: pd.DataFrame, nodes: pd.DataFrame) -> pd.DataFrame:
    if edges.empty:
        return edges.copy()
    n = nodes.reset_index(drop=True)
    e = edges.copy()
    for side, idx_col in [("u", "u_index"), ("v", "v_index")]:
        e[f"{side}_symbol"] = e[idx_col].map(n["symbol"])
        e[f"{side}_class"] = e[idx_col].map(n["radius_class"])
        e[f"{side}_ring"] = e[idx_col].map(n["ring"])
        e[f"{side}_id"] = e[idx_col].map(n["id"])
    e["pair_symbol"] = ["".join(sorted([str(a), str(b)])) for a, b in zip(e.u_symbol, e.v_symbol)]
    e["same_symbol"] = e.u_symbol == e.v_symbol
    e["abs_class_diff"] = (e.u_class - e.v_class).abs()
    return e


def adjacency(edges: pd.DataFrame, n_nodes: int) -> dict[int, list[int]]:
    adj = {i: [] for i in range(n_nodes)}
    for _, row in edges.iterrows():
        u, v = int(row.u_index), int(row.v_index)
        adj[u].append(v)
        adj[v].append(u)
    return adj


def neighbour_table(edges: pd.DataFrame, nodes: pd.DataFrame, symbols: list[str]) -> pd.DataFrame:
    n = nodes.reset_index(drop=True)
    adj = adjacency(edges, len(n))
    rows = []
    for i, nbs in adj.items():
        cnt = Counter(str(n.loc[j, "symbol"]) for j in nbs)
        rec = {
            "index": i,
            "id": int(n.loc[i, "id"]),
            "symbol": str(n.loc[i, "symbol"]),
            "radius_class": int(n.loc[i, "radius_class"]),
            "ring": int(n.loc[i, "ring"]),
            "is_outer_boundary": bool(n.loc[i, "is_outer_boundary"]),
            "degree": int(len(nbs)),
            "neighbour_signature": "".join(sym * cnt[sym] for sym in symbols),
        }
        for sym in symbols:
            rec[f"n_{sym}"] = int(cnt[sym])
        rows.append(rec)
    return pd.DataFrame(rows).sort_values(["symbol", "ring", "id"])


def centered_motifs(edges: pd.DataFrame, nodes: pd.DataFrame) -> Counter:
    n = nodes.reset_index(drop=True)
    adj = adjacency(edges, len(n))
    counts = Counter()
    for centre_idx, nbs in adj.items():
        if len(nbs) < 2:
            continue
        centre = str(n.loc[centre_idx, "symbol"])
        sides = sorted(str(n.loc[j, "symbol"]) for j in nbs)
        for a in range(len(sides)):
            for b in range(a + 1, len(sides)):
                counts[f"{sides[a]}-{centre}-{sides[b]}"] += 1
    return counts


def motif_anchor_table(edges: pd.DataFrame, nodes: pd.DataFrame) -> pd.DataFrame:
    n = nodes.reset_index(drop=True)
    adj = adjacency(edges, len(n))
    rows = []
    for centre_idx, nbs in adj.items():
        if len(nbs) < 2:
            continue
        centre = str(n.loc[centre_idx, "symbol"])
        sides = sorted(str(n.loc[j, "symbol"]) for j in nbs)
        local = Counter()
        for a in range(len(sides)):
            for b in range(a + 1, len(sides)):
                local[f"{sides[a]}-{centre}-{sides[b]}"] += 1
        for motif, count in local.items():
            rows.append({
                "centre_index": centre_idx,
                "centre_id": int(n.loc[centre_idx, "id"]),
                "centre_symbol": centre,
                "centre_ring": int(n.loc[centre_idx, "ring"]),
                "centre_degree": int(len(nbs)),
                "motif": motif,
                "count": int(count),
            })
    return pd.DataFrame(rows).sort_values(["motif", "centre_id"]) if rows else pd.DataFrame()


def metrics(edges: pd.DataFrame, nodes: pd.DataFrame, motifs: list[str], symbols: list[str]) -> dict:
    mcounts = centered_motifs(edges, nodes)
    pair_counts = edges["pair_symbol"].value_counts() if len(edges) else pd.Series(dtype=int)
    neigh = neighbour_table(edges, nodes, symbols)
    e = neigh[neigh.symbol == "E"].copy()

    out = {
        "n_edges": int(len(edges)),
        "same_symbol_edges": int(edges["same_symbol"].sum()) if len(edges) else 0,
        "same_symbol_rate": float(edges["same_symbol"].mean()) if len(edges) else np.nan,
        "mean_abs_class_diff": float(edges["abs_class_diff"].mean()) if len(edges) else np.nan,
        "total_centered_motifs": int(sum(mcounts.values())),
        "edge_AE": int(pair_counts.get("AE", 0)),
        "edge_CE": int(pair_counts.get("CE", 0)),
        "edge_AB": int(pair_counts.get("AB", 0)),
        "edge_BE": int(pair_counts.get("BE", 0)),
    }
    for motif in motifs:
        out[f"motif_{motif}"] = int(mcounts.get(motif, 0))

    if len(e):
        out["E_total_degree"] = int(e.degree.sum())
        out["E_total_A_neighbours"] = int(e.get("n_A", pd.Series(0, index=e.index)).sum())
        out["E_total_B_neighbours"] = int(e.get("n_B", pd.Series(0, index=e.index)).sum())
        out["E_total_C_neighbours"] = int(e.get("n_C", pd.Series(0, index=e.index)).sum())
        out["E_anchors_with_A"] = int((e.get("n_A", pd.Series(0, index=e.index)) > 0).sum())
        out["E_anchors_with_2plus_A"] = int((e.get("n_A", pd.Series(0, index=e.index)) >= 2).sum())
        out["E_anchors_with_A_and_B"] = int(((e.get("n_A", pd.Series(0, index=e.index)) > 0) & (e.get("n_B", pd.Series(0, index=e.index)) > 0)).sum())
    else:
        out.update({
            "E_total_degree": 0,
            "E_total_A_neighbours": 0,
            "E_total_B_neighbours": 0,
            "E_total_C_neighbours": 0,
            "E_anchors_with_A": 0,
            "E_anchors_with_2plus_A": 0,
            "E_anchors_with_A_and_B": 0,
        })
    return out


def shuffle_nodes(nodes: pd.DataFrame, mode: str, rng: np.random.Generator) -> pd.DataFrame:
    out = nodes.copy()
    syms = out.symbol.to_numpy().copy()
    cls = out.radius_class.to_numpy().copy()
    base_syms = out.symbol.to_numpy()
    base_cls = out.radius_class.to_numpy()
    if mode == "global_shuffle":
        idx = np.arange(len(out))
        perm = rng.permutation(idx)
        syms[idx] = base_syms[perm]
        cls[idx] = base_cls[perm]
    elif mode == "ring_shuffle":
        rings = out.ring.to_numpy()
        for ring in sorted(np.unique(rings)):
            idx = np.where(rings == ring)[0]
            if len(idx) > 1:
                perm = rng.permutation(idx)
                syms[idx] = base_syms[perm]
                cls[idx] = base_cls[perm]
    else:
        raise ValueError(mode)
    out["symbol"] = syms
    out["radius_class"] = cls
    return out


def null_trials(nodes: pd.DataFrame, base_edges: pd.DataFrame, motifs: list[str], symbols: list[str], mode: str, trials: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for t in range(trials):
        nn = shuffle_nodes(nodes, mode, rng)
        ee = annotate_edges(base_edges, nn)
        row = metrics(ee, nn, motifs, symbols)
        row["trial"] = t + 1
        rows.append(row)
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


def bh_q(pvals: pd.Series) -> pd.Series:
    p = pvals.to_numpy(dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        val = p[idx] * n / rank
        prev = min(prev, val)
        q[idx] = min(prev, 1.0)
    return pd.Series(q, index=pvals.index)


def summarize(real: dict, null: pd.DataFrame, directions: dict[str, str]) -> pd.DataFrame:
    rows = []
    for metric, direction in directions.items():
        if metric not in null.columns:
            continue
        rv = float(real.get(metric, np.nan))
        vals = null[metric].to_numpy(dtype=float)
        vals_f = vals[np.isfinite(vals)]
        mean = float(vals_f.mean()) if len(vals_f) else np.nan
        std = float(vals_f.std(ddof=1)) if len(vals_f) > 1 else np.nan
        z = float((rv - mean) / (std + 1e-12)) if np.isfinite(rv) and np.isfinite(std) else np.nan
        rows.append({
            "metric": metric,
            "real": rv,
            "null_mean": mean,
            "null_std": std,
            "z": z,
            "p_empirical": empirical_p(rv, vals, direction),
            "direction": direction,
        })
    out = pd.DataFrame(rows).sort_values(["p_empirical", "metric"])
    if len(out):
        out["q_bh"] = bh_q(out.p_empirical)
    return out


def leave_one_e(nodes: pd.DataFrame, base_edges: pd.DataFrame, motifs: list[str], symbols: list[str]) -> pd.DataFrame:
    rows = []
    for eid in nodes[nodes.symbol == "E"].id.astype(int).tolist():
        idx = int(nodes.index[nodes.id == eid][0])
        sub_edges = base_edges[(base_edges.u_index != idx) & (base_edges.v_index != idx)].copy()
        ee = annotate_edges(sub_edges, nodes)
        row = metrics(ee, nodes, motifs, symbols)
        row["removed_E_id"] = eid
        rows.append(row)
    return pd.DataFrame(rows).sort_values("removed_E_id") if rows else pd.DataFrame()


def plot_p_sweep(sweep: pd.DataFrame, metric: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    for mode in ["global_shuffle", "ring_shuffle"]:
        sub = sweep[(sweep.null_model == mode) & (sweep.metric == metric)].sort_values("tolerance_px")
        if len(sub):
            ax.plot(sub.tolerance_px, sub.p_empirical, marker="o", label=mode)
    ax.axhline(0.05, linestyle="--", linewidth=1)
    ax.set_xlabel("contact tolerance [px]")
    ax.set_ylabel("empirical p-value")
    ax.set_title(metric)
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default="output/radius_neighbourhood_motif")
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--tolerances", default="45,50,55,60")
    ap.add_argument("--trials", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = normalize_columns(pd.read_csv(args.csv))
    cx, cy = float(df.x.mean()), float(df.y.mean())
    df["rho"] = np.sqrt((df.x - cx) ** 2 + (df.y - cy) ** 2)
    df["theta_deg"] = theta_deg(df.x.to_numpy(), df.y.to_numpy(), cx, cy)
    labels, _ = kmeans_1d(df.radius.to_numpy(), args.radius_classes)
    df["radius_class"] = labels + 1
    df["symbol"] = [SYMBOLS[i] for i in labels]
    rings, _ = kmeans_1d(df.rho.to_numpy(), args.rings)
    df["ring"] = rings + 1
    outer_ids = set(df.sort_values("rho", ascending=False).head(args.outer_count).id.astype(int))
    df["is_outer_boundary"] = df.id.astype(int).isin(outer_ids)

    symbols = [SYMBOLS[i] for i in range(args.radius_classes)]
    tolerances = [float(x.strip()) for x in args.tolerances.split(",") if x.strip()]
    motifs = ["A-E-A", "A-E-B", "A-E-C", "B-E-B", "B-E-C", "C-E-C", "A-A-E", "B-A-E", "A-B-A", "D-C-E"]
    directions = {
        "edge_AE": "high",
        "edge_CE": "high",
        "same_symbol_edges": "low",
        "same_symbol_rate": "low",
        "mean_abs_class_diff": "high",
        "E_total_A_neighbours": "high",
        "E_anchors_with_A": "high",
        "E_anchors_with_2plus_A": "high",
        "E_anchors_with_A_and_B": "high",
    }
    for motif in motifs:
        directions[f"motif_{motif}"] = "high"

    all_gaps = all_pair_gaps(df)
    all_gaps.to_csv(outdir / "all_pair_tangent_gaps.csv", index=False)
    df.to_csv(outdir / "circles_motif_annotated.csv", index=False)

    sweep_rows = []
    observed_rows = []
    for tol in tolerances:
        print(f"Tolerance {tol:g}px...")
        td = outdir / f"tol_{tol:g}"
        td.mkdir(exist_ok=True)
        base = all_gaps[all_gaps.abs_tangent_gap_px <= tol].copy().reset_index(drop=True)
        edges = annotate_edges(base, df)
        real = metrics(edges, df, motifs, symbols)
        real["tolerance_px"] = tol
        observed_rows.append(real)

        neigh = neighbour_table(edges, df, symbols)
        mtable = motif_anchor_table(edges, df)
        mcounts = centered_motifs(edges, df)
        loo = leave_one_e(df, base, motifs, symbols)

        edges.to_csv(td / "contacts_annotated.csv", index=False)
        neigh.to_csv(td / "neighbourhood_signatures.csv", index=False)
        mtable.to_csv(td / "motif_anchor_table.csv", index=False)
        pd.DataFrame(mcounts.most_common(), columns=["motif", "count"]).to_csv(td / "centered_motif_counts.csv", index=False)
        loo.to_csv(td / "leave_one_E_out_metrics.csv", index=False)
        pd.DataFrame([real]).to_csv(td / "real_motif_metrics.csv", index=False)

        for mode, seed_offset in [("global_shuffle", 1000), ("ring_shuffle", 2000)]:
            null = null_trials(df, base, motifs, symbols, mode, args.trials, args.seed + seed_offset + int(tol * 10))
            null.to_csv(td / f"null_{mode}_motif_metrics.csv", index=False)
            summ = summarize(real, null, directions)
            summ.insert(0, "null_model", mode)
            summ.insert(0, "tolerance_px", tol)
            summ.to_csv(td / f"summary_{mode}.csv", index=False)
            sweep_rows.extend(summ.to_dict("records"))

    sweep = pd.DataFrame(sweep_rows)
    observed = pd.DataFrame(observed_rows)
    sweep.to_csv(outdir / "radius_neighbourhood_motif_sweep_summary.csv", index=False)
    observed.to_csv(outdir / "radius_neighbourhood_motif_observed_compact.csv", index=False)

    for metric in ["edge_AE", "motif_A-E-A", "motif_A-E-B", "motif_A-E-C", "E_total_A_neighbours", "E_anchors_with_A"]:
        plot_p_sweep(sweep, metric, outdir / f"p_sweep_{metric}.png")

    radius_summary = (df.groupby(["symbol", "radius_class"])
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .reset_index().sort_values("radius_class"))

    default_tol = 45.0 if 45.0 in tolerances else tolerances[0]
    td = outdir / f"tol_{default_tol:g}"
    ring_summary = pd.read_csv(td / "summary_ring_shuffle.csv")
    global_summary = pd.read_csv(td / "summary_global_shuffle.csv")
    neigh = pd.read_csv(td / "neighbourhood_signatures.csv")
    motif_counts = pd.read_csv(td / "centered_motif_counts.csv")
    loo = pd.read_csv(td / "leave_one_E_out_metrics.csv")
    e_neigh = neigh[neigh.symbol == "E"].copy()

    report = []
    report.append("# CCAT Radius-Neighbourhood Motif Null Test\n\n")
    report.append(f"Input: `{Path(args.csv).name}`\n\n")
    report.append(f"Circles: **{len(df)}**\n\n")
    report.append(f"Rings: **{args.rings}**\n\n")
    report.append(f"Radius classes: **{args.radius_classes}**\n\n")
    report.append(f"Tolerances tested: **{', '.join(str(int(t)) if t.is_integer() else str(t) for t in tolerances)} px**\n\n")
    report.append(f"Null trials per tolerance/model: **{args.trials}**\n\n")
    report.append("## Radius vocabulary\n\n")
    report.append(radius_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")
    report.append("## Motif definition\n\n")
    report.append("For every centre circle X, all unordered pairs of neighbouring circles are counted as centred motifs. For example, an E circle with neighbours A, A, A, B, B contributes A-E-A, A-E-B, and B-E-B motifs.\n\n")
    report.append("## Observed compact metrics across tolerances\n\n")
    keep_obs = ["tolerance_px", "n_edges", "edge_AE", "E_total_A_neighbours", "E_anchors_with_A", "motif_A-E-A", "motif_A-E-B", "motif_A-E-C", "same_symbol_edges", "mean_abs_class_diff"]
    report.append(observed[[c for c in keep_obs if c in observed.columns]].to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")
    report.append(f"## Default tolerance {default_tol:g}px: ring-shuffle summary\n\n")
    report.append(ring_summary.sort_values("p_empirical").head(25).to_markdown(index=False, floatfmt=".5f"))
    report.append("\n\n")
    report.append(f"## Default tolerance {default_tol:g}px: global-shuffle summary\n\n")
    report.append(global_summary.sort_values("p_empirical").head(25).to_markdown(index=False, floatfmt=".5f"))
    report.append("\n\n")
    report.append(f"## Default tolerance {default_tol:g}px: E-anchor neighbourhoods\n\n")
    cols = ["id", "ring", "degree", "neighbour_signature", "n_A", "n_B", "n_C", "n_D", "n_E"]
    report.append(e_neigh[[c for c in cols if c in e_neigh.columns]].to_markdown(index=False))
    report.append("\n\n")
    report.append(f"## Default tolerance {default_tol:g}px: top centred motifs\n\n")
    report.append(motif_counts.head(25).to_markdown(index=False))
    report.append("\n\n")
    report.append(f"## Default tolerance {default_tol:g}px: leave-one-E-out sensitivity\n\n")
    keep_loo = ["removed_E_id", "edge_AE", "E_total_A_neighbours", "E_anchors_with_A", "motif_A-E-A", "motif_A-E-B", "motif_A-E-C"]
    report.append(loo[[c for c in keep_loo if c in loo.columns]].to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")
    report.append("## Interpretation guide\n\n")
    report.append("- A robust motif signal should survive the ring-shuffle null across neighbouring tolerances.\n")
    report.append("- A signal dominated by one E anchor will weaken strongly in leave-one-E-out sensitivity.\n")
    report.append("- A distributed motif grammar should persist qualitatively after removing any single E circle.\n")
    report.append("- This remains a construction-grammar test, not a decoding claim.\n\n")
    report.append("## Outputs\n\n")
    for name in ["radius_neighbourhood_motif_sweep_summary.csv", "radius_neighbourhood_motif_observed_compact.csv", "circles_motif_annotated.csv", "tol_*/contacts_annotated.csv", "tol_*/neighbourhood_signatures.csv", "tol_*/centered_motif_counts.csv", "tol_*/motif_anchor_table.csv", "tol_*/leave_one_E_out_metrics.csv", "tol_*/summary_global_shuffle.csv", "tol_*/summary_ring_shuffle.csv", "p_sweep_edge_AE.png", "p_sweep_motif_A-E-A.png", "p_sweep_motif_A-E-B.png"]:
        report.append(f"- `{name}`\n")
    (outdir / "radius_neighbourhood_motif_report.md").write_text("".join(report), encoding="utf-8")
    print(f"Wrote {outdir / 'radius_neighbourhood_motif_report.md'}")
    print(f"Best check: cat {outdir / 'radius_neighbourhood_motif_report.md'}")


if __name__ == "__main__":
    main()
