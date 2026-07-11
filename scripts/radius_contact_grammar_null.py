#!/usr/bin/env python3
"""
CCAT radius contact / adjacency grammar null test.

Builds a candidate contact graph and tests whether A-E radius-class adjacencies
are non-random under two null models:

1. global_shuffle: shuffle A-E labels over all fixed circle positions.
2. ring_shuffle: shuffle A-E labels only within radial rings.

Usage:
python scripts/radius_contact_grammar_null.py data/circles_drag_60.csv \
  --out output/radius_contact_grammar_60 \
  --rings 5 --radius_classes 5 --outer_count 17 \
  --gap_abs_tol_px 45 --trials 10000
"""

from __future__ import annotations

import argparse, math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

SYMBOLS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    lower = {c.lower().strip(): c for c in df.columns}
    def pick(*names):
        for n in names:
            if n in lower:
                return lower[n]
        raise ValueError(f"Missing one of {names}; found {list(df.columns)}")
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


def kmeans_1d(values, k, iters=100):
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


def theta_deg(x, y, cx, cy):
    return (np.degrees(np.arctan2(cy - y, x - cx)) + 360.0) % 360.0


def all_pair_gaps(nodes):
    rows = []
    a = nodes.reset_index(drop=True)
    for i in range(len(a)):
        xi, yi, ri = a.loc[i, ["x", "y", "radius"]]
        for j in range(i + 1, len(a)):
            xj, yj, rj = a.loc[j, ["x", "y", "radius"]]
            dist = float(math.hypot(xj - xi, yj - yi))
            gap = float(dist - (ri + rj))
            rows.append({
                "u_index": i, "v_index": j,
                "u_id": int(a.loc[i, "id"]), "v_id": int(a.loc[j, "id"]),
                "distance_px": dist, "radius_sum_px": float(ri + rj),
                "tangent_gap_px": gap, "abs_tangent_gap_px": abs(gap),
            })
    return pd.DataFrame(rows)


def annotate_edges(edges, nodes):
    if edges.empty:
        return edges.copy()
    n = nodes.reset_index(drop=True)
    e = edges.copy()
    for side, col in [("u", "u_index"), ("v", "v_index")]:
        e[f"{side}_symbol"] = e[col].map(n["symbol"])
        e[f"{side}_class"] = e[col].map(n["radius_class"])
        e[f"{side}_ring"] = e[col].map(n["ring"])
        e[f"{side}_is_outer_boundary"] = e[col].map(n["is_outer_boundary"])
    e["pair_symbol"] = ["".join(sorted([str(a), str(b)])) for a, b in zip(e.u_symbol, e.v_symbol)]
    e["same_symbol"] = e.u_symbol == e.v_symbol
    e["abs_class_diff"] = (e.u_class - e.v_class).abs()
    e["same_ring"] = e.u_ring == e.v_ring
    zones = []
    for uo, vo in zip(e.u_is_outer_boundary, e.v_is_outer_boundary):
        if bool(uo) and bool(vo):
            zones.append("outer_outer")
        elif (not bool(uo)) and (not bool(vo)):
            zones.append("interior_interior")
        else:
            zones.append("interior_outer")
    e["edge_zone"] = zones
    return e


def graph_stats(edges, nodes):
    n, m = len(nodes), len(edges)
    deg = np.zeros(n, dtype=int)
    adj = [[] for _ in range(n)]
    for _, r in edges.iterrows():
        u, v = int(r.u_index), int(r.v_index)
        deg[u] += 1; deg[v] += 1
        adj[u].append(v); adj[v].append(u)
    seen = np.zeros(n, dtype=bool); comps = []
    for s in range(n):
        if seen[s]:
            continue
        stack = [s]; seen[s] = True; size = 0
        while stack:
            cur = stack.pop(); size += 1
            for nb in adj[cur]:
                if not seen[nb]:
                    seen[nb] = True; stack.append(nb)
        comps.append(size)
    return {
        "nodes": n, "edges": m,
        "mean_degree": float(deg.mean()) if n else float("nan"),
        "median_degree": float(np.median(deg)) if n else float("nan"),
        "max_degree": int(deg.max()) if n else 0,
        "isolated_nodes": int((deg == 0).sum()),
        "components": len(comps),
        "largest_component": max(comps) if comps else 0,
        "edge_density": float(2*m/(n*(n-1))) if n > 1 else float("nan"),
    }


def edge_metrics(edges, symbols):
    pairs = [a+b for i, a in enumerate(symbols) for b in symbols[i:]]
    out = {"n_edges": int(len(edges))}
    if len(edges) == 0:
        out.update({"same_symbol_edges": 0, "same_symbol_rate": np.nan,
                    "mean_abs_class_diff": np.nan, "same_ring_rate": np.nan})
        for p in pairs: out[f"pair_{p}"] = 0
        return out
    vc = edges.pair_symbol.value_counts()
    out.update({
        "same_symbol_edges": int(edges.same_symbol.sum()),
        "same_symbol_rate": float(edges.same_symbol.mean()),
        "mean_abs_class_diff": float(edges.abs_class_diff.mean()),
        "same_ring_rate": float(edges.same_ring.mean()),
    })
    for p in pairs:
        out[f"pair_{p}"] = int(vc.get(p, 0))
    return out


def contact_matrix(edges, symbols):
    mat = pd.DataFrame(0, index=symbols, columns=symbols, dtype=int)
    for pair, count in edges.pair_symbol.value_counts().items():
        if len(pair) != 2:
            continue
        a, b = pair[0], pair[1]
        mat.loc[a, b] += int(count)
        if a != b:
            mat.loc[b, a] += int(count)
    return mat


def pair_counts(edges, symbols):
    pairs = [a+b for i, a in enumerate(symbols) for b in symbols[i:]]
    vc = edges.pair_symbol.value_counts().reindex(pairs, fill_value=0)
    return vc.rename_axis("pair_symbol").reset_index(name="count")


def neighbourhood_table(edges, nodes, symbols):
    n = nodes.reset_index(drop=True)
    neigh = {i: Counter() for i in range(len(n))}
    deg = {i: 0 for i in range(len(n))}
    for _, r in edges.iterrows():
        u, v = int(r.u_index), int(r.v_index)
        su, sv = str(n.loc[u, "symbol"]), str(n.loc[v, "symbol"])
        neigh[u][sv] += 1; neigh[v][su] += 1
        deg[u] += 1; deg[v] += 1
    rows = []
    for i, row in n.iterrows():
        rec = {"id": int(row.id), "symbol": row.symbol, "radius_class": int(row.radius_class),
               "ring": int(row.ring), "is_outer_boundary": bool(row.is_outer_boundary),
               "degree": deg[i], "neighbour_signature": "".join(sym * neigh[i][sym] for sym in symbols)}
        for sym in symbols:
            rec[f"n_{sym}"] = int(neigh[i][sym])
        rows.append(rec)
    return pd.DataFrame(rows).sort_values(["ring", "symbol", "id"])


def centered_motifs(edges, nodes):
    n = nodes.reset_index(drop=True)
    adj = defaultdict(list)
    for _, r in edges.iterrows():
        u, v = int(r.u_index), int(r.v_index)
        su, sv = str(n.loc[u, "symbol"]), str(n.loc[v, "symbol"])
        adj[u].append(sv); adj[v].append(su)
    counts = Counter()
    for i, nbs in adj.items():
        if len(nbs) < 2: continue
        centre = str(n.loc[i, "symbol"])
        nbs = sorted(nbs)
        for a in range(len(nbs)):
            for b in range(a+1, len(nbs)):
                counts[f"{nbs[a]}-{centre}-{nbs[b]}"] += 1
    return counts


def shuffle_nodes(nodes, mode, rng):
    out = nodes.copy()
    sy = out.symbol.to_numpy().copy()
    cl = out.radius_class.to_numpy().copy()
    if mode == "global_shuffle":
        perm = rng.permutation(len(out))
        out["symbol"] = sy[perm]
        out["radius_class"] = cl[perm]
        return out
    if mode == "ring_shuffle":
        sy2, cl2 = sy.copy(), cl.copy()
        rings = out.ring.to_numpy()
        for ring in sorted(out.ring.unique()):
            idx = np.where(rings == ring)[0]
            perm_idx = rng.permutation(idx)
            sy2[idx] = sy[perm_idx]
            cl2[idx] = cl[perm_idx]
        out["symbol"] = sy2; out["radius_class"] = cl2
        return out
    raise ValueError(mode)


def null_trials(nodes, base_edges, symbols, mode, trials, seed):
    rng = np.random.default_rng(seed)
    rows = []
    for t in range(trials):
        shuf = shuffle_nodes(nodes, mode, rng)
        e = annotate_edges(base_edges, shuf)
        m = edge_metrics(e, symbols)
        m["trial"] = t + 1
        rows.append(m)
    return pd.DataFrame(rows)


def empirical_summary(real, null_df, symbols):
    rows = []
    tests = [("same_symbol_edges", "high"), ("same_symbol_rate", "high"),
             ("mean_abs_class_diff", "low"), ("same_ring_rate", "two-sided")]
    for i, a in enumerate(symbols):
        for b in symbols[i:]:
            tests.append((f"pair_{a+b}", "two-sided"))
    for metric, direction in tests:
        if metric not in null_df.columns: continue
        rv = float(real.get(metric, 0))
        vals = null_df[metric].to_numpy(dtype=float)
        mu, sd = float(vals.mean()), float(vals.std(ddof=1))
        if direction == "high":
            p = (np.sum(vals >= rv) + 1) / (len(vals) + 1)
        elif direction == "low":
            p = (np.sum(vals <= rv) + 1) / (len(vals) + 1)
        else:
            p = (np.sum(np.abs(vals - mu) >= abs(rv - mu)) + 1) / (len(vals) + 1)
        rows.append({"metric": metric, "real": rv, "null_mean": mu, "null_std": sd,
                     "z": float((rv - mu) / (sd + 1e-12)), "p_empirical": float(p),
                     "direction": direction})
    return pd.DataFrame(rows).sort_values(["p_empirical", "metric"])


def plot_matrix(mat, title, path):
    fig, ax = plt.subplots(figsize=(6,5))
    im = ax.imshow(mat.to_numpy(dtype=float), aspect="equal")
    ax.set_xticks(np.arange(mat.shape[1])); ax.set_xticklabels(mat.columns)
    ax.set_yticks(np.arange(mat.shape[0])); ax.set_yticklabels(mat.index)
    ax.set_xlabel("radius symbol"); ax.set_ylabel("radius symbol"); ax.set_title(title)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = int(mat.iloc[i, j])
            if val: ax.text(j, i, str(val), ha="center", va="center", fontsize=9)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def plot_gap_hist(gaps, tol, path):
    fig, ax = plt.subplots(figsize=(8,5))
    ax.hist(gaps.tangent_gap_px.to_numpy(), bins=80)
    ax.axvline(-tol, linestyle="--", linewidth=1.2)
    ax.axvline(tol, linestyle="--", linewidth=1.2)
    ax.set_xlabel("tangent gap: centre distance - radius sum [px]")
    ax.set_ylabel("pair count"); ax.set_title("Pair tangent-gap distribution")
    fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default="output/radius_contact_grammar")
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--gap_abs_tol_px", type=float, default=45.0)
    ap.add_argument("--trials", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    df = normalize_columns(pd.read_csv(args.csv))

    cx, cy = float(df.x.mean()), float(df.y.mean())
    df["rho"] = np.sqrt((df.x - cx)**2 + (df.y - cy)**2)
    df["theta_deg"] = theta_deg(df.x.to_numpy(), df.y.to_numpy(), cx, cy)
    rlabels, _ = kmeans_1d(df.radius.to_numpy(), args.radius_classes)
    df["radius_class"] = rlabels + 1
    df["symbol"] = [SYMBOLS[i] for i in rlabels]
    ring_labels, _ = kmeans_1d(df.rho.to_numpy(), args.rings)
    df["ring"] = ring_labels + 1
    outer_ids = set(df.sort_values("rho", ascending=False).head(args.outer_count).id.astype(int))
    df["is_outer_boundary"] = df.id.astype(int).isin(outer_ids)
    symbols = [SYMBOLS[i] for i in range(args.radius_classes)]

    gaps = all_pair_gaps(df)
    base_edges = gaps[gaps.abs_tangent_gap_px <= args.gap_abs_tol_px].copy().reset_index(drop=True)
    edges = annotate_edges(base_edges, df)
    real = edge_metrics(edges, symbols)
    graph = graph_stats(edges, df)
    mat = contact_matrix(edges, symbols)
    pc = pair_counts(edges, symbols)
    neigh = neighbourhood_table(edges, df, symbols)
    motifs = pd.DataFrame(centered_motifs(edges, df).most_common(), columns=["centered_motif", "count"])

    zone_tables = []
    for zone in ["interior_interior", "interior_outer", "outer_outer"]:
        zc = pair_counts(edges[edges.edge_zone == zone], symbols)
        zc.insert(0, "edge_zone", zone)
        zone_tables.append(zc)
    zones = pd.concat(zone_tables, ignore_index=True)

    gnull = null_trials(df, base_edges, symbols, "global_shuffle", args.trials, args.seed + 1)
    rnull = null_trials(df, base_edges, symbols, "ring_shuffle", args.trials, args.seed + 2)
    gsum = empirical_summary(real, gnull, symbols)
    rsum = empirical_summary(real, rnull, symbols)

    df.sort_values("id").to_csv(out / "circles_contact_annotated.csv", index=False)
    gaps.to_csv(out / "all_pair_tangent_gaps.csv", index=False)
    edges.to_csv(out / "contacts_annotated.csv", index=False)
    pd.DataFrame([graph]).to_csv(out / "contact_graph_stats.csv", index=False)
    pd.DataFrame([real]).to_csv(out / "real_contact_metrics.csv", index=False)
    pc.to_csv(out / "contact_pair_counts.csv", index=False)
    mat.to_csv(out / "contact_pair_matrix.csv")
    neigh.to_csv(out / "neighbourhood_signatures.csv", index=False)
    zones.to_csv(out / "contact_pair_counts_by_zone.csv", index=False)
    motifs.to_csv(out / "centered_motif_counts.csv", index=False)
    gnull.to_csv(out / "null_global_shuffle_contact_metrics.csv", index=False)
    rnull.to_csv(out / "null_ring_shuffle_contact_metrics.csv", index=False)
    gsum.to_csv(out / "null_global_shuffle_summary.csv", index=False)
    rsum.to_csv(out / "null_ring_shuffle_summary.csv", index=False)

    plot_matrix(mat, "Observed contact matrix by radius symbol", out / "contact_pair_matrix.png")
    plot_gap_hist(gaps, args.gap_abs_tol_px, out / "tangent_gap_histogram.png")

    for label, summary, null_df in [("global", gsum, gnull), ("ring", rsum, rnull)]:
        for metric in summary.head(8).metric.tolist():
            if metric not in null_df.columns: continue
            fig, ax = plt.subplots(figsize=(7,4))
            ax.hist(null_df[metric].to_numpy(dtype=float), bins=40)
            ax.axvline(float(real.get(metric, 0)), linestyle="--", linewidth=2.0)
            ax.set_xlabel(metric); ax.set_ylabel("null count")
            ax.set_title(f"{label} shuffle null: {metric}")
            fig.tight_layout(); fig.savefig(out / f"null_hist_{label}_{metric}.png", dpi=180); plt.close(fig)

    radius_summary = df.groupby(["symbol", "radius_class"]).agg(
        count=("id", "count"), mean_radius=("radius", "mean"),
        min_radius=("radius", "min"), max_radius=("radius", "max")
    ).reset_index().sort_values("radius_class")
    ring_summary = df.groupby("ring").agg(count=("id", "count"), symbols=("symbol", lambda s: "".join(sorted(set(s))))).reset_index()
    zone_pivot = zones.pivot(index="pair_symbol", columns="edge_zone", values="count").fillna(0).astype(int)

    report = []
    report.append("# CCAT Radius Contact / Adjacency Grammar Null Test\n\n")
    report.append(f"Input: `{Path(args.csv).name}`\n\n")
    report.append(f"Circles: **{len(df)}**\n\n")
    report.append(f"Contact tolerance: **abs(tangent_gap) <= {args.gap_abs_tol_px:.3f} px**\n\n")
    report.append(f"Permutation trials per null model: **{args.trials}**\n\n")
    report.append("## Radius vocabulary\n\n" + radius_summary.to_markdown(index=False, floatfmt=".3f") + "\n\n")
    report.append("## Ring summary\n\n" + ring_summary.to_markdown(index=False) + "\n\n")
    report.append("## Contact graph statistics\n\n" + pd.DataFrame([graph]).to_markdown(index=False, floatfmt=".4f") + "\n\n")
    report.append("## Observed contact-pair counts\n\n" + pc.to_markdown(index=False) + "\n\n")
    report.append("## Observed contact matrix\n\n" + mat.to_markdown() + "\n\n")
    report.append("## Contact-pair counts by zone\n\n" + zone_pivot.to_markdown() + "\n\n")
    report.append("## Global-shuffle null summary\n\nThis null shuffles A-E labels globally over the fixed contact graph.\n\n")
    report.append(gsum.head(20).to_markdown(index=False, floatfmt=".5f") + "\n\n")
    report.append("## Ring-shuffle null summary\n\nThis stricter null shuffles A-E labels within each radial ring. Signals that survive here are not merely caused by radial layering.\n\n")
    report.append(rsum.head(20).to_markdown(index=False, floatfmt=".5f") + "\n\n")
    report.append("## Top centred motifs\n\n" + motifs.head(25).to_markdown(index=False) + "\n\n")
    report.append("## Interpretation guide\n\n")
    report.append("- Strong global-shuffle but weak ring-shuffle results mean the contact pattern is mostly explained by radial layering.\n")
    report.append("- Strong ring-shuffle results mean there is adjacency grammar beyond radial layering.\n")
    report.append("- D-D and C-D edges are relevant for the outer boundary chain.\n")
    report.append("- A/B/E neighbourhoods are relevant for the interior construction grammar.\n")
    report.append("- This is a graph/construction-grammar test, not a decoding claim.\n\n")
    report.append("## Outputs\n\n")
    for name in ["circles_contact_annotated.csv", "all_pair_tangent_gaps.csv", "contacts_annotated.csv", "contact_graph_stats.csv", "real_contact_metrics.csv", "contact_pair_counts.csv", "contact_pair_matrix.csv", "contact_pair_counts_by_zone.csv", "neighbourhood_signatures.csv", "centered_motif_counts.csv", "null_global_shuffle_summary.csv", "null_ring_shuffle_summary.csv", "contact_pair_matrix.png", "tangent_gap_histogram.png"]:
        report.append(f"- `{name}`\n")
    (out / "radius_contact_grammar_report.md").write_text("".join(report), encoding="utf-8")
    print(f"Wrote {out / 'radius_contact_grammar_report.md'}")
    print(f"Best check: cat {out / 'radius_contact_grammar_report.md'}")


if __name__ == "__main__":
    main()
