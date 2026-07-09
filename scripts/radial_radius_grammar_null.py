#!/usr/bin/env python3
"""
CCAT radial radius-grammar null test.

Tests whether radius symbols A-E are unusually structured by radial ring.

Usage:
python scripts/radial_radius_grammar_null.py data/circles_drag_60.csv \
  --out output/radial_radius_grammar_60 \
  --rings 5 \
  --radius_classes 5 \
  --outer_count 17 \
  --trials 10000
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


def cramers_v(table: np.ndarray) -> float:
    table = np.asarray(table, dtype=float)
    n = table.sum()
    row = table.sum(axis=1, keepdims=True)
    col = table.sum(axis=0, keepdims=True)
    expected = row @ col / n
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = (table - expected) ** 2 / expected
        terms[expected == 0] = 0
    chi2 = terms.sum()
    r, c = table.shape
    return float(math.sqrt(chi2 / (n * max(1, min(r - 1, c - 1)))))


def chi_square(table: np.ndarray) -> float:
    table = np.asarray(table, dtype=float)
    n = table.sum()
    row = table.sum(axis=1, keepdims=True)
    col = table.sum(axis=0, keepdims=True)
    expected = row @ col / n
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = (table - expected) ** 2 / expected
        terms[expected == 0] = 0
    return float(terms.sum())


def mutual_information_bits(table: np.ndarray) -> float:
    table = np.asarray(table, dtype=float)
    n = table.sum()
    p = table / n
    pr = p.sum(axis=1, keepdims=True)
    pc = p.sum(axis=0, keepdims=True)
    expected = pr @ pc
    mask = p > 0
    return float(np.sum(p[mask] * np.log2(p[mask] / expected[mask])))


def adjusted_ring_purity(table: np.ndarray) -> float:
    table = np.asarray(table, dtype=float)
    n = table.sum()
    raw = table.max(axis=1).sum() / n
    baseline = table.sum(axis=0).max() / n
    return float((raw - baseline) / (1 - baseline)) if baseline < 1 else 0.0


def spearman_corr(x: np.ndarray, y: np.ndarray) -> float:
    rx = pd.Series(x).rank(method="average").to_numpy()
    ry = pd.Series(y).rank(method="average").to_numpy()
    rx -= rx.mean()
    ry -= ry.mean()
    denom = np.sqrt(np.sum(rx * rx) * np.sum(ry * ry))
    return float(np.sum(rx * ry) / denom) if denom else float("nan")


def eta_squared(values: np.ndarray, groups: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    groups = np.asarray(groups)
    grand = values.mean()
    ss_total = np.sum((values - grand) ** 2)
    if ss_total == 0:
        return 0.0
    ss_between = 0.0
    for g in np.unique(groups):
        v = values[groups == g]
        ss_between += len(v) * (v.mean() - grand) ** 2
    return float(ss_between / ss_total)


def make_table(df: pd.DataFrame, rings: int, symbols: list[str]) -> pd.DataFrame:
    tab = pd.crosstab(df["ring"], df["symbol"])
    tab = tab.reindex(index=range(1, rings + 1), columns=symbols, fill_value=0)
    tab.index = [f"R{i}" for i in tab.index]
    return tab


def compute_metrics(df: pd.DataFrame, rings: int, symbols: list[str]) -> dict:
    tab = make_table(df, rings, symbols).to_numpy(dtype=float)
    return {
        "n_circles": int(len(df)),
        "cramers_v_ring_symbol": cramers_v(tab),
        "chi_square_ring_symbol": chi_square(tab),
        "mi_ring_symbol_bits": mutual_information_bits(tab),
        "adjusted_ring_purity": adjusted_ring_purity(tab),
        "spearman_rho_radius_vs_rho": spearman_corr(df["radius"].to_numpy(), df["rho"].to_numpy()),
        "eta_squared_radius_by_ring": eta_squared(df["radius"].to_numpy(), df["ring"].to_numpy()),
    }


def permutation_null(df: pd.DataFrame, rings: int, symbols: list[str], trials: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    original_symbols = df["symbol"].to_numpy().copy()
    original_rclasses = df["radius_class"].to_numpy().copy()
    original_radii = df["radius"].to_numpy().copy()

    rows = []
    for i in range(trials):
        perm = rng.permutation(len(df))
        tmp = df.copy()
        tmp["symbol"] = original_symbols[perm]
        tmp["radius_class"] = original_rclasses[perm]
        tmp["radius"] = original_radii[perm]
        m = compute_metrics(tmp, rings, symbols)
        m["trial"] = i + 1
        rows.append(m)

    return pd.DataFrame(rows)


def empirical_p(real: float, vals: np.ndarray, direction: str) -> float:
    if direction == "high":
        return float((np.sum(vals >= real) + 1) / (len(vals) + 1))
    if direction == "low":
        return float((np.sum(vals <= real) + 1) / (len(vals) + 1))
    mu = vals.mean()
    return float((np.sum(np.abs(vals - mu) >= abs(real - mu)) + 1) / (len(vals) + 1))


def summarize_null(real: dict, null_df: pd.DataFrame) -> pd.DataFrame:
    directions = {
        "cramers_v_ring_symbol": "high",
        "chi_square_ring_symbol": "high",
        "mi_ring_symbol_bits": "high",
        "adjusted_ring_purity": "high",
        "spearman_rho_radius_vs_rho": "two-sided",
        "eta_squared_radius_by_ring": "high",
    }

    rows = []
    for metric, direction in directions.items():
        vals = null_df[metric].to_numpy(dtype=float)
        rv = float(real[metric])
        std = vals.std(ddof=1)
        rows.append({
            "metric": metric,
            "real": rv,
            "null_mean": float(vals.mean()),
            "null_std": float(std),
            "z": float((rv - vals.mean()) / (std + 1e-12)),
            "p_empirical": empirical_p(rv, vals, direction),
            "direction": direction,
        })
    return pd.DataFrame(rows).sort_values("p_empirical")


def ring_symbol_sequence(df: pd.DataFrame) -> str:
    chunks = []
    for r in sorted(df.ring.unique()):
        chunks.append("".join(df[df.ring == r].sort_values("theta_deg")["symbol"].tolist()))
    return "|".join(chunks)


def plot_ring_symbol_heatmap(tab: pd.DataFrame, title: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    im = ax.imshow(tab.to_numpy(dtype=float), aspect="auto")
    ax.set_xticks(np.arange(tab.shape[1]))
    ax.set_xticklabels(tab.columns)
    ax.set_yticks(np.arange(tab.shape[0]))
    ax.set_yticklabels(tab.index)
    ax.set_xlabel("radius symbol")
    ax.set_ylabel("ring")
    ax.set_title(title)
    for i in range(tab.shape[0]):
        for j in range(tab.shape[1]):
            val = int(tab.iloc[i, j])
            if val:
                ax.text(j, i, str(val), ha="center", va="center", fontsize=9)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_radius_vs_rho(df: pd.DataFrame, title: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 5))
    for sym in sorted(df.symbol.unique()):
        sub = df[df.symbol == sym]
        ax.scatter(sub.rho, sub.radius, label=sym)
    ax.set_xlabel("radial distance from centre [px]")
    ax.set_ylabel("circle radius [px]")
    ax.set_title(title)
    ax.legend(title="symbol")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_null_hist(null_df: pd.DataFrame, real: float, metric: str, outpath: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(null_df[metric].to_numpy(), bins=40, alpha=0.85)
    ax.axvline(real, linestyle="--", linewidth=2.0)
    ax.set_xlabel(metric)
    ax.set_ylabel("null count")
    ax.set_title(f"Null distribution: {metric}")
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def process_group(name: str, sub: pd.DataFrame, outdir: Path, rings: int, symbols: list[str], trials: int, seed: int) -> tuple[dict, pd.DataFrame]:
    group_dir = outdir / name
    group_dir.mkdir(parents=True, exist_ok=True)

    tab = make_table(sub, rings, symbols)
    real = compute_metrics(sub, rings, symbols)

    tab.to_csv(group_dir / "ring_symbol_count_matrix.csv")
    sub.sort_values(["ring", "theta_deg"]).to_csv(group_dir / "circles_radial_annotated.csv", index=False)
    plot_ring_symbol_heatmap(tab, f"{name}: ring x radius-symbol counts", group_dir / "ring_symbol_heatmap.png")
    plot_radius_vs_rho(sub, f"{name}: radius versus radial distance", group_dir / "radius_vs_rho.png")

    ring_summary = (
        sub.groupby("ring")
        .agg(
            count=("id", "count"),
            mean_rho=("rho", "mean"),
            min_rho=("rho", "min"),
            max_rho=("rho", "max"),
            mean_radius=("radius", "mean"),
            symbols=("symbol", lambda s: "".join(sorted(set(s)))),
        )
        .reset_index()
    )
    ring_summary.to_csv(group_dir / "ring_summary.csv", index=False)
    (group_dir / "ring_sequence.txt").write_text(ring_symbol_sequence(sub) + "\n", encoding="utf-8")

    if name != "outer_17":
        null_df = permutation_null(sub, rings, symbols, trials, seed=seed)
        null_summary = summarize_null(real, null_df)
        null_df.to_csv(group_dir / "null_trials.csv", index=False)
        null_summary.to_csv(group_dir / "null_summary.csv", index=False)
        for metric in ["cramers_v_ring_symbol", "mi_ring_symbol_bits", "adjusted_ring_purity", "eta_squared_radius_by_ring"]:
            plot_null_hist(null_df, real[metric], metric, group_dir / f"null_hist_{metric}.png")
    else:
        null_summary = pd.DataFrame()

    return real, null_summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="Circle geometry CSV")
    ap.add_argument("--out", default="output/radial_radius_grammar", help="Output folder")
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--trials", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    df = normalize_columns(pd.read_csv(args.csv))

    cx = float(df.x.mean())
    cy = float(df.y.mean())
    df["rho"] = np.sqrt((df.x - cx) ** 2 + (df.y - cy) ** 2)
    df["theta_deg"] = (np.degrees(np.arctan2(cy - df.y, df.x - cx)) + 360.0) % 360.0

    rlabels, _ = kmeans_1d(df.radius.to_numpy(), args.radius_classes)
    df["radius_class"] = rlabels + 1
    df["symbol"] = [SYMBOLS[i] for i in rlabels]

    ring_labels, _ = kmeans_1d(df.rho.to_numpy(), args.rings)
    df["ring"] = ring_labels + 1

    outer_ids = set(df.sort_values("rho", ascending=False).head(args.outer_count)["id"].astype(int))
    df["is_outer_boundary"] = df["id"].astype(int).isin(outer_ids)

    interior = df[~df.is_outer_boundary].copy()
    outer = df[df.is_outer_boundary].copy()
    symbols = [SYMBOLS[i] for i in range(args.radius_classes)]

    all_real, all_null = process_group("all_60", df.copy(), outdir, args.rings, symbols, args.trials, args.seed + 1)
    int_real, int_null = process_group("interior_43", interior.copy(), outdir, args.rings, symbols, args.trials, args.seed + 2)
    outer_real, _ = process_group("outer_17", outer.copy(), outdir, args.rings, symbols, args.trials, args.seed + 3)

    df.sort_values("id").to_csv(outdir / "circles_radial_radius_annotated.csv", index=False)

    radius_summary = (
        df.groupby(["symbol", "radius_class"])
        .agg(count=("id", "count"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .reset_index()
        .sort_values("radius_class")
    )

    top_summary = pd.DataFrame([
        {"group": "all_60", **all_real},
        {"group": "interior_43", **int_real},
        {"group": "outer_17", **outer_real},
    ])
    top_summary.to_csv(outdir / "radial_radius_grammar_summary.csv", index=False)

    def p_of(summary: pd.DataFrame, metric: str) -> float:
        return float(summary[summary.metric == metric]["p_empirical"].iloc[0])

    all_tab = make_table(df, args.rings, symbols)
    int_tab = make_table(interior, args.rings, symbols)
    out_tab = make_table(outer, args.rings, symbols)

    report = []
    report.append("# CCAT Radial Radius-Grammar Null Test\n\n")
    report.append(f"Input: `{Path(args.csv).name}`\n\n")
    report.append(f"Total circles: **{len(df)}**\n\n")
    report.append(f"Outer boundary excluded for interior test: **{args.outer_count}**\n\n")
    report.append(f"Interior circles: **{len(interior)}**\n\n")
    report.append(f"Rings: **{args.rings}**\n\n")
    report.append(f"Radius classes: **{args.radius_classes}**\n\n")
    report.append(f"Permutation trials: **{args.trials}**\n\n")

    report.append("## Radius vocabulary\n\n")
    report.append(radius_summary.to_markdown(index=False, floatfmt=".3f"))
    report.append("\n\n")

    report.append("## All 60 circles: ring x radius-symbol matrix\n\n")
    report.append(all_tab.to_markdown())
    report.append("\n\n")

    report.append("## Interior 43 circles: ring x radius-symbol matrix\n\n")
    report.append(int_tab.to_markdown())
    report.append("\n\n")

    report.append("## Outer 17 circles: ring x radius-symbol matrix\n\n")
    report.append(out_tab.to_markdown())
    report.append("\n\n")

    report.append("## All 60 circles: null summary\n\n")
    report.append(all_null.to_markdown(index=False, floatfmt=".5f"))
    report.append("\n\n")

    report.append("## Interior 43 circles: null summary\n\n")
    report.append(int_null.to_markdown(index=False, floatfmt=".5f"))
    report.append("\n\n")

    report.append("## Main interpretation\n\n")
    report.append("The permutation null preserves the number of A-E circles and shuffles them across the fixed radial positions. Low p-values indicate that radius classes are unusually concentrated by ring.\n\n")
    report.append(f"- All-circle Cramer's V p-value: **{p_of(all_null, 'cramers_v_ring_symbol'):.5f}**\n")
    report.append(f"- Interior-only Cramer's V p-value: **{p_of(int_null, 'cramers_v_ring_symbol'):.5f}**\n")
    report.append(f"- All-circle mutual-information p-value: **{p_of(all_null, 'mi_ring_symbol_bits'):.5f}**\n")
    report.append(f"- Interior-only mutual-information p-value: **{p_of(int_null, 'mi_ring_symbol_bits'):.5f}**\n")
    report.append(f"- All-circle eta-squared p-value: **{p_of(all_null, 'eta_squared_radius_by_ring'):.5f}**\n")
    report.append(f"- Interior-only eta-squared p-value: **{p_of(int_null, 'eta_squared_radius_by_ring'):.5f}**\n\n")

    report.append("A strong all-circle result but weak interior-only result means the radial grammar is mostly driven by the outer shell. A strong interior-only result means the inner body itself has a radial radius-class grammar.\n\n")

    report.append("## Ring sequences\n\n")
    report.append(f"- All 60: `{ring_symbol_sequence(df)}`\n")
    report.append(f"- Interior 43: `{ring_symbol_sequence(interior)}`\n")
    report.append(f"- Outer 17: `{ring_symbol_sequence(outer)}`\n\n")

    report.append("## Outputs\n\n")
    report.append("- `radial_radius_grammar_summary.csv`\n")
    report.append("- `circles_radial_radius_annotated.csv`\n")
    report.append("- `all_60/`\n")
    report.append("- `interior_43/`\n")
    report.append("- `outer_17/`\n")
    report.append("- each folder contains matrices, annotated circles, null summaries, histograms, and plots\n")

    (outdir / "radial_radius_grammar_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'radial_radius_grammar_report.md'}")
    print(f"Best check: cat {outdir / 'radial_radius_grammar_report.md'}")


if __name__ == "__main__":
    main()
