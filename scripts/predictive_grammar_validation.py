#!/usr/bin/env python3
"""
CCAT v0.9.0 — Predictive grammar validation.

Question
--------
Can the recovered construction grammar predict hidden A-E radius-class labels
better than simpler baselines?

This is a fixed-geometry predictive test:
- circle centres are known;
- the contact/proximity graph is known;
- some A-E labels are hidden;
- each model predicts the hidden labels.

Models
------
P0_GLOBAL_PRIOR
    Uses only global visible A-E frequencies.

P1_RADIAL_PRIOR
    Uses visible A-E frequencies within each radial ring.

P2_PAIR_GRAMMAR
    Uses radial priors plus pairwise grammar:
    A-E enrichment, same-symbol suppression, class-difference preference.

P3_PAIR_MOTIF_GRAMMAR
    Uses radial priors plus pair grammar plus motif grammar:
    A-E-B, B-A-E, A-E-A.

Important
---------
This is not symbolic decoding. It tests whether the geometric grammar has
predictive power over hidden radius-class structure.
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


def kmeans_1d(values: np.ndarray, k: int, iters: int = 100):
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


def annotate(df: pd.DataFrame, radius_classes: int, rings: int, outer_count: int) -> pd.DataFrame:
    out = df.copy()
    cx = out["x"].mean()
    cy = out["y"].mean()
    out["rho"] = np.sqrt((out["x"] - cx) ** 2 + (out["y"] - cy) ** 2)

    rlab, _ = kmeans_1d(out["radius"].to_numpy(), radius_classes)
    out["radius_class"] = rlab + 1
    out["symbol"] = [SYMBOLS[i] for i in rlab]

    ring_lab, _ = kmeans_1d(out["rho"].to_numpy(), rings)
    out["ring"] = ring_lab + 1

    outer_ids = set(out.sort_values("rho", ascending=False).head(outer_count)["id"].astype(int))
    out["is_outer_boundary"] = out["id"].astype(int).isin(outer_ids)
    return out.reset_index(drop=True)


def contact_edges(df: pd.DataFrame, gap_abs_tol_px: float) -> pd.DataFrame:
    rows = []
    for i in range(len(df)):
        xi, yi, ri = df.loc[i, ["x", "y", "radius"]]
        for j in range(i + 1, len(df)):
            xj, yj, rj = df.loc[j, ["x", "y", "radius"]]
            dist = math.hypot(xj - xi, yj - yi)
            gap = dist - (ri + rj)
            if abs(gap) <= gap_abs_tol_px:
                rows.append({
                    "u": i,
                    "v": j,
                    "u_id": int(df.loc[i, "id"]),
                    "v_id": int(df.loc[j, "id"]),
                    "tangent_gap_px": gap,
                    "abs_tangent_gap_px": abs(gap),
                })
    return pd.DataFrame(rows)


def adjacency(edges: pd.DataFrame, n: int) -> dict[int, list[int]]:
    adj = {i: [] for i in range(n)}
    for _, row in edges.iterrows():
        u, v = int(row["u"]), int(row["v"])
        adj[u].append(v)
        adj[v].append(u)
    return adj


def motif_counts(classes: np.ndarray, adj: dict[int, list[int]]) -> Counter:
    counts = Counter()
    for centre, nbs in adj.items():
        if len(nbs) < 2:
            continue
        centre_sym = SYMBOLS[classes[centre] - 1]
        side_syms = sorted(SYMBOLS[classes[n] - 1] for n in nbs)
        for i in range(len(side_syms)):
            for j in range(i + 1, len(side_syms)):
                counts[f"{side_syms[i]}-{centre_sym}-{side_syms[j]}"] += 1
    return counts


def score_assignment(
    classes: np.ndarray,
    visible_mask: np.ndarray,
    visible_classes: np.ndarray,
    rings: np.ndarray,
    edges: pd.DataFrame,
    adj: dict[int, list[int]],
    priors: dict,
    model: str,
    weights: dict,
) -> float:
    score = 0.0
    eps = 1e-12

    hidden_idx = np.where(~visible_mask)[0]

    # Prior likelihood for hidden labels.
    for i in hidden_idx:
        c = int(classes[i])
        r = int(rings[i])
        if model == "P0_GLOBAL_PRIOR":
            p = priors["global"].get(c, eps)
        else:
            p = priors["ring"].get(r, priors["global"]).get(c, eps)
        score += math.log(max(p, eps))

    if model in {"P2_PAIR_GRAMMAR", "P3_PAIR_MOTIF_GRAMMAR"}:
        for _, row in edges.iterrows():
            u, v = int(row["u"]), int(row["v"])
            cu, cv = int(classes[u]), int(classes[v])

            if {cu, cv} == {1, 5}:
                score += weights["edge_AE"]

            if cu == cv:
                score -= weights["same_symbol_edges"]

            score += weights["class_diff"] * abs(cu - cv)

    if model == "P3_PAIR_MOTIF_GRAMMAR":
        motifs = motif_counts(classes, adj)
        score += weights["motif_A-E-B"] * motifs.get("A-E-B", 0)
        score += weights["motif_B-A-E"] * motifs.get("B-A-E", 0)
        score += weights["motif_A-E-A"] * motifs.get("A-E-A", 0)

    return float(score)


def make_priors(true_classes: np.ndarray, visible_mask: np.ndarray, rings: np.ndarray, k: int, alpha: float):
    visible = true_classes[visible_mask]
    global_counts = Counter(int(c) for c in visible)
    global_total = sum(global_counts.values()) + alpha * k
    global_probs = {c: (global_counts.get(c, 0) + alpha) / global_total for c in range(1, k + 1)}

    ring_probs = {}
    for r in sorted(np.unique(rings)):
        idx = visible_mask & (rings == r)
        vals = true_classes[idx]
        counts = Counter(int(c) for c in vals)
        total = sum(counts.values()) + alpha * k
        ring_probs[int(r)] = {c: (counts.get(c, 0) + alpha) / total for c in range(1, k + 1)}

    return {"global": global_probs, "ring": ring_probs}


def draw_from_probs(probs: dict[int, float], rng: np.random.Generator):
    keys = np.array(sorted(probs.keys()), dtype=int)
    p = np.array([probs[int(k)] for k in keys], dtype=float)
    p = p / p.sum()
    return int(rng.choice(keys, p=p))


def initialize_assignment(
    true_classes: np.ndarray,
    visible_mask: np.ndarray,
    rings: np.ndarray,
    priors: dict,
    model: str,
    rng: np.random.Generator,
):
    classes = true_classes.copy()
    hidden_idx = np.where(~visible_mask)[0]
    for i in hidden_idx:
        r = int(rings[i])
        if model == "P0_GLOBAL_PRIOR":
            classes[i] = draw_from_probs(priors["global"], rng)
        else:
            classes[i] = draw_from_probs(priors["ring"].get(r, priors["global"]), rng)
    return classes


def map_prior_assignment(
    true_classes: np.ndarray,
    visible_mask: np.ndarray,
    rings: np.ndarray,
    priors: dict,
    model: str,
):
    classes = true_classes.copy()
    hidden_idx = np.where(~visible_mask)[0]
    for i in hidden_idx:
        r = int(rings[i])
        probs = priors["global"] if model == "P0_GLOBAL_PRIOR" else priors["ring"].get(r, priors["global"])
        classes[i] = max(probs, key=probs.get)
    return classes


def mcmc_predict(
    true_classes: np.ndarray,
    visible_mask: np.ndarray,
    rings: np.ndarray,
    edges: pd.DataFrame,
    adj: dict[int, list[int]],
    priors: dict,
    model: str,
    weights: dict,
    rng: np.random.Generator,
    restarts: int,
    steps: int,
    temperature: float,
    k: int,
):
    if model in {"P0_GLOBAL_PRIOR", "P1_RADIAL_PRIOR"}:
        return map_prior_assignment(true_classes, visible_mask, rings, priors, model)

    hidden_idx = np.where(~visible_mask)[0]
    best_classes = None
    best_score = -float("inf")

    for _ in range(restarts):
        classes = initialize_assignment(true_classes, visible_mask, rings, priors, model, rng)
        cur = score_assignment(classes, visible_mask, true_classes, rings, edges, adj, priors, model, weights)

        for _step in range(steps):
            i = int(rng.choice(hidden_idx))
            old = int(classes[i])
            new = int(rng.integers(1, k + 1))
            if new == old:
                continue

            proposal = classes.copy()
            proposal[i] = new

            prop = score_assignment(proposal, visible_mask, true_classes, rings, edges, adj, priors, model, weights)
            delta = prop - cur

            if delta >= 0 or rng.random() < math.exp(delta / max(temperature, 1e-9)):
                classes = proposal
                cur = prop

        if cur > best_score:
            best_score = cur
            best_classes = classes.copy()

    return best_classes


def macro_f1(true: np.ndarray, pred: np.ndarray, k: int) -> float:
    f1s = []
    for c in range(1, k + 1):
        tp = np.sum((true == c) & (pred == c))
        fp = np.sum((true != c) & (pred == c))
        fn = np.sum((true == c) & (pred != c))
        if tp + fp + fn == 0:
            continue
        precision = tp / (tp + fp) if tp + fp else 0.0
        recall = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        f1s.append(f1)
    return float(np.mean(f1s)) if f1s else float("nan")


def evaluate(true_classes: np.ndarray, pred_classes: np.ndarray, hidden_mask: np.ndarray, k: int):
    true = true_classes[hidden_mask]
    pred = pred_classes[hidden_mask]

    return {
        "accuracy": float(np.mean(true == pred)),
        "macro_f1": macro_f1(true, pred, k),
        "mean_abs_class_error": float(np.mean(np.abs(true - pred))),
        "n_hidden": int(len(true)),
    }


def make_random_visible_mask(n: int, mask_fraction: float, rng: np.random.Generator):
    n_hide = max(1, int(round(n * mask_fraction)))
    hidden = rng.choice(np.arange(n), size=n_hide, replace=False)
    visible_mask = np.ones(n, dtype=bool)
    visible_mask[hidden] = False
    return visible_mask


def make_stratified_visible_mask(classes: np.ndarray, mask_fraction: float, rng: np.random.Generator):
    visible_mask = np.ones(len(classes), dtype=bool)
    for c in sorted(np.unique(classes)):
        idx = np.where(classes == c)[0]
        n_hide = max(1, int(round(len(idx) * mask_fraction)))
        hide = rng.choice(idx, size=min(n_hide, len(idx)), replace=False)
        visible_mask[hide] = False
    return visible_mask


def confusion_matrix_rows(true_classes, pred_classes, hidden_mask, model, split_id, k):
    rows = []
    true = true_classes[hidden_mask]
    pred = pred_classes[hidden_mask]
    for t in range(1, k + 1):
        for p in range(1, k + 1):
            rows.append({
                "model": model,
                "split_id": split_id,
                "true_class": t,
                "pred_class": p,
                "count": int(np.sum((true == t) & (pred == p))),
            })
    return rows


def plot_accuracy_boxplot(results: pd.DataFrame, outpath: Path):
    models = list(results["model"].drop_duplicates())
    data = [results[results["model"] == m]["accuracy"].to_numpy() for m in models]

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.boxplot(data, labels=models)
    ax.set_ylabel("hidden-label accuracy")
    ax.set_title("Predictive grammar validation")
    ax.tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_macro_f1_boxplot(results: pd.DataFrame, outpath: Path):
    models = list(results["model"].drop_duplicates())
    data = [results[results["model"] == m]["macro_f1"].to_numpy() for m in models]

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.boxplot(data, labels=models)
    ax.set_ylabel("hidden-label macro F1")
    ax.set_title("Predictive grammar validation")
    ax.tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_confusion(conf: pd.DataFrame, outdir: Path, k: int):
    for model, sub in conf.groupby("model"):
        mat = np.zeros((k, k), dtype=int)
        agg = sub.groupby(["true_class", "pred_class"])["count"].sum().reset_index()
        for _, row in agg.iterrows():
            mat[int(row.true_class) - 1, int(row.pred_class) - 1] = int(row["count"])

        fig, ax = plt.subplots(figsize=(5.5, 5))
        im = ax.imshow(mat)
        ax.set_xticks(range(k))
        ax.set_yticks(range(k))
        ax.set_xticklabels(list(SYMBOLS[:k]))
        ax.set_yticklabels(list(SYMBOLS[:k]))
        ax.set_xlabel("predicted")
        ax.set_ylabel("true")
        ax.set_title(model)
        for i in range(k):
            for j in range(k):
                ax.text(j, i, str(mat[i, j]), ha="center", va="center")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        fig.tight_layout()
        safe = model.lower()
        fig.savefig(outdir / f"confusion_{safe}.png", dpi=180)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default="output/predictive_grammar_validation_v0_9_0")
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--gap_abs_tol_px", type=float, default=45.0)
    ap.add_argument("--splits", type=int, default=80)
    ap.add_argument("--mask_fraction", type=float, default=0.25)
    ap.add_argument("--mask_mode", choices=["random", "stratified"], default="stratified")
    ap.add_argument("--restarts", type=int, default=16)
    ap.add_argument("--steps", type=int, default=350)
    ap.add_argument("--temperature", type=float, default=1.5)
    ap.add_argument("--alpha", type=float, default=0.5)
    ap.add_argument("--seed", type=int, default=9001)

    ap.add_argument("--w_AE_pair", type=float, default=0.8)
    ap.add_argument("--w_same_penalty", type=float, default=0.8)
    ap.add_argument("--w_class_diff", type=float, default=0.08)
    ap.add_argument("--w_AEB", type=float, default=0.6)
    ap.add_argument("--w_BAE", type=float, default=0.6)
    ap.add_argument("--w_AEA", type=float, default=0.25)

    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(args.seed)

    df = annotate(
        normalize_columns(pd.read_csv(args.csv)),
        args.radius_classes,
        args.rings,
        args.outer_count,
    )

    true_classes = df["radius_class"].to_numpy(dtype=int)
    rings = df["ring"].to_numpy(dtype=int)
    edges = contact_edges(df, args.gap_abs_tol_px)
    adj = adjacency(edges, len(df))

    models = [
        "P0_GLOBAL_PRIOR",
        "P1_RADIAL_PRIOR",
        "P2_PAIR_GRAMMAR",
        "P3_PAIR_MOTIF_GRAMMAR",
    ]

    weights = {
        "edge_AE": args.w_AE_pair,
        "same_symbol_edges": args.w_same_penalty,
        "class_diff": args.w_class_diff,
        "motif_A-E-B": args.w_AEB,
        "motif_B-A-E": args.w_BAE,
        "motif_A-E-A": args.w_AEA,
    }

    result_rows = []
    conf_rows = []

    for split in range(1, args.splits + 1):
        if split % 10 == 0:
            print(f"Split {split}/{args.splits}")

        if args.mask_mode == "stratified":
            visible_mask = make_stratified_visible_mask(true_classes, args.mask_fraction, rng)
        else:
            visible_mask = make_random_visible_mask(len(df), args.mask_fraction, rng)

        hidden_mask = ~visible_mask
        priors = make_priors(true_classes, visible_mask, rings, args.radius_classes, args.alpha)

        for model in models:
            pred = mcmc_predict(
                true_classes=true_classes,
                visible_mask=visible_mask,
                rings=rings,
                edges=edges,
                adj=adj,
                priors=priors,
                model=model,
                weights=weights,
                rng=rng,
                restarts=args.restarts,
                steps=args.steps,
                temperature=args.temperature,
                k=args.radius_classes,
            )

            metrics = evaluate(true_classes, pred, hidden_mask, args.radius_classes)
            metrics.update({
                "split_id": split,
                "model": model,
                "mask_mode": args.mask_mode,
                "mask_fraction": args.mask_fraction,
            })
            result_rows.append(metrics)
            conf_rows.extend(confusion_matrix_rows(true_classes, pred, hidden_mask, model, split, args.radius_classes))

    results = pd.DataFrame(result_rows)
    conf = pd.DataFrame(conf_rows)

    summary = (
        results.groupby("model")
        .agg(
            accuracy_mean=("accuracy", "mean"),
            accuracy_std=("accuracy", "std"),
            macro_f1_mean=("macro_f1", "mean"),
            macro_f1_std=("macro_f1", "std"),
            mean_abs_class_error_mean=("mean_abs_class_error", "mean"),
            mean_abs_class_error_std=("mean_abs_class_error", "std"),
            n_splits=("split_id", "count"),
            n_hidden_mean=("n_hidden", "mean"),
        )
        .reset_index()
        .sort_values("accuracy_mean", ascending=False)
    )

    # Improvement relative to P1 radial prior.
    radial_acc = float(summary.loc[summary["model"] == "P1_RADIAL_PRIOR", "accuracy_mean"].iloc[0])
    radial_f1 = float(summary.loc[summary["model"] == "P1_RADIAL_PRIOR", "macro_f1_mean"].iloc[0])
    summary["accuracy_gain_vs_radial"] = summary["accuracy_mean"] - radial_acc
    summary["macro_f1_gain_vs_radial"] = summary["macro_f1_mean"] - radial_f1

    df.to_csv(outdir / "circles_predictive_annotated.csv", index=False)
    edges.to_csv(outdir / "contact_edges_used.csv", index=False)
    results.to_csv(outdir / "predictive_split_results.csv", index=False)
    summary.to_csv(outdir / "predictive_model_summary.csv", index=False)
    conf.to_csv(outdir / "predictive_confusion_counts.csv", index=False)

    plot_accuracy_boxplot(results, outdir / "predictive_accuracy_boxplot.png")
    plot_macro_f1_boxplot(results, outdir / "predictive_macro_f1_boxplot.png")
    plot_confusion(conf, outdir, args.radius_classes)

    report = []
    report.append("# CCAT Predictive Grammar Validation\n\n")
    report.append("## Status\n\n")
    report.append("Predictive validation prototype for CCAT v0.9.0.\n\n")
    report.append("This is not a symbolic decoding claim. It tests hidden A–E radius-class reconstruction.\n\n")

    report.append("## Question\n\n")
    report.append("If part of the radius-class pattern is hidden, can the recovered grammar predict it better than simpler baselines?\n\n")

    report.append("## Inputs\n\n")
    report.append(f"- Circles: `{args.csv}`\n")
    report.append(f"- Contact tolerance: `{args.gap_abs_tol_px}` px\n")
    report.append(f"- Splits: `{args.splits}`\n")
    report.append(f"- Mask mode: `{args.mask_mode}`\n")
    report.append(f"- Mask fraction: `{args.mask_fraction}`\n")
    report.append(f"- MCMC restarts: `{args.restarts}`\n")
    report.append(f"- MCMC steps: `{args.steps}`\n\n")

    report.append("## Models\n\n")
    for model in models:
        report.append(f"- `{model}`\n")
    report.append("\n")

    report.append("## Summary\n\n")
    report.append(summary.to_string(index=False))
    report.append("\n\n")

    best = summary.iloc[0]["model"]
    report.append("## Provisional interpretation\n\n")
    report.append(f"Best predictive model: `{best}`\n\n")

    if best == "P3_PAIR_MOTIF_GRAMMAR":
        report.append(
            "The full motif grammar gives the best hidden-label reconstruction. "
            "This supports predictive power beyond radial priors alone.\n\n"
        )
    elif best == "P2_PAIR_GRAMMAR":
        report.append(
            "The pair grammar gives the best hidden-label reconstruction. "
            "Motif rules may need retuning or may be less predictive than pair rules.\n\n"
        )
    elif best == "P1_RADIAL_PRIOR":
        report.append(
            "The radial prior is currently sufficient or best. This would weaken the claim "
            "that local grammar has independent predictive power in this masking setup.\n\n"
        )
    else:
        report.append(
            "The global prior is currently best, suggesting the predictive setup or grammar weights need revision.\n\n"
        )

    report.append("## Interpretation boundary\n\n")
    report.append(
        "A positive result would show predictive power of the recovered geometric grammar. "
        "It would not establish symbolic meaning, authorship, or construction method.\n\n"
    )

    report.append("## Outputs\n\n")
    report.append("- `predictive_split_results.csv`\n")
    report.append("- `predictive_model_summary.csv`\n")
    report.append("- `predictive_confusion_counts.csv`\n")
    report.append("- `predictive_accuracy_boxplot.png`\n")
    report.append("- `predictive_macro_f1_boxplot.png`\n")
    report.append("- `confusion_*.png`\n")

    (outdir / "predictive_grammar_validation_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'predictive_grammar_validation_report.md'}")
    print(f"Wrote {outdir / 'predictive_model_summary.csv'}")


if __name__ == "__main__":
    main()
