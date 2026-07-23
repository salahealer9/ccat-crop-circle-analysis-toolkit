#!/usr/bin/env python3
"""
CCAT v0.7.0 — Generative construction-grammar prototype.

This is a fixed-scaffold generator.

It keeps the measured 60 circle centres fixed, then tests whether the observed
A-E radius-class structure can be reproduced from increasingly structured rules:

M0_GLOBAL_COUNTS
    Preserve only the global A-E counts.

M1_RADIAL_COUNTS
    Preserve A-E counts within each radial ring.

M2_RADIAL_PAIR_GRAMMAR
    Preserve radial counts, then prefer A-E edges, suppress same-class edges,
    and prefer larger class differences.

M3_RADIAL_PAIR_MOTIF_GRAMMAR
    Preserve radial counts, pair grammar, and enrich A-E-B / B-A-E / A-E-A motifs.

This is not yet a full geometric construction from scratch. It is the first
controlled test of whether the discovered construction rules behave like a
compact generative grammar on the measured scaffold.
"""

from __future__ import annotations

import argparse
import math
from collections import Counter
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
        raise ValueError(f"Missing one of {names}; found columns {list(df.columns)}")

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

    rlab, rcentres = kmeans_1d(out["radius"].to_numpy(), radius_classes)
    out["radius_class"] = rlab + 1
    out["symbol"] = [SYMBOLS[i] for i in rlab]

    ring_lab, ring_centres = kmeans_1d(out["rho"].to_numpy(), rings)
    out["ring"] = ring_lab + 1

    outer_ids = set(out.sort_values("rho", ascending=False).head(outer_count)["id"].astype(int))
    out["is_outer_boundary"] = out["id"].astype(int).isin(outer_ids)

    return out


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
                    "distance_px": dist,
                    "tangent_gap_px": gap,
                })
    return pd.DataFrame(rows)


def motif_counts(classes: np.ndarray, edges: pd.DataFrame) -> Counter:
    symbols = np.array([SYMBOLS[c - 1] for c in classes])
    adj = {i: [] for i in range(len(classes))}
    for _, row in edges.iterrows():
        u, v = int(row["u"]), int(row["v"])
        adj[u].append(v)
        adj[v].append(u)

    counts = Counter()
    for centre, nbs in adj.items():
        if len(nbs) < 2:
            continue
        centre_sym = symbols[centre]
        side_syms = sorted(symbols[n] for n in nbs)
        for i in range(len(side_syms)):
            for j in range(i + 1, len(side_syms)):
                counts[f"{side_syms[i]}-{centre_sym}-{side_syms[j]}"] += 1
    return counts


def compute_metrics(classes: np.ndarray, edges: pd.DataFrame) -> dict:
    symbols = np.array([SYMBOLS[c - 1] for c in classes])
    u = edges["u"].to_numpy(dtype=int)
    v = edges["v"].to_numpy(dtype=int)

    su = symbols[u]
    sv = symbols[v]
    cu = classes[u]
    cv = classes[v]

    edge_AE = int(np.sum(((su == "A") & (sv == "E")) | ((su == "E") & (sv == "A"))))
    same = int(np.sum(su == sv))
    absdiff = np.abs(cu - cv)
    sum_abs = int(np.sum(absdiff))
    mean_abs = float(np.mean(absdiff)) if len(absdiff) else float("nan")

    motifs = motif_counts(classes, edges)

    return {
        "edge_AE": edge_AE,
        "same_symbol_edges": same,
        "same_symbol_rate": float(same / len(edges)) if len(edges) else float("nan"),
        "sum_abs_class_diff": sum_abs,
        "mean_abs_class_diff": mean_abs,
        "motif_A-E-B": int(motifs.get("A-E-B", 0)),
        "motif_B-A-E": int(motifs.get("B-A-E", 0)),
        "motif_A-E-A": int(motifs.get("A-E-A", 0)),
        "motif_C-E-C": int(motifs.get("C-E-C", 0)),
        "motif_D-C-E": int(motifs.get("D-C-E", 0)),
        "total_centered_motifs": int(sum(motifs.values())),
    }


def global_shuffle(classes: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    out = classes.copy()
    rng.shuffle(out)
    return out


def ring_shuffle(classes: np.ndarray, rings: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    out = classes.copy()
    for r in sorted(np.unique(rings)):
        idx = np.where(rings == r)[0]
        vals = out[idx].copy()
        rng.shuffle(vals)
        out[idx] = vals
    return out


def energy(metrics: dict, weights: dict) -> float:
    return (
        weights.get("edge_AE", 0.0) * metrics["edge_AE"]
        - weights.get("same_symbol_edges", 0.0) * metrics["same_symbol_edges"]
        + weights.get("sum_abs_class_diff", 0.0) * metrics["sum_abs_class_diff"]
        + weights.get("motif_A-E-B", 0.0) * metrics["motif_A-E-B"]
        + weights.get("motif_B-A-E", 0.0) * metrics["motif_B-A-E"]
        + weights.get("motif_A-E-A", 0.0) * metrics["motif_A-E-A"]
    )


def mcmc_ring_preserving(
    start_classes: np.ndarray,
    rings: np.ndarray,
    edges: pd.DataFrame,
    weights: dict,
    rng: np.random.Generator,
    steps: int,
    temperature: float,
) -> np.ndarray:
    classes = start_classes.copy()
    ring_values = [r for r in sorted(np.unique(rings)) if np.sum(rings == r) >= 2]

    cur_metrics = compute_metrics(classes, edges)
    cur_energy = energy(cur_metrics, weights)

    for _ in range(steps):
        r = rng.choice(ring_values)
        idx = np.where(rings == r)[0]
        i, j = rng.choice(idx, size=2, replace=False)

        if classes[i] == classes[j]:
            continue

        proposal = classes.copy()
        proposal[i], proposal[j] = proposal[j], proposal[i]

        prop_metrics = compute_metrics(proposal, edges)
        prop_energy = energy(prop_metrics, weights)
        delta = prop_energy - cur_energy

        if delta >= 0 or rng.random() < math.exp(delta / max(temperature, 1e-9)):
            classes = proposal
            cur_energy = prop_energy

    return classes


def sample_model(
    model_name: str,
    observed_classes: np.ndarray,
    rings: np.ndarray,
    edges: pd.DataFrame,
    trials: int,
    rng: np.random.Generator,
    mcmc_steps: int,
    temperature: float,
    weights: dict | None = None,
) -> pd.DataFrame:
    rows = []

    for t in range(trials):
        if model_name == "M0_GLOBAL_COUNTS":
            classes = global_shuffle(observed_classes, rng)

        elif model_name == "M1_RADIAL_COUNTS":
            classes = ring_shuffle(observed_classes, rings, rng)

        elif model_name in {"M2_RADIAL_PAIR_GRAMMAR", "M3_RADIAL_PAIR_MOTIF_GRAMMAR"}:
            start = ring_shuffle(observed_classes, rings, rng)
            classes = mcmc_ring_preserving(
                start,
                rings,
                edges,
                weights or {},
                rng,
                steps=mcmc_steps,
                temperature=temperature,
            )

        else:
            raise ValueError(model_name)

        m = compute_metrics(classes, edges)
        m["model"] = model_name
        m["trial"] = t + 1
        rows.append(m)

    return pd.DataFrame(rows)


def comparison_table(samples: pd.DataFrame, observed: dict, features: list[str]) -> pd.DataFrame:
    rows = []
    for model, sub in samples.groupby("model"):
        z2 = []
        within1 = 0
        within2 = 0

        for f in features:
            mean = float(sub[f].mean())
            std = float(sub[f].std(ddof=1))
            obs = float(observed[f])
            z = (obs - mean) / (std + 1e-12)

            if abs(z) <= 1:
                within1 += 1
            if abs(z) <= 2:
                within2 += 1

            z2.append(z * z)

            rows.append({
                "model": model,
                "feature": f,
                "observed": obs,
                "model_mean": mean,
                "model_std": std,
                "z_observed_vs_model": z,
                "p_low": (np.sum(sub[f].to_numpy() <= obs) + 1) / (len(sub) + 1),
                "p_high": (np.sum(sub[f].to_numpy() >= obs) + 1) / (len(sub) + 1),
            })

        rows.append({
            "model": model,
            "feature": "__CORE_FIT_SCORE__",
            "observed": float("nan"),
            "model_mean": float(np.sqrt(np.mean(z2))),
            "model_std": float("nan"),
            "z_observed_vs_model": float("nan"),
            "p_low": within1,
            "p_high": within2,
        })

    return pd.DataFrame(rows)


def plot_fit_score(comp: pd.DataFrame, outpath: Path) -> None:
    sub = comp[comp["feature"] == "__CORE_FIT_SCORE__"].copy()
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.bar(sub["model"], sub["model_mean"])
    ax.set_ylabel("core RMSE z-distance; lower is better")
    ax.set_title("Generative grammar model fit score")
    ax.tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_feature_boxplots(samples: pd.DataFrame, observed: dict, features: list[str], outdir: Path) -> None:
    models = list(samples["model"].drop_duplicates())
    for f in features:
        fig, ax = plt.subplots(figsize=(8, 4.5))
        data = [samples[samples["model"] == m][f].to_numpy() for m in models]
        ax.boxplot(data, labels=models)
        ax.axhline(float(observed[f]), linestyle="--", linewidth=1.5)
        ax.set_ylabel(f)
        ax.set_title(f"Observed versus generated: {f}")
        ax.tick_params(axis="x", rotation=25)
        fig.tight_layout()
        safe = f.replace("-", "_").replace("/", "_")
        fig.savefig(outdir / f"feature_boxplot_{safe}.png", dpi=180)
        plt.close(fig)


def model_description() -> str:
    return """# CCAT Generative Construction-Grammar Prototype

## Status

Prototype fixed-scaffold generative model.

This is not yet a full coordinate generator and it is not a decoding claim.

## Question

Given the measured 60-circle scaffold, can a small set of construction rules reproduce the observed A-E radius-class, contact, and motif structure?

## Models

### M0_GLOBAL_COUNTS

Preserves only the global A-E class counts.

### M1_RADIAL_COUNTS

Preserves the A-E counts inside each radial ring.

### M2_RADIAL_PAIR_GRAMMAR

Preserves radial counts and adds pairwise local rules:

```text
prefer A-E contacts
suppress same-symbol contacts
prefer larger radius-class differences
````

### M3_RADIAL_PAIR_MOTIF_GRAMMAR

Preserves radial counts, pairwise rules, and adds motif rules:

```text
prefer A-E-B
prefer B-A-E
prefer A-E-A
```

## Interpretation

If M3 has the lowest core fit score, then the v0.3.0 and v0.4.0 rules behave as a compact generative grammar on the measured scaffold.

If M1 is already sufficient, the apparent contact/motif grammar may mostly be explained by radial layering.

If no model approaches the observed metrics, the rule set is incomplete.
"""

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default="output/generative_grammar_v0_7_0")
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--gap_abs_tol_px", type=float, default=45.0)
    ap.add_argument("--trials", type=int, default=1000)
    ap.add_argument("--mcmc_steps", type=int, default=800)
    ap.add_argument("--temperature", type=float, default=2.0)
    ap.add_argument("--seed", type=int, default=7001)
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

    edges = contact_edges(df, args.gap_abs_tol_px)
    observed_classes = df["radius_class"].to_numpy(dtype=int)
    rings = df["ring"].to_numpy(dtype=int)

    observed = compute_metrics(observed_classes, edges)

    features = [
        "edge_AE",
        "same_symbol_edges",
        "mean_abs_class_diff",
        "motif_A-E-B",
        "motif_B-A-E",
        "motif_A-E-A",
    ]

    weights_pair = {
        "edge_AE": args.w_AE_pair,
        "same_symbol_edges": args.w_same_penalty,
        "sum_abs_class_diff": args.w_class_diff,
    }

    weights_motif = {
        **weights_pair,
        "motif_A-E-B": args.w_AEB,
        "motif_B-A-E": args.w_BAE,
        "motif_A-E-A": args.w_AEA,
    }

    all_samples = []
    for model_name, weights in [
        ("M0_GLOBAL_COUNTS", None),
        ("M1_RADIAL_COUNTS", None),
        ("M2_RADIAL_PAIR_GRAMMAR", weights_pair),
        ("M3_RADIAL_PAIR_MOTIF_GRAMMAR", weights_motif),
    ]:
        print(f"Sampling {model_name}...")
        s = sample_model(
            model_name,
            observed_classes,
            rings,
            edges,
            trials=args.trials,
            rng=rng,
            mcmc_steps=args.mcmc_steps,
            temperature=args.temperature,
            weights=weights,
        )
        all_samples.append(s)

    samples = pd.concat(all_samples, ignore_index=True)
    comp = comparison_table(samples, observed, features)

    df.to_csv(outdir / "circles_generative_annotated.csv", index=False)
    edges.to_csv(outdir / "contact_edges_used.csv", index=False)
    pd.DataFrame([observed]).to_csv(outdir / "observed_metrics.csv", index=False)
    samples.to_csv(outdir / "generated_model_samples.csv", index=False)
    comp.to_csv(outdir / "model_comparison.csv", index=False)

    plot_fit_score(comp, outdir / "model_fit_score.png")
    plot_feature_boxplots(samples, observed, features, outdir)

    summary = comp[comp["feature"] == "__CORE_FIT_SCORE__"].copy()
    summary = summary.sort_values("model_mean")

    report = []
    report.append(model_description())
    report.append("\n## Inputs\n\n")
    report.append(f"- Circles: `{args.csv}`\n")
    report.append(f"- Contact tolerance: `{args.gap_abs_tol_px}` px\n")
    report.append(f"- Trials per model: `{args.trials}`\n")
    report.append(f"- MCMC steps: `{args.mcmc_steps}`\n")
    report.append(f"- Temperature: `{args.temperature}`\n\n")

    report.append("## Observed core metrics\n\n")
    for f in features:
        report.append(f"- `{f}`: {observed[f]}\n")
    report.append("\n")

    report.append("## Model fit score\n\n")
    report.append("Lower is better. The score is the RMSE z-distance across the core metrics.\n\n")
    report.append(summary[["model", "model_mean", "p_low", "p_high"]].rename(columns={
        "model_mean": "core_rmse_z",
        "p_low": "features_within_1sd",
        "p_high": "features_within_2sd",
    }).to_string(index=False))
    report.append("\n\n")

    best = summary.iloc[0]["model"] if len(summary) else "unknown"
    report.append("## Provisional interpretation\n\n")
    report.append(f"Best-fitting prototype model: `{best}`\n\n")
    if best == "M3_RADIAL_PAIR_MOTIF_GRAMMAR":
        report.append(
            "The motif grammar model is currently the best prototype. This supports the idea "
            "that the observed A/B/E motif rules behave like a compact generative grammar "
            "on the measured 60-circle scaffold.\n\n"
        )
    elif best == "M2_RADIAL_PAIR_GRAMMAR":
        report.append(
            "The pairwise grammar model is currently the best prototype. This suggests that "
            "A-E adjacency and same-symbol suppression may explain much of the local structure, "
            "while explicit motif rules may need retuning.\n\n"
        )
    elif best == "M1_RADIAL_COUNTS":
        report.append(
            "The radial-count model is currently sufficient or best. This would suggest caution: "
            "local grammar may be partly explained by radial layering alone.\n\n"
        )
    else:
        report.append(
            "The global-count model is currently best or the rule set is not yet informative. "
            "The generative grammar needs revision before any stronger claim.\n\n"
        )

    report.append("## Output files\n\n")
    report.append("- `observed_metrics.csv`\n")
    report.append("- `generated_model_samples.csv`\n")
    report.append("- `model_comparison.csv`\n")
    report.append("- `model_fit_score.png`\n")
    report.append("- `feature_boxplot_*.png`\n")

    (outdir / "generative_grammar_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'generative_grammar_report.md'}")
    print(f"Wrote {outdir / 'model_comparison.csv'}")


if __name__ == "__main__":
    main()
