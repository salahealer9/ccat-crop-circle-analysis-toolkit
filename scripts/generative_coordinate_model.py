#!/usr/bin/env python3
"""
CCAT v0.8.0 — Generative coordinate model prototype.

This extends v0.7.0.

v0.7.0:
    fixed measured scaffold + generated A-E class grammar

v0.8.0:
    generated coordinate scaffold + generated A-E class grammar

The model does not yet claim to recover the physical construction process.
It tests whether a compact geometric grammar can reproduce the approximate
coordinate layout and the radius/contact/motif structure.

Models
------
G0_RANDOM_DISC_GLOBAL_CLASSES
    random 60-point disc, global A-E counts only.

G1_RING_SCAFFOLD_GLOBAL_CLASSES
    generated radial-ring scaffold + near-regular 17-circle outer ring,
    global A-E counts.

G2_RING_SCAFFOLD_RADIAL_CLASSES
    generated scaffold + A-E counts preserved within each radial ring.

G3_RING_PAIR_GRAMMAR
    generated scaffold + radial counts + A-E adjacency / same-symbol suppression.

G4_RING_PAIR_MOTIF_GRAMMAR
    generated scaffold + radial counts + pair grammar + A/B/E motif grammar.

Main output
-----------
output/generative_coordinate_model_v0_8_0/generative_coordinate_model_report.md
"""

from __future__ import annotations

import argparse
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

try:
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import cdist
except Exception as exc:
    raise SystemExit(
        "This script requires scipy. Install with:\n\n"
        "    pip install scipy\n\n"
        f"Original import error: {exc}"
    )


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


def annotate_observed(df: pd.DataFrame, radius_classes: int, rings: int, outer_count: int) -> pd.DataFrame:
    out = df.copy()
    cx = out["x"].mean()
    cy = out["y"].mean()

    out["x0"] = out["x"] - cx
    out["y0"] = out["y"] - cy
    out["rho"] = np.sqrt(out["x0"] ** 2 + out["y0"] ** 2)
    out["theta"] = np.mod(np.arctan2(out["y0"], out["x0"]), 2 * np.pi)

    rlab, _ = kmeans_1d(out["radius"].to_numpy(), radius_classes)
    out["radius_class"] = rlab + 1
    out["symbol"] = [SYMBOLS[i] for i in rlab]

    ring_lab, _ = kmeans_1d(out["rho"].to_numpy(), rings)
    out["ring"] = ring_lab + 1

    outer_ids = set(out.sort_values("rho", ascending=False).head(outer_count)["id"].astype(int))
    out["is_outer_boundary"] = out["id"].astype(int).isin(outer_ids)

    return out.reset_index(drop=True)


def standardize_points(P: np.ndarray) -> np.ndarray:
    P = np.asarray(P, dtype=float)
    X = P - P.mean(axis=0)
    scale = np.sqrt(np.mean(np.sum(X * X, axis=1)))
    if scale <= 0:
        return X
    return X / scale


def similarity_fit(P: np.ndarray, Q: np.ndarray):
    pc = P.mean(axis=0)
    qc = Q.mean(axis=0)
    X = P - pc
    Y = Q - qc

    H = X.T @ Y
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T

    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T

    denom = np.sum(X * X)
    scale = float(np.sum(S) / denom) if denom > 0 else 1.0
    return scale * X @ R.T + qc


def assignment_rms_after_similarity(P: np.ndarray, Q: np.ndarray, starts: int = 12, iters: int = 8) -> float:
    """
    Fit generated P to observed Q using rotation/scale/translation and assignment.

    Lower RMS means the generated coordinate scaffold is more similar to the
    measured scaffold after allowing global similarity transforms.
    """
    P0 = standardize_points(P)
    Q0 = standardize_points(Q)

    best = float("inf")

    for ang in np.linspace(0, 2 * np.pi, starts, endpoint=False):
        R0 = np.array([
            [math.cos(ang), -math.sin(ang)],
            [math.sin(ang),  math.cos(ang)],
        ])
        P_work = P0 @ R0.T
        last_cols = None

        for _ in range(iters):
            D = cdist(P_work, Q0)
            rows, cols = linear_sum_assignment(D)

            P_fit = similarity_fit(P0[rows], Q0[cols])

            # Apply transform inferred from matched subset to all points by
            # refitting using all matched rows/cols and then update P_work.
            pc = P0[rows].mean(axis=0)
            qc = Q0[cols].mean(axis=0)
            X = P0[rows] - pc
            Y = Q0[cols] - qc
            H = X.T @ Y
            U, S, Vt = np.linalg.svd(H)
            R = Vt.T @ U.T
            if np.linalg.det(R) < 0:
                Vt[-1, :] *= -1
                R = Vt.T @ U.T
            denom = np.sum(X * X)
            scale = float(np.sum(S) / denom) if denom > 0 else 1.0
            P_work = scale * (P0 - pc) @ R.T + qc

            if last_cols is not None and np.array_equal(cols, last_cols):
                break
            last_cols = cols.copy()

        D = cdist(P_work, Q0)
        rows, cols = linear_sum_assignment(D)
        d = D[rows, cols]
        rms = float(np.sqrt(np.mean(d * d)))
        best = min(best, rms)

    return best


def pair_geometry(coords: np.ndarray) -> dict:
    ui = []
    vi = []
    dist = []
    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            ui.append(i)
            vi.append(j)
            dist.append(float(np.linalg.norm(coords[j] - coords[i])))
    return {
        "ui": np.array(ui, dtype=int),
        "vi": np.array(vi, dtype=int),
        "dist": np.array(dist, dtype=float),
        "n": len(coords),
    }


def contact_edges(classes: np.ndarray, geom: dict, class_radius_px: dict[int, float], gap_abs_tol_px: float):
    ui = geom["ui"]
    vi = geom["vi"]
    dist = geom["dist"]

    r = np.zeros(max(class_radius_px.keys()) + 1)
    for k, v in class_radius_px.items():
        r[int(k)] = float(v)

    gap = dist - (r[classes[ui]] + r[classes[vi]])
    mask = np.abs(gap) <= gap_abs_tol_px
    return ui[mask], vi[mask], gap[mask]


def motif_counts(classes: np.ndarray, edge_u: np.ndarray, edge_v: np.ndarray) -> Counter:
    adj = {i: [] for i in range(len(classes))}
    for u, v in zip(edge_u, edge_v):
        adj[int(u)].append(int(v))
        adj[int(v)].append(int(u))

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


def compute_metrics(classes: np.ndarray, geom: dict, class_radius_px: dict[int, float], gap_abs_tol_px: float) -> dict:
    eu, ev, _ = contact_edges(classes, geom, class_radius_px, gap_abs_tol_px)

    cu = classes[eu]
    cv = classes[ev]

    if len(eu):
        edge_AE = int(np.sum(((cu == 1) & (cv == 5)) | ((cu == 5) & (cv == 1))))
        same = int(np.sum(cu == cv))
        diff = np.abs(cu - cv)
        mean_abs = float(np.mean(diff))
        sum_abs = int(np.sum(diff))
    else:
        edge_AE = 0
        same = 0
        mean_abs = float("nan")
        sum_abs = 0

    motifs = motif_counts(classes, eu, ev)

    return {
        "n_edges": int(len(eu)),
        "edge_AE": edge_AE,
        "same_symbol_edges": same,
        "same_symbol_rate": float(same / len(eu)) if len(eu) else float("nan"),
        "mean_abs_class_diff": mean_abs,
        "sum_abs_class_diff": sum_abs,
        "motif_A-E-B": int(motifs.get("A-E-B", 0)),
        "motif_B-A-E": int(motifs.get("B-A-E", 0)),
        "motif_A-E-A": int(motifs.get("A-E-A", 0)),
        "motif_C-E-C": int(motifs.get("C-E-C", 0)),
        "motif_D-C-E": int(motifs.get("D-C-E", 0)),
        "total_centered_motifs": int(sum(motifs.values())),
    }


def boundary_gap_std(coords: np.ndarray, ring_labels: np.ndarray) -> float:
    max_ring = int(np.max(ring_labels))
    sub = coords[ring_labels == max_ring]
    if len(sub) < 3:
        return float("nan")
    cen = sub.mean(axis=0)
    theta = np.sort(np.mod(np.arctan2(sub[:, 1] - cen[1], sub[:, 0] - cen[0]), 2 * np.pi))
    gaps = np.diff(np.r_[theta, theta[0] + 2 * np.pi])
    return float(np.degrees(np.std(gaps, ddof=0)))


def observed_parameters(obs: pd.DataFrame):
    ring_params = []
    for ring, sub in obs.groupby("ring"):
        ring_params.append({
            "ring": int(ring),
            "count": int(len(sub)),
            "rho_mean": float(sub["rho"].mean()),
            "rho_std": float(sub["rho"].std(ddof=0)),
        })

    class_radius_px = {
        int(k): float(v)
        for k, v in obs.groupby("radius_class")["radius"].mean().to_dict().items()
    }

    global_classes = obs["radius_class"].to_numpy(dtype=int)

    ring_class_lists = {
        int(r): sub["radius_class"].to_numpy(dtype=int)
        for r, sub in obs.groupby("ring")
    }

    return pd.DataFrame(ring_params).sort_values("ring"), class_radius_px, global_classes, ring_class_lists


def generate_random_disc(n: int, max_rho: float, ring_params: pd.DataFrame, rng: np.random.Generator):
    theta = rng.uniform(0, 2 * np.pi, n)
    rho = max_rho * np.sqrt(rng.uniform(0, 1, n))
    coords = np.column_stack([rho * np.cos(theta), rho * np.sin(theta)])

    # Assign ring labels by sorted radius to match observed ring counts.
    order = np.argsort(rho)
    rings = np.zeros(n, dtype=int)
    start = 0
    for _, row in ring_params.iterrows():
        count = int(row["count"])
        rings[order[start:start + count]] = int(row["ring"])
        start += count

    return coords, rings


def generate_ring_scaffold(ring_params: pd.DataFrame, rng: np.random.Generator):
    coords = []
    rings = []

    max_ring = int(ring_params["ring"].max())

    for _, row in ring_params.iterrows():
        ring = int(row["ring"])
        n = int(row["count"])
        rho_mean = float(row["rho_mean"])
        rho_std = float(row["rho_std"])

        phase = rng.uniform(0, 2 * np.pi)

        if ring == max_ring and n == 17:
            # Near-regular outer boundary.
            theta = phase + 2 * np.pi * np.arange(n) / n
            theta += rng.normal(0, np.radians(2.0), n)
            rho = rng.normal(rho_mean, max(rho_std * 0.55, 1.0), n)
        else:
            # Interior rings: quasi-even ring scaffolds with jitter.
            theta = phase + 2 * np.pi * np.arange(n) / n
            theta += rng.normal(0, 0.35 * 2 * np.pi / max(n, 1), n)
            rng.shuffle(theta)
            rho = rng.normal(rho_mean, max(rho_std * 0.70, 1.0), n)

        coords.append(np.column_stack([rho * np.cos(theta), rho * np.sin(theta)]))
        rings.extend([ring] * n)

    coords = np.vstack(coords)
    rings = np.array(rings, dtype=int)
    return coords, rings


def assign_global(global_classes: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    out = global_classes.copy()
    rng.shuffle(out)
    return out


def assign_radial(rings: np.ndarray, ring_class_lists: dict[int, np.ndarray], rng: np.random.Generator) -> np.ndarray:
    out = np.zeros(len(rings), dtype=int)
    for r in sorted(np.unique(rings)):
        idx = np.where(rings == r)[0]
        vals = ring_class_lists[int(r)].copy()
        if len(vals) != len(idx):
            # Fallback if generated ring count differs.
            vals = np.resize(vals, len(idx))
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
    classes: np.ndarray,
    rings: np.ndarray,
    geom: dict,
    class_radius_px: dict[int, float],
    gap_abs_tol_px: float,
    weights: dict,
    rng: np.random.Generator,
    steps: int,
    temperature: float,
) -> np.ndarray:
    out = classes.copy()
    ring_values = [r for r in sorted(np.unique(rings)) if np.sum(rings == r) >= 2]

    cur_metrics = compute_metrics(out, geom, class_radius_px, gap_abs_tol_px)
    cur_energy = energy(cur_metrics, weights)

    for _ in range(steps):
        r = int(rng.choice(ring_values))
        idx = np.where(rings == r)[0]
        i, j = rng.choice(idx, size=2, replace=False)

        if out[i] == out[j]:
            continue

        proposal = out.copy()
        proposal[i], proposal[j] = proposal[j], proposal[i]

        prop_metrics = compute_metrics(proposal, geom, class_radius_px, gap_abs_tol_px)
        prop_energy = energy(prop_metrics, weights)
        delta = prop_energy - cur_energy

        if delta >= 0 or rng.random() < math.exp(delta / max(temperature, 1e-9)):
            out = proposal
            cur_energy = prop_energy

    return out


def sample_one(
    model: str,
    obs_coords: np.ndarray,
    ring_params: pd.DataFrame,
    class_radius_px: dict[int, float],
    global_classes: np.ndarray,
    ring_class_lists: dict[int, np.ndarray],
    gap_abs_tol_px: float,
    weights_pair: dict,
    weights_motif: dict,
    rng: np.random.Generator,
    mcmc_steps: int,
    temperature: float,
) -> dict:
    if model == "G0_RANDOM_DISC_GLOBAL_CLASSES":
        coords, rings = generate_random_disc(
            n=len(global_classes),
            max_rho=float(ring_params["rho_mean"].max()),
            ring_params=ring_params,
            rng=rng,
        )
        classes = assign_global(global_classes, rng)

    else:
        coords, rings = generate_ring_scaffold(ring_params, rng)

        if model == "G1_RING_SCAFFOLD_GLOBAL_CLASSES":
            classes = assign_global(global_classes, rng)

        elif model == "G2_RING_SCAFFOLD_RADIAL_CLASSES":
            classes = assign_radial(rings, ring_class_lists, rng)

        elif model == "G3_RING_PAIR_GRAMMAR":
            start = assign_radial(rings, ring_class_lists, rng)
            geom = pair_geometry(coords)
            classes = mcmc_ring_preserving(
                start, rings, geom, class_radius_px, gap_abs_tol_px,
                weights_pair, rng, mcmc_steps, temperature
            )

        elif model == "G4_RING_PAIR_MOTIF_GRAMMAR":
            start = assign_radial(rings, ring_class_lists, rng)
            geom = pair_geometry(coords)
            classes = mcmc_ring_preserving(
                start, rings, geom, class_radius_px, gap_abs_tol_px,
                weights_motif, rng, mcmc_steps, temperature
            )

        else:
            raise ValueError(model)

    geom = pair_geometry(coords)
    metrics = compute_metrics(classes, geom, class_radius_px, gap_abs_tol_px)
    metrics["coord_rms_to_observed"] = assignment_rms_after_similarity(coords, obs_coords)
    metrics["boundary_gap_std_deg"] = boundary_gap_std(coords, rings)
    metrics["model"] = model

    return metrics


def summarize_models(samples: pd.DataFrame, observed_metrics: dict, features: list[str]) -> pd.DataFrame:
    rows = []

    # Global feature std for z-style distance, to avoid zero divisions.
    global_stds = {}
    for f in features:
        s = float(samples[f].std(ddof=1))
        global_stds[f] = s if s > 1e-12 else 1.0

    for model, sub in samples.groupby("model"):
        grammar_z2 = []
        for f in features:
            mean = float(sub[f].mean())
            std = float(sub[f].std(ddof=1))
            obs = float(observed_metrics[f])
            z_model = (obs - mean) / (std + 1e-12)
            z_global = (obs - mean) / global_stds[f]
            grammar_z2.append(z_global * z_global)

            rows.append({
                "model": model,
                "feature": f,
                "observed": obs,
                "model_mean": mean,
                "model_std": std,
                "z_observed_vs_model": z_model,
            })

        grammar_rmse_z = float(np.sqrt(np.mean(grammar_z2)))
        coord_mean = float(sub["coord_rms_to_observed"].mean())
        coord_std = float(sub["coord_rms_to_observed"].std(ddof=1))
        boundary_gap_mean = float(sub["boundary_gap_std_deg"].mean())

        rows.append({
            "model": model,
            "feature": "__SUMMARY__",
            "observed": float("nan"),
            "model_mean": float("nan"),
            "model_std": float("nan"),
            "z_observed_vs_model": float("nan"),
            "coord_rms_mean": coord_mean,
            "coord_rms_std": coord_std,
            "boundary_gap_std_mean": boundary_gap_mean,
            "grammar_rmse_z": grammar_rmse_z,
            "composite_score": coord_mean + grammar_rmse_z,
        })

    return pd.DataFrame(rows)


def plot_summary(summary_rows: pd.DataFrame, outpath: Path) -> None:
    sub = summary_rows[summary_rows["feature"] == "__SUMMARY__"].copy()
    sub = sub.sort_values("composite_score")

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(sub["model"], sub["composite_score"])
    ax.set_ylabel("composite score; lower is better")
    ax.set_title("Coordinate + grammar generative model score")
    ax.tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_coord_boxplot(samples: pd.DataFrame, outpath: Path) -> None:
    models = list(samples["model"].drop_duplicates())
    data = [samples[samples["model"] == m]["coord_rms_to_observed"].to_numpy() for m in models]

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.boxplot(data, labels=models)
    ax.set_ylabel("coordinate RMS to observed")
    ax.set_title("Generated coordinate scaffold similarity")
    ax.tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_feature_boxplots(samples: pd.DataFrame, observed: dict, features: list[str], outdir: Path) -> None:
    models = list(samples["model"].drop_duplicates())
    for f in features:
        data = [samples[samples["model"] == m][f].to_numpy() for m in models]

        fig, ax = plt.subplots(figsize=(9, 5))
        ax.boxplot(data, labels=models)
        ax.axhline(float(observed[f]), linestyle="--", linewidth=1.5)
        ax.set_ylabel(f)
        ax.set_title(f"Observed vs generated: {f}")
        ax.tick_params(axis="x", rotation=25)
        fig.tight_layout()
        fig.savefig(outdir / f"feature_boxplot_{f.replace('-', '_')}.png", dpi=180)
        plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--out", default="output/generative_coordinate_model_v0_8_0")
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--gap_abs_tol_px", type=float, default=45.0)
    ap.add_argument("--trials", type=int, default=250)
    ap.add_argument("--mcmc_steps", type=int, default=300)
    ap.add_argument("--temperature", type=float, default=2.0)
    ap.add_argument("--seed", type=int, default=8001)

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

    obs = annotate_observed(
        normalize_columns(pd.read_csv(args.csv)),
        args.radius_classes,
        args.rings,
        args.outer_count,
    )

    obs_coords = obs[["x0", "y0"]].to_numpy(dtype=float)
    ring_params, class_radius_px, global_classes, ring_class_lists = observed_parameters(obs)

    obs_geom = pair_geometry(obs_coords)
    observed_metrics = compute_metrics(global_classes, obs_geom, class_radius_px, args.gap_abs_tol_px)
    observed_metrics["coord_rms_to_observed"] = 0.0
    observed_metrics["boundary_gap_std_deg"] = boundary_gap_std(obs_coords, obs["ring"].to_numpy(dtype=int))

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

    models = [
        "G0_RANDOM_DISC_GLOBAL_CLASSES",
        "G1_RING_SCAFFOLD_GLOBAL_CLASSES",
        "G2_RING_SCAFFOLD_RADIAL_CLASSES",
        "G3_RING_PAIR_GRAMMAR",
        "G4_RING_PAIR_MOTIF_GRAMMAR",
    ]

    rows = []
    for model in models:
        print(f"Sampling {model}...")
        for t in range(args.trials):
            m = sample_one(
                model=model,
                obs_coords=obs_coords,
                ring_params=ring_params,
                class_radius_px=class_radius_px,
                global_classes=global_classes,
                ring_class_lists=ring_class_lists,
                gap_abs_tol_px=args.gap_abs_tol_px,
                weights_pair=weights_pair,
                weights_motif=weights_motif,
                rng=rng,
                mcmc_steps=args.mcmc_steps,
                temperature=args.temperature,
            )
            m["trial"] = t + 1
            rows.append(m)

    samples = pd.DataFrame(rows)

    features = [
        "edge_AE",
        "same_symbol_edges",
        "mean_abs_class_diff",
        "motif_A-E-B",
        "motif_B-A-E",
        "motif_A-E-A",
    ]

    summary = summarize_models(samples, observed_metrics, features)

    obs.to_csv(outdir / "observed_annotated.csv", index=False)
    ring_params.to_csv(outdir / "observed_ring_parameters.csv", index=False)
    pd.DataFrame([observed_metrics]).to_csv(outdir / "observed_metrics.csv", index=False)
    samples.to_csv(outdir / "generated_coordinate_model_samples.csv", index=False)
    summary.to_csv(outdir / "coordinate_model_summary.csv", index=False)

    plot_summary(summary, outdir / "coordinate_model_composite_score.png")
    plot_coord_boxplot(samples, outdir / "coordinate_rms_boxplot.png")
    plot_feature_boxplots(samples, observed_metrics, features, outdir)

    summary_rows = summary[summary["feature"] == "__SUMMARY__"].copy()
    summary_rows = summary_rows.sort_values("composite_score")

    report = []
    report.append("# CCAT Generative Coordinate Model Prototype\n\n")
    report.append("## Status\n\n")
    report.append("Prototype coordinate + grammar generator for CCAT v0.8.0.\n\n")
    report.append("This is not a symbolic decoding claim and not a physical construction-process claim.\n\n")

    report.append("## Question\n\n")
    report.append("Can a compact geometric grammar generate an approximate coordinate scaffold and the observed A–E radius/contact/motif structure?\n\n")

    report.append("## Inputs\n\n")
    report.append(f"- Circles: `{args.csv}`\n")
    report.append(f"- Trials per model: `{args.trials}`\n")
    report.append(f"- MCMC steps for grammar models: `{args.mcmc_steps}`\n")
    report.append(f"- Contact tolerance: `{args.gap_abs_tol_px}` px\n\n")

    report.append("## Models\n\n")
    for m in models:
        report.append(f"- `{m}`\n")
    report.append("\n")

    report.append("## Observed metrics\n\n")
    for k, v in observed_metrics.items():
        report.append(f"- `{k}`: {v}\n")
    report.append("\n")

    report.append("## Model summary\n\n")
    report.append("Lower composite score is better.\n\n")
    cols = [
        "model",
        "coord_rms_mean",
        "coord_rms_std",
        "boundary_gap_std_mean",
        "grammar_rmse_z",
        "composite_score",
    ]
    report.append(summary_rows[cols].to_string(index=False))
    report.append("\n\n")

    best = summary_rows.iloc[0]["model"]
    report.append("## Provisional interpretation\n\n")
    report.append(f"Best prototype model: `{best}`\n\n")

    if best == "G4_RING_PAIR_MOTIF_GRAMMAR":
        report.append(
            "The full coordinate + motif grammar model is currently best. This suggests that the "
            "observed geometry is partly reproducible from a compact rule set involving radial rings, "
            "a near-regular 17-circle boundary, radius-class counts, A-E adjacency, and A/B/E motifs.\n\n"
        )
    elif best == "G3_RING_PAIR_GRAMMAR":
        report.append(
            "The pair-grammar coordinate model is currently best. Motif weights may need retuning, "
            "or motif structure may be partly explained by pairwise adjacency on the generated scaffold.\n\n"
        )
    elif best == "G2_RING_SCAFFOLD_RADIAL_CLASSES":
        report.append(
            "The radial-class model is currently best. This suggests caution: the coordinate scaffold "
            "and radial class structure explain most of the recovered pattern in this prototype.\n\n"
        )
    else:
        report.append(
            "A simpler model is currently best. The coordinate generator or grammar weights need revision "
            "before making a stronger geometric-deciphering claim.\n\n"
        )

    report.append("## Limitations\n\n")
    report.append("- The model uses ring counts and ring-radius parameters estimated from the measured formation.\n")
    report.append("- It generates an approximate coordinate scaffold, not an exact construction process.\n")
    report.append("- It does not infer symbolic meaning.\n")
    report.append("- It should be treated as a prototype until robustness checks are complete.\n\n")

    report.append("## Output files\n\n")
    report.append("- `observed_annotated.csv`\n")
    report.append("- `observed_ring_parameters.csv`\n")
    report.append("- `observed_metrics.csv`\n")
    report.append("- `generated_coordinate_model_samples.csv`\n")
    report.append("- `coordinate_model_summary.csv`\n")
    report.append("- `coordinate_model_composite_score.png`\n")
    report.append("- `coordinate_rms_boxplot.png`\n")
    report.append("- `feature_boxplot_*.png`\n")

    (outdir / "generative_coordinate_model_report.md").write_text("".join(report), encoding="utf-8")

    print(f"Wrote {outdir / 'generative_coordinate_model_report.md'}")
    print(f"Wrote {outdir / 'coordinate_model_summary.csv'}")


if __name__ == "__main__":
    main()
