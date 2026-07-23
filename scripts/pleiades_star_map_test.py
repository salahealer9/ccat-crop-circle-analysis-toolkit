#!/usr/bin/env python3
"""
CCAT v0.5.1 — Pleiades / star-map hypothesis test.

Inputs
------
1) circles CSV: measured crop-circle geometry, e.g. data/circles_drag_60.csv
2) stars CSV: catalogue with columns name,ra_deg,dec_deg,mag[,source]

This script implements a controlled point-map test. It is not a decoding claim.
It compares predefined circle subsets against the same number of brightest stars,
fits translation + rotation + uniform scale, then compares the fit to null models.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

try:
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import cdist
    from scipy.stats import spearmanr
except Exception as exc:
    raise SystemExit("This script requires scipy. Install with: pip install scipy\n" + str(exc))

SYMBOLS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    lower = {c.lower().strip(): c for c in df.columns}

    def pick(*names: str) -> str:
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
        out["id"] = ids.fillna(pd.Series(np.arange(1, len(df)+1), index=df.index)).astype(int)
    else:
        out["id"] = np.arange(1, len(df)+1)
    out["x"] = pd.to_numeric(df[xcol], errors="coerce")
    out["y"] = pd.to_numeric(df[ycol], errors="coerce")
    out["radius"] = pd.to_numeric(df[rcol], errors="coerce")
    return out.dropna().reset_index(drop=True)


def kmeans_1d(values: np.ndarray, k: int, iters: int = 100) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(values, dtype=float)
    centers = np.quantile(values, np.linspace(0, 1, k+2)[1:-1])
    for _ in range(iters):
        labels = np.argmin(np.abs(values[:, None] - centers[None, :]), axis=1)
        new = centers.copy()
        for j in range(k):
            if np.any(labels == j):
                new[j] = values[labels == j].mean()
        if np.allclose(new, centers):
            break
        centers = new
    order = np.argsort(centers)
    remap = {old: new for new, old in enumerate(order)}
    labels2 = np.array([remap[int(v)] for v in labels])
    return labels2, centers[order]


def annotate_circles(df: pd.DataFrame, radius_classes: int, rings: int, outer_count: int) -> pd.DataFrame:
    out = df.copy()
    cx, cy = out.x.mean(), out.y.mean()
    out["rho"] = np.sqrt((out.x - cx)**2 + (out.y - cy)**2)
    out["theta_deg"] = (np.degrees(np.arctan2(cy - out.y, out.x - cx)) + 360) % 360
    rlab, _ = kmeans_1d(out.radius.to_numpy(), radius_classes)
    out["radius_class"] = rlab + 1
    out["symbol"] = [SYMBOLS[i] for i in rlab]
    ringlab, _ = kmeans_1d(out.rho.to_numpy(), rings)
    out["ring"] = ringlab + 1
    outer_ids = set(out.sort_values("rho", ascending=False).head(outer_count).id.astype(int))
    out["is_outer_boundary"] = out.id.astype(int).isin(outer_ids)
    return out


def load_stars(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    lower = {c.lower().strip(): c for c in df.columns}
    for c in ["name", "ra_deg", "dec_deg", "mag"]:
        if c not in lower:
            raise ValueError("Star CSV must contain: name,ra_deg,dec_deg,mag")
    out = pd.DataFrame({
        "name": df[lower["name"]].astype(str),
        "ra_deg": pd.to_numeric(df[lower["ra_deg"]], errors="coerce"),
        "dec_deg": pd.to_numeric(df[lower["dec_deg"]], errors="coerce"),
        "mag": pd.to_numeric(df[lower["mag"]], errors="coerce"),
    })
    out["source"] = df[lower["source"]].astype(str) if "source" in lower else ""
    return out.dropna(subset=["ra_deg", "dec_deg", "mag"]).sort_values("mag").reset_index(drop=True)


def tangent_project(stars: pd.DataFrame) -> np.ndarray:
    ra = np.radians(stars.ra_deg.to_numpy(float))
    dec = np.radians(stars.dec_deg.to_numpy(float))
    ra0 = math.atan2(np.sin(ra).mean(), np.cos(ra).mean())
    dec0 = dec.mean()
    dra = ra - ra0
    cosc = np.sin(dec0)*np.sin(dec) + np.cos(dec0)*np.cos(dec)*np.cos(dra)
    x = np.cos(dec)*np.sin(dra) / cosc
    y = (np.cos(dec0)*np.sin(dec) - np.sin(dec0)*np.cos(dec)*np.cos(dra)) / cosc
    return np.column_stack([x, y])


def standardize(P: np.ndarray) -> np.ndarray:
    P = np.asarray(P, float)
    X = P - P.mean(axis=0)
    s = np.sqrt(np.mean(np.sum(X*X, axis=1)))
    return X / s if s > 0 else X


def fit_similarity(P: np.ndarray, Q: np.ndarray, allow_reflection: bool = False) -> np.ndarray:
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    X, Y = P - pc, Q - qc
    U, S, Vt = np.linalg.svd(X.T @ Y)
    R = Vt.T @ U.T
    if not allow_reflection and np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    scale = np.sum(S) / max(np.sum(X*X), 1e-12)
    return scale * X @ R.T + qc


def assignment_rms(P: np.ndarray, Q: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    D = cdist(P, Q)
    rows, cols = linear_sum_assignment(D)
    d = D[rows, cols]
    return float(np.sqrt(np.mean(d*d))), rows, cols


def icp_fit(star_xy: np.ndarray, circle_xy: np.ndarray, allow_reflection: bool = False, starts: int = 72, iterations: int = 25) -> dict:
    P0, Q0 = standardize(star_xy), standardize(circle_xy)
    best = None
    reflect_opts = [False, True] if allow_reflection else [False]
    for refl in reflect_opts:
        Pref = P0.copy()
        if refl:
            Pref[:, 0] *= -1
        for ang in np.linspace(0, 2*np.pi, starts, endpoint=False):
            R0 = np.array([[math.cos(ang), -math.sin(ang)], [math.sin(ang), math.cos(ang)]])
            Pwork = Pref @ R0.T
            last_cols = None
            for _ in range(iterations):
                _, rows, cols = assignment_rms(Pwork, Q0)
                Pfit_pair = fit_similarity(Pref[rows], Q0[cols], allow_reflection=False)
                pc = Pref[rows].mean(axis=0)
                qc = Q0[cols].mean(axis=0)
                # refit using full matched transform through another Procrustes on pairs
                U, S, Vt = np.linalg.svd((Pref[rows]-pc).T @ (Q0[cols]-qc))
                R = Vt.T @ U.T
                if np.linalg.det(R) < 0:
                    Vt[-1, :] *= -1
                    R = Vt.T @ U.T
                scale = np.sum(S) / max(np.sum((Pref[rows]-pc)**2), 1e-12)
                Pwork = scale * (Pref - pc) @ R.T + qc
                if last_cols is not None and np.array_equal(cols, last_cols):
                    break
                last_cols = cols.copy()
            rms, rows, cols = assignment_rms(Pwork, Q0)
            if best is None or rms < best["rms"]:
                best = {"rms": rms, "star_rows": rows, "circle_cols": cols, "star_fit_xy": Pwork, "circle_xy_std": Q0, "reflection_used": refl}
    return best


def all_pair_gaps(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for i in range(len(df)):
        xi, yi, ri = df.loc[i, ["x", "y", "radius"]]
        for j in range(i+1, len(df)):
            xj, yj, rj = df.loc[j, ["x", "y", "radius"]]
            gap = math.hypot(xj-xi, yj-yi) - (ri+rj)
            rows.append({"u": i, "v": j, "abs_gap": abs(gap)})
    return pd.DataFrame(rows)


def motif_nodes(df: pd.DataFrame, tol: float = 45.0) -> set[int]:
    edges = all_pair_gaps(df)
    edges = edges[edges.abs_gap <= tol]
    adj = {i: [] for i in range(len(df))}
    for _, e in edges.iterrows():
        u, v = int(e.u), int(e.v)
        adj[u].append(v); adj[v].append(u)
    keep = set()
    for c, nbs in adj.items():
        for a_i in range(len(nbs)):
            for b_i in range(a_i+1, len(nbs)):
                sides = sorted([df.loc[nbs[a_i], "symbol"], df.loc[nbs[b_i], "symbol"]])
                motif = f"{sides[0]}-{df.loc[c, 'symbol']}-{sides[1]}"
                if motif in {"A-E-B", "B-A-E"}:
                    keep.update([c, nbs[a_i], nbs[b_i]])
    return keep


def subset(df: pd.DataFrame, rule: str) -> pd.DataFrame:
    if rule == "all":
        out = df
    elif rule == "E":
        out = df[df.symbol == "E"]
    elif rule == "A_E":
        out = df[df.symbol.isin(["A", "E"])]
    elif rule == "rings_2_3":
        out = df[df.ring.isin([2, 3])]
    elif rule == "no_outer":
        out = df[~df.is_outer_boundary]
    elif rule == "ABE_motif_nodes_45":
        out = df.loc[sorted(motif_nodes(df, 45.0))]
    else:
        raise ValueError(f"Unknown subset rule: {rule}")
    return out.reset_index(drop=True)


def p_low(real: float, vals: list[float]) -> float:
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    return float((np.sum(v <= real) + 1) / (len(v) + 1)) if len(v) else np.nan


def p_high(real: float, vals: list[float]) -> float:
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    return float((np.sum(v >= real) + 1) / (len(v) + 1)) if len(v) and np.isfinite(real) else np.nan


def random_angularize(P: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    X = standardize(P)
    rho = np.sqrt(np.sum(X*X, axis=1))
    th = rng.uniform(0, 2*np.pi, len(X))
    return np.column_stack([rho*np.cos(th), rho*np.sin(th)])


def plot_overlay(fit: dict, stars: pd.DataFrame, circles: pd.DataFrame, path: Path, title: str):
    P, Q = fit["star_fit_xy"], fit["circle_xy_std"]
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(Q[:,0], Q[:,1], s=55, label="circle centres")
    ax.scatter(P[:,0], P[:,1], s=35, marker="x", label="fitted stars")
    for sr, cc in zip(fit["star_rows"], fit["circle_cols"]):
        ax.plot([P[sr,0], Q[cc,0]], [P[sr,1], Q[cc,1]], linewidth=0.7, alpha=0.5)
    ax.set_aspect("equal")
    ax.set_title(title)
    ax.legend()
    fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def plot_hist(vals, real, path: Path, title: str):
    vals = np.asarray(vals, float)
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0: return
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.hist(vals, bins=30)
    ax.axvline(real, linestyle="--", linewidth=1.5)
    ax.set_title(title); ax.set_xlabel("assignment RMS"); ax.set_ylabel("null count")
    fig.tight_layout(); fig.savefig(path, dpi=180); plt.close(fig)


def run_one(circles: pd.DataFrame, stars_all: pd.DataFrame, rule: str, out: Path, trials: int, seed: int, allow_reflection: bool) -> dict:
    cs = subset(circles, rule)
    n = len(cs)
    if n < 3:
        return {"subset_rule": rule, "status": "skipped: fewer than 3 circles", "n_circles": n}
    if len(stars_all) < n:
        return {"subset_rule": rule, "status": f"skipped: catalogue has {len(stars_all)} stars, needs {n}", "n_circles": n}

    stars = stars_all.head(n).copy().reset_index(drop=True)
    star_xy = tangent_project(stars)
    circle_xy = cs[["x", "y"]].to_numpy(float)
    fit = icp_fit(star_xy, circle_xy, allow_reflection=allow_reflection)

    assigned = pd.DataFrame({
        "star_name": stars.iloc[fit["star_rows"]].name.to_numpy(),
        "star_mag": stars.iloc[fit["star_rows"]].mag.to_numpy(),
        "circle_id": cs.iloc[fit["circle_cols"]].id.to_numpy(),
        "circle_symbol": cs.iloc[fit["circle_cols"]].symbol.to_numpy(),
        "circle_radius_class": cs.iloc[fit["circle_cols"]].radius_class.to_numpy(),
        "circle_ring": cs.iloc[fit["circle_cols"]].ring.to_numpy(),
    })
    assigned.to_csv(out / f"assignment_{rule}.csv", index=False)
    plot_overlay(fit, stars, cs, out / f"overlay_{rule}.png", f"Star-map fit: {rule}")

    brightness = -stars.iloc[fit["star_rows"]].mag.to_numpy(float)
    rclass = cs.iloc[fit["circle_cols"]].radius_class.to_numpy(float)
    rho, rho_p = (np.nan, np.nan)
    if len(np.unique(brightness)) > 1 and len(np.unique(rclass)) > 1:
        rho, rho_p = spearmanr(rclass, brightness)
        rho, rho_p = float(rho), float(rho_p)

    rng = np.random.default_rng(seed)
    null_star, null_circle, null_catalog, null_corr = [], [], [], []
    for _ in range(trials):
        fs = icp_fit(random_angularize(star_xy, rng), circle_xy, allow_reflection=allow_reflection, starts=36, iterations=15)
        null_star.append(fs["rms"])
        fc = icp_fit(star_xy, random_angularize(circle_xy, rng), allow_reflection=allow_reflection, starts=36, iterations=15)
        null_circle.append(fc["rms"])
        if len(stars_all) > n:
            pick = rng.choice(len(stars_all), size=n, replace=False)
            rand_stars = stars_all.iloc[pick].sort_values("mag").reset_index(drop=True)
            fcat = icp_fit(tangent_project(rand_stars), circle_xy, allow_reflection=allow_reflection, starts=36, iterations=15)
            null_catalog.append(fcat["rms"])
        if np.isfinite(rho):
            rc = rclass.copy(); rng.shuffle(rc)
            if len(np.unique(rc)) > 1:
                null_corr.append(float(spearmanr(rc, brightness).statistic))

    plot_hist(null_star, fit["rms"], out / f"null_star_cloud_{rule}.png", f"Star-cloud null: {rule}")
    plot_hist(null_circle, fit["rms"], out / f"null_circle_angles_{rule}.png", f"Circle-angle null: {rule}")
    if null_catalog:
        plot_hist(null_catalog, fit["rms"], out / f"null_catalog_subset_{rule}.png", f"Catalogue-subset null: {rule}")

    return {
        "subset_rule": rule, "status": "ok", "n_circles": n, "n_stars": n,
        "rms": fit["rms"], "reflection_used": fit["reflection_used"],
        "p_star_cloud_low": p_low(fit["rms"], null_star),
        "p_circle_angle_low": p_low(fit["rms"], null_circle),
        "p_catalog_subset_low": p_low(fit["rms"], null_catalog),
        "brightness_radius_spearman": rho,
        "brightness_radius_spearman_nominal_p": rho_p,
        "p_radius_corr_high_vs_shuffle": p_high(rho, null_corr),
        "null_star_cloud_mean": float(np.mean(null_star)),
        "null_circle_angle_mean": float(np.mean(null_circle)),
        "null_catalog_subset_mean": float(np.mean(null_catalog)) if null_catalog else np.nan,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("circles_csv")
    ap.add_argument("stars_csv", nargs="?")
    ap.add_argument("--out", default="output/pleiades_star_map_test_60")
    ap.add_argument("--radius_classes", type=int, default=5)
    ap.add_argument("--rings", type=int, default=5)
    ap.add_argument("--outer_count", type=int, default=17)
    ap.add_argument("--subsets", default="E,A_E,rings_2_3,ABE_motif_nodes_45,no_outer,all")
    ap.add_argument("--trials", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=202607)
    ap.add_argument("--allow_reflection", action="store_true")
    ap.add_argument("--make_template", action="store_true")
    args = ap.parse_args()

    if args.make_template:
        Path("data").mkdir(exist_ok=True)
        Path("data/pleiades_catalog_template.csv").write_text("name,ra_deg,dec_deg,mag,source\nExample_star_1,0.0,0.0,1.0,replace_with_catalogue_source\n")
        print("Wrote data/pleiades_catalog_template.csv")
        return

    if not args.stars_csv:
        raise SystemExit("stars_csv is required unless --make_template is used")

    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    circles = annotate_circles(normalize_columns(pd.read_csv(args.circles_csv)), args.radius_classes, args.rings, args.outer_count)
    stars = load_stars(args.stars_csv)
    circles.to_csv(out / "circles_star_test_annotated.csv", index=False)
    stars.to_csv(out / "star_catalog_used.csv", index=False)

    rows = []
    rules = [s.strip() for s in args.subsets.split(",") if s.strip()]
    for i, rule in enumerate(rules):
        print(f"Testing {rule}...")
        try:
            rows.append(run_one(circles, stars, rule, out, args.trials, args.seed + i*1000, args.allow_reflection))
        except Exception as exc:
            rows.append({"subset_rule": rule, "status": f"error: {exc}"})

    summary = pd.DataFrame(rows)
    summary.to_csv(out / "pleiades_star_map_summary.csv", index=False)

    report = []
    report.append("# CCAT Pleiades Star-Map Test\n\n")
    report.append("## Status\n\nControlled hypothesis test implementation. This report is not a decoding claim.\n\n")
    report.append("## Inputs\n\n")
    report.append(f"- Circles: `{args.circles_csv}`\n")
    report.append(f"- Star catalogue: `{args.stars_csv}`\n")
    report.append(f"- Circle subsets: `{', '.join(rules)}`\n")
    report.append(f"- Null trials per subset: `{args.trials}`\n")
    report.append(f"- Reflection allowed: `{args.allow_reflection}`\n\n")
    report.append("## Method\n\n")
    report.append("For each predefined subset, the same number of brightest catalogue stars is projected to a local tangent plane and fitted to circle centres using translation, rotation, and uniform scale. Correspondence is assigned by Hungarian matching inside an ICP-style loop.\n\n")
    report.append("## Null models\n\n- randomized star angular structure preserving star radial compactness;\n- randomized circle angles preserving circle radial distribution;\n- random catalogue subsets when enough stars are available;\n- shuffled radius classes for the brightness-radius correspondence.\n\n")
    report.append("## Summary\n\n")
    report.append(summary.to_markdown(index=False, floatfmt=".5f") if len(summary) else "No tests were run.")
    report.append("\n\n## Interpretation guide\n\nA strong candidate should show both unusually low geometric RMS against nulls and positive brightness-radius correspondence against shuffled radius classes. A visual resemblance alone is not sufficient.\n")
    (out / "pleiades_star_map_report.md").write_text("".join(report))
    print(f"Wrote {out / 'pleiades_star_map_report.md'}")
    print(f"Wrote {out / 'pleiades_star_map_summary.csv'}")


if __name__ == "__main__":
    main()
