#!/usr/bin/env python3
"""
CCAT small module: symbolic sequence probe

Purpose
-------
Convert a digitized crop-circle geometry (circle centres + radii) into reproducible
symbolic sequences. This is a *pre-decoding* module: it does not claim that any
sequence is a true message. It builds many candidate reading orders and scores
basic structure (entropy, repeat content, compression ratio, binary/ASCII probes).

Input CSV columns required:
    id,x,y,radius

Example
-------
python scripts/sequence_probe_analysis.py data/circles_drag.csv --out output/sequence_probe \
    --ring_count 7 --n_values 7,11,12,13,19,20
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


SYMBOLS = list("ABCDEFGHIJKLMNOPQRSTUVWXYZ")


def clean_symbol_sequence(seq: str) -> str:
    """Keep only A-Z radius symbols; remove separators such as |, spaces, dots."""
    return "".join(ch for ch in str(seq) if ch in SYMBOLS)



def ensure_dir(path: str | Path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def load_circles(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {"id", "x", "y", "radius"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Input CSV is missing columns: {sorted(missing)}. Required: {sorted(required)}")
    df = df.copy()
    df["id"] = df["id"].astype(int)
    for c in ["x", "y", "radius"]:
        df[c] = df[c].astype(float)
    return df


def kmeans_1d(values: np.ndarray, k: int, max_iter: int = 200) -> Tuple[np.ndarray, np.ndarray]:
    """Simple deterministic 1D k-means. Returns labels 0..k-1 sorted by centre."""
    values = np.asarray(values, dtype=float)
    if len(values) == 0:
        raise ValueError("No values for k-means")
    k = int(min(max(1, k), len(values)))

    # Quantile initialization is stable for radius/rho bands.
    qs = np.linspace(0, 100, k + 2)[1:-1]
    centers = np.percentile(values, qs)
    # Avoid duplicate centers if many values are equal.
    if len(np.unique(np.round(centers, 8))) < k:
        centers = np.linspace(values.min(), values.max(), k)

    labels = np.zeros(len(values), dtype=int)
    for _ in range(max_iter):
        dist = np.abs(values[:, None] - centers[None, :])
        new_labels = dist.argmin(axis=1)
        new_centers = centers.copy()
        for j in range(k):
            mask = new_labels == j
            if mask.any():
                new_centers[j] = values[mask].mean()
        if np.array_equal(labels, new_labels) and np.allclose(centers, new_centers):
            break
        labels, centers = new_labels, new_centers

    # Sort classes by centre ascending.
    order = np.argsort(centers)
    remap = {old: new for new, old in enumerate(order)}
    sorted_centers = centers[order]
    sorted_labels = np.array([remap[int(x)] for x in labels], dtype=int)
    return sorted_labels, sorted_centers


def circular_mean_deg(theta_deg: np.ndarray, weights: np.ndarray | None = None) -> float:
    theta = np.deg2rad(theta_deg)
    if weights is None:
        weights = np.ones_like(theta)
    z = np.sum(weights * np.exp(1j * theta))
    return float((np.rad2deg(np.angle(z)) + 360.0) % 360.0)


def compute_geometry(df: pd.DataFrame, radius_classes: int, ring_count: int, center_mode: str) -> Tuple[pd.DataFrame, Dict]:
    df = df.copy()

    # Radius classes.
    r_labels, r_centers = kmeans_1d(df["radius"].to_numpy(), radius_classes)
    df["radius_class"] = r_labels + 1
    df["symbol"] = [SYMBOLS[i] for i in r_labels]

    # Centre estimate.
    if center_mode == "mean":
        cx = float(df["x"].mean())
        cy = float(df["y"].mean())
    elif center_mode == "radius":
        w = df["radius"].to_numpy()
        cx = float(np.average(df["x"], weights=w))
        cy = float(np.average(df["y"], weights=w))
    elif center_mode == "area":
        w = df["radius"].to_numpy() ** 2
        cx = float(np.average(df["x"], weights=w))
        cy = float(np.average(df["y"], weights=w))
    else:
        raise ValueError("center_mode must be one of: mean, radius, area")

    dx = df["x"].to_numpy() - cx
    dy = df["y"].to_numpy() - cy
    rho = np.sqrt(dx * dx + dy * dy)
    theta = (np.rad2deg(np.arctan2(dy, dx)) + 360.0) % 360.0
    df["rho"] = rho
    df["theta_deg"] = theta

    ring_labels, ring_centers = kmeans_1d(rho, ring_count)
    df["ring"] = ring_labels + 1

    meta = {
        "cx": cx,
        "cy": cy,
        "radius_centers": r_centers,
        "ring_centers": ring_centers,
    }
    return df, meta


def largest_gap_start(theta_deg: np.ndarray) -> float:
    """Return a sector start angle at the midpoint of the largest empty angular gap."""
    th = np.sort(np.asarray(theta_deg) % 360.0)
    if len(th) == 0:
        return 0.0
    gaps = np.diff(np.r_[th, th[0] + 360.0])
    i = int(np.argmax(gaps))
    start = (th[i] + gaps[i] / 2.0) % 360.0
    return float(start)


def assign_sectors(df: pd.DataFrame, n: int, start_angle: float) -> pd.Series:
    width = 360.0 / n
    rel = (df["theta_deg"].to_numpy() - start_angle) % 360.0
    sectors = np.floor(rel / width).astype(int) + 1
    return pd.Series(sectors, index=df.index)


def sequence_entropy(seq: str) -> float:
    seq = clean_symbol_sequence(seq)
    if not seq:
        return 0.0
    c = Counter(seq)
    n = len(seq)
    return float(-sum((v / n) * math.log2(v / n) for v in c.values()))


def normalized_entropy(seq: str) -> float:
    seq = clean_symbol_sequence(seq)
    if not seq:
        return 0.0
    alph = len(set(seq))
    if alph <= 1:
        return 0.0
    return sequence_entropy(seq) / math.log2(alph)


def compression_ratio(seq: str) -> float:
    raw = seq.encode("utf-8")
    if not raw:
        return 0.0
    comp = zlib.compress(raw, level=9)
    return len(comp) / len(raw)


def top_ngrams(seq: str, n: int, top: int = 5) -> str:
    s = clean_symbol_sequence(seq)
    if len(s) < n:
        return ""
    counts = Counter(s[i:i+n] for i in range(len(s)-n+1))
    common = [(gram, c) for gram, c in counts.most_common(top) if c > 1]
    return "; ".join(f"{g}:{c}" for g, c in common)


def summarize_sequence(name: str, seq: str) -> Dict:
    s = clean_symbol_sequence(seq)
    return {
        "name": name,
        "length": len(s),
        "alphabet": "".join(sorted(set(s))),
        "alphabet_size": len(set(s)),
        "entropy_bits_per_symbol": round(sequence_entropy(s), 6),
        "normalized_entropy": round(normalized_entropy(s), 6),
        "compression_ratio_zlib": round(compression_ratio(s), 6),
        "top_bigrams": top_ngrams(s, 2, 6),
        "top_trigrams": top_ngrams(s, 3, 6),
    }


def build_basic_sequences(df: pd.DataFrame) -> Dict[str, str]:
    seqs: Dict[str, str] = {}

    # Global angular sequence, clockwise/counterclockwise.
    by_theta = df.sort_values("theta_deg")
    seqs["global_clockwise_symbols"] = "".join(by_theta["symbol"])
    seqs["global_counterclockwise_symbols"] = seqs["global_clockwise_symbols"][::-1]

    # Ring-by-ring sequences.
    parts = []
    parts_rev = []
    for ring in sorted(df["ring"].unique()):
        sub = df[df["ring"] == ring].sort_values("theta_deg")
        parts.append("".join(sub["symbol"]))
        parts_rev.append("".join(sub["symbol"])[::-1])
    seqs["rings_inward_to_outward_clockwise"] = "|".join(parts)
    seqs["rings_inward_to_outward_counterclockwise"] = "|".join(parts_rev)
    seqs["rings_outward_to_inward_clockwise"] = "|".join(parts[::-1])

    # Alternating rings sometimes approximate a continuous boustrophedon path.
    alt = []
    for idx, ring in enumerate(sorted(df["ring"].unique())):
        sub = df[df["ring"] == ring].sort_values("theta_deg")
        s = "".join(sub["symbol"])
        alt.append(s if idx % 2 == 0 else s[::-1])
    seqs["rings_alternating_clockwise_counter"] = "|".join(alt)

    return seqs


def build_sector_sequences(df: pd.DataFrame, n: int, start_angle: float) -> Tuple[Dict[str, str], pd.DataFrame, Dict]:
    d = df.copy()
    d["sector"] = assign_sectors(d, n, start_angle)
    d = d.sort_values(["ring", "sector", "theta_deg", "rho", "id"])

    # Matrix stats.
    cell_counts = d.groupby(["ring", "sector"]).size()
    cells = int(d["ring"].nunique() * n)
    occupied = int((cell_counts > 0).sum())
    multi = int((cell_counts > 1).sum())
    empty = cells - occupied

    # Reading by ring across sectors; within each cell sort by theta/rho.
    ring_parts = []
    ring_parts_cells = []
    for ring in sorted(d["ring"].unique()):
        s = []
        cell_s = []
        for sector in range(1, n + 1):
            sub = d[(d["ring"] == ring) & (d["sector"] == sector)].sort_values(["theta_deg", "rho", "id"])
            tok = "".join(sub["symbol"])
            if tok:
                s.append(tok)
                cell_s.append(tok)
            else:
                cell_s.append(".")
        ring_parts.append("".join(s))
        ring_parts_cells.append(" ".join(cell_s))

    sector_parts = []
    sector_parts_cells = []
    for sector in range(1, n + 1):
        s = []
        cell_s = []
        for ring in sorted(d["ring"].unique()):
            sub = d[(d["ring"] == ring) & (d["sector"] == sector)].sort_values(["rho", "theta_deg", "id"])
            tok = "".join(sub["symbol"])
            if tok:
                s.append(tok)
                cell_s.append(tok)
            else:
                cell_s.append(".")
        sector_parts.append("".join(s))
        sector_parts_cells.append(" ".join(cell_s))

    seqs = {
        f"C{n}_rings_clockwise_symbols": "|".join(ring_parts),
        f"C{n}_sectors_outward_symbols": "|".join(sector_parts),
        f"C{n}_rings_clockwise_cells": " / ".join(ring_parts_cells),
        f"C{n}_sectors_outward_cells": " / ".join(sector_parts_cells),
        f"C{n}_rings_outward_to_inward_symbols": "|".join(ring_parts[::-1]),
        f"C{n}_sectors_inward_symbols": "|".join([p[::-1] for p in sector_parts]),
    }

    stats = {
        "n": n,
        "start_angle_deg": start_angle,
        "cells": cells,
        "occupied_cells": occupied,
        "empty_cells": empty,
        "multi_circle_cells": multi,
        "single_circle_cells": int((cell_counts == 1).sum()),
        "occupancy_fraction": occupied / cells if cells else 0.0,
        "multi_fraction_of_occupied": multi / occupied if occupied else 0.0,
    }
    return seqs, d, stats


def symbols_to_bits(seq: str, split: int) -> str:
    """Map radius class A..E to bits by threshold. A..split => 0, above split => 1."""
    s = clean_symbol_sequence(seq)
    bits = []
    for ch in s:
        if ch not in SYMBOLS:
            continue
        val = SYMBOLS.index(ch) + 1
        bits.append("0" if val <= split else "1")
    return "".join(bits)


def decode_ascii_bits(bits: str, width: int = 8, offset: int = 0) -> str:
    out = []
    b = bits[offset:]
    for i in range(0, len(b) - width + 1, width):
        val = int(b[i:i+width], 2)
        if 32 <= val <= 126:
            out.append(chr(val))
        else:
            out.append("·")
    return "".join(out)


def printable_fraction(text: str) -> float:
    if not text:
        return 0.0
    good = sum(1 for ch in text if ch != "·" and ch in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789 .,;:-_!?/()[]{}@#&+=*'\"\n")
    return good / len(text)


def binary_ascii_probes(sequences: Dict[str, str]) -> pd.DataFrame:
    rows = []
    for name, seq in sequences.items():
        # Only use symbolic sequences, not cell dot sequences.
        if "cells" in name:
            continue
        for split in [1, 2, 3, 4]:
            bits = symbols_to_bits(seq, split)
            if len(bits) < 8:
                continue
            for direction in ["forward", "reverse"]:
                b = bits if direction == "forward" else bits[::-1]
                for offset in range(8):
                    text = decode_ascii_bits(b, 8, offset)
                    if not text:
                        continue
                    frac = printable_fraction(text)
                    rows.append({
                        "sequence": name,
                        "split_A_to_threshold_as_0": split,
                        "direction": direction,
                        "offset": offset,
                        "bits_used": len(b[offset:]) // 8 * 8,
                        "n_chars": len(text),
                        "printable_fraction": round(frac, 6),
                        "decoded_preview": text[:80],
                    })
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values(["printable_fraction", "n_chars"], ascending=[False, False])
    return df


def write_sequence_text(sequences: Dict[str, str], path: Path) -> None:
    with open(path, "w", encoding="utf-8") as f:
        for name, seq in sequences.items():
            f.write(f"## {name}\n")
            f.write(seq + "\n\n")


def plot_entropy(scores: pd.DataFrame, outpath: Path) -> None:
    if scores.empty:
        return
    s = scores.sort_values("normalized_entropy")
    plt.figure(figsize=(12, max(5, 0.25 * len(s))))
    y = np.arange(len(s))
    plt.barh(y, s["normalized_entropy"].to_numpy())
    plt.yticks(y, s["name"].to_list(), fontsize=7)
    plt.xlabel("normalized entropy")
    plt.title("Symbolic sequence entropy by reading order")
    plt.xlim(0, 1.05)
    plt.tight_layout()
    plt.savefig(outpath, dpi=200)
    plt.close()


def plot_sector_quality(sector_stats: pd.DataFrame, outpath: Path) -> None:
    if sector_stats.empty:
        return
    plt.figure(figsize=(8, 5))
    plt.plot(sector_stats["n"], sector_stats["multi_fraction_of_occupied"], marker="o", label="multi-cell fraction")
    plt.plot(sector_stats["n"], sector_stats["occupancy_fraction"], marker="o", label="occupancy fraction")
    plt.xlabel("sector count Cn")
    plt.ylabel("fraction")
    plt.title("Ring-sector matrix quality")
    plt.legend()
    plt.grid(True, alpha=0.25)
    plt.tight_layout()
    plt.savefig(outpath, dpi=200)
    plt.close()


def make_markdown_summary(
    input_path: str,
    outdir: Path,
    df: pd.DataFrame,
    meta: Dict,
    radius_vocab: pd.DataFrame,
    ring_summary: pd.DataFrame,
    sector_stats: pd.DataFrame,
    scores: pd.DataFrame,
    ascii_df: pd.DataFrame,
) -> None:
    lines = []
    lines.append("# CCAT Symbolic Sequence Probe")
    lines.append("")
    lines.append(f"Input: `{Path(input_path).name}`")
    lines.append("")
    lines.append(f"Number of circles: **{len(df)}**")
    lines.append(f"Estimated centre: **({meta['cx']:.2f}, {meta['cy']:.2f}) px**")
    lines.append("")
    lines.append("## Radius vocabulary")
    lines.append("")
    lines.append(radius_vocab.to_markdown(index=False))
    lines.append("")
    lines.append("## Ring summary")
    lines.append("")
    lines.append(ring_summary.to_markdown(index=False))
    lines.append("")
    lines.append("## Sector matrix quality")
    lines.append("")
    if not sector_stats.empty:
        show = sector_stats.copy()
        for c in ["occupancy_fraction", "multi_fraction_of_occupied"]:
            show[c] = show[c].map(lambda x: f"{x:.3f}")
        lines.append(show.to_markdown(index=False))
    lines.append("")
    lines.append("Interpretation: low multi-cell fraction means the sector grid separates circles cleanly. High occupancy means fewer empty cells. These two goals conflict, so this is a diagnostic, not a proof of symmetry.")
    lines.append("")
    lines.append("## Most structured symbolic sequences")
    lines.append("")
    lines.append("Lower normalized entropy and lower compression ratio can indicate repetition or structure. Very short sequences are less meaningful.")
    lines.append("")
    if not scores.empty:
        top = scores.sort_values(["normalized_entropy", "compression_ratio_zlib"]).head(12)
        lines.append(top[["name", "length", "alphabet", "normalized_entropy", "compression_ratio_zlib", "top_bigrams", "top_trigrams"]].to_markdown(index=False))
    lines.append("")
    lines.append("## Binary/ASCII sanity check")
    lines.append("")
    lines.append("This deliberately tests a crude binary idea: radius classes A..threshold = 0 and larger classes = 1. A high printable score alone is **not** evidence of decoding; random short bit strings can produce apparent fragments. Use this only to reject or prioritize hypotheses.")
    lines.append("")
    if not ascii_df.empty:
        topa = ascii_df.head(12).copy()
        lines.append(topa.to_markdown(index=False))
    lines.append("")
    lines.append("## Outputs")
    lines.append("")
    for name in [
        "circles_sequence_probe.csv",
        "radius_vocabulary.csv",
        "ring_summary.csv",
        "sector_quality.csv",
        "sequence_catalog.txt",
        "sequence_scores.csv",
        "binary_ascii_probes.csv",
        "sequence_entropy.png",
        "sector_quality.png",
    ]:
        lines.append(f"- `{name}`")
    lines.append("")
    lines.append("## Next step")
    lines.append("")
    lines.append("Pick the sector count that gives the cleanest matrix visually and numerically, then test whether its ring/sector sequences remain stable when the centre, sector phase, and ring count are perturbed slightly.")
    (outdir / "summary_sequence_probe.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description="CCAT symbolic sequence probe from digitized circles")
    ap.add_argument("csv", help="Input circles CSV with columns id,x,y,radius")
    ap.add_argument("--out", default="sequence_probe_output", help="Output directory")
    ap.add_argument("--radius_classes", type=int, default=5, help="Number of radius classes")
    ap.add_argument("--ring_count", type=int, default=7, help="Number of radial rings/bands")
    ap.add_argument("--n_values", default="7,11,12,13,19,20", help="Comma-separated angular sector counts")
    ap.add_argument("--center_mode", choices=["mean", "radius", "area"], default="radius", help="Centre estimate mode")
    ap.add_argument("--start_angle", default="auto", help="Sector start angle in degrees, or 'auto' for largest angular gap")
    args = ap.parse_args()

    outdir = ensure_dir(args.out)
    df0 = load_circles(args.csv)
    df, meta = compute_geometry(df0, args.radius_classes, args.ring_count, args.center_mode)

    # Vocabulary and ring summaries.
    radius_vocab = (
        df.groupby(["symbol", "radius_class"], as_index=False)
        .agg(count=("id", "size"), mean_radius=("radius", "mean"), min_radius=("radius", "min"), max_radius=("radius", "max"))
        .sort_values("radius_class")
    )
    radius_vocab[["mean_radius", "min_radius", "max_radius"]] = radius_vocab[["mean_radius", "min_radius", "max_radius"]].round(3)

    ring_summary = (
        df.groupby("ring", as_index=False)
        .agg(count=("id", "size"), mean_rho=("rho", "mean"), min_rho=("rho", "min"), max_rho=("rho", "max"), symbols=("symbol", lambda x: "".join(sorted(set(x)))))
    )
    for c in ["mean_rho", "min_rho", "max_rho"]:
        ring_summary[c] = ring_summary[c].round(3)

    # Sector phase.
    if str(args.start_angle).lower() == "auto":
        start_angle = largest_gap_start(df["theta_deg"].to_numpy())
    else:
        start_angle = float(args.start_angle) % 360.0

    n_values = [int(x.strip()) for x in args.n_values.split(",") if x.strip()]

    sequences = build_basic_sequences(df)
    all_sector_stats = []
    per_n_dirs = outdir / "sector_sequences"
    per_n_dirs.mkdir(exist_ok=True)

    for n in n_values:
        seqs_n, d_n, stats_n = build_sector_sequences(df, n, start_angle)
        sequences.update(seqs_n)
        all_sector_stats.append(stats_n)
        d_n.to_csv(per_n_dirs / f"circles_C{n}.csv", index=False)

        # Also write compact sequences for this n.
        with open(per_n_dirs / f"sequences_C{n}.txt", "w", encoding="utf-8") as f:
            for k, v in seqs_n.items():
                f.write(f"## {k}\n{v}\n\n")

    # Scores.
    score_rows = [summarize_sequence(name, seq) for name, seq in sequences.items() if "cells" not in name]
    scores = pd.DataFrame(score_rows).sort_values(["normalized_entropy", "compression_ratio_zlib", "length"])
    sector_stats = pd.DataFrame(all_sector_stats)

    # Binary / ASCII probes.
    ascii_df = binary_ascii_probes(sequences)

    # Save data.
    df_out = df.sort_values(["ring", "theta_deg", "id"])
    df_out.to_csv(outdir / "circles_sequence_probe.csv", index=False)
    radius_vocab.to_csv(outdir / "radius_vocabulary.csv", index=False)
    ring_summary.to_csv(outdir / "ring_summary.csv", index=False)
    sector_stats.to_csv(outdir / "sector_quality.csv", index=False)
    scores.to_csv(outdir / "sequence_scores.csv", index=False)
    ascii_df.to_csv(outdir / "binary_ascii_probes.csv", index=False)
    write_sequence_text(sequences, outdir / "sequence_catalog.txt")

    # Plots.
    plot_entropy(scores, outdir / "sequence_entropy.png")
    plot_sector_quality(sector_stats, outdir / "sector_quality.png")

    # Summary.
    make_markdown_summary(args.csv, outdir, df, meta, radius_vocab, ring_summary, sector_stats, scores, ascii_df,)

    print(f"Wrote CCAT symbolic sequence probe to: {outdir}")
    print(f"Summary: {outdir / 'summary_sequence_probe.md'}")


if __name__ == "__main__":
    main()
