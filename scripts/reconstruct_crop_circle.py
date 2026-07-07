#!/usr/bin/env python3
"""
Reconstruct a crop-circle geometry from an aerial photograph.

Outputs:
  - circles_detected.csv  : center_x, center_y, radius, radius_class
  - reconstruction.svg    : clean vector drawing on a plane
  - reconstruction.png    : raster preview
  - detected_overlay.png  : circles overlaid on the source image

Usage:
  python reconstruct_crop_circle.py input.jpg --out output_folder

Optional perspective rectification:
  python reconstruct_crop_circle.py input.jpg --out output_folder --quad x1,y1 x2,y2 x3,y3 x4,y4
where quad points are the four corners of the field/plane in source image order:
  top-left top-right bottom-right bottom-left
"""

from __future__ import annotations

import argparse
import csv
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

import cv2
import numpy as np


@dataclass
class Circle:
    x: float
    y: float
    r: float
    cls: int = -1


def parse_point(text: str) -> Tuple[float, float]:
    a, b = text.split(",")
    return float(a), float(b)


def rectify_image(img: np.ndarray, quad: Optional[List[Tuple[float, float]]]) -> np.ndarray:
    """Apply homography if the user supplies a quadrilateral."""
    if not quad:
        return img
    src = np.array(quad, dtype=np.float32)
    w1 = np.linalg.norm(src[1] - src[0])
    w2 = np.linalg.norm(src[2] - src[3])
    h1 = np.linalg.norm(src[3] - src[0])
    h2 = np.linalg.norm(src[2] - src[1])
    W = int(max(w1, w2))
    H = int(max(h1, h2))
    dst = np.array([[0, 0], [W - 1, 0], [W - 1, H - 1], [0, H - 1]], dtype=np.float32)
    M = cv2.getPerspectiveTransform(src, dst)
    return cv2.warpPerspective(img, M, (W, H))


def preprocess(img: np.ndarray) -> np.ndarray:
    gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
    # Enhance the pale flattened-crop rings relative to the darker field.
    clahe = cv2.createCLAHE(clipLimit=2.5, tileGridSize=(8, 8))
    eq = clahe.apply(gray)
    blur = cv2.GaussianBlur(eq, (7, 7), 1.5)
    return blur


def detect_circles(img: np.ndarray, min_r: int, max_r: int, dp: float, min_dist: float, param2: float) -> List[Circle]:
    proc = preprocess(img)
    circles = cv2.HoughCircles(
        proc,
        cv2.HOUGH_GRADIENT,
        dp=dp,
        minDist=min_dist,
        param1=70,
        param2=param2,
        minRadius=min_r,
        maxRadius=max_r,
    )
    if circles is None:
        return []
    out = []
    for x, y, r in np.round(circles[0, :], 2):
        out.append(Circle(float(x), float(y), float(r)))
    return merge_duplicates(out)


def merge_duplicates(circles: List[Circle], center_tol_factor: float = 0.35, radius_tol: float = 8.0) -> List[Circle]:
    """Hough may return near-duplicates; merge them."""
    circles = sorted(circles, key=lambda c: c.r, reverse=True)
    kept: List[Circle] = []
    for c in circles:
        merged = False
        for k in kept:
            d = math.hypot(c.x - k.x, c.y - k.y)
            if d < center_tol_factor * min(c.r, k.r) and abs(c.r - k.r) < radius_tol:
                # weighted average, favour larger/earlier circle slightly
                k.x = 0.65 * k.x + 0.35 * c.x
                k.y = 0.65 * k.y + 0.35 * c.y
                k.r = 0.65 * k.r + 0.35 * c.r
                merged = True
                break
        if not merged:
            kept.append(c)
    return sorted(kept, key=lambda c: (c.y, c.x))


def kmeans_radius_classes(circles: List[Circle], k: int) -> None:
    if not circles:
        return
    radii = np.array([[c.r] for c in circles], dtype=np.float32)
    k = min(k, len(circles))
    criteria = (cv2.TERM_CRITERIA_EPS + cv2.TERM_CRITERIA_MAX_ITER, 200, 0.01)
    _, labels, centers = cv2.kmeans(radii, k, None, criteria, 30, cv2.KMEANS_PP_CENTERS)
    order = np.argsort(centers[:, 0])
    remap = {int(old): int(new) for new, old in enumerate(order)}
    for c, lab in zip(circles, labels.flatten()):
        c.cls = remap[int(lab)]


def export_csv(circles: List[Circle], path: Path) -> None:
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "x", "y", "radius", "radius_class"])
        for i, c in enumerate(circles, 1):
            w.writerow([i, f"{c.x:.3f}", f"{c.y:.3f}", f"{c.r:.3f}", c.cls])


def draw_overlay(img: np.ndarray, circles: List[Circle], path: Path) -> None:
    out = img.copy()
    for i, c in enumerate(circles, 1):
        cv2.circle(out, (round(c.x), round(c.y)), round(c.r), (0, 255, 255), 2)
        cv2.circle(out, (round(c.x), round(c.y)), 2, (0, 0, 255), 3)
        cv2.putText(out, str(i), (round(c.x + 4), round(c.y - 4)), cv2.FONT_HERSHEY_SIMPLEX, 0.45, (0,0,255), 1)
    cv2.imwrite(str(path), out)


def export_svg(circles: List[Circle], img_shape: Tuple[int, int, int], path: Path, margin: int = 40) -> None:
    if not circles:
        return
    minx = min(c.x - c.r for c in circles) - margin
    miny = min(c.y - c.r for c in circles) - margin
    maxx = max(c.x + c.r for c in circles) + margin
    maxy = max(c.y + c.r for c in circles) + margin
    W = maxx - minx
    H = maxy - miny
    # Simple grayscale class styling; SVG remains editable.
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.1f}" height="{H:.1f}" viewBox="{minx:.1f} {miny:.1f} {W:.1f} {H:.1f}">',
        '<rect x="-100000" y="-100000" width="200000" height="200000" fill="#f6f1e4"/>',
        '<g fill="none" stroke="#111" stroke-width="2.2">',
    ]
    for c in circles:
        lines.append(f'<circle id="c{circles.index(c)+1}" cx="{c.x:.3f}" cy="{c.y:.3f}" r="{c.r:.3f}" data-radius-class="{c.cls}"/>')
    lines += ['</g>', '<g font-family="monospace" font-size="12" fill="#111">']
    for i, c in enumerate(circles, 1):
        lines.append(f'<text x="{c.x + 3:.3f}" y="{c.y - 3:.3f}">{i}</text>')
    lines.append('</g></svg>')
    path.write_text("\n".join(lines), encoding="utf-8")


def export_png_from_svg_like(circles: List[Circle], path: Path, scale: float = 1.0, margin: int = 50) -> None:
    if not circles:
        return
    minx = min(c.x - c.r for c in circles) - margin
    miny = min(c.y - c.r for c in circles) - margin
    maxx = max(c.x + c.r for c in circles) + margin
    maxy = max(c.y + c.r for c in circles) + margin
    W = int((maxx - minx) * scale)
    H = int((maxy - miny) * scale)
    canvas = np.full((H, W, 3), 245, dtype=np.uint8)
    for c in circles:
        center = (round((c.x - minx) * scale), round((c.y - miny) * scale))
        radius = round(c.r * scale)
        cv2.circle(canvas, center, radius, (20, 20, 20), 2)
        cv2.circle(canvas, center, 2, (20, 20, 20), -1)
    cv2.imwrite(str(path), canvas)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("image")
    ap.add_argument("--out", default="crop_reconstruction_output")
    ap.add_argument("--quad", nargs=4, type=parse_point, help="optional perspective plane: TL TR BR BL")
    ap.add_argument("--min-radius", type=int, default=18)
    ap.add_argument("--max-radius", type=int, default=95)
    ap.add_argument("--dp", type=float, default=1.5)
    ap.add_argument("--min-dist", type=float, default=80)
    ap.add_argument("--hough-threshold", type=float, default=90, help="larger = fewer, stricter circles")
    ap.add_argument("--radius-classes", type=int, default=6)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    img = cv2.imread(args.image)
    if img is None:
        raise FileNotFoundError(args.image)

    rectified = rectify_image(img, args.quad)
    cv2.imwrite(str(outdir / "rectified_input.png"), rectified)

    circles = detect_circles(rectified, args.min_radius, args.max_radius, args.dp, args.min_dist, args.hough_threshold)
    kmeans_radius_classes(circles, args.radius_classes)

    export_csv(circles, outdir / "circles_detected.csv")
    draw_overlay(rectified, circles, outdir / "detected_overlay.png")
    export_svg(circles, rectified.shape, outdir / "reconstruction.svg")
    export_png_from_svg_like(circles, outdir / "reconstruction.png")

    print(f"Detected {len(circles)} circles")
    print(f"Wrote outputs to: {outdir}")


if __name__ == "__main__":
    main()
