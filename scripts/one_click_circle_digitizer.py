#!/usr/bin/env python3
"""
One-click crop-circle digitizer.

Workflow
--------
Click once near the centre of a circle. The script estimates the boundary radius
from image edges, fits a circle, and draws it. It autosaves after every accepted
circle.

Controls
--------
left click       auto-fit a circle around the clicked centre and accept it
u / ctrl+z       undo last circle
backspace/delete undo last circle
+ / =            enlarge last circle slightly
- / _            shrink last circle slightly
[                move last circle radius -5 px
]                move last circle radius +5 px
r                remove all circles after confirmation in terminal
q / enter / esc  save and quit

Outputs
-------
<out>/circles_oneclick.csv
<out>/reconstruction_oneclick.svg
<out>/reconstruction_oneclick.png
<out>/detected_overlay_oneclick.png
"""
from __future__ import annotations

import argparse, csv, math, sys
from dataclasses import dataclass
from pathlib import Path

import cv2
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle as CirclePatch


@dataclass
class Circle:
    x: float
    y: float
    r: float
    score: float = 0.0


def fit_circle_least_squares(points: np.ndarray) -> tuple[float, float, float] | None:
    """Algebraic least-squares circle fit: x^2+y^2+Ax+By+C=0."""
    if len(points) < 12:
        return None
    x = points[:, 0].astype(float)
    y = points[:, 1].astype(float)
    A = np.column_stack([x, y, np.ones_like(x)])
    b = -(x*x + y*y)
    try:
        a, bcoef, c = np.linalg.lstsq(A, b, rcond=None)[0]
    except np.linalg.LinAlgError:
        return None
    cx = -a / 2.0
    cy = -bcoef / 2.0
    rr = cx*cx + cy*cy - c
    if rr <= 0 or not np.isfinite(rr):
        return None
    return cx, cy, math.sqrt(rr)


def robust_circle_fit(edge_img: np.ndarray, cx0: float, cy0: float, r0: float, band: float = 4.0):
    """Fit using edge pixels near the initially detected annulus."""
    ys, xs = np.nonzero(edge_img)
    if len(xs) == 0:
        return None
    d = np.hypot(xs - cx0, ys - cy0)
    mask = np.abs(d - r0) <= band
    pts = np.column_stack([xs[mask], ys[mask]])
    fit = fit_circle_least_squares(pts)
    if fit is None:
        return None
    # one refinement pass around fitted circle
    cx, cy, r = fit
    d2 = np.hypot(xs - cx, ys - cy)
    mask2 = np.abs(d2 - r) <= band
    pts2 = np.column_stack([xs[mask2], ys[mask2]])
    fit2 = fit_circle_least_squares(pts2)
    return fit2 or fit


def estimate_circle(gray: np.ndarray, edge: np.ndarray, x: float, y: float, rmin: int, rmax: int):
    """Estimate radius by circular edge response around click point."""
    h, w = gray.shape
    max_possible = int(min(x, y, w-1-x, h-1-y))
    rmax = max(rmin + 3, min(rmax, max_possible))
    if rmax <= rmin:
        return None

    # Edge response integral by sampling circles.
    angles = np.linspace(0, 2*np.pi, 192, endpoint=False)
    best_r, best_score = None, -1.0
    scores = []
    for r in range(rmin, rmax + 1):
        xs = np.clip(np.round(x + r*np.cos(angles)).astype(int), 0, w-1)
        ys = np.clip(np.round(y + r*np.sin(angles)).astype(int), 0, h-1)
        vals = edge[ys, xs]
        score = float(np.mean(vals > 0))
        # slight reward for strong continuous rings, not isolated noise
        scores.append(score)
        if score > best_score:
            best_score, best_r = score, r

    if best_r is None:
        return None

    fit = robust_circle_fit(edge, x, y, float(best_r), band=5.0)
    if fit is None:
        cx, cy, r = x, y, float(best_r)
    else:
        cx, cy, r = fit
        # If fit wanders too far from click, keep clicked centre and radius.
        if math.hypot(cx - x, cy - y) > max(15, 0.35*r):
            cx, cy, r = x, y, float(best_r)
    return Circle(float(cx), float(cy), float(r), float(best_score))


def export_csv(circles, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "x", "y", "radius", "score"])
        for i, c in enumerate(circles, 1):
            w.writerow([i, f"{c.x:.6f}", f"{c.y:.6f}", f"{c.r:.6f}", f"{c.score:.6f}"])


def export_svg(circles, path, margin=50):
    if not circles:
        Path(path).write_text("<svg xmlns='http://www.w3.org/2000/svg'></svg>\n", encoding="utf-8")
        return
    minx = min(c.x-c.r for c in circles) - margin
    maxx = max(c.x+c.r for c in circles) + margin
    miny = min(c.y-c.r for c in circles) - margin
    maxy = max(c.y+c.r for c in circles) + margin
    W, H = maxx-minx, maxy-miny
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{minx:.3f} {miny:.3f} {W:.3f} {H:.3f}" width="{W:.0f}" height="{H:.0f}">',
        '<rect x="-100000" y="-100000" width="200000" height="200000" fill="#f7f1df"/>',
        '<g fill="none" stroke="#111" stroke-width="2">'
    ]
    for i, c in enumerate(circles, 1):
        lines.append(f'<circle id="c{i}" cx="{c.x:.6f}" cy="{c.y:.6f}" r="{c.r:.6f}"/>')
    lines.append('</g><g font-family="monospace" font-size="12" fill="#111">')
    for i, c in enumerate(circles, 1):
        lines.append(f'<text x="{c.x+3:.3f}" y="{c.y-3:.3f}">{i}</text>')
    lines.append('</g></svg>')
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def export_png(circles, path, margin=50):
    if not circles:
        cv2.imwrite(str(path), np.full((100, 100, 3), 247, np.uint8)); return
    minx = min(c.x-c.r for c in circles) - margin
    maxx = max(c.x+c.r for c in circles) + margin
    miny = min(c.y-c.r for c in circles) - margin
    maxy = max(c.y+c.r for c in circles) + margin
    W, H = int(math.ceil(maxx-minx)), int(math.ceil(maxy-miny))
    img = np.full((H, W, 3), 247, np.uint8)
    for i, c in enumerate(circles, 1):
        cc = (round(c.x-minx), round(c.y-miny))
        cv2.circle(img, cc, max(1, round(c.r)), (20,20,20), 2)
        cv2.circle(img, cc, 2, (20,20,20), -1)
        cv2.putText(img, str(i), (cc[0]+4, cc[1]-4), cv2.FONT_HERSHEY_SIMPLEX, 0.35, (20,20,20), 1, cv2.LINE_AA)
    cv2.imwrite(str(path), img)


class OneClickDigitizer:
    def __init__(self, image_bgr, outdir, rmin=8, rmax=140):
        self.bgr = image_bgr
        self.rgb = cv2.cvtColor(image_bgr, cv2.COLOR_BGR2RGB)
        gray = cv2.cvtColor(image_bgr, cv2.COLOR_BGR2GRAY)
        gray = cv2.GaussianBlur(gray, (5,5), 0)
        self.gray = gray
        # Auto Canny thresholds from median.
        med = np.median(gray)
        lo = int(max(0, 0.66*med)); hi = int(min(255, 1.33*med))
        self.edge = cv2.Canny(gray, lo, hi)
        self.outdir = Path(outdir)
        self.rmin = int(rmin); self.rmax = int(rmax)
        self.circles: list[Circle] = []
        self.artists = []
        self.fig, self.ax = plt.subplots(figsize=(10, 10))
        self.ax.imshow(self.rgb)
        self.ax.set_title("One-click circle digitizer | click centre | u=undo | +/- radius | q=save")
        self.fig.canvas.mpl_connect("button_press_event", self.on_click)
        self.fig.canvas.mpl_connect("key_press_event", self.on_key)

    def autosave(self):
        self.outdir.mkdir(parents=True, exist_ok=True)
        export_csv(self.circles, self.outdir / "circles_oneclick.csv")
        export_svg(self.circles, self.outdir / "reconstruction_oneclick.svg")
        export_png(self.circles, self.outdir / "reconstruction_oneclick.png")
        # overlay on original image
        overlay = self.bgr.copy()
        for i, c in enumerate(self.circles, 1):
            cv2.circle(overlay, (round(c.x), round(c.y)), max(1, round(c.r)), (0,255,255), 2)
            cv2.putText(overlay, str(i), (round(c.x)+4, round(c.y)-4), cv2.FONT_HERSHEY_SIMPLEX, 0.45, (0,0,255), 1, cv2.LINE_AA)
        cv2.imwrite(str(self.outdir / "detected_overlay_oneclick.png"), overlay)

    def draw_circle(self, c):
        patch = CirclePatch((c.x, c.y), c.r, fill=False, linewidth=1.5, edgecolor="cyan")
        txt = self.ax.text(c.x + 3, c.y - 3, str(len(self.circles)), color="yellow", fontsize=8)
        self.ax.add_patch(patch)
        self.artists.append((patch, txt))
        self.fig.canvas.draw_idle()

    def refresh_last(self):
        if not self.artists or not self.circles: return
        patch, txt = self.artists[-1]
        c = self.circles[-1]
        patch.center = (c.x, c.y); patch.radius = c.r
        self.autosave(); self.fig.canvas.draw_idle()
        print(f"Adjusted {len(self.circles):03d}: r={c.r:.2f}")

    def on_click(self, event):
        if event.inaxes != self.ax or event.xdata is None or event.ydata is None or event.button != 1:
            return
        c = estimate_circle(self.gray, self.edge, float(event.xdata), float(event.ydata), self.rmin, self.rmax)
        if c is None:
            print("Could not fit a circle here. Try closer to the centre or change --rmin/--rmax.")
            return
        self.circles.append(c)
        self.draw_circle(c)
        self.autosave()
        print(f"{len(self.circles):03d}: x={c.x:.2f} y={c.y:.2f} r={c.r:.2f} edge_score={c.score:.3f}")

    def undo(self):
        if not self.circles:
            print("Nothing to undo"); return
        self.circles.pop()
        patch, txt = self.artists.pop()
        patch.remove(); txt.remove()
        self.autosave(); self.fig.canvas.draw_idle()
        print(f"Undid last circle. Remaining: {len(self.circles)}")

    def on_key(self, event):
        key = (event.key or "").lower()
        if key in {"u", "ctrl+z", "backspace", "delete"}:
            self.undo()
        elif key in {"+", "="} and self.circles:
            self.circles[-1].r += 1; self.refresh_last()
        elif key in {"-", "_"} and self.circles:
            self.circles[-1].r = max(1, self.circles[-1].r - 1); self.refresh_last()
        elif key == "]" and self.circles:
            self.circles[-1].r += 5; self.refresh_last()
        elif key == "[" and self.circles:
            self.circles[-1].r = max(1, self.circles[-1].r - 5); self.refresh_last()
        elif key == "r":
            ans = input("Clear ALL circles? type YES: ")
            if ans.strip() == "YES":
                while self.circles: self.undo()
        elif key in {"q", "enter", "escape"}:
            self.autosave(); print(f"Saved {len(self.circles)} circles to {self.outdir}"); plt.close(self.fig)

    def show(self):
        plt.show()
        self.autosave()
        print(f"Wrote {len(self.circles)} circles to {self.outdir}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("image", help="photo/rectified image of the crop circle")
    ap.add_argument("--out", default="crop_oneclick_geometry")
    ap.add_argument("--rmin", type=int, default=8, help="minimum circle radius in pixels")
    ap.add_argument("--rmax", type=int, default=160, help="maximum circle radius in pixels")
    args = ap.parse_args()
    img = cv2.imread(args.image)
    if img is None:
        raise FileNotFoundError(args.image)
    OneClickDigitizer(img, args.out, args.rmin, args.rmax).show()

if __name__ == "__main__":
    main()
