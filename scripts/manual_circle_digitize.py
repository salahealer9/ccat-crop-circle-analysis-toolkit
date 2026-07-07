#!/usr/bin/env python3
"""
Manual crop-circle digitizer v2.

Click 3 boundary points per circle. After the 3rd point the circle is fitted.

Controls
--------
left click   : add boundary point
u / ctrl+z   : undo last completed circle, or last pending point
backspace    : same as undo
r            : clear current pending points only
q / enter    : save and quit
escape       : save and quit

Outputs
-------
<out>/circles_manual.csv
<out>/reconstruction_manual.svg
<out>/reconstruction_manual.png
"""

from __future__ import annotations
import argparse, csv, math
from pathlib import Path
from dataclasses import dataclass

import cv2
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle as CirclePatch


@dataclass
class Circle:
    x: float
    y: float
    r: float


def circle_from_3_points(p1, p2, p3):
    x1, y1 = p1; x2, y2 = p2; x3, y3 = p3
    temp = x2*x2 + y2*y2
    bc = (x1*x1 + y1*y1 - temp) / 2.0
    cd = (temp - x3*x3 - y3*y3) / 2.0
    det = (x1-x2)*(y2-y3) - (x2-x3)*(y1-y2)
    if abs(det) < 1e-9:
        raise ValueError("The three points are nearly collinear; use wider-spaced boundary clicks.")
    cx = (bc*(y2-y3) - cd*(y1-y2)) / det
    cy = ((x1-x2)*cd - (x2-x3)*bc) / det
    return Circle(cx, cy, math.hypot(cx-x1, cy-y1))


def export_csv(circles, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "x", "y", "radius"])
        for i, c in enumerate(circles, 1):
            w.writerow([i, f"{c.x:.6f}", f"{c.y:.6f}", f"{c.r:.6f}"])


def export_svg(circles, path, margin=50):
    if not circles:
        Path(path).write_text("<svg xmlns='http://www.w3.org/2000/svg'></svg>\n", encoding="utf-8")
        return
    minx = min(c.x-c.r for c in circles) - margin
    maxx = max(c.x+c.r for c in circles) + margin
    miny = min(c.y-c.r for c in circles) - margin
    maxy = max(c.y+c.r for c in circles) + margin
    w = maxx-minx; h = maxy-miny
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{minx:.3f} {miny:.3f} {w:.3f} {h:.3f}" width="{w:.0f}" height="{h:.0f}">',
        '<rect x="-100000" y="-100000" width="200000" height="200000" fill="#f7f1df"/>',
        '<g fill="none" stroke="#111" stroke-width="2">',
    ]
    for i, c in enumerate(circles, 1):
        lines.append(f'<circle id="c{i}" cx="{c.x:.6f}" cy="{c.y:.6f}" r="{c.r:.6f}"/>')
    lines += ['</g>', '<g font-family="monospace" font-size="12" fill="#111">']
    for i, c in enumerate(circles, 1):
        lines.append(f'<text x="{c.x+3:.3f}" y="{c.y-3:.3f}">{i}</text>')
    lines.append('</g></svg>')
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def export_png(circles, path, margin=50):
    if not circles:
        cv2.imwrite(str(path), np.full((100, 100, 3), 247, np.uint8))
        return
    minx = min(c.x-c.r for c in circles) - margin
    maxx = max(c.x+c.r for c in circles) + margin
    miny = min(c.y-c.r for c in circles) - margin
    maxy = max(c.y+c.r for c in circles) + margin
    W = max(1, int(math.ceil(maxx-minx)))
    H = max(1, int(math.ceil(maxy-miny)))
    img = np.full((H, W, 3), 247, dtype=np.uint8)
    for i, c in enumerate(circles, 1):
        center = (round(c.x-minx), round(c.y-miny))
        cv2.circle(img, center, round(c.r), (20, 20, 20), 2)
        cv2.circle(img, center, 2, (20, 20, 20), -1)
        cv2.putText(img, str(i), (center[0]+4, center[1]-4), cv2.FONT_HERSHEY_SIMPLEX, 0.35, (20,20,20), 1, cv2.LINE_AA)
    cv2.imwrite(str(path), img)


class Digitizer:
    def __init__(self, image_rgb, outdir):
        self.image_rgb = image_rgb
        self.outdir = Path(outdir)
        self.circles: list[Circle] = []
        self.pending: list[tuple[float, float]] = []
        self.circle_artists = []
        self.pending_artists = []
        self.done = False

        self.fig, self.ax = plt.subplots(figsize=(10, 10))
        self.ax.imshow(image_rgb)
        self.ax.set_title("Click 3 boundary points per circle | u/backspace=undo | q/enter=save+quit")
        self.fig.canvas.mpl_connect("button_press_event", self.on_click)
        self.fig.canvas.mpl_connect("key_press_event", self.on_key)

    def autosave(self):
        self.outdir.mkdir(parents=True, exist_ok=True)
        export_csv(self.circles, self.outdir / "circles_manual.csv")
        export_svg(self.circles, self.outdir / "reconstruction_manual.svg")
        export_png(self.circles, self.outdir / "reconstruction_manual.png")

    def redraw_pending(self):
        for a in self.pending_artists:
            try: a.remove()
            except Exception: pass
        self.pending_artists = []
        for x, y in self.pending:
            self.pending_artists.append(self.ax.plot(x, y, "rx", markersize=8)[0])
        self.fig.canvas.draw_idle()

    def add_circle_artist(self, c):
        patch = CirclePatch((c.x, c.y), c.r, fill=False, linewidth=1.5, edgecolor="cyan")
        txt = self.ax.text(c.x + 3, c.y - 3, str(len(self.circles)), color="yellow", fontsize=8)
        self.ax.add_patch(patch)
        self.circle_artists.append((patch, txt))

    def on_click(self, event):
        if event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        if event.button != 1:
            return
        self.pending.append((float(event.xdata), float(event.ydata)))
        if len(self.pending) == 3:
            try:
                c = circle_from_3_points(*self.pending)
            except ValueError as e:
                print(e)
                self.pending = []
                self.redraw_pending()
                return
            self.circles.append(c)
            self.pending = []
            self.add_circle_artist(c)
            self.autosave()
            print(f"{len(self.circles):03d}: x={c.x:.2f} y={c.y:.2f} r={c.r:.2f}")
        self.redraw_pending()

    def undo(self):
        if self.pending:
            self.pending.pop()
            print("Undid pending point")
            self.redraw_pending()
            return
        if self.circles:
            self.circles.pop()
            patch, txt = self.circle_artists.pop()
            patch.remove(); txt.remove()
            self.autosave()
            print(f"Undid last circle. Remaining: {len(self.circles)}")
            self.fig.canvas.draw_idle()
        else:
            print("Nothing to undo")

    def on_key(self, event):
        key = (event.key or "").lower()
        if key in {"u", "ctrl+z", "backspace", "delete"}:
            self.undo()
        elif key == "r":
            self.pending = []
            self.redraw_pending()
            print("Cleared pending points")
        elif key in {"q", "enter", "escape"}:
            self.autosave()
            print(f"Saved {len(self.circles)} circles to {self.outdir}")
            plt.close(self.fig)

    def show(self):
        plt.show()
        self.autosave()
        print(f"Wrote {len(self.circles)} circles to {self.outdir}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("image")
    ap.add_argument("--out", default="crop_manual_geometry")
    args = ap.parse_args()

    bgr = cv2.imread(args.image)
    if bgr is None:
        raise FileNotFoundError(args.image)
    image_rgb = cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)
    Digitizer(image_rgb, args.out).show()


if __name__ == "__main__":
    main()
