#!/usr/bin/env python3
"""
Drag circle digitizer for crop-circle reconstruction.

Workflow
--------
Press mouse at the circle centre, drag to the circle boundary, release.
This gives an exact circle with only one drag gesture and no repeated +/- edits.

Controls
--------
mouse drag       centre -> boundary, release to add circle
u / ctrl+z       undo last circle
backspace/delete undo last circle
+ / =            enlarge last circle by 1 px
- / _            shrink last circle by 1 px
]                enlarge last circle by 5 px
[                shrink last circle by 5 px
q / enter / esc  save and quit

Outputs
-------
<out>/circles_drag.csv
<out>/reconstruction_drag.svg
<out>/reconstruction_drag.png
<out>/detected_overlay_drag.png
"""
from __future__ import annotations

import argparse, csv, math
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


class DragDigitizer:
    def __init__(self, image_bgr, outdir):
        self.bgr = image_bgr
        self.rgb = cv2.cvtColor(image_bgr, cv2.COLOR_BGR2RGB)
        self.outdir = Path(outdir)
        self.circles: list[Circle] = []
        self.artists = []
        self.press_xy = None
        self.preview = None
        self.fig, self.ax = plt.subplots(figsize=(10, 10))
        self.ax.imshow(self.rgb)
        self.ax.set_title("Drag digitizer: press at centre, drag to edge, release | u=undo | q=save")
        self.fig.canvas.mpl_connect("button_press_event", self.on_press)
        self.fig.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.fig.canvas.mpl_connect("button_release_event", self.on_release)
        self.fig.canvas.mpl_connect("key_press_event", self.on_key)

    def autosave(self):
        self.outdir.mkdir(parents=True, exist_ok=True)
        export_csv(self.circles, self.outdir / "circles_drag.csv")
        export_svg(self.circles, self.outdir / "reconstruction_drag.svg")
        export_png(self.circles, self.outdir / "reconstruction_drag.png")
        overlay = self.bgr.copy()
        for i, c in enumerate(self.circles, 1):
            cv2.circle(overlay, (round(c.x), round(c.y)), max(1, round(c.r)), (0,255,255), 2)
            cv2.circle(overlay, (round(c.x), round(c.y)), 2, (0,0,255), -1)
            cv2.putText(overlay, str(i), (round(c.x)+4, round(c.y)-4), cv2.FONT_HERSHEY_SIMPLEX, 0.45, (0,0,255), 1, cv2.LINE_AA)
        cv2.imwrite(str(self.outdir / "detected_overlay_drag.png"), overlay)

    def add_artist(self, c):
        patch = CirclePatch((c.x, c.y), c.r, fill=False, linewidth=1.5, edgecolor="cyan")
        txt = self.ax.text(c.x + 3, c.y - 3, str(len(self.circles)), color="yellow", fontsize=8)
        self.ax.add_patch(patch)
        self.artists.append((patch, txt))
        self.fig.canvas.draw_idle()

    def on_press(self, event):
        if event.inaxes != self.ax or event.button != 1 or event.xdata is None or event.ydata is None:
            return
        self.press_xy = (float(event.xdata), float(event.ydata))
        if self.preview is not None:
            self.preview.remove(); self.preview = None

    def on_motion(self, event):
        if self.press_xy is None or event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        x0, y0 = self.press_xy
        r = math.hypot(float(event.xdata)-x0, float(event.ydata)-y0)
        if self.preview is None:
            self.preview = CirclePatch((x0, y0), r, fill=False, linewidth=1.2, edgecolor="red", linestyle="--")
            self.ax.add_patch(self.preview)
        else:
            self.preview.center = (x0, y0); self.preview.radius = r
        self.fig.canvas.draw_idle()

    def on_release(self, event):
        if self.press_xy is None or event.inaxes != self.ax or event.button != 1 or event.xdata is None or event.ydata is None:
            self.press_xy = None; return
        x0, y0 = self.press_xy
        r = math.hypot(float(event.xdata)-x0, float(event.ydata)-y0)
        self.press_xy = None
        if self.preview is not None:
            self.preview.remove(); self.preview = None
        if r < 3:
            print("Drag was too small; ignored.")
            self.fig.canvas.draw_idle(); return
        c = Circle(x0, y0, r)
        self.circles.append(c)
        self.add_artist(c)
        self.autosave()
        print(f"{len(self.circles):03d}: x={c.x:.2f} y={c.y:.2f} r={c.r:.2f}")

    def undo(self):
        if not self.circles:
            print("Nothing to undo"); return
        self.circles.pop()
        patch, txt = self.artists.pop()
        patch.remove(); txt.remove()
        self.autosave(); self.fig.canvas.draw_idle()
        print(f"Undid last circle. Remaining: {len(self.circles)}")

    def adjust_last(self, delta):
        if not self.circles: return
        self.circles[-1].r = max(1, self.circles[-1].r + delta)
        patch, txt = self.artists[-1]
        patch.radius = self.circles[-1].r
        self.autosave(); self.fig.canvas.draw_idle()
        print(f"Adjusted {len(self.circles):03d}: r={self.circles[-1].r:.2f}")

    def on_key(self, event):
        key = (event.key or "").lower()
        if key in {"u", "ctrl+z", "backspace", "delete"}:
            self.undo()
        elif key in {"+", "="}:
            self.adjust_last(1)
        elif key in {"-", "_"}:
            self.adjust_last(-1)
        elif key == "]":
            self.adjust_last(5)
        elif key == "[":
            self.adjust_last(-5)
        elif key in {"q", "enter", "escape"}:
            self.autosave(); print(f"Saved {len(self.circles)} circles to {self.outdir}"); plt.close(self.fig)

    def show(self):
        plt.show()
        self.autosave()
        print(f"Wrote {len(self.circles)} circles to {self.outdir}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("image", help="photo/rectified image of the crop circle")
    ap.add_argument("--out", default="crop_drag_geometry")
    args = ap.parse_args()
    img = cv2.imread(args.image)
    if img is None:
        raise FileNotFoundError(args.image)
    DragDigitizer(img, args.out).show()

if __name__ == "__main__":
    main()
