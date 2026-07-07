#!/usr/bin/env python3
"""
CCAT circle editor: load an existing circle CSV, overlay it on the crop image,
and add/delete circles interactively.

Typical use from project root:
    python scripts/circle_editor_add_missing.py data/crop.jpg data/circles_drag.csv --out data/circles_drag_60.csv

Controls:
    left-drag      add a circle: press at centre, drag to edge, release
    right-click    delete nearest circle
    u/backspace    undo last add/delete
    s              save CSV
    q              save and quit
    h              print help in terminal
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def load_image(path: Path) -> np.ndarray:
    img = plt.imread(str(path))
    if img.dtype.kind == "f":
        return img
    return img.astype(float) / 255.0


def normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    cols = {c.lower().strip(): c for c in df.columns}
    if "x" not in cols or "y" not in cols:
        raise ValueError("CSV must contain x and y columns.")
    if "radius" in cols:
        rcol = cols["radius"]
    elif "r" in cols:
        rcol = cols["r"]
    else:
        raise ValueError("CSV must contain radius or r column.")
    out = pd.DataFrame({
        "x": pd.to_numeric(df[cols["x"]], errors="raise"),
        "y": pd.to_numeric(df[cols["y"]], errors="raise"),
        "radius": pd.to_numeric(df[rcol], errors="raise"),
    })
    if "id" in cols:
        ids = pd.to_numeric(df[cols["id"]], errors="coerce")
        fallback_ids = pd.Series(np.arange(1, len(out) + 1), index=out.index)
        ids = ids.reindex(out.index).fillna(fallback_ids).astype(int)
        out.insert(0, "id", ids.to_numpy())
    else:
        out.insert(0, "id", np.arange(1, len(out) + 1))
    return out


def renumber(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy().reset_index(drop=True)
    df["id"] = np.arange(1, len(df) + 1)
    return df[["id", "x", "y", "radius"]]


class CircleEditor:
    def __init__(self, image_path: Path, csv_path: Path, out_path: Path, min_radius: float = 5.0):
        self.image_path = image_path
        self.csv_path = csv_path
        self.out_path = out_path
        self.min_radius = float(min_radius)

        self.img = load_image(image_path)
        self.df = renumber(normalize_columns(pd.read_csv(csv_path)))
        self.history: list[pd.DataFrame] = []
        self.press_xy: tuple[float, float] | None = None
        self.preview_patch: Circle | None = None
        self.circle_patches: list[Circle] = []
        self.text_artists: list[Any] = []

        self.fig, self.ax = plt.subplots(figsize=(10, 10))
        self.ax.imshow(self.img)
        self.ax.set_aspect("equal")
        self.ax.set_title(self.title())
        self.ax.axis("off")
        self.redraw_circles()
        self.connect()
        self.print_help()

    def title(self) -> str:
        return f"CCAT circle editor | circles: {len(self.df)} | left-drag add, right-click delete, u undo, q save+quit"

    def print_help(self) -> None:
        print("\nControls:")
        print("  left-drag      add missing circle: press at centre, drag to edge, release")
        print("  right-click    delete nearest circle")
        print("  u/backspace    undo last add/delete")
        print("  s              save CSV")
        print("  q              save and quit")
        print("  h              print this help")
        print(f"\nLoaded {len(self.df)} circles from {self.csv_path}")
        print(f"Saving to {self.out_path}\n")

    def connect(self) -> None:
        self.fig.canvas.mpl_connect("button_press_event", self.on_press)
        self.fig.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.fig.canvas.mpl_connect("button_release_event", self.on_release)
        self.fig.canvas.mpl_connect("key_press_event", self.on_key)

    def push_history(self) -> None:
        self.history.append(self.df.copy(deep=True))
        if len(self.history) > 50:
            self.history = self.history[-50:]

    def save(self) -> None:
        self.out_path.parent.mkdir(parents=True, exist_ok=True)
        self.df = renumber(self.df)
        self.df.to_csv(self.out_path, index=False)
        print(f"Saved {len(self.df)} circles → {self.out_path}")

    def redraw_circles(self) -> None:
        for p in self.circle_patches:
            p.remove()
        for t in self.text_artists:
            t.remove()
        self.circle_patches = []
        self.text_artists = []

        for _, row in self.df.iterrows():
            circ = Circle((row.x, row.y), row.radius, fill=False, linewidth=1.4, edgecolor="lime")
            self.ax.add_patch(circ)
            self.circle_patches.append(circ)
            txt = self.ax.text(row.x, row.y, str(int(row.id)), color="yellow", fontsize=7,
                               ha="center", va="center")
            self.text_artists.append(txt)
        self.ax.set_title(self.title())
        self.fig.canvas.draw_idle()

    def nearest_index(self, x: float, y: float) -> int | None:
        if len(self.df) == 0:
            return None
        dx = self.df["x"].to_numpy() - x
        dy = self.df["y"].to_numpy() - y
        d = np.sqrt(dx * dx + dy * dy)
        idx = int(np.argmin(d))
        threshold = float(self.df.iloc[idx]["radius"] + 25.0)
        if d[idx] <= threshold:
            return idx
        return None

    def on_press(self, event) -> None:
        if event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        x, y = float(event.xdata), float(event.ydata)
        if event.button == 1:
            self.press_xy = (x, y)
            if self.preview_patch is not None:
                self.preview_patch.remove()
                self.preview_patch = None
            self.preview_patch = Circle((x, y), 1.0, fill=False, linewidth=2.0, edgecolor="red")
            self.ax.add_patch(self.preview_patch)
            self.fig.canvas.draw_idle()
        elif event.button == 3:
            idx = self.nearest_index(x, y)
            if idx is None:
                print("No nearby circle found for deletion.")
                return
            self.push_history()
            deleted = self.df.iloc[idx].to_dict()
            self.df = self.df.drop(self.df.index[idx]).reset_index(drop=True)
            self.df = renumber(self.df)
            print(f"Deleted circle near ({deleted['x']:.1f}, {deleted['y']:.1f}), r={deleted['radius']:.1f}; now {len(self.df)} circles")
            self.save()
            self.redraw_circles()

    def on_motion(self, event) -> None:
        if self.press_xy is None or self.preview_patch is None:
            return
        if event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        x0, y0 = self.press_xy
        r = float(np.hypot(float(event.xdata) - x0, float(event.ydata) - y0))
        self.preview_patch.set_radius(max(r, 1.0))
        self.fig.canvas.draw_idle()

    def on_release(self, event) -> None:
        if self.press_xy is None:
            return
        if event.button != 1:
            self.press_xy = None
            return
        if event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            self.press_xy = None
            return
        x0, y0 = self.press_xy
        x1, y1 = float(event.xdata), float(event.ydata)
        r = float(np.hypot(x1 - x0, y1 - y0))
        self.press_xy = None
        if self.preview_patch is not None:
            self.preview_patch.remove()
            self.preview_patch = None
        if r < self.min_radius:
            print(f"Ignored tiny radius r={r:.1f} px")
            self.fig.canvas.draw_idle()
            return
        self.push_history()
        new = pd.DataFrame([{"id": len(self.df) + 1, "x": x0, "y": y0, "radius": r}])
        self.df = renumber(pd.concat([self.df, new], ignore_index=True))
        print(f"Added circle {len(self.df)}: x={x0:.2f}, y={y0:.2f}, r={r:.2f}")
        self.save()
        self.redraw_circles()

    def on_key(self, event) -> None:
        key = (event.key or "").lower()
        if key in {"u", "backspace", "ctrl+z"}:
            if not self.history:
                print("Nothing to undo.")
                return
            self.df = self.history.pop()
            print(f"Undo → {len(self.df)} circles")
            self.save()
            self.redraw_circles()
        elif key == "s":
            self.save()
        elif key == "h":
            self.print_help()
        elif key == "q":
            self.save()
            plt.close(self.fig)

    def show(self) -> None:
        plt.show()


def main() -> None:
    ap = argparse.ArgumentParser(description="Edit/append circles in a CCAT digitized CSV.")
    ap.add_argument("image", type=Path, help="Crop-circle image, e.g. data/crop.jpg")
    ap.add_argument("csv", type=Path, help="Existing circle CSV, e.g. data/circles_drag.csv")
    ap.add_argument("--out", type=Path, default=None, help="Output CSV. Default: <input_stem>_edited.csv")
    ap.add_argument("--min-radius", type=float, default=5.0, help="Ignore dragged circles below this pixel radius")
    args = ap.parse_args()

    out = args.out
    if out is None:
        out = args.csv.with_name(args.csv.stem + "_edited.csv")

    editor = CircleEditor(args.image, args.csv, out, min_radius=args.min_radius)
    editor.show()


if __name__ == "__main__":
    main()
