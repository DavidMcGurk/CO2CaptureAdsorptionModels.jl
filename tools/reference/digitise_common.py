"""Paper-independent parts of the digitising scripts in this directory: linear axes,
readings, the log, pixel helpers, the tick-mark check, overlay marks and the CSV of
readings. See README.md for the method.
"""

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from PIL import ImageDraw
from scipy import ndimage


@dataclass(frozen=True)
class Axes:
    """Linear axes of one panel: pixel positions of two known values on each axis."""

    col0: float
    col1: float
    x0: float
    x1: float
    row0: float
    row1: float
    y0: float
    y1: float

    def x(self, col: np.ndarray | float) -> np.ndarray | float:
        return self.x0 + (col - self.col0) / (self.col1 - self.col0) * (self.x1 - self.x0)

    def y(self, row: np.ndarray | float) -> np.ndarray | float:
        return self.y0 + (row - self.row0) / (self.row1 - self.row0) * (self.y1 - self.y0)

    def col(self, x: np.ndarray | float) -> np.ndarray | float:
        return self.col0 + (x - self.x0) / (self.x1 - self.x0) * (self.col1 - self.col0)

    def row(self, y: np.ndarray | float) -> np.ndarray | float:
        return self.row0 + (y - self.y0) / (self.y1 - self.y0) * (self.row1 - self.row0)

    @property
    def x_per_px(self) -> float:
        return abs((self.x1 - self.x0) / (self.col1 - self.col0))

    @property
    def y_per_px(self) -> float:
        return abs((self.y1 - self.y0) / (self.row1 - self.row0))


@dataclass
class Reading:
    id: str
    target: str
    source: str
    quantity: str
    conditions: str
    value: float
    unit: str
    atol: float
    basis: str
    note: str = ""


@dataclass
class Report:
    readings: list[Reading] = field(default_factory=list)
    log: list[str] = field(default_factory=list)

    def say(self, text: str) -> None:
        print(text)
        self.log.append(text)


def group_centres(idx: np.ndarray) -> list[float]:
    if idx.size == 0:
        return []
    splits = np.flatnonzero(np.diff(idx) > 1) + 1
    return [float(g.mean()) for g in np.split(idx, splits)]


def components(mask: np.ndarray, min_size: int) -> np.ndarray:
    """The union of the connected components of `mask` with at least `min_size` pixels."""
    labels, count = ndimage.label(mask, structure=np.ones((3, 3)))
    if count == 0:
        return np.zeros_like(mask)
    sizes = ndimage.sum(mask, labels, index=range(1, count + 1))
    return np.isin(labels, np.flatnonzero(sizes >= min_size) + 1)


def column_centres(mask: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For each column with curve pixels: the column, the centroid row and the vertical extent."""
    cols = np.flatnonzero(mask.any(axis=0))
    rows_idx = np.arange(mask.shape[0])[:, None]
    centre = (mask[:, cols] * rows_idx).sum(axis=0) / mask[:, cols].sum(axis=0)
    top = np.argmax(mask[:, cols], axis=0)
    bottom = mask.shape[0] - 1 - np.argmax(mask[::-1, cols], axis=0)
    return cols, centre, bottom - top + 1


def crossings(x: np.ndarray, y: np.ndarray, level: float) -> list[float]:
    s = y - level
    idx = np.flatnonzero(s[:-1] * s[1:] < 0)
    return [float(x[i] + (x[i + 1] - x[i]) * (-s[i]) / (s[i + 1] - s[i])) for i in idx]


def tick_check(dark: np.ndarray, ax: Axes, x_band: tuple[int, int], x_values: list[float], y_band: tuple[int, int], y_values: list[float]) -> float:
    """Largest distance in pixels between a tick mark and where the calibration puts its value.

    `x_band` is a pair of rows crossed by the x-axis tick marks, `y_band` a pair of columns
    crossed by the y-axis tick marks.
    """
    worst = 0.0
    found_x = np.array(group_centres(np.flatnonzero(dark[x_band[0] : x_band[1], :].all(axis=0))))
    found_y = np.array(group_centres(np.flatnonzero(dark[:, y_band[0] : y_band[1]].all(axis=1))))
    for value in x_values:
        worst = max(worst, float(np.abs(found_x - ax.col(value)).min()))
    for value in y_values:
        worst = max(worst, float(np.abs(found_y - ax.row(value)).min()))
    return worst


def mark(draw: ImageDraw.ImageDraw, col: float, row: float, radius: int, colour: tuple[int, int, int]) -> None:
    draw.ellipse([col - radius, row - radius, col + radius, row + radius], outline=colour, width=max(2, radius // 4))
    draw.line([col - 2 * radius, row, col - radius, row], fill=colour, width=max(1, radius // 6))
    draw.line([col + radius, row, col + 2 * radius, row], fill=colour, width=max(1, radius // 6))
    draw.line([col, row - 2 * radius, col, row - radius], fill=colour, width=max(1, radius // 6))
    draw.line([col, row + radius, col, row + 2 * radius], fill=colour, width=max(1, radius // 6))


def shown(value: float, atol: float) -> str:
    """The value with one more decimal place than the leading digit of its tolerance."""
    decimals = max(0, 1 - math.floor(math.log10(atol)))
    return f"{value:.{decimals}f}"



READINGS_HEADER = ["id", "target", "source", "quantity", "conditions", "value", "unit", "atol", "tolerance_basis", "note"]


def write_readings(readings: list[Reading], path: Path) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(READINGS_HEADER)
        for x in readings:
            writer.writerow([x.id, x.target, x.source, x.quantity, x.conditions, shown(x.value, x.atol), x.unit, f"{x.atol:.2g}", x.basis, x.note])
