"""Read validation targets V3 and V6 of roeder2014 off Figure 3 of Roeder and Kather 2014
(Energy Procedia 51, 207-216, p. 211 = PDF page 5), from the vector graphics of the page.

    python digitise_roeder2014.py <paper.pdf> <output directory>

Needs numpy, scipy and Pillow, and poppler's `pdftoppm` for the overlay only. Writes, into the
output directory: the readings (readings.csv), an overlay image with every marker read
marked on the rendered page (overlay_figure3.png), and a log (digitisation_log.txt).

Figure 3 is drawn as vector paths, so nothing is read from pixels: the page's content stream
is decompressed and interpreted (transformation matrix, colours, paths), and every tick
mark, gridline and marker is taken from its coordinates in PDF points. The CO2 content
(filled squares) is read on the left axis (9-14 vol%), the flue-gas mass flow (open
circles, drawn as white-filled hexagons) on the right axis (200-700 kg/s); both share the
load axis.

Calibration. Each value axis is calibrated from the two horizontal frame lines, whose values
the tick labels give (9 and 14 vol% on the left, 200 and 700 kg/s on the right). The load
frame lines carry no label (they stand at 35 and 105 %), so the load axis is calibrated from
the outermost labelled tick marks, 40 and 100 %. The other tick marks, minor tick marks and
dotted gridlines are read back as a check, and the tick labels are matched to their tick
marks.

Marker centre. A square's centre is the centre of its rectangle; a hexagon's is the centre
of its bounding box. The load of each marker is the nominal load of the nearest labelled
tick; its calibrated load is logged as a check. As a further check, each connecting line
segment of a series is extended and the distance of the two marker centres it joins from
that line is logged.

Tolerance. The coordinates lie on the drawing grid of the program that made the figure:
the evenly spaced tick marks alternate between two spacings that differ by one grid step.
The step is the largest difference between the spacings of neighbouring labelled tick marks
on any axis. A reading's tolerance is two grid steps in the value, the counterpart of the two
pixels of a raster reading, fixed before any comparison with printed values.
"""

import hashlib
import re
import subprocess
import sys
import tempfile
import zlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

# Under `python -I` neither the script's directory nor PYTHONPATH is on sys.path.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from digitise_common import Axes, Reading, Report, mark, write_readings  # noqa: E402

SOURCE = "Figure 3, p. 211"
PAGE_INDEX = 4  # PDF page 5
LOADS = (40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0)  # %, the labelled load ticks
READ_LOADS = (50.0, 60.0, 70.0, 80.0, 90.0)  # %, spec 11.1 V3 and V6
CO2_LABELS = (9.0, 10.0, 11.0, 12.0, 13.0, 14.0)  # vol%, left axis
FLOW_LABELS = (200.0, 300.0, 400.0, 500.0, 600.0, 700.0)  # kg/s, right axis

# Printed in the text of p. 211 (spec 8.2 and 11.1, V1, V2, V4, V5), for the checks only.
PRINTED_CO2_FULL = 13.6  # vol% (wet), 100 % load, V1
PRINTED_CO2_40 = 10.3  # vol%, 40 % load, V2
PRINTED_FLOW_FULL = 564.7  # kg/s, 100 % load, V4
PRINTED_FLOW_RATIO_40 = 52.9  # % of the full-load flow, 40 % load, V5

RENDER_DPI = 600
PT = 72.0


# ----------------------------------------------------------------------------------------
# PDF content stream
# ----------------------------------------------------------------------------------------

def pdf_objects(data: bytes) -> dict[int, bytes]:
    return {int(m.group(1)): m.group(2) for m in re.finditer(rb"(?<![0-9])(\d+)\s+0\s+obj(.*?)endobj", data, re.S)}


def stream_bytes(body: bytes) -> bytes:
    start = re.search(rb"stream\r?\n", body)
    raw = body[start.end() : body.rindex(b"endstream")]
    head = body[: start.start()]
    if b"/Filter" in head and b"/FlateDecode" not in head:
        raise ValueError(f"unsupported stream filter: {head!r}")
    return zlib.decompress(raw) if b"/FlateDecode" in head else raw


def page_content(data: bytes, index: int) -> tuple[str, float]:
    """The decompressed content stream of page `index` (0-based) and the page height in pt."""
    objs = pdf_objects(data)
    root = next(v for v in objs.values() if re.search(rb"/Type\s*/Pages\b", v) and not re.search(rb"/Parent\s", v))
    kids = [int(k) for k in re.findall(rb"(\d+)\s+0\s+R", re.search(rb"/Kids\s*\[(.*?)\]", root, re.S).group(1))]
    page = objs[kids[index]]
    if re.search(rb"/Type\s*/Pages\b", page):
        raise ValueError("nested page tree not supported")
    contents = re.search(rb"/Contents\s*(\[.*?\]|\d+\s+0\s+R)", page, re.S).group(1)
    refs = [int(k) for k in re.findall(rb"(\d+)\s+0\s+R", contents)]
    box = [float(v) for v in re.search(rb"/MediaBox\s*\[(.*?)\]", page, re.S).group(1).split()]
    return b"\n".join(stream_bytes(objs[r]) for r in refs).decode("latin-1"), box[3] - box[1]


@dataclass
class Painted:
    op: str  # the painting operator: S, f, f*, B, ...
    subpaths: list[list[tuple[float, float]]]  # in page coordinates, pt
    stroke: tuple[float, ...]
    fill: tuple[float, ...]
    width: float  # line width in user units (the figure's matrices do not scale)

    @property
    def points(self) -> np.ndarray:
        return np.array([p for sp in self.subpaths for p in sp])


@dataclass
class Text:
    x: float  # start of the text object's line, pt
    y: float
    parts: list[str]  # the strings of one Tj or TJ, in order

    @property
    def text(self) -> str:
        return "".join(self.parts)


TOKEN = re.compile(r"\((?:\\.|[^\\)])*\)|<<|>>|\[|\]|/[^\s/\[\]()<>]+|<[0-9A-Fa-f\s]*>|[^\s/\[\]()<>]+")


def interpret(content: str) -> tuple[list[Painted], list[Text]]:
    """Painted paths and text strings of a content stream, in page coordinates.

    Only what Figure 3 uses is interpreted: q/Q, cm, w, grey/RGB/CMYK colours, m l c v y re h,
    the painting operators, and the text positioning operators. Curves keep their control points.
    """
    def mul(a: list[float], b: list[float]) -> list[float]:
        return [a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2],
                a[2] * b[1] + a[3] * b[3], a[4] * b[0] + a[5] * b[2] + b[4], a[4] * b[1] + a[5] * b[3] + b[5]]

    ctm = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0]
    stack = []
    state = {"w": 1.0, "stroke": (0.0,), "fill": (0.0,)}
    tm = tlm = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0]
    leading = 0.0
    args: list = []
    path: list[list[tuple[float, float]]] = []
    painted: list[Painted] = []
    texts: list[Text] = []

    def to_page(x: float, y: float) -> tuple[float, float]:
        return (ctm[0] * x + ctm[2] * y + ctm[4], ctm[1] * x + ctm[3] * y + ctm[5])

    def show(strings: list[str]) -> None:
        x, y = to_page(tm[4], tm[5])
        texts.append(Text(x, y, [re.sub(r"\\(.)", r"\1", s[1:-1]) for s in strings]))

    for tok in TOKEN.findall(content):
        try:
            args.append(float(tok))
            continue
        except ValueError:
            pass
        if tok[0] in "/([<]" or tok in ("<<", ">>"):
            args.append(tok)
            continue
        op, nums = tok, [a for a in args if isinstance(a, float)]
        if op == "q":
            stack.append((ctm[:], dict(state)))
        elif op == "Q":
            ctm, state = stack.pop()
        elif op == "cm":
            ctm = mul(nums[-6:], ctm)
        elif op == "w":
            state["w"] = nums[-1]
        elif op in ("G", "RG", "K"):
            state["stroke"] = tuple(nums[-{"G": 1, "RG": 3, "K": 4}[op]:])
        elif op in ("g", "rg", "k"):
            state["fill"] = tuple(nums[-{"g": 1, "rg": 3, "k": 4}[op]:])
        elif op in ("sc", "scn"):
            state["fill"] = tuple(nums)
        elif op in ("SC", "SCN"):
            state["stroke"] = tuple(nums)
        elif op == "m":
            path.append([to_page(*nums[-2:])])
        elif op == "l":
            path[-1].append(to_page(*nums[-2:]))
        elif op == "c":
            path[-1].extend([to_page(*nums[-6:-4]), to_page(*nums[-4:-2]), to_page(*nums[-2:])])
        elif op in ("v", "y"):
            path[-1].extend([to_page(*nums[-4:-2]), to_page(*nums[-2:])])
        elif op == "re":
            x, y, w, h = nums[-4:]
            path.append([to_page(x, y), to_page(x + w, y), to_page(x + w, y + h), to_page(x, y + h), to_page(x, y)])
        elif op in ("S", "s", "f", "F", "f*", "B", "B*", "b", "b*"):
            painted.append(Painted(op, path, state["stroke"], state["fill"], state["w"]))
            path = []
        elif op == "n":
            path = []
        elif op == "BT":
            tm = tlm = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        elif op == "Tm":
            tm = tlm = nums[-6:]
        elif op in ("Td", "TD"):
            tx, ty = nums[-2:]
            if op == "TD":
                leading = -ty
            tm = tlm = [tlm[0], tlm[1], tlm[2], tlm[3], tlm[4] + tx * tlm[0] + ty * tlm[2], tlm[5] + tx * tlm[1] + ty * tlm[3]]
        elif op == "TL":
            leading = nums[-1]
        elif op == "T*":
            tm = tlm = [tlm[0], tlm[1], tlm[2], tlm[3], tlm[4] - leading * tlm[2], tlm[5] - leading * tlm[3]]
        elif op == "Tj":
            show([a for a in args if isinstance(a, str) and a.startswith("(")][-1:])
        elif op == "TJ":
            show([a for a in args if isinstance(a, str) and a.startswith("(")])
        args = []
    return painted, texts


# ----------------------------------------------------------------------------------------
# Figure 3
# ----------------------------------------------------------------------------------------

def segments(painted: list[Painted]) -> list[tuple[Painted, np.ndarray]]:
    """Stroked two-point segments, each with its end points."""
    return [(p, p.points) for p in painted if p.op == "S" and len(p.subpaths) == 1 and len(p.subpaths[0]) == 2]


def black(colour: tuple[float, ...]) -> bool:
    return colour in ((0.0,), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 1.0))


def white(colour: tuple[float, ...]) -> bool:
    return colour in ((1.0,), (1.0, 1.0, 1.0), (0.0, 0.0, 0.0, 0.0))


def frame(painted: list[Painted], page_width: float) -> tuple[float, float, float, float]:
    """Bottom, top, left and right frame lines of the right-hand figure on the page."""
    horizontal, vertical = [], []
    for p, pts in segments(painted):
        if not black(p.stroke) or pts[:, 0].min() < page_width / 2:
            continue
        dx, dy = np.ptp(pts[:, 0]), np.ptp(pts[:, 1])
        if dy == 0 and dx > 100:
            horizontal.append(float(pts[0, 1]))
        elif dx == 0 and dy > 100:
            vertical.append(float(pts[0, 0]))
    # An axis line drawn twice (with the axis and again with its tick marks) counts once.
    horizontal = [float(np.mean(g)) for g in np.split(np.sort(horizontal), np.flatnonzero(np.diff(np.sort(horizontal)) > 0.01) + 1)]
    vertical = [float(np.mean(g)) for g in np.split(np.sort(vertical), np.flatnonzero(np.diff(np.sort(vertical)) > 0.01) + 1)]
    if len(horizontal) != 2 or len(vertical) != 2:
        raise ValueError(f"expected 2 horizontal and 2 vertical frame lines, found {horizontal} and {vertical}")
    return min(horizontal), max(horizontal), min(vertical), max(vertical)


def ticks(painted: list[Painted], bottom: float, top: float, left: float, right: float) -> dict[str, list[tuple[float, float]]]:
    """Tick marks as (position, length): below the bottom frame line, left of the left one, inside the right one."""
    found: dict[str, list[tuple[float, float]]] = {"x": [], "left": [], "right": []}
    eps = 0.01
    for p, pts in segments(painted):
        if not black(p.stroke):
            continue
        dx, dy = np.ptp(pts[:, 0]), np.ptp(pts[:, 1])
        if dx == 0 and 0 < dy < 5 and abs(pts[:, 1].max() - bottom) < eps and left - eps <= pts[0, 0] <= right + eps:
            found["x"].append((float(pts[0, 0]), float(dy)))
        elif dy == 0 and 0 < dx < 5 and abs(pts[:, 0].max() - left) < eps and bottom - eps <= pts[0, 1] <= top + eps:
            found["left"].append((float(pts[0, 1]), float(dx)))
        elif dy == 0 and 0 < dx < 5 and abs(pts[:, 0].max() - right) < eps and bottom - eps <= pts[0, 1] <= top + eps:
            found["right"].append((float(pts[0, 1]), float(dx)))
    return {k: sorted(v) for k, v in found.items()}


def gridlines(painted: list[Painted], bottom: float, top: float, left: float, right: float) -> tuple[list[float], list[float]]:
    """Positions of the dotted gridlines: columns of the vertical ones, rows of the horizontal ones."""
    cols, rows = {}, {}
    for p, pts in segments(painted):
        if black(p.stroke) or not (left < pts[:, 0].min() and pts[:, 0].max() < right and bottom < pts[:, 1].min() and pts[:, 1].max() < top):
            continue
        dx, dy = np.ptp(pts[:, 0]), np.ptp(pts[:, 1])
        if dx == 0:
            cols.setdefault(round(float(pts[0, 0]), 3), []).append(dy)
        elif dy == 0:
            rows.setdefault(round(float(pts[0, 1]), 3), []).append(dx)
    # A gridline is many dashes at one position; a stray segment is not one.
    return sorted(c for c, d in cols.items() if len(d) > 20), sorted(r for r, d in rows.items() if len(d) > 20)


def inside(texts: list[Text], box: tuple[float, float, float, float]) -> list[Text]:
    """The non-blank text objects that start inside `box` (x0, x1, y0, y1)."""
    return [t for t in texts if box[0] <= t.x <= box[1] and box[2] <= t.y <= box[3] and t.text.strip()]


def labels_by_row(texts: list[Text], rows: list[float]) -> list[str]:
    """For each tick row, the text whose vertical extent (baseline to cap height) contains it."""
    out = []
    for row in rows:
        hit = [t.text.strip() for t in texts if t.y <= row <= t.y + 4.0]
        out.append(hit[0] if len(hit) == 1 else f"<{len(hit)} labels>")
    return out


@dataclass
class Marker:
    series: str
    x: float
    y: float
    width: float
    height: float


def markers(painted: list[Painted], bottom: float, top: float, left: float, right: float) -> tuple[list[Marker], tuple[float, float, float, float]]:
    """Data markers inside the frame: filled black squares and white-filled hexagons, legend excluded."""
    legend = None
    for p in painted:
        pts = p.points
        if p.op == "f" and white(p.fill) and len(p.subpaths) == 1 and len(pts) == 5 and np.ptp(pts[:, 0]) > 30:
            if left < pts[:, 0].min() and pts[:, 0].max() < right and bottom < pts[:, 1].min() and pts[:, 1].max() < top:
                legend = (float(pts[:, 0].min()), float(pts[:, 0].max()), float(pts[:, 1].min()), float(pts[:, 1].max()))
    if legend is None:
        raise ValueError("legend box not found")
    found = []
    for p in painted:
        pts = p.points
        if len(p.subpaths) != 1 or p.op not in ("f", "f*"):
            continue
        x0, x1, y0, y1 = pts[:, 0].min(), pts[:, 0].max(), pts[:, 1].min(), pts[:, 1].max()
        if not (left < x0 and x1 < right and bottom < y0 and y1 < top) or (legend[0] <= x0 and x1 <= legend[1] and legend[2] <= y0 and y1 <= legend[3]):
            continue
        if p.op == "f" and black(p.fill) and len(pts) == 5 and x1 - x0 < 5:
            series = "CO2 content"
        elif p.op == "f*" and white(p.fill) and len(pts) == 7 and x1 - x0 < 5:
            series = "flue gas mass flow"
        else:
            continue
        found.append(Marker(series, float((x0 + x1) / 2), float((y0 + y1) / 2), float(x1 - x0), float(y1 - y0)))
    return found, legend


def line_check(painted: list[Painted], series: list[Marker], legend: tuple[float, float, float, float]) -> tuple[float, int]:
    """Largest distance (pt) of a marker centre from the extension of a connecting segment that ends near it, and the number of segments."""
    worst, count = 0.0, 0
    for p, pts in segments(painted):
        if not black(p.stroke) or p.width > 0.2:
            continue
        a, b = pts
        if legend[0] <= min(a[0], b[0]) and max(a[0], b[0]) <= legend[1] and legend[2] <= min(a[1], b[1]) and max(a[1], b[1]) <= legend[3]:
            continue
        ends = []
        for end in (a, b):
            near = min(series, key=lambda m: np.hypot(m.x - end[0], m.y - end[1]))
            ends.append((near, float(np.hypot(near.x - end[0], near.y - end[1]))))
        if any(d > 2.5 for _, d in ends) or ends[0][0] is ends[1][0]:
            continue  # not a segment of this series
        d = b - a
        count += 1
        for m, _ in ends:
            dist = abs(d[0] * (m.y - a[1]) - d[1] * (m.x - a[0])) / float(np.hypot(*d))
            worst = max(worst, dist)
    return worst, count


def figure3(content: str, page_height: float, page_width: float, report: Report) -> tuple[list[tuple[str, Marker, float, float]], float, float]:
    painted, texts = interpret(content)
    bottom, top, left, right = frame(painted, page_width)
    report.say(f"Figure 3: vector graphics, {len(painted)} painted paths on the page; frame lines at y = {bottom:.3f} and {top:.3f} pt, "
               f"x = {left:.3f} and {right:.3f} pt")

    tk = ticks(painted, bottom, top, left, right)
    major_len = {k: max(length for _, length in v) for k, v in tk.items()}
    major = {k: [pos for pos, length in v if abs(length - major_len[k]) < 0.01] for k, v in tk.items()}
    minor = {k: [pos for pos, length in v if abs(length - major_len[k]) >= 0.01] for k, v in tk.items()}
    x_major = [c for c in major["x"] if left + 0.01 < c < right - 0.01]  # the frame corners carry ticks too
    if len(x_major) != len(LOADS) or len(major["left"]) != len(CO2_LABELS) or len(major["right"]) != len(FLOW_LABELS):
        raise ValueError(f"unexpected major tick counts: {len(x_major)}, {len(major['left'])}, {len(major['right'])}")

    # The load labels are one TJ string, so they are matched by order: one label per major tick,
    # left to right, starting within one label width left of the first tick.
    below = inside(texts, (left - 5, right + 5, bottom - 15, bottom - 2))
    if len(below) != 1 or not 0 < x_major[0] - below[0].x < 5:
        raise ValueError(f"expected one string of load labels starting left of the first tick, found {[(t.x, t.text) for t in below]}")
    lab_x = [s.strip() for s in below[0].parts]
    lab_l = labels_by_row(inside(texts, (left - 15, left - 2, bottom - 5, top + 5)), major["left"])
    lab_r = labels_by_row(inside(texts, (right + 1, right + 15, bottom - 5, top + 5)), major["right"])
    for name, got, want in (("load", lab_x, LOADS), ("left", lab_l, CO2_LABELS), ("right", lab_r, FLOW_LABELS)):
        if [float(s) for s in got] != list(want):
            raise ValueError(f"{name} tick labels {got} do not match {want}")
    report.say(f"   tick labels next to the major tick marks: load {lab_x}, left {lab_l}, right {lab_r}")
    for name, rows in (("left", major["left"]), ("right", major["right"])):
        if abs(rows[0] - bottom) > 0.01 or abs(rows[-1] - top) > 0.01:
            raise ValueError(f"{name} end ticks {rows[0]}, {rows[-1]} are not at the frame lines {bottom}, {top}")

    # Value axes from the frame lines (labelled 9/14 vol% and 200/700 kg/s); load from the 40 and 100 % ticks.
    co2 = Axes(x_major[0], x_major[-1], LOADS[0], LOADS[-1], bottom, top, CO2_LABELS[0], CO2_LABELS[-1])
    flow = Axes(x_major[0], x_major[-1], LOADS[0], LOADS[-1], bottom, top, FLOW_LABELS[0], FLOW_LABELS[-1])

    spacings = {"load": np.diff(x_major), "left": np.diff(major["left"]), "right": np.diff(major["right"])}
    step = max(float(np.ptp(s)) for s in spacings.values())
    for name, s in spacings.items():
        report.say(f"   {name} axis: labelled tick spacings {[round(float(v), 3) for v in s]} pt (range {np.ptp(s):.3f} pt)")
    report.say(f"   drawing grid step: {step:.3f} pt (largest range of the labelled tick spacings)")

    def worst(values: list[float], expected: list[float]) -> float:
        return max(min(abs(v - e) for v in values) for e in expected)

    x_minor_expected = [float(co2.col(v)) for v in np.arange(35.0, 105.1, 10.0)]
    dev = {
        "load major": worst(x_major, [float(co2.col(v)) for v in LOADS]),
        "load minor": worst(minor["x"], x_minor_expected),
        "left major": worst(major["left"], [float(co2.row(v)) for v in CO2_LABELS]),
        "left minor": worst(minor["left"], [float(co2.row(v)) for v in np.arange(9.5, 14.0, 1.0)]),
        "right major": worst(major["right"], [float(flow.row(v)) for v in FLOW_LABELS]),
        "right minor": worst(minor["right"], [float(flow.row(v)) for v in np.arange(250.0, 700.0, 100.0)]),
    }
    grid_cols, grid_rows = gridlines(painted, bottom, top, left, right)
    dev["vertical gridlines"] = worst(grid_cols, [float(co2.col(v)) for v in LOADS])
    dev["horizontal gridlines"] = worst(grid_rows, [float(co2.row(v)) for v in CO2_LABELS[1:-1]])
    report.say(f"   calibration: load {co2.x_per_px:.6g} %/pt, CO2 {co2.y_per_px:.6g} vol%/pt, flow {flow.y_per_px:.6g} (kg/s)/pt")
    report.say(f"   check, largest distance from the calibration (pt): " + ", ".join(f"{k} {v:.3f}" for k, v in dev.items())
               + f"; minor ticks {len(minor['x'])} load, {len(minor['left'])} left, {len(minor['right'])} right; "
               f"gridlines {len(grid_cols)} vertical, {len(grid_rows)} horizontal")

    found, legend = markers(painted, bottom, top, left, right)
    atol = {"CO2 content": 2 * step * co2.y_per_px, "flue gas mass flow": 2 * step * flow.y_per_px}
    report.say(f"   tolerance fixed before any comparison: 2 grid steps = {2 * step:.3f} pt = {atol['CO2 content']:.4f} vol% (CO2) "
               f"and {atol['flue gas mass flow']:.3f} kg/s (flow)")
    by_load = []
    for series, ax in (("CO2 content", co2), ("flue gas mass flow", flow)):
        ms = sorted((m for m in found if m.series == series), key=lambda m: m.x)
        if len(ms) != len(LOADS):
            raise ValueError(f"{series}: expected {len(LOADS)} markers, found {len(ms)}")
        line_worst, line_count = line_check(painted, ms, legend)
        report.say(f"   {series}: {len(ms)} markers, sizes {min(m.width for m in ms):.3f}-{max(m.width for m in ms):.3f} pt wide, "
                   f"{min(m.height for m in ms):.3f}-{max(m.height for m in ms):.3f} pt high; its {line_count} connecting segments, extended, "
                   f"pass within {line_worst:.3f} pt of the marker centres they join")
        for load, m in zip(LOADS, ms):
            off = m.x - float(ax.col(load))
            if abs(off) > 2 * step:
                raise ValueError(f"{series} marker at x = {m.x:.3f} pt is {off:+.3f} pt from the {load:g} % tick")
            value = float(ax.y(m.y))
            by_load.append((series, m, load, value))
            report.say(f"      load {load:5.1f} %: centre x {m.x:.3f} pt ({off:+.3f} pt from the tick, calibrated load {float(ax.x(m.x)):.3f} %), "
                       f"y {m.y:.4f} pt -> {value:.4f} {'vol%' if series == 'CO2 content' else 'kg/s'}")
    return by_load, atol["CO2 content"], atol["flue gas mass flow"]


def checks(by_load: list[tuple[str, Marker, float, float]], atol_co2: float, atol_flow: float, report: Report) -> None:
    value = {(s, load): v for s, _, load, v in by_load}
    report.say("Checks against the values printed on p. 211 (not readings):")
    for load, printed, target in ((100.0, PRINTED_CO2_FULL, "V1"), (40.0, PRINTED_CO2_40, "V2")):
        read = value["CO2 content", load]
        report.say(f"   CO2 content at {load:g} % load: read {read:.4f} +/- {atol_co2:.4f} vol%, {target} prints {printed} vol%; "
                   f"difference {read - printed:+.4f} vol% ({(read - printed) / atol_co2:+.1f} tolerances); half the last printed digit is 0.05 vol%")
    read_full = value["flue gas mass flow", 100.0]
    read_40 = value["flue gas mass flow", 40.0]
    report.say(f"   flue-gas mass flow at 100 % load: read {read_full:.3f} +/- {atol_flow:.3f} kg/s, V4 prints {PRINTED_FLOW_FULL} kg/s; "
               f"difference {read_full - PRINTED_FLOW_FULL:+.3f} kg/s ({(read_full - PRINTED_FLOW_FULL) / atol_flow:+.1f} tolerances); "
               f"half the last printed digit is 0.05 kg/s")
    expected_40 = PRINTED_FLOW_RATIO_40 / 100 * PRINTED_FLOW_FULL
    report.say(f"   flue-gas mass flow at 40 % load: read {read_40:.3f} +/- {atol_flow:.3f} kg/s; V5 x V4 = {PRINTED_FLOW_RATIO_40} % of "
               f"{PRINTED_FLOW_FULL} kg/s = {expected_40:.3f} kg/s; difference {read_40 - expected_40:+.3f} kg/s "
               f"({(read_40 - expected_40) / atol_flow:+.1f} tolerances); half the last printed digit of V5 is "
               f"{0.0005 * PRINTED_FLOW_FULL:.3f} kg/s")
    report.say(f"   ratio of the read flows, 40 % to 100 % load: {100 * read_40 / read_full:.3f} %; V5 prints {PRINTED_FLOW_RATIO_40} %")


def render_overlay(pdf: Path, by_load: list[tuple[str, Marker, float, float]], page_height: float, out_dir: Path) -> None:
    with tempfile.TemporaryDirectory() as work:
        subprocess.run(["pdftoppm", "-f", str(PAGE_INDEX + 1), "-l", str(PAGE_INDEX + 1), "-r", str(RENDER_DPI), "-png",
                        str(pdf), str(Path(work) / "page")], check=True)
        image = Image.open(next(Path(work).glob("page*.png"))).convert("RGB")
    scale = RENDER_DPI / PT
    draw = ImageDraw.Draw(image)
    xs = [m.x for _, m, _, _ in by_load]
    ys = [m.y for _, m, _, _ in by_load]
    for series, m, load, _ in by_load:
        colour = (255, 0, 255) if load in READ_LOADS else (0, 190, 0)
        mark(draw, m.x * scale, (page_height - m.y) * scale, 12 if series == "CO2 content" else 16, colour)
    crop = (int((min(xs) - 25) * scale), int((page_height - max(ys) - 20) * scale),
            int((max(xs) + 30) * scale), int((page_height - min(ys) + 30) * scale))
    image.crop(crop).save(out_dir / "overlay_figure3.png")


def main(pdf: str, out: str) -> None:
    out_dir = Path(out)
    out_dir.mkdir(parents=True, exist_ok=True)
    report = Report()
    data = Path(pdf).read_bytes()
    report.say(f"PDF: {Path(pdf).name}, SHA-256 {hashlib.sha256(data).hexdigest()}")
    content, page_height = page_content(data, PAGE_INDEX)
    page_width = float(re.search(rb"/MediaBox\s*\[\s*[\d.]+\s+[\d.]+\s+([\d.]+)", data).group(1))
    by_load, atol_co2, atol_flow = figure3(content, page_height, page_width, report)
    checks(by_load, atol_co2, atol_flow, report)

    for series, _, load, value in by_load:
        if load not in READ_LOADS:
            continue
        if series == "CO2 content":
            report.readings.append(Reading(
                id=f"v3-co2-load{load:03.0f}", target="V3", source=SOURCE,
                quantity="CO2 content of the flue gas y_CO2, filled squares, left axis",
                conditions=f"conventional plant (no PCC), steady state; load = {load / 100:.2f}",
                value=value / 100, unit="mol/mol", atol=atol_co2 / 100,
                basis=f"digitisation: 2 drawing-grid steps in the value ({atol_co2:.4f} vol%); marker centre from the vector path",
                note="vol% read on the left axis, converted to a mole fraction (assumption 1); wet basis (U1)"))
        else:
            report.readings.append(Reading(
                id=f"v6-flow-load{load:03.0f}", target="V6", source=SOURCE,
                quantity="flue-gas mass flow m_dot_flue_gas, open circles, right axis",
                conditions=f"conventional plant (no PCC), steady state; load = {load / 100:.2f}",
                value=value, unit="kg/s", atol=atol_flow,
                basis=f"digitisation: 2 drawing-grid steps in the value ({atol_flow:.3f} kg/s); marker centre from the vector path",
                note="wet total mass flow (U3); location in the flue-gas path as U2"))
    report.say(f"{len(report.readings)} readings; no marker covered (vector paths are read whole)")
    render_overlay(Path(pdf), by_load, page_height, out_dir)
    write_readings(report.readings, out_dir / "readings.csv")
    (out_dir / "digitisation_log.txt").write_text("\n".join(report.log) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
