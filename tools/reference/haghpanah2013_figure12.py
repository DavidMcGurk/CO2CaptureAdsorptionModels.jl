"""Figure 12 of Haghpanah et al. 2013 (V11): the reader used by digitise_haghpanah2013.py.

Read validation target V11 off Figure 12 of Haghpanah et al. 2013 (Ind. Eng. Chem. Res.
52, 4249-4265): the productivity of the minimum-energy point of each of the five Pareto
curves, from the image embedded on PDF page 13.
Its readings go to readings.csv and its overlay to overlay_figure12.png.

The axes are calibrated from the frame lines, whose values the corner tick labels give
(productivity 0.3 and 4.3, energy 100 and 600); the inner tick marks are read back as a check.
The minimum-energy point of a series is its leftmost marker. Markers of one series overlap,
so the leftmost marker is located from its own outline: the legend marker of the same series
is the template, and its left and bottom outline is fitted to the outline of the leftmost
marker. The data point of a legend marker is the common legend anchor (one column for all
entries, evenly spaced rows), measured on the markers that are symmetric about it. The
tolerance is 2 px in productivity, fixed before any comparison with printed values. Energies
are compared with Table 6 and the 0.02 bar productivity with the printed 0.49 (V8) in the
log only.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

from digitise_common import Axes, Reading, Report, components, group_centres, mark, tick_check, write_readings


# P_L in bar -> (fill colour, marker), legend entries top to bottom.
SERIES = {
    "0.1": ((255, 0, 0), "diamond"),
    "0.07": ((0, 153, 0), "left-pointing triangle"),
    "0.05": ((0, 50, 204), "down-pointing triangle"),
    "0.03": ((255, 0, 204), "square"),
    "0.02": ((153, 0, 0), "right triangle"),
}
SYMMETRIC_X = ("0.1", "0.05", "0.03")  # markers whose x-centroid is their centre
SYMMETRIC_Y = ("0.1", "0.07", "0.03")  # markers whose y-centroid is their centre
LEGEND_WINDOW = (345, 492, 690, 725)  # rows, columns holding only the five legend markers

TABLE6_ENERGY = {"0.02": 148.96, "0.03": 201.50, "0.05": 298.92, "0.07": 388.68, "0.1": 499.65}  # kWh/t, Table 6 (V7)
V8_PRODUCTIVITY = 0.49  # mol/(m3 s), printed for the 0.02 bar minimum-energy point (V8)

WINDOW = 3  # px of antialiasing summed into one outline position
TRUNCATE = 1.0  # px: an outline point further outside the template is taken to belong to a neighbour


def coverage(rgb: np.ndarray, colour: tuple[int, int, int]) -> np.ndarray:
    """Fraction of each pixel covered by `colour` on white; 0 where the pixel is another colour."""
    v = 255.0 - rgb.astype(float)
    d = 255.0 - np.array(colour, dtype=float)
    a = v @ d / (d @ d)
    residual = np.linalg.norm(v - a[..., None] * d, axis=-1)
    a = np.clip(a, 0.0, 1.0)
    a[residual > 40.0] = 0.0
    return a


def edge(seg: np.ndarray) -> float | None:
    """Sub-pixel position, in pixel units along `seg`, of the first edge met scanning from index 0.

    Area-conserving: the first pixel with coverage >= 0.5 at index k gives k + 0.5 minus the
    coverage summed over it and the WINDOW pixels before it. NaN marks a masked pixel; the
    edge is unknown (None) when the window or the next pixel is masked, and absent when no
    pixel is covered (returns NaN).
    """
    hit = np.flatnonzero(seg >= 0.5)
    if hit.size == 0:
        return float("nan") if not np.isnan(seg).any() else None
    k = int(hit[0])
    w = seg[max(k - WINDOW, 0) : k + 2]
    if np.isnan(w).any():
        return None
    return k + 0.5 - float(seg[max(k - WINDOW, 0) : k + 1].sum())


@dataclass(frozen=True)
class Outline:
    """Left outline per row and bottom outline per column, in image pixel coordinates.

    NaN: the row or column holds no ink. Masked rows and columns are left out.
    """

    left: dict[int, float]
    bottom: dict[int, float]


def outline(a: np.ndarray, r0: int, r1: int, c0: int, c1: int) -> Outline:
    left = {}
    for r in range(r0, r1):
        e = edge(a[r, c0:c1])
        if e is not None:
            left[r] = c0 + e if not np.isnan(e) else float("nan")
    bottom = {}
    for c in range(c0, c1):
        e = edge(a[r1 - 1 : r0 - 1 if r0 > 0 else None : -1, c])
        if e is not None:
            bottom[c] = (r1 - 1) - e if not np.isnan(e) else float("nan")
    return Outline(left, bottom)


def centroid(a: np.ndarray) -> tuple[float, float]:
    rows, cols = np.indices(a.shape)
    return float((a * cols).sum() / a.sum()), float((a * rows).sum() / a.sum())


@dataclass(frozen=True)
class Template:
    """A legend marker: its coverage, outline, and the anchor (data point) it is drawn at."""

    window: tuple[int, int, int, int]
    a: np.ndarray
    outline: Outline
    anchor_col: float
    anchor_row: float


def fit(obs: Outline, tpl: Template, dx0: float, dy0: float) -> tuple[float, float, dict[str, float]]:
    """Shift (dx, dy) that carries the template's outline onto the observed one.

    Residuals are observed minus template outline. An observed left outline further left, or
    an observed bottom outline further down, than the template may belong to an overlapping
    neighbour of the same series, so on that side the squared residual is truncated at
    TRUNCATE**2; on the other side it is not, since the marker's own ink cannot be missing.
    A row or column inside the template where the observation holds no ink costs TRUNCATE**2.
    """
    tl = np.array(sorted((r, e) for r, e in tpl.outline.left.items() if not np.isnan(e)))
    tb = np.array(sorted((c, e) for c, e in tpl.outline.bottom.items() if not np.isnan(e)))
    ol = np.array(sorted(obs.left.items()))
    ob = np.array(sorted(obs.bottom.items()))

    def residuals(dx: float, dy: float) -> tuple[np.ndarray, np.ndarray, int]:
        t = ol[:, 0] - dy
        inl = (t >= tl[0, 0]) & (t <= tl[-1, 0])
        rl = ol[inl, 1] - (np.interp(t[inl], tl[:, 0], tl[:, 1]) + dx)
        s = ob[:, 0] - dx
        inb = (s >= tb[0, 0]) & (s <= tb[-1, 0])
        rb = ob[inb, 1] - (np.interp(s[inb], tb[:, 0], tb[:, 1]) + dy)
        # Inner template rows/columns (one away from the ends) with no observed ink.
        inner_l = (t >= tl[0, 0] + 1) & (t <= tl[-1, 0] - 1)
        inner_b = (s >= tb[0, 0] + 1) & (s <= tb[-1, 0] - 1)
        empty = int((inner_l & np.isnan(ol[:, 1])).sum() + (inner_b & np.isnan(ob[:, 1])).sum())
        return rl[~np.isnan(rl)], rb[~np.isnan(rb)], empty

    def cost(dx: float, dy: float) -> float:
        rl, rb, empty = residuals(dx, dy)
        ll = np.where(rl < 0, np.minimum(rl**2, TRUNCATE**2), rl**2)
        lb = np.where(rb > 0, np.minimum(rb**2, TRUNCATE**2), rb**2)
        n = rl.size + rb.size + empty
        return float((ll.sum() + lb.sum() + empty * TRUNCATE**2) / n) if n else np.inf

    best = (dx0, dy0)
    for half, step in ((4.0, 0.25), (0.5, 0.02)):
        grid = np.arange(-half, half + step / 2, step)
        scores = [(cost(best[0] + i, best[1] + j), best[0] + i, best[1] + j) for i in grid for j in grid]
        _, bx, by = min(scores)
        best = (bx, by)
    rl, rb, empty = residuals(*best)
    own_l, own_b = rl[rl >= -TRUNCATE], rb[rb <= TRUNCATE]
    own = np.concatenate([own_l, own_b])
    stats = {
        "left_used": own_l.size, "left_neighbour": rl.size - own_l.size,
        "bottom_used": own_b.size, "bottom_neighbour": rb.size - own_b.size, "empty": empty,
        "rms": float(np.sqrt((own**2).mean())), "max": float(np.abs(own).max()),
    }
    return best[0], best[1], stats


def legend_templates(rgb: np.ndarray, report: Report) -> dict[str, Template]:
    r0, r1, c0, c1 = LEGEND_WINDOW
    found = {}
    for p, (colour, _) in SERIES.items():
        a = coverage(rgb, colour)
        win = a[r0:r1, c0:c1]
        if win[0].any() or win[-1].any() or win[:, 0].any() or win[:, -1].any():
            raise ValueError(f"legend window cuts ink of the {p} bar colour")
        labels, count = ndimage.label(win >= 0.5, structure=np.ones((3, 3)))
        if count != 1:
            raise ValueError(f"{count} components of the {p} bar colour in the legend window, expected 1")
        sl = ndimage.find_objects(labels)[0]
        box = (r0 + sl[0].start - 3, r0 + sl[0].stop + 3, c0 + sl[1].start - 3, c0 + sl[1].stop + 3)
        found[p] = (box, a[box[0] : box[1], box[2] : box[3]].copy())
    entries = list(SERIES)
    cx = {p: centroid(found[p][1])[0] + found[p][0][2] for p in entries}
    cy = {p: centroid(found[p][1])[1] + found[p][0][0] for p in entries}
    anchor_col = float(np.mean([cx[p] for p in SYMMETRIC_X]))
    idx = np.array([entries.index(p) for p in SYMMETRIC_Y], dtype=float)
    k, row0 = np.polyfit(idx, [cy[p] for p in SYMMETRIC_Y], 1)
    report.say(f"   legend anchor column {anchor_col:.2f} (x-centroids of the {', '.join(m for m in (SERIES[p][1] for p in SYMMETRIC_X))}: "
               + ", ".join(f"{cx[p]:.2f}" for p in SYMMETRIC_X) + ")")
    report.say(f"   legend anchor rows {row0:.2f} + {k:.3f} n (y-centroids of the {', '.join(SERIES[p][1] for p in SYMMETRIC_Y)} "
               + "off the line by " + ", ".join(f"{cy[p] - (row0 + k * entries.index(p)):+.2f}" for p in SYMMETRIC_Y) + " px)")
    templates = {}
    for n, p in enumerate(entries):
        box, a = found[p]
        ar = float(row0 + k * n)
        templates[p] = Template(box, a, outline(a, 0, a.shape[0], 0, a.shape[1]), anchor_col - box[2], ar - box[0])
        report.say(f"   legend {p} bar ({SERIES[p][1]}): anchor minus coverage centroid {anchor_col - cx[p]:+.2f} px in x, {ar - cy[p]:+.2f} px in y; "
                   f"{a[a >= 0.5].size} px at coverage >= 0.5")
    return templates


def figure12(image: Image.Image, out_dir: Path, report: Report) -> list[dict[str, str]]:
    rgb = np.array(image.convert("RGB"))
    height, width = rgb.shape[:2]
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    dark = (r + g + b) < 270

    cols = group_centres(np.flatnonzero(dark.sum(axis=0) > 0.6 * height))
    rows = group_centres(np.flatnonzero(dark.sum(axis=1) > 0.6 * width))
    if len(cols) != 2 or len(rows) != 2:
        raise ValueError(f"frame lines: columns {cols}, rows {rows}")
    left, right, top, bottom = cols[0], cols[1], rows[0], rows[1]
    ax = Axes(left, right, 0.3, 4.3, bottom, top, 100.0, 600.0)
    x_band, y_band = (int(bottom) + 3, int(bottom) + 12), (int(left) - 12, int(left) - 2)
    worst = tick_check(dark, ax, x_band, [1.3, 2.3, 3.3], y_band, [200.0, 300.0, 400.0, 500.0])
    report.say(f"Figure 12: frame at columns {left:.1f}, {right:.1f} (productivity 0.3, 4.3) and rows {bottom:.1f}, {top:.1f} (energy 100, 600 kWh/t)")
    report.say(f"   {ax.x_per_px:.6f} mol/(m3 s) per px, {ax.y_per_px:.4f} kWh/t per px; ticks 1.3, 2.3, 3.3 and 200-500 within {worst:.2f} px of the calibration")

    report.say("Figure 12, legend markers as templates:")
    templates = legend_templates(rgb, report)

    interior = np.zeros((height, width), dtype=bool)
    interior[int(top) + 3 : int(bottom) - 2, int(left) + 3 : int(right) - 2] = True
    lr0, lr1, lc0, lc1 = LEGEND_WINDOW
    interior[lr0:lr1, lc0:lc1] = False
    # The dotted "VSA" box and its label are the only black ink inside the frame outside the
    # legend; masked with a 2 px margin that takes in their antialiased edges.
    black = (rgb < 70).all(axis=-1) & interior
    _, n_black = ndimage.label(black, structure=np.ones((3, 3)))
    masked = ndimage.binary_dilation(black, iterations=2)
    report.say(f"   masked: {n_black} black components inside the frame (dots of the VSA box and its label), dilated by 2 px, {masked.sum()} px")

    overlay_scale = 4
    overlay = image.convert("RGB").resize((width * overlay_scale, height * overlay_scale), Image.NEAREST)
    draw = ImageDraw.Draw(overlay)
    cyan, orange = (0, 200, 230), (255, 140, 0)
    for rr, cc in zip(*np.nonzero(black)):
        draw.rectangle([cc * overlay_scale, rr * overlay_scale, cc * overlay_scale + overlay_scale - 1, rr * overlay_scale + overlay_scale - 1], fill=orange)

    hidden = []
    report.say("Figure 12, leftmost marker of each series:")
    for p, (colour, shape) in SERIES.items():
        tpl = templates[p]
        a = coverage(rgb, colour)
        ink = components((a >= 0.5) & interior, 20)
        labels, _ = ndimage.label(ink, structure=np.ones((3, 3)))
        ink_cols = np.flatnonzero(ink.any(axis=0))
        first = labels[:, ink_cols[0]][labels[:, ink_cols[0]] > 0][0]
        comp = labels == first
        sl = ndimage.find_objects(comp.astype(int))[0]
        region = ndimage.binary_dilation(comp, iterations=2)
        obs_a = np.where(region, a, 0.0)
        obs_a[masked] = np.nan
        th, tw = tpl.a.shape
        # The observed outline is taken over the template's extent from the component's left end.
        r0, r1 = sl[0].start - 4, sl[0].stop + 4
        c0, c1 = sl[1].start - 4, sl[1].start + tw + 4
        obs = outline(obs_a, r0, r1, c0, c1)
        masked_rows = sum(1 for rr in range(r0, r1) if rr not in obs.left)
        masked_cols = sum(1 for cc in range(c0, c1) if cc not in obs.bottom)

        def extreme(o: Outline) -> tuple[float, float]:
            vals = {k: v for k, v in o.left.items() if not np.isnan(v)}
            m = min(vals.values())
            return m, float(np.mean([k for k, v in vals.items() if v <= m + 0.5]))

        oe, orow = extreme(obs)
        te, trow = extreme(tpl.outline)
        dx0, dy0 = oe - te, orow - trow
        dx, dy, st = fit(obs, tpl, dx0, dy0)
        # The template outline is in the template's own pixel frame, so (dx, dy) carries it into the image.
        col = tpl.anchor_col + dx
        row = tpl.anchor_row + dy
        simple = tpl.anchor_col + dx0
        x, y = float(ax.x(col)), float(ax.y(row))
        report.say(f"   {p} bar ({shape}): component of {comp.sum()} px from column {sl[1].start}; outline rows used {st['left_used']} "
                   f"(neighbour {st['left_neighbour']}), columns used {st['bottom_used']} (neighbour {st['bottom_neighbour']}), "
                   f"empty {st['empty']}; rows of the window with the outline masked {masked_rows}, columns {masked_cols}")
        report.say(f"      fitted outline residuals rms {st['rms']:.2f} px, max {st['max']:.2f} px; centre at column {col:.2f}, row {row:.2f}; "
                   f"leftmost-pixel estimate column {simple:.2f} ({simple - col:+.2f} px)")

        # Another series covering the marker: foreign ink inside its fitted footprint.
        shift_r, shift_c = int(round(dy)), int(round(dx))
        foot = np.zeros((height, width), dtype=bool)
        foot[shift_r : shift_r + th, shift_c : shift_c + tw] = tpl.a >= 0.5
        white = (rgb.astype(int).sum(axis=-1) > 720)
        foreign = foot & ~white & (a < 0.1) & ~masked
        touching_dots = int((foot & black).sum())
        report.say(f"      footprint {foot.sum()} px: {foreign.sum()} px of another colour, {touching_dots} px of the VSA dots")
        if foreign.any():
            others = [q for q, (c2, _) in SERIES.items() if q != p and (coverage(rgb, c2)[foreign] > 0.5).any()]
            hidden.append({"figure": "12", "series": f"{p} bar", "marker": f"leftmost {shape}", "status": "covered or partly covered",
                           "covered_by": "; ".join(f"{q} bar" for q in others) or "unidentified ink"})
            report.say(f"      not read: covered by {hidden[-1]['covered_by']}")
            continue

        atol = 2 * ax.x_per_px
        report.readings.append(Reading(
            id=f"v11-productivity-pl{p}bar", target="V11", source="Figure 12, p. 4261",
            quantity="productivity at the minimum-energy point of the Pareto curve, Eq. (71)",
            conditions=f"P_L = {p} bar, minimum-energy point (Table 6 row)", value=x, unit="mol/(m3 s)", atol=atol,
            basis=f"digitisation: 2 px in productivity ({atol:.4f} mol/(m3 s))",
            note="centre of the leftmost marker, located by fitting the legend marker's left and bottom outline"
                 + ("; the dots of the VSA box were masked" if touching_dots or p == "0.02" else "")))
        e_tab = TABLE6_ENERGY[p]
        report.say(f"      productivity {x:.4f} +/- {atol:.4f} mol/(m3 s); check, energy read {y:.2f} kWh/t, Table 6 {e_tab:.2f}: "
                   f"{y - e_tab:+.2f} kWh/t = {(y - e_tab) / ax.y_per_px:+.2f} px")
        if p == "0.02":
            report.say(f"      check, productivity against V8's printed {V8_PRODUCTIVITY}: {x - V8_PRODUCTIVITY:+.4f} mol/(m3 s) = "
                       f"{(x - V8_PRODUCTIVITY) / ax.x_per_px:+.2f} px = {(x - V8_PRODUCTIVITY) / atol:+.2f} tolerances")

        s = overlay_scale
        for rr, cc in zip(*np.nonzero(foot & ~ndimage.binary_erosion(foot))):
            draw.rectangle([cc * s + 1, rr * s + 1, cc * s + 2, rr * s + 2], fill=cyan)
        mark(draw, (col + 0.5) * s, (row + 0.5) * s, 10, cyan)
        draw.line([(col + 0.5) * s - 4, (row + 0.5) * s, (col + 0.5) * s + 4, (row + 0.5) * s], fill=(0, 0, 0), width=1)
        draw.line([(col + 0.5) * s, (row + 0.5) * s - 4, (col + 0.5) * s, (row + 0.5) * s + 4], fill=(0, 0, 0), width=1)

    s = overlay_scale
    for p, tpl in templates.items():
        mark(draw, (tpl.window[2] + tpl.anchor_col + 0.5) * s, (tpl.window[0] + tpl.anchor_row + 0.5) * s, 10, cyan)
    overlay.save(out_dir / "overlay_figure12.png")
    return hidden
