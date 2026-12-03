"""Read validation targets V1, V2, V6, V9, V10 and V11 off Figures 3, 4, 8, 9a and 12 of
Haghpanah et al. 2013 (Ind. Eng. Chem. Res. 52, 4249-4265), using the images embedded in
the PDF. Figures 9a and 12 are read by haghpanah2013_figure9a.py and haghpanah2013_figure12.py.

    python digitise_haghpanah2013.py <paper.pdf> <output directory>

Needs poppler's `pdfimages`, numpy, scipy and Pillow. Writes, into the output directory:
the readings (readings.csv), the sample points of Figure 8 that another curve hides
(figure8_hidden.csv), the markers of Figure 9a that another series covers
(figure9a_hidden.csv), one overlay image per figure with every reading marked on the
original, and a log. build_reference_draft.py turns the readings into the reference file.

Each axis is calibrated from the two frame lines whose values the tick labels give; the
other tick marks are then read back as a check. A reading is the centre of the drawn line.
Its tolerance is two pixels in the value plus the local slope times two pixels in the
abscissa, fixed before any comparison with a model. A sample point of Figure 8 that another
curve hides is read as the value of the covering curve, with the half widths of both lines
added to its tolerance; near the feed end it is not read.
"""

import csv
import math
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
from scipy.interpolate import PchipInterpolator
from scipy.signal import savgol_filter

from haghpanah2013_figure9a import figure9a
from haghpanah2013_figure12 import figure12
from digitise_common import (
    Axes, Reading, Report, column_centres, components, crossings, group_centres, mark, tick_check, write_readings,
)

GAS_CONSTANT = 8.314  # Pa m3 mol-1 K-1, Table 3
T_FEED = 298.15  # K, Table 3


def colour_masks(rgb: np.ndarray) -> dict[str, np.ndarray]:
    """Pixels of each line colour, with thresholds that leave out blended edge pixels."""
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    return {
        "black": (r < 70) & (g < 70) & (b < 70),
        "red": (r > 170) & (g < 110) & (b < 110),
        "blue": (b > 140) & (r < 110) & (g < 110),
        "green": (g > 110) & (r < 150) & (b < 110),
    }


@dataclass(frozen=True)
class DottedCurve:
    """A dotted line, traced through the centroids of the dots that nothing else covers."""

    cols: np.ndarray
    rows: np.ndarray
    spline: PchipInterpolator
    spacing: float  # median distance between neighbouring dots, px

    def visible(self, col: float) -> bool:
        """Whether the dots on either side of `col` are neighbours, with none covered between them."""
        i = int(np.searchsorted(self.cols, col))
        if not 0 < i < self.cols.size:
            return False
        return math.hypot(self.cols[i] - self.cols[i - 1], self.rows[i] - self.rows[i - 1]) <= 1.6 * self.spacing

    def leave_one_out(self) -> np.ndarray:
        """Distance in rows of each inner dot from the curve through all the other dots."""
        keep = np.ones(self.cols.size, dtype=bool)
        out = []
        for i in range(1, self.cols.size - 1):
            if not (self.visible(self.cols[i] - 0.5) and self.visible(self.cols[i] + 0.5)):
                continue
            keep[i] = False
            out.append(self.rows[i] - PchipInterpolator(self.cols[keep], self.rows[keep])(self.cols[i]))
            keep[i] = True
        return np.array(out)


def dotted_curve(dots: np.ndarray, other_ink: np.ndarray, min_size: int) -> DottedCurve:
    labels, count = ndimage.label(dots, structure=np.ones((3, 3)))
    index = np.arange(1, count + 1)
    sizes = ndimage.sum(dots, labels, index)
    covered = ndimage.maximum(ndimage.binary_dilation(other_ink, iterations=2).astype(int), labels, index) > 0
    kept = index[(sizes >= min_size) & ~covered]
    centres = np.array(ndimage.center_of_mass(dots, labels, kept))
    order = np.argsort(centres[:, 1])
    cols, rows = centres[order, 1], centres[order, 0]
    gaps = np.hypot(np.diff(cols), np.diff(rows))
    spacing = float(np.median(gaps))
    # A dot with a covered dot on both sides says nothing about the curve between dots.
    near = gaps <= 1.6 * spacing
    paired = np.concatenate(([False], near)) | np.concatenate((near, [False]))
    cols, rows = cols[paired], rows[paired]
    return DottedCurve(cols, rows, PchipInterpolator(cols, rows), spacing)


def dsl_loading(p_co2: float, p_n2: float, component: str) -> float:
    """Equilibrium loading in mol/kg at the feed temperature from Eq. (37) with Table 2."""
    rt = GAS_CONSTANT * T_FEED
    c_co2, c_n2 = p_co2 / rt, p_n2 / rt
    b_co2 = 8.65e-7 * math.exp(36641.21 / rt)
    d_co2 = 2.63e-8 * math.exp(35690.66 / rt)
    b_n2 = 2.50e-6 * math.exp(1.58e4 / rt)
    site_b = 1 + b_co2 * c_co2 + b_n2 * c_n2
    site_d = 1 + d_co2 * c_co2
    if component == "CO2":
        return 3.09 * b_co2 * c_co2 / site_b + 2.54 * d_co2 * c_co2 / site_d
    return 5.84 * b_n2 * c_n2 / site_b


# ----------------------------------------------------------------------------------------
# Figure 3: single-component isotherms at 25 degC (V1)
# ----------------------------------------------------------------------------------------

def figure3(image: Image.Image, out_dir: Path, report: Report) -> None:
    ink = np.array(image.convert("L")) < 128
    if ink.mean() > 0.5:  # the PDF stores this figure as a stencil mask, ink and paper swapped
        ink = ~ink
    height, width = ink.shape
    cols = group_centres(np.flatnonzero(ink.sum(axis=0) > 0.8 * height))
    rows = group_centres(np.flatnonzero(ink.sum(axis=1) > 0.8 * width))
    left, right, top, bottom = cols[0], cols[1], rows[0], rows[1]
    ax = Axes(left, right, 0.0, 0.15, bottom, top, 0.0, 4.0)
    worst = tick_check(ink, ax, (int(top) - 35, int(top) - 15), [0.05, 0.10], (int(right) + 15, int(right) + 35), [1.0, 2.0, 3.0])
    report.say(f"Figure 3: {ax.x_per_px:.3e} bar/px, {ax.y_per_px:.3e} mmol/g per px; intermediate ticks within {worst:.2f} px of the calibration")

    margin = 45
    interior = np.zeros_like(ink)
    interior[int(top) + margin : int(bottom) - margin, int(left) + margin : int(right) - margin] = True
    labels, count = ndimage.label(ink & interior)
    sizes = ndimage.sum(ink & interior, labels, index=range(1, count + 1))
    curve = labels == (int(np.argmax(sizes)) + 1)

    # A column cuts a steep line obliquely and a row cuts a flat one obliquely, so the
    # centre line is read row by row where the curve is steeper than 45 degrees.
    ccols, centre_y, _ = column_centres(curve)
    crows, centre_x, _ = column_centres(curve.T)
    line_width = float(np.median(curve[:, ccols].sum(axis=0)))
    step = int(2 * line_width)
    slope = np.abs(centre_y[step:] - centre_y[:-step]) / step
    switch_col = ccols[int(np.flatnonzero(slope < 1.0)[0]) + step // 2]
    by_col, by_row = ccols >= switch_col, centre_x < switch_col
    px_c = np.concatenate([centre_x[by_row], ccols[by_col].astype(float)])
    px_r = np.concatenate([crows[by_row].astype(float), centre_y[by_col]])
    order = np.argsort(px_c)
    p_bar, q = ax.x(px_c[order]), ax.y(px_r[order])

    model = np.array([dsl_loading(p * 1e5, 0.0, "CO2") for p in p_bar])
    for lo, hi in ((0.003, 0.01), (0.01, 0.05), (0.05, 0.15)):
        sel = (p_bar >= lo) & (p_bar < hi)
        report.say(f"   check, CO2 reading minus Eq. (37) for P in [{lo}, {hi}) bar: max abs {np.abs(q - model)[sel].max():.4f} mmol/g over {sel.sum()} points")

    # The N2 dots sit on the bottom axis line, so a dot is located by its top edge and
    # the dot height measured on the dots that clear the line.
    line_rows = np.flatnonzero(ink.sum(axis=1) > 0.8 * width)
    axis_top = int(line_rows[line_rows > height // 2].min()) - 1
    strip = ink[axis_top - 70 : axis_top + 1, :].copy()
    strip[:, : int(left) + margin] = False
    strip[:, int(right) - margin :] = False
    strip &= ~curve[axis_top - 70 : axis_top + 1, :]
    dot_labels, _ = ndimage.label(strip)
    boxes = [sl for sl in ndimage.find_objects(dot_labels) if 20 <= sl[1].stop - sl[1].start <= 45]
    dot_height = float(np.median([sl[0].stop - sl[0].start for sl in boxes if sl[0].stop < strip.shape[0]]))
    dots = np.array(sorted(((sl[1].start + sl[1].stop - 1) / 2, axis_top - 70 + sl[0].start + (dot_height - 1) / 2) for sl in boxes))
    p_n2, q_n2 = ax.x(dots[:, 0]), ax.y(dots[:, 1])
    model_n2 = np.array([dsl_loading(0.0, p * 1e5, "N2") for p in p_n2])
    report.say(f"   check, N2 reading minus Eq. (37): max abs {np.abs(q_n2 - model_n2).max():.4f} mmol/g over {p_n2.size} dots")

    overlay = Image.fromarray(np.where(ink, 0, 255).astype(np.uint8)).convert("RGB")
    draw = ImageDraw.Draw(overlay)
    for p in (0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.10, 0.147):
        value = float(np.interp(p, p_bar, q))
        i = int(np.searchsorted(p_bar, p))
        local = abs((q[min(i + 40, q.size - 1)] - q[max(i - 40, 0)]) / (p_bar[min(i + 40, q.size - 1)] - p_bar[max(i - 40, 0)]))
        atol = 2 * ax.y_per_px + local * 2 * ax.x_per_px
        report.readings.append(Reading(
            id=f"v1-co2-{round(p * 1e5):05d}Pa", target="V1", source="Figure 3, p. 4253",
            quantity="equilibrium loading q* of CO2, single component",
            conditions=f"T = 298.15 K, P = {round(p * 1e5)} Pa", value=value, unit="mol/kg", atol=atol,
            basis=f"digitisation: 2 px in q* ({2 * ax.y_per_px:.4f} mol/kg) plus slope times 2 px in P"))
        mark(draw, ax.col(p), ax.row(value), 14, (230, 0, 0))
    for p in (0.10, 0.147):
        value = float(np.interp(p, p_n2, q_n2))
        report.readings.append(Reading(
            id=f"v1-n2-{round(p * 1e5):05d}Pa", target="V1", source="Figure 3, p. 4253",
            quantity="equilibrium loading q* of N2, single component",
            conditions=f"T = 298.15 K, P = {round(p * 1e5)} Pa", value=value, unit="mol/kg", atol=3 * ax.y_per_px,
            basis=f"digitisation: 3 px in q* ({3 * ax.y_per_px:.4f} mol/kg); the dotted curve is read from the top edge of its dots",
            note="weak test: the whole N2 curve is about 27 px tall"))
        mark(draw, ax.col(p), ax.row(value), 14, (0, 110, 255))
    overlay.save(out_dir / "overlay_figure3.png")


# ----------------------------------------------------------------------------------------
# Figure 4: breakthrough at the column exit (V2)
# ----------------------------------------------------------------------------------------

def figure4(image: Image.Image, out_dir: Path, report: Report) -> None:
    rgb = np.array(image.convert("RGB"))
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    dark = (r + g + b) < 270
    masks = colour_masks(rgb)
    overlay = image.convert("RGB")
    draw = ImageDraw.Draw(overlay)
    cyan = (0, 200, 230)

    panels = {
        "v/v0": (Axes(590.0, 1264.5, 0.0, 8000.0, 220.0, 18.0, 0.8, 1.4), "blue", [0.9, 1.0, 1.1, 1.2, 1.3]),
        "T/T0": (Axes(590.0, 1264.5, 0.0, 8000.0, 456.5, 254.0, 0.8, 1.4), "green", [0.9, 1.0, 1.1, 1.2, 1.3]),
        "y_CO2": (Axes(590.0, 1264.5, 0.0, 8000.0, 692.5, 490.0, 0.0, 0.16), "red", [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14]),
    }
    traced = {}
    for name, (ax, colour, y_ticks) in panels.items():
        worst = tick_check(dark, ax, (695, 699), [2000.0, 4000.0, 6000.0], (584, 588), y_ticks)
        sub = np.zeros_like(dark)
        r0, r1 = int(ax.row1) - 6, int(ax.row0) + 7
        sub[r0:r1, int(ax.col0) - 3 : int(ax.col1) + 4] = masks[colour][r0:r1, int(ax.col0) - 3 : int(ax.col1) + 4]
        curve = components(sub, 200)
        cols, centre, extent = column_centres(curve)
        flat = extent <= 7
        traced[name] = (ax, curve, ax.x(cols[flat].astype(float)), ax.y(centre[flat]))
        report.say(f"Figure 4a, {name}: {ax.x_per_px:.2f} tau/px, {ax.y_per_px:.5f} per px; intermediate ticks within {worst:.2f} px")

    def level_at(name: str, tau: float, label: str, check: bool = False) -> None:
        ax, _, t, v = traced[name]
        value = float(np.interp(tau, t, v))
        if check:
            report.say(f"   check, {name} at tau = {tau:.0f} ({label}): read {value:.4f}")
            return
        report.readings.append(Reading(
            id=f"v2-{name.split('/')[0].split('_')[0]}-tau{tau:.0f}", target="V2", source="Figure 4a, p. 4256",
            quantity=f"{name} at the column exit, {label}", conditions=f"breakthrough, WENO, N = 2000; tau = {tau:.0f}",
            value=value, unit="1", atol=2 * ax.y_per_px, basis=f"digitisation: 2 px in {name} ({2 * ax.y_per_px:.4f})"))
        mark(draw, ax.col(tau), ax.row(value), 6, cyan)

    level_at("y_CO2", 250.0, "before the CO2 front, expected 0", check=True)
    level_at("y_CO2", 6000.0, "after the heat front, expected the feed value 0.15", check=True)
    level_at("T/T0", 250.0, "before the CO2 front, expected 1", check=True)
    level_at("T/T0", 6000.0, "after the heat front, expected 1", check=True)
    level_at("y_CO2", 1500.0, "plateau between the two fronts")
    level_at("y_CO2", 2500.0, "plateau between the two fronts")
    level_at("y_CO2", 6000.0, "after the heat front")
    level_at("T/T0", 1500.0, "plateau between the two fronts")
    level_at("T/T0", 2500.0, "plateau between the two fronts")
    level_at("T/T0", 6000.0, "after the heat front")
    level_at("v/v0", 250.0, "before the CO2 front")
    level_at("v/v0", 1500.0, "plateau between the two fronts")
    level_at("v/v0", 2500.0, "plateau between the two fronts")
    level_at("v/v0", 6000.0, "after the heat front")

    for name, level, label, lo, hi in (
        ("T/T0", 1.10, "first", 300.0, 900.0),
        ("T/T0", 1.10, "second", 2800.0, 4600.0),
        ("v/v0", 1.06, "first", 300.0, 900.0),
        ("v/v0", 1.125, "second", 2800.0, 4600.0),
    ):
        ax, curve, _, _ = traced[name]
        row = int(round(ax.row(level)))
        c0, c1 = int(ax.col(lo)), int(ax.col(hi))
        hits = np.flatnonzero(curve[row, c0:c1]) + c0
        tau = float(ax.x(hits.mean()))
        atol = (hits.size / 2 + 1) * ax.x_per_px
        short = name.split("/")[0]
        report.readings.append(Reading(
            id=f"v2-tau-{short}{level:.3f}-{label}", target="V2", source="Figure 4a, p. 4256",
            quantity=f"tau at which {name} at the column exit crosses {level:.3f}, {label} front",
            conditions="breakthrough, WENO, N = 2000", value=tau, unit="1", atol=atol,
            basis=f"digitisation: half the line width plus 1 px in tau ({atol:.0f}); one pixel is {ax.x_per_px:.1f} in tau",
            note="coarse: the front is steep at the scale of panel (a)"))
        mark(draw, hits.mean(), row, 6, cyan)

    ink = (r + g + b) < 600
    greenish = (g > r + 40) & (g > b + 40)
    zooms = {
        "4b": (Axes(139.0, 813.5, 490.0, 550.0, 1420.0, 914.0, 0.0, 0.14), (150, 925, 470, 1125), [500.0, 510.0, 520.0, 530.0, 540.0], (1424, 1428), [0.02, 0.04, 0.06, 0.08, 0.10, 0.12], (131, 135), [0.02, 0.04, 0.06, 0.08, 0.10, 0.12], [495.0, 500.0, 505.0, 510.0, 535.0, 540.0, 545.0, 549.0], "CO2 front"),
        "4c": (Axes(1056.0, 1730.5, 3000.0, 4400.0, 1418.5, 912.5, 0.12, 0.16), (1066, 923, 1380, 1112), [3200.0, 3400.0, 3600.0, 3800.0, 4000.0, 4200.0], (1423, 1427), [0.13, 0.14, 0.15], (1048, 1051), [0.130, 0.135, 0.140, 0.145], [3010.0, 3100.0, 3200.0, 3300.0, 3800.0, 3900.0, 4000.0, 4200.0], "heat front"),
    }
    for name, (ax, legend, x_ticks, x_band, y_ticks, y_band, levels, taus, front) in zooms.items():
        worst = tick_check(dark, ax, x_band, x_ticks, y_band, y_ticks)
        inside = np.zeros(dark.shape, dtype=bool)
        inside[int(ax.row1) + 5 : int(ax.row0) - 4, int(ax.col0) + 5 : int(ax.col1) - 4] = True
        inside[legend[1] : legend[3], legend[0] : legend[2]] = False
        # The N = 2000 curve lies under the dashes of three schemes that the figure draws
        # on top of it; the bundle of the four is read, and the UDS curve (green) left out.
        bundle = components(ink & ~greenish & inside, 60)
        cols, centre, extent = column_centres(bundle)
        smooth = savgol_filter(centre, 41, 2)
        tau, value = ax.x(cols.astype(float)), ax.y(smooth)
        report.say(f"Figure {name}: {ax.x_per_px:.4f} tau/px, {ax.y_per_px:.6f} per px; intermediate ticks within {worst:.2f} px; "
                   f"bundle {np.median(extent):.0f} px thick, its centre scatters by {np.std(centre - smooth):.2f} px about the smoothed line")
        for level in levels:
            hit = crossings(tau, value, level)
            if len(hit) != 1:
                raise ValueError(f"Figure {name}: {len(hit)} crossings of {level}")
            i = int(np.argmin(np.abs(value - level)))
            lo, hi = max(i - 10, 0), min(i + 10, value.size - 1)
            slope = abs((value[hi] - value[lo]) / (tau[hi] - tau[lo]))
            atol = 2 * ax.y_per_px / slope + 2 * ax.x_per_px
            report.readings.append(Reading(
                id=f"v2-tau-y{level:.3f}", target="V2", source=f"Figure {name}, p. 4256",
                quantity=f"tau at which y_CO2 at the column exit crosses {level:.3f}, {front}",
                conditions="breakthrough, WENO, N = 2000", value=hit[0], unit="1", atol=atol,
                basis="digitisation: 2 px across the line, converted with the local slope, plus 2 px in tau",
                note="read from the bundle of the N = 2000 curve and the three schemes drawn over it"))
            mark(draw, ax.col(hit[0]), ax.row(level), 6, cyan)
        # The foot and the shoulder of a front are flat, so there the value is read at a
        # fixed tau. This is where the UDS curve departs most from the others.
        uds_cols, uds_centre, _ = column_centres(components(masks["green"] & inside, 8))
        uds_tau, uds_value = ax.x(uds_cols.astype(float)), ax.y(uds_centre)
        for t in taus:
            v = float(np.interp(t, tau, value))
            i = int(np.argmin(np.abs(tau - t)))
            lo, hi = max(i - 10, 0), min(i + 10, value.size - 1)
            slope = abs((value[hi] - value[lo]) / (tau[hi] - tau[lo]))
            atol = 3 * ax.y_per_px + slope * 2 * ax.x_per_px
            report.readings.append(Reading(
                id=f"v2-y-tau{t:.0f}", target="V2", source=f"Figure {name}, p. 4256",
                quantity=f"y_CO2 at the column exit, {front}",
                conditions=f"breakthrough, WENO, N = 2000; tau = {t:.0f}", value=v, unit="1", atol=atol,
                basis=f"digitisation: 3 px in y_CO2 ({3 * ax.y_per_px:.5f}) plus slope times 2 px in tau",
                note="read from the bundle of the N = 2000 curve and the three schemes drawn over it"))
            mark(draw, ax.col(t), ax.row(v), 6, cyan)
            gap = abs(float(np.interp(t, uds_tau, uds_value)) - v)
            report.say(f"   Figure {name}, tau = {t:.0f}: y = {v:.5f} +/- {atol:.5f}; the UDS curve differs by {gap:.5f} = {gap / atol:.1f} tolerances")
        for level in levels:
            ref = crossings(tau, value, level)[0]
            uds = crossings(uds_tau, savgol_filter(uds_value, 31, 2), level)
            i = int(np.argmin(np.abs(value - level)))
            lo, hi = max(i - 10, 0), min(i + 10, value.size - 1)
            atol = 2 * ax.y_per_px / abs((value[hi] - value[lo]) / (tau[hi] - tau[lo])) + 2 * ax.x_per_px
            if uds:
                nearest = min(uds, key=lambda u: abs(u - ref))
                report.say(f"   Figure {name}, y = {level:.3f}: tau = {ref:.2f} +/- {atol:.2f}; the UDS curve crosses {abs(nearest - ref):.1f} away = {abs(nearest - ref) / atol:.1f} tolerances")
        if name == "4c":
            report.say(f"   check, y_CO2 at tau = 4390 (expected the feed value 0.15): read {np.interp(4390.0, tau, value):.4f}")

        # V9: the UDS curve (N = 200) is dotted and drawn under the bundle, so it is traced
        # through the centres of its dots and not read where the bundle covers them.
        uds_curve = dotted_curve(masks["green"] & inside, bundle, 8)
        loo = uds_curve.leave_one_out()
        report.say(f"Figure {name}, UDS curve: {uds_curve.cols.size} dots clear of the bundle, {uds_curve.spacing:.1f} px apart; "
                   f"each dot lies within {np.abs(loo).max():.2f} px (rms {np.sqrt((loo ** 2).mean()):.2f} px) of the curve through the others")
        fine = np.arange(uds_curve.cols[0], uds_curve.cols[-1], 0.05)
        fine_tau, fine_value = ax.x(fine), ax.y(uds_curve.spline(fine))
        slope_at = lambda col: abs(float(uds_curve.spline.derivative()(col))) * ax.y_per_px / ax.x_per_px
        orange = (255, 140, 0)
        for level in levels:
            hit = crossings(fine_tau, fine_value, level)
            if len(hit) != 1 or not uds_curve.visible(float(ax.col(hit[0]))):
                report.say(f"   Figure {name}, UDS, y = {level:.3f}: not read, {'covered by the bundle' if len(hit) == 1 else f'{len(hit)} crossings'}")
                continue
            atol = 2 * ax.y_per_px / slope_at(float(ax.col(hit[0]))) + 2 * ax.x_per_px
            report.readings.append(Reading(
                id=f"v9-tau-y{level:.3f}", target="V9", source=f"Figure {name}, p. 4256",
                quantity=f"tau at which y_CO2 at the column exit crosses {level:.3f}, {front}",
                conditions="breakthrough, UDS, N = 200", value=hit[0], unit="1", atol=atol,
                basis="digitisation: 2 px across the line, converted with the local slope, plus 2 px in tau",
                note="read through the centres of the dots of the UDS curve"))
            mark(draw, ax.col(hit[0]), ax.row(level), 6, orange)
            ref = crossings(tau, value, level)[0]
            report.say(f"   Figure {name}, UDS, y = {level:.3f}: tau = {hit[0]:.2f} +/- {atol:.2f}; the N = 2000 reference crosses at {ref:.2f}")
        for t in taus:
            col = float(ax.col(t))
            if not uds_curve.visible(col):
                report.say(f"   Figure {name}, UDS, tau = {t:.0f}: not read, covered by the bundle or outside the dots")
                continue
            v = float(ax.y(uds_curve.spline(col)))
            atol = 2 * ax.y_per_px + slope_at(col) * 2 * ax.x_per_px
            report.readings.append(Reading(
                id=f"v9-y-tau{t:.0f}", target="V9", source=f"Figure {name}, p. 4256",
                quantity=f"y_CO2 at the column exit, {front}",
                conditions=f"breakthrough, UDS, N = 200; tau = {t:.0f}", value=v, unit="1", atol=atol,
                basis=f"digitisation: 2 px in y_CO2 ({2 * ax.y_per_px:.5f}) plus slope times 2 px in tau",
                note="read through the centres of the dots of the UDS curve"))
            mark(draw, col, ax.row(v), 6, orange)
            report.say(f"   Figure {name}, UDS, tau = {t:.0f}: y = {v:.5f} +/- {atol:.5f}; the N = 2000 reference reads {np.interp(t, tau, value):.5f}")
        for c, r_ in zip(uds_curve.cols, uds_curve.rows):
            draw.point([(c, r_)], fill=orange)
    overlay.save(out_dir / "overlay_figure4.png")


# ----------------------------------------------------------------------------------------
# Figure 8: column profiles at cyclic steady state, end of each step (V6)
# ----------------------------------------------------------------------------------------

STEPS = {"red": "pressurisation", "blue": "adsorption", "green": "blowdown", "black": "evacuation"}
Z_SAMPLES = (0.05, 0.10, 0.20, 0.30, 0.40, 0.60, 0.80, 0.98)
# Near the feed end the profiles are steep and bend sharply. There a point is read only
# where the curve is straight within the 3 px reading window and the slope fitted within
# 8 px, which sets the tolerance, is the local one; a hidden point there is not read.
Z_NEAR_INLET = (0.01, 0.025)
STRAIGHT_PX = 1.0  # largest distance of a column centre from the line fitted within 3 px
SLOPE_AGREEMENT = 0.25  # px/px, between the slopes fitted within 3 px and within 8 px


def z_label(z: float) -> str:
    return f"{z:.2f}" if round(z, 2) == z else f"{z:.3f}"


def figure8(image: Image.Image, out_dir: Path, report: Report) -> list[dict[str, str]]:
    rgb = np.array(image.convert("RGB"))
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    dark = (r + g + b) < 270
    masks = colour_masks(rgb)
    overlay = image.convert("RGB")
    draw = ImageDraw.Draw(overlay)
    magenta = (255, 0, 255)
    hidden_rows = []

    panels = {
        "a": ("T/T0", Axes(133.5, 939.5, 0.0, 1.0, 661.5, 16.5, 0.96, 1.04), (665, 669), (128, 131), [0.98, 1.00, 1.02]),
        "b": ("q_CO2/q_s,0", Axes(133.5, 939.5, 0.0, 1.0, 1507.5, 863.0, 0.52, 0.60), (1511, 1515), (128, 131), [0.54, 0.56, 0.58]),
        "c": ("y_CO2", Axes(127.0, 933.0, 0.0, 1.0, 2356.5, 1711.5, 0.0, 1.0), (2360, 2364), (122, 125), [0.2, 0.4, 0.6, 0.8]),
    }
    for panel, (quantity, ax, x_band, y_band, y_ticks) in panels.items():
        worst = tick_check(dark, ax, x_band, [0.2, 0.4, 0.6, 0.8], y_band, y_ticks)
        top, bottom, left, right = int(ax.row1), int(ax.row0), int(ax.col0), int(ax.col1)
        inside = np.zeros(dark.shape, dtype=bool)
        inside[top + 4 : bottom - 3, left + 4 : right - 3] = True
        labels, _ = ndimage.label(masks["black"] & inside, structure=np.ones((3, 3)))
        legend = next(sl for sl in ndimage.find_objects(labels) if 80 < sl[0].stop - sl[0].start < 250 and 150 < sl[1].stop - sl[1].start < 400)
        box = (legend[0].start - 2, legend[0].stop + 2, legend[1].start - 2, legend[1].stop + 2)
        report.say(f"Figure 8{panel}, {quantity}: {ax.x_per_px:.5f} in Z per px, {ax.y_per_px:.6f} per px; intermediate ticks within {worst:.2f} px")

        curves = {}
        for colour in STEPS:
            cand = masks[colour].copy()
            if colour == "black":
                cand &= inside
            else:
                cand[: top - 3] = False
                cand[bottom + 4 :] = False
                cand[:, : left - 2] = False
                cand[:, right + 3 :] = False
            cand[box[0] : box[1], box[2] : box[3]] = False
            cols, centre, extent = column_centres(components(cand, 25))
            curves[colour] = (cols, centre, extent, float(np.median(extent)))

        def line_at(cols: np.ndarray, centre: np.ndarray, c: float) -> tuple[np.ndarray, float, float]:
            """The line fitted within 3 px of column c, its row at c, and the slope within 8 px in value per Z."""
            fit = np.polyfit(cols[np.abs(cols - c) <= 3], centre[np.abs(cols - c) <= 3], 1)
            wide = np.abs(cols - c) <= 8
            return fit, float(np.polyval(fit, c)), abs(np.polyfit(ax.x(cols[wide].astype(float)), ax.y(centre[wide]), 1)[0])

        def v6_reading(step: str, z: float, value: float, atol: float, basis: str, note: str = "") -> None:
            report.readings.append(Reading(
                id=f"v6-{panel}-{step[:5]}-z{z_label(z)}", target="V6", source=f"Figure 8{panel}, p. 4258",
                quantity=f"{quantity} at the end of the {step} step",
                conditions=f"base case at cyclic steady state (n_cycle = 500), WENO, N = 1000; Z = {z_label(z)}",
                value=value, unit="1", atol=atol, basis=basis, note=note))

        for colour, step in STEPS.items():
            cols, centre, extent, thickness = curves[colour]
            for z in sorted(Z_SAMPLES + Z_NEAR_INLET):
                c = ax.col(z)
                near = np.abs(cols - c) <= 3
                whole = near & (extent >= 0.75 * thickness)
                if whole.sum() < 5:
                    # The covering curve is the one closest to where this curve was last seen whole.
                    seen = extent >= 0.75 * thickness
                    last = float(centre[seen][np.argmin(np.abs(cols[seen] - c))])
                    cover_rows = {other: float(np.interp(c, curves[other][0], curves[other][1])) for other in STEPS if other != colour}
                    nearest = min(cover_rows, key=lambda o: abs(cover_rows[o] - last))
                    hidden_rows.append({"panel": f"8{panel}", "quantity": quantity, "step": step, "Z": z_label(z),
                                        "status": "hidden or partly hidden", "behind": STEPS[nearest],
                                        "value_of_covering_curve": f"{ax.y(cover_rows[nearest]):.4f}"})
                    cover_cols, cover_centre, cover_extent, cover_thickness = curves[nearest]
                    cover_near = np.abs(cover_cols - c) <= 3
                    if z in Z_NEAR_INLET or (cover_near & (cover_extent >= 0.75 * cover_thickness)).sum() < 5:
                        report.say(f"   Figure 8{panel}, {step}, Z = {z_label(z)}: not read, hidden or partly hidden behind the {STEPS[nearest]} curve"
                                   + (", near the feed end" if z in Z_NEAR_INLET else ", which is not seen whole there either"))
                        continue
                    # The hidden line can lie anywhere under the covering one or show at its edge,
                    # so its centre is within half the sum of the two widths of the covering centre;
                    # 1 px more for the blended edge pixels that the colour masks leave out.
                    _, row, slope = line_at(cover_cols, cover_centre, c)
                    widths = float(np.median(cover_extent[cover_near])) + thickness
                    half_widths = widths / 2 + 1
                    atol = 2 * ax.y_per_px + slope * 2 * ax.x_per_px + half_widths * ax.y_per_px
                    v6_reading(step, z, float(ax.y(row)), atol,
                               f"digitisation: 2 px in the value ({2 * ax.y_per_px:.5f}) plus slope times 2 px in Z, on the {STEPS[nearest]} curve, "
                               f"plus half the two line widths and 1 px for their blended edges ({half_widths:.1f} px, {half_widths * ax.y_per_px:.5f})",
                               f"read from the covering curve: the {step} curve is hidden or partly hidden behind the {STEPS[nearest]} curve here, "
                               f"so the value is that of the {STEPS[nearest]} curve and the tolerance adds the half widths of both lines")
                    report.say(f"   Figure 8{panel}, {step}, Z = {z_label(z)}: read from the covering {STEPS[nearest]} curve, {ax.y(row):.5f} +/- {atol:.5f} "
                               f"(line widths {widths - thickness:.1f} px and {thickness:.1f} px)")
                    mark(draw, c, row, 6, (255, 140, 0))
                    continue
                fit, row, slope = line_at(cols, centre, c)
                if z in Z_NEAR_INLET:
                    straight = float(np.abs(centre[near] - np.polyval(fit, cols[near])).max())
                    slope_near, slope_wide = abs(fit[0]), slope * ax.x_per_px / ax.y_per_px
                    resolved = straight <= STRAIGHT_PX and abs(slope_near - slope_wide) <= SLOPE_AGREEMENT
                    report.say(f"   Figure 8{panel}, {step}, Z = {z_label(z)}: {'read' if resolved else 'not read'}; column centres within {straight:.2f} px "
                               f"of the line fitted within 3 px (limit {STRAIGHT_PX}), slopes within 3 and 8 px {slope_near:.2f} and {slope_wide:.2f} px/px "
                               f"(limit on the difference {SLOPE_AGREEMENT})")
                    if not resolved:
                        continue
                atol = 2 * ax.y_per_px + slope * 2 * ax.x_per_px
                v6_reading(step, z, float(ax.y(row)), atol, f"digitisation: 2 px in the value ({2 * ax.y_per_px:.5f}) plus slope times 2 px in Z")
                mark(draw, c, row, 6, magenta)

        if panel == "c":
            cols, centre, _, _ = curves["blue"]
            report.say(f"   check, y_CO2 at the feed end after adsorption (expected the feed value 0.15): read {ax.y(np.interp(ax.col(0.004), cols, centre)):.4f} at Z = 0.004")
        if panel == "b":
            cols, centre, _, _ = curves["blue"]
            expected = dsl_loading(0.15e5, 0.85e5, "CO2") / 5.84
            report.say(f"   check, q_CO2/q_s,0 at the feed end after adsorption: read {ax.y(np.interp(ax.col(0.004), cols, centre)):.4f} at Z = 0.004; "
                       f"Eq. (37) at the feed state (1 bar, y = 0.15, T0) gives {expected:.4f}")
    overlay.save(out_dir / "overlay_figure8.png")
    return hidden_rows


# ----------------------------------------------------------------------------------------

def extract_images(pdf: Path, work: Path) -> dict[str, Image.Image]:
    subprocess.run(["pdfimages", "-png", "-f", "5", "-l", "13", str(pdf), str(work / "img")], check=True)
    wanted = {(3796, 2566): "figure3", (1762, 1579): "figure4", (958, 2505): "figure8", (1000, 1515): "figure9", (1000, 681): "figure12"}
    found = {}
    for path in sorted(work.glob("img-*.png")):
        image = Image.open(path)
        if image.size in wanted:
            found[wanted[image.size]] = image
    missing = set(wanted.values()) - set(found)
    if missing:
        raise SystemExit(f"images not found in the PDF: {sorted(missing)}")
    return found


def write_outputs(report: Report, hidden: list[dict[str, str]], hidden_9a: list[dict[str, str]], out_dir: Path) -> None:
    write_readings(report.readings, out_dir / "readings.csv")
    with open(out_dir / "figure8_hidden.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["panel", "quantity", "step", "Z", "status", "behind", "value_of_covering_curve"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(hidden)
    with open(out_dir / "figure9a_hidden.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["id", "panel", "series", "N", "status", "reason", "covered_by"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(hidden_9a)
    (out_dir / "digitisation_log.txt").write_text("\n".join(report.log) + "\n")


def main(pdf: str, out: str) -> None:
    out_dir = Path(out)
    out_dir.mkdir(parents=True, exist_ok=True)
    report = Report()
    with tempfile.TemporaryDirectory() as work:
        images = extract_images(Path(pdf), Path(work))
        figure3(images["figure3"], out_dir, report)
        figure4(images["figure4"], out_dir, report)
        hidden = figure8(images["figure8"], out_dir, report)
        hidden_9a = figure9a(images["figure9"], out_dir, report)
        hidden_12 = figure12(images["figure12"], out_dir, report)
    if hidden_12:
        raise SystemExit(f"Figure 12: a minimum-energy marker is covered by another series: {hidden_12}")
    covering = sum(x.note.startswith("read from the covering curve") for x in report.readings)
    report.say(f"{len(report.readings)} readings; {len(hidden)} sample points of Figure 8 hidden behind another curve, {covering} of them read from the covering curve; "
               f"{len(hidden_9a)} markers of Figure 9a covered by another series")
    write_outputs(report, hidden, hidden_9a, out_dir)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
