"""Read validation targets V1 and V2 of ward2022 off Figure S1 of the Supporting Information
of Ward and Pini 2022 (SI p. 9), using the image embedded in the PDF.

    python digitise_ward2022.py <SI.pdf> <output directory>

Needs poppler's `pdfimages`, numpy, scipy and Pillow. Writes, into the output directory:
the readings (readings.csv), the bars that another series covers (figureS1_hidden.csv), an
overlay image with every reading marked on the original (overlay_figureS1.png), and a log
(digitisation_log.txt). build_reference_draft.py turns the readings into the reference file.

The figure has two bar-chart panels, productivity (left) and E_T (right), with five groups of
two bars each. The image is stored with a soft mask, so it is composited onto white first.
Each value axis is calibrated from the two frame lines whose values the tick labels give; the
other tick marks are then read back as a check. A bar is read at the centre of the top stroke
of its black outline. Its tolerance is two pixels in the value, fixed before any comparison
with printed values.
"""

import csv
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

from digitise_common import Axes, Reading, Report, group_centres, mark, tick_check, write_readings

SOURCE = "Figure S1, SI p. 9"
GROUPS_LEFT_TO_RIGHT = ("0.1", "0.07", "0.05", "0.03", "0.02")  # p_L in bar, the group labels of Figure S1
J_PER_KG_PER_KWH_PER_T = 3.6e6 / 1e3  # 1 kWh = 3.6e6 J, 1 t = 1e3 kg

# Printed in haghpanah2013 Table 6, kWh/t, for information only (logged next to the orange E_T bars).
HAGHPANAH_TABLE6_ENERGY = {"0.02": 148.96, "0.03": 201.50, "0.05": 298.92, "0.07": 388.68, "0.1": 499.65}

FRAME_GREY = 38  # the frame and tick colour, (38, 38, 38)
FILLS = {"blue": (164, 179, 213), "orange": (253, 164, 129)}

PANELS = {
    "left": {
        "target": "V1", "short": "productivity", "y_top": 0.8, "y_ticks": [0.2, 0.4, 0.6],
        "unit": "mol/(m3 s)", "to_si": 1.0,
        "quantity": {
            "blue": "productivity, SI Eq. (39): blue bar, Ward and Pini's model",
            "orange": "productivity: orange bar, the modelling of Haghpanah et al. (2013) as plotted by Ward and Pini, on the bed volume of SI Eq. (39) (U2)",
        },
    },
    "right": {
        "target": "V2", "short": "energy", "y_top": 600.0, "y_ticks": [200.0, 400.0],
        "unit": "J/kg", "to_si": J_PER_KG_PER_KWH_PER_T,
        "quantity": {
            "blue": "total energy usage E_T: blue bar, Ward and Pini's model",
            "orange": "total energy usage E_T: orange bar, the modelling of Haghpanah et al. (2013) as plotted by Ward and Pini",
        },
    },
}


def composite_on_white(rgb_image: Image.Image, alpha_image: Image.Image) -> np.ndarray:
    rgb = np.asarray(rgb_image.convert("RGB"), dtype=float)
    alpha = np.asarray(alpha_image.convert("L"), dtype=float)[..., None] / 255.0
    return np.rint(rgb * alpha + 255.0 * (1.0 - alpha)).astype(np.uint8)


def coverage_centre(levels: np.ndarray, ink: float, before: float, after: float) -> tuple[float, float]:
    """Centre (pixel-centre index) and width (px) of a stroke of level `ink` across a 1-D profile.

    `levels` is the summed RGB along the profile, `before` and `after` the summed RGB of what
    the stroke is drawn over on either side. Each pixel's coverage follows from linear
    anti-aliasing, against the background on its own side of the stroke's fully covered core.
    """
    core = np.flatnonzero(np.abs(levels - ink) <= 6)
    if core.size == 0:
        raise ValueError("no fully covered pixel in the stroke profile")
    idx = np.arange(levels.size)
    background = np.where(idx < core[0], before, np.where(idx > core[-1], after, before))
    cover = np.clip((background - levels) / (background - ink), 0.0, 1.0)
    cover[core] = 1.0
    return float((cover * idx).sum() / cover.sum()), float(cover.sum())


def frame_lines(rgb: np.ndarray) -> tuple[list[float], list[float]]:
    """Approximate frame rows and columns: lines of frame grey spanning most of the image."""
    grey = np.all(np.abs(rgb.astype(int) - FRAME_GREY) <= 6, axis=2)
    rows = group_centres(np.flatnonzero(grey.sum(axis=1) > 0.5 * grey.shape[1]))
    top, bottom = int(rows[0]), int(rows[-1])
    cols = group_centres(np.flatnonzero(grey[top:bottom].sum(axis=0) > 0.9 * (bottom - top)))
    return rows, cols


def frame_row_centre(level: np.ndarray, rgb: np.ndarray, row: int, c0: int, c1: int) -> tuple[float, int]:
    """Centre of a horizontal frame line, median over the columns where only the line and paper are drawn."""
    centres = []
    for c in range(c0, c1):
        prof = level[row - 5 : row + 6, c]
        px = rgb[row - 5 : row + 6, c].astype(int)
        neutral = np.all(np.abs(px - px[:, :1]) <= 2, axis=1) & (px[:, 0] >= FRAME_GREY - 2)
        if not neutral.all() or prof[0] != 765 or prof[-1] != 765:
            continue
        centre, _ = coverage_centre(prof, 3 * FRAME_GREY, 765.0, 765.0)
        centres.append(row - 5 + centre)
    return float(np.median(centres)), len(centres)


def frame_col_centre(level: np.ndarray, rgb: np.ndarray, col: int, r0: int, r1: int) -> tuple[float, int]:
    centre, count = frame_row_centre(level.T, rgb.transpose(1, 0, 2), col, r0, r1)
    return centre, count


def find_bars(rgb: np.ndarray, left: float, right: float, top: float, bottom: float) -> list[dict]:
    bars = []
    for colour, fill in FILLS.items():
        mask = np.all(np.abs(rgb.astype(int) - np.array(fill)) <= 3, axis=2)
        mask[:, : int(left) + 3] = False
        mask[:, int(right) - 2 :] = False
        mask[: int(top) + 3] = False
        mask[int(bottom) - 2 :] = False
        labels, count = ndimage.label(mask)
        for sl in ndimage.find_objects(labels):
            if (sl[0].stop - sl[0].start) * (sl[1].stop - sl[1].start) < 100:
                continue
            bars.append({"colour": colour, "rows": (sl[0].start, sl[0].stop), "cols": (sl[1].start, sl[1].stop), "fill": float(sum(fill))})
    return sorted(bars, key=lambda b: b["cols"][0])


def read_bar(level: np.ndarray, bar: dict) -> dict:
    """Top stroke centre and width, and the lower edge of the bottom stroke, over the bar's inner columns."""
    r_top, r_bottom = bar["rows"]
    c0, c1 = bar["cols"]
    tops, widths, lower_edges = [], [], []
    for c in range(c0 + 1, c1 - 1):
        prof = level[r_top - 10 : r_top + 1, c]
        centre, width = coverage_centre(prof, 0.0, 765.0, bar["fill"])
        tops.append(r_top - 10 + centre)
        widths.append(width)
        # Below the frame line only the lower edge of the bottom stroke shows; it is drawn over paper.
        below = level[r_bottom : r_bottom + 12, c]
        k = int(np.flatnonzero(below < 765)[-1])
        lower_edges.append(r_bottom + k - 0.5 + (765.0 - below[k]) / 765.0)
    return {
        "top": float(np.median(tops)), "top_spread": float(np.ptp(tops)),
        "width": float(np.median(widths)), "width_spread": float(np.ptp(widths)),
        "lower_edge": float(np.median(lower_edges)), "lower_spread": float(np.ptp(lower_edges)),
        "columns": c1 - c0 - 2,
    }


def figureS1(rgb_image: Image.Image, alpha_image: Image.Image, out_dir: Path, report: Report) -> list[dict[str, str]]:
    rgb = composite_on_white(rgb_image, alpha_image)
    level = rgb.astype(float).sum(axis=2)
    grey = np.all(np.abs(rgb.astype(int) - FRAME_GREY) <= 6, axis=2)
    overlay = Image.fromarray(rgb).convert("RGB")
    draw = ImageDraw.Draw(overlay)
    magenta, cyan = (255, 0, 255), (0, 190, 0)
    hidden: list[dict[str, str]] = []

    rows, cols = frame_lines(rgb)
    if len(rows) != 2 or len(cols) != 4:
        raise ValueError(f"expected 2 frame rows and 4 frame columns, found {rows} and {cols}")
    report.say(f"Figure S1: image {rgb.shape[1]} x {rgb.shape[0]} px, composited onto white with its soft mask")

    for (panel, spec), (c_left, c_right) in zip(PANELS.items(), ((cols[0], cols[1]), (cols[2], cols[3]))):
        top, n_top = frame_row_centre(level, rgb, int(rows[0]), int(c_left) + 8, int(c_right) - 7)
        bottom, n_bottom = frame_row_centre(level, rgb, int(rows[1]), int(c_left) + 8, int(c_right) - 7)
        left, _ = frame_col_centre(level, rgb, int(c_left), int(rows[0]) + 8, int(rows[1]) - 7)
        right, _ = frame_col_centre(level, rgb, int(c_right), int(rows[0]) + 8, int(rows[1]) - 7)
        # The value axis is the only one read; the categorical x axis is given nominal values 0 and 1.
        ax = Axes(left, right, 0.0, 1.0, bottom, top, 0.0, spec["y_top"])
        # The y ticks point inwards from both side frames; each band of columns lies within the tick marks.
        x_band = (round(bottom) - 5, round(bottom) - 3)
        worst_left = tick_check(grey, ax, x_band, [], (round(left) + 3, round(left) + 5), spec["y_ticks"])
        worst_right = tick_check(grey, ax, x_band, [], (round(right) - 5, round(right) - 3), spec["y_ticks"])
        worst = max(worst_left, worst_right)
        report.say(f"Figure S1 {panel} ({spec['target']}): frame rows {top:.2f} (= {spec['y_top']:g}, median over {n_top} clear columns) and "
                   f"{bottom:.2f} (= 0, over {n_bottom} columns), frame columns {left:.2f} and {right:.2f}; "
                   f"{ax.y_per_px:.6g} per px; intermediate ticks {spec['y_ticks']} within {worst_left:.2f} px (left side) and {worst_right:.2f} px (right side) of the calibration")
        atol_axis = 2 * ax.y_per_px
        atol = atol_axis * spec["to_si"]
        report.say(f"   tolerance fixed before any comparison: 2 px = {atol_axis:.6g} in the axis unit = {atol:.6g} {spec['unit']}")

        bars = find_bars(rgb, left, right, top, bottom)
        colours = [b["colour"] for b in bars]
        if colours != ["blue", "orange"] * 5:
            raise ValueError(f"Figure S1 {panel}: expected five blue-orange pairs, found {colours}")
        # The x-axis tick marks stand at the group centres, in the gap between the two bars of a group.
        ticks_x = np.array(group_centres(np.flatnonzero(grey[x_band[0] : x_band[1], :].all(axis=0))))
        ticks_x = ticks_x[(ticks_x > left + 5) & (ticks_x < right - 5)]
        gaps = [(bars[2 * i]["cols"][1] - 1 + bars[2 * i + 1]["cols"][0]) / 2 for i in range(5)]
        report.say(f"   x-axis ticks at columns {[round(float(t), 1) for t in ticks_x]}; centres of the pairs' fills {[round(g, 1) for g in gaps]}")

        for i, bar in enumerate(bars):
            p_l = GROUPS_LEFT_TO_RIGHT[i // 2]
            colour = bar["colour"]
            m = read_bar(level, bar)
            value_axis = float(ax.y(m["top"]))
            bottom_centre = m["lower_edge"] - m["width"] / 2
            zero_px = bottom_centre - bottom
            zero_value = float(ax.y(bottom_centre))
            note = ""
            if spec["target"] == "V1" and colour == "orange":
                note = "Haghpanah et al.'s Figure 12 minimum-energy productivity times (1 - epsilon), on the bed volume of SI Eq. (39) (ward2022 U2)"
            report.readings.append(Reading(
                id=f"{spec['target'].lower()}-{spec['short']}-{colour}-pl{p_l}bar", target=spec["target"], source=SOURCE,
                quantity=spec["quantity"][colour], conditions=f"Table S1 row p_L = {p_l} bar",
                value=value_axis * spec["to_si"], unit=spec["unit"], atol=atol,
                basis=(f"digitisation: 2 px in the value ({atol_axis:.4f} mol/(m3 s))" if spec["target"] == "V1"
                       else f"digitisation: 2 px in the value ({atol:.0f} J/kg = {atol_axis:.2f} kWh/t)"),
                note=note))
            report.say(f"   {p_l} bar {colour:6s}: top stroke centre row {m['top']:.3f} (spread {m['top_spread']:.2f} px over {m['columns']} columns), "
                       f"width {m['width']:.2f} px -> {value_axis:.5g} = {value_axis * spec['to_si']:.6g} {spec['unit']}; "
                       f"check, bottom stroke centre {bottom_centre:.3f} (lower edge {m['lower_edge']:.3f} minus half the top-stroke width) "
                       f"is {zero_px:+.2f} px from the zero line -> {zero_value:+.5g}, {'within' if abs(zero_px) <= 2 else 'OUTSIDE'} 2 px")
            centre_col = (bar["cols"][0] + bar["cols"][1] - 1) / 2
            mark(draw, centre_col, m["top"], 5, magenta)
            mark(draw, centre_col, bottom_centre, 5, cyan)

        if spec["target"] == "V2":
            report.say("   information only, orange E_T bars next to haghpanah2013 Table 6 (kWh/t):")
            for r in report.readings:
                if r.target == "V2" and "orange" in r.id:
                    p_l = r.conditions.split("= ")[1].split(" ")[0]
                    read = r.value / spec["to_si"]
                    printed = HAGHPANAH_TABLE6_ENERGY[p_l]
                    report.say(f"      p_L = {p_l} bar: read {read:.2f} +/- {atol_axis:.2f}, Table 6 prints {printed:.2f}, "
                               f"difference {read - printed:+.2f} = {(read - printed) / ax.y_per_px:+.2f} px")
    overlay.save(out_dir / "overlay_figureS1.png")
    return hidden


# ----------------------------------------------------------------------------------------

def extract_images(pdf: Path, work: Path) -> tuple[Image.Image, Image.Image]:
    subprocess.run(["pdfimages", "-png", "-f", "9", "-l", "9", str(pdf), str(work / "img")], check=True)
    found = {}
    for path in sorted(work.glob("img-*.png")):
        image = Image.open(path)
        image.load()
        if image.size == (1475, 770):
            found[image.mode] = image
    if set(found) != {"RGB", "L"}:
        raise SystemExit(f"Figure S1 image and soft mask not found on page 9: {sorted(found)}")
    return found["RGB"], found["L"]


def write_outputs(report: Report, hidden: list[dict[str, str]], out_dir: Path) -> None:
    write_readings(report.readings, out_dir / "readings.csv")
    with open(out_dir / "figureS1_hidden.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["panel", "quantity", "bar", "p_L", "status", "behind"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(hidden)
    (out_dir / "digitisation_log.txt").write_text("\n".join(report.log) + "\n")


def main(pdf: str, out: str) -> None:
    out_dir = Path(out)
    out_dir.mkdir(parents=True, exist_ok=True)
    report = Report()
    report.say(f"PDF: {Path(pdf).name}, SHA-256 {hashlib.sha256(Path(pdf).read_bytes()).hexdigest()}")
    with tempfile.TemporaryDirectory() as work:
        rgb_image, alpha_image = extract_images(Path(pdf), Path(work))
        hidden = figureS1(rgb_image, alpha_image, out_dir, report)
    report.say(f"{len(report.readings)} readings; {len(hidden)} bars covered by another series")
    write_outputs(report, hidden, out_dir)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
