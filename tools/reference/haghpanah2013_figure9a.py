"""Figure 9a of Haghpanah et al. 2013 (V10): the reader used by digitise_haghpanah2013.py.

Read validation target V10 off Figure 9a of Haghpanah et al. 2013 (Ind. Eng. Chem.
Res. 52, 4249-4265), using the image embedded in the PDF (page 10, 1000 x 1515 px, 300 ppi).
Its readings go to readings.csv, its overlay to overlay_figure9a.png, and the markers
it does not read to figure9a_hidden.csv.

Figure 9a has two panels on one N axis: recovery [%] (32-38) above purity [%] (87.0-89.0).
The value read is the vertical centre of each UDS marker (green diamond) and WENO marker
(magenta circle) at N = 10, 20, 30, 50, 75, 100, 200, 300. N is known exactly; the
calibrated x is used only to find the marker and, after the fit, as a check.

Calibration. x: the left (N = 0) and right (N = 330) frame lines. y: each panel has one
horizontal frame line (recovery 38 at the top, purity 87.0 at the bottom); the panels have
no frame line between them, the vertical frame lines end there at the 32 and the 89.0
tick marks, so those two tick marks are the second calibration point. Every stroke is
located at the darkness-weighted centre of its profile. The other tick marks are read back
as a check.

Marker centre. The outline is the series colour (the outline is drawn lighter than the
line), minus the series' own line (its saturated core dilated by 2 px to drop its
anti-aliased edge). A 45-degree diamond |dx| + |dy| = h or a circle hypot(dx, dy) = R is
fitted to the outline pixels by robust least squares, with centre and size free. The line
between markers is never used.

Hidden markers (criteria fixed before any reading was looked at). The fitted outline is
sampled every 5 degrees; a sample is visible when an outline pixel lies within 1.5 px. A
sample counts as free unless it is invisible and lies on another series' ink (or on
nothing identified): the marker's own line does not hide it, since the approved plan
leaves out only markers that another series covers (DM, 2026-12-01; the first run also
counted the own line, which left out uds-recovery-n010 and uds-purity-n020). A marker is
read only if (i) at least half of its outline samples are free, (ii) at least half of
the samples within 45 degrees of the top, and of the bottom, are free (these fix the
vertical centre), (iii) its fitted size is within 1 px of the median fitted size of the
16 markers of its series and (iv) its fitted centre is within 3 px of the calibrated column of its N. Otherwise it
is not read and is listed in figure9a_hidden.csv with what covers the invisible part of its outline.
(Criterion (iii) first compared with the legend marker; the legend markers turned out to be
drawn smaller than the data markers, so the series median replaced it. No other criterion
was changed after the first run.)

Tolerance: 2 px in the value, fixed from the pixel scale before any comparison.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
from scipy.optimize import least_squares

from digitise_common import Axes, Reading, Report, column_centres, components, mark, tick_check, write_readings

N_SAMPLES = (10, 20, 30, 50, 75, 100, 200, 300)
PRINTED_V5 = {"purity": 88.74, "recovery": 35.83}  # % ; Table 5 / V5, base case, check only


def masks(rgb: np.ndarray) -> dict[str, np.ndarray]:
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    return {
        "green": (g > r + 40) & (g > b + 40) & (np.abs(r - b) < 30),
        "green_core": (r < 20) & (b < 20) & (g > 110) & (g < 180),
        "magenta": (r > 200) & (b > g + 60),
        "magenta_core": (r > 230) & (g < 30) & (b > 170),
        "blue": (b > r + 60) & (b > g + 60),
        "red": (r > 200) & (r > g + 60) & (np.abs(g - b) < 40),
        "black": (r < 70) & (g < 70) & (b < 70),
    }


def stroke_centre(darkness: np.ndarray, guess: int, half: int = 4) -> float:
    """Darkness-weighted centre of a stroke in a 1-D profile, within `half` px of `guess`."""
    idx = np.arange(guess - half, guess + half + 1)
    w = darkness[idx].astype(float)
    return float((idx * w).sum() / w.sum())


@dataclass(frozen=True)
class Series:
    name: str
    label: str
    colour: str
    shape: str  # "diamond" or "circle"


SERIES = (Series("uds", "UDS", "green", "diamond"), Series("weno", "WENO", "magenta", "circle"))


def residuals(p: np.ndarray, cols: np.ndarray, rows: np.ndarray, shape: str) -> np.ndarray:
    dx, dy = cols - p[0], rows - p[1]
    if shape == "diamond":
        return (np.abs(dx) + np.abs(dy) - p[2]) / np.sqrt(2.0)
    return np.hypot(dx, dy) - p[2]


def outline_points(p: np.ndarray, shape: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Samples of the fitted outline every 5 degrees (polar angle from the centre, 0 = up)."""
    theta = np.deg2rad(np.arange(0, 360, 5))
    ux, uy = np.sin(theta), -np.cos(theta)
    rad = p[2] / (np.abs(ux) + np.abs(uy)) if shape == "diamond" else np.full(theta.size, p[2])
    return p[0] + rad * ux, p[1] + rad * uy, np.rad2deg(theta)


def fit_marker(outline: np.ndarray, guess: tuple[float, float, float], shape: str) -> tuple[np.ndarray, float, int]:
    rows, cols = np.nonzero(outline)
    p0 = np.array(guess, dtype=float)
    fit = least_squares(residuals, p0, args=(cols.astype(float), rows.astype(float), shape), loss="soft_l1", f_scale=1.0)
    # One refit on the pixels near the first fit, so stray pixels do not pull the second one.
    near = np.abs(residuals(fit.x, cols, rows, shape)) <= 3.0
    fit = least_squares(residuals, fit.x, args=(cols[near].astype(float), rows[near].astype(float), shape), loss="soft_l1", f_scale=1.0)
    res = residuals(fit.x, cols[near], rows[near], shape)
    return fit.x, float(np.sqrt((res ** 2).mean())), int(near.sum())


def coverage(p: np.ndarray, shape: str, outline: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Visible flag of each outline sample, with the sample positions and angles."""
    xs, ys, ang = outline_points(p, shape)
    rows, cols = np.nonzero(outline)
    d = np.hypot(cols[None, :] - xs[:, None], rows[None, :] - ys[:, None])
    return d.min(axis=1) <= 1.5, xs, ys, ang


def figure9a(image: Image.Image, out_dir: Path, report: Report) -> list[dict[str, str]]:
    rgb = np.array(image.convert("RGB"))
    grey = np.array(image.convert("L")).astype(int)
    darkness = 255 - grey
    r, g, b = (rgb[..., k].astype(int) for k in range(3))
    dark = (r + g + b) < 270
    m = masks(rgb)
    overlay = image.convert("RGB")
    draw = ImageDraw.Draw(overlay)
    hidden: list[dict[str, str]] = []

    # --- calibration ------------------------------------------------------------------
    height, width = dark.shape
    long_cols = np.flatnonzero(dark[: height // 2].sum(axis=0) > 400)
    left_guess, right_guess = int(long_cols[long_cols < width // 2].mean()), int(long_cols[long_cols > width // 2].mean())
    # Frame columns are measured in a clear row of each panel; both panels share the N axis.
    col_left = [stroke_centre(darkness[row], left_guess) for row in (200, 450)]
    col_right = [stroke_centre(darkness[row], right_guess) for row in (200, 450)]
    report.say(f"Figure 9a: left frame at col {col_left[0]:.3f} (recovery) / {col_left[1]:.3f} (purity), "
               f"right frame at col {col_right[0]:.3f} / {col_right[1]:.3f}")
    left, right = float(np.mean(col_left)), float(np.mean(col_right))

    # Horizontal strokes: frame lines measured at mid-width, end tick marks measured on
    # the outward ticks on both sides (left at col left-9, right at col right+9).
    def row_of(guess: int, cols: list[int]) -> float:
        return float(np.mean([stroke_centre(darkness[:, c], guess) for c in cols]))

    mid = int((left + right) / 2)
    rec_top = row_of(17, [mid - 100, mid, mid + 100])
    rec_bottom = row_of(254, [int(left) - 9, int(right) + 9])
    pur_top = row_of(307, [int(left) - 9, int(right) + 9])
    pur_bottom = row_of(545, [mid - 100, mid, mid + 100])
    report.say(f"   recovery: 38 frame line at row {rec_top:.3f}, 32 tick marks at row {rec_bottom:.3f}; "
               f"purity: 89.0 tick marks at row {pur_top:.3f}, 87.0 frame line at row {pur_bottom:.3f}")
    panels = {
        "recovery": Axes(left, right, 0.0, 330.0, rec_bottom, rec_top, 32.0, 38.0),
        "purity": Axes(left, right, 0.0, 330.0, pur_bottom, pur_top, 87.0, 89.0),
    }
    x_ticks = [30.0 * k for k in range(1, 11)]
    y_ticks = {"recovery": [33.0, 34.0, 35.0, 36.0, 37.0], "purity": [87.5, 88.0, 88.5]}
    for name, ax in panels.items():
        # The bands lie within the minor (unlabelled) y ticks, which are shorter than the major ones.
        worst_l = tick_check(dark, ax, (548, 558), x_ticks, (int(left) - 7, int(left) - 3), y_ticks[name])
        worst_r = tick_check(dark, ax, (3, 13), x_ticks, (int(right) + 3, int(right) + 8), y_ticks[name])
        report.say(f"   {name}: {ax.x_per_px:.5f} N/px, {ax.y_per_px:.6f} %/px; intermediate ticks within {max(worst_l, worst_r):.2f} px "
                   f"(x ticks below and above the frame, y ticks left and right)")
    # Sub-pixel check of the intermediate y ticks, with the same stroke centre as the calibration.
    for name, ax in panels.items():
        devs = [abs(row_of(int(round(ax.row(v))), [int(left) - 9, int(right) + 9]) - ax.row(v)) for v in y_ticks[name]]
        report.say(f"   {name}: darkness-weighted intermediate y ticks within {max(devs):.2f} px of the calibration")
    devs = [abs(np.mean([stroke_centre(darkness[row], int(round(panels["purity"].col(v)))) for row in (553, 8)]) - panels["purity"].col(v)) for v in x_ticks]
    report.say(f"   darkness-weighted intermediate x ticks within {max(devs):.2f} px of the calibration")

    # --- legend box and legend markers (reference sizes) --------------------------------
    labels, _ = ndimage.label(m["black"], structure=np.ones((3, 3)))
    legend = next(sl for sl in ndimage.find_objects(labels)
                  if sl[0].start > pur_top and 100 < sl[0].stop - sl[0].start < 250 and 150 < sl[1].stop - sl[1].start < 400)
    legend_box = (legend[0].start, legend[0].stop, legend[1].start, legend[1].stop)
    report.say(f"   legend box rows {legend_box[0]}-{legend_box[1]}, cols {legend_box[2]}-{legend_box[3]}")

    def outline_mask(s: Series) -> np.ndarray:
        line = ndimage.binary_dilation(components(m[f"{s.colour}_core"], 4), structure=np.ones((3, 3)), iterations=2)
        return m[s.colour] & ~line

    outlines = {s.name: outline_mask(s) for s in SERIES}
    legend_size = {}
    for s in SERIES:
        inside = np.zeros_like(dark)
        inside[legend_box[0] + 3 : legend_box[1] - 3, legend_box[2] + 3 : legend_box[3] - 3] = True
        o = outlines[s.name] & inside
        rows, cols = np.nonzero(o)
        p, rms, n = fit_marker(o, (cols.mean(), rows.mean(), 9.0), s.shape)
        vis, *_ = coverage(p, s.shape, o)
        legend_size[s.name] = p[2]
        report.say(f"   legend {s.label} marker: size {p[2]:.2f} px ({'half-diagonal' if s.shape == 'diamond' else 'radius'}), "
                   f"fit rms {rms:.2f} px over {n} px, {vis.mean():.0%} of the outline visible")

    # --- markers ----------------------------------------------------------------------
    cover_masks = {
        "WENO N=1000 dashed line (black)": ndimage.binary_dilation(m["black"], iterations=1),
        "van Leer line or marker (blue)": ndimage.binary_dilation(m["blue"], iterations=1),
        "Superbee line or marker (red)": ndimage.binary_dilation(m["red"], iterations=1),
        "UDS line (green)": ndimage.binary_dilation(components(m["green_core"], 4), structure=np.ones((3, 3)), iterations=2),
        "WENO line (magenta)": ndimage.binary_dilation(components(m["magenta_core"], 4), structure=np.ones((3, 3)), iterations=2),
    }
    OWN_LINE = {"uds": "UDS line (green)", "weno": "WENO line (magenta)"}
    colours = {"uds": (255, 140, 0), "weno": (0, 200, 230)}
    insides = {}
    for panel, ax in panels.items():
        top, bottom = int(min(ax.row0, ax.row1)), int(max(ax.row0, ax.row1))
        inside = np.zeros_like(dark)
        inside[top + 4 : bottom - 3, int(left) + 4 : int(right) - 3] = True
        inside[legend_box[0] - 2 : legend_box[1] + 2, legend_box[2] - 2 : legend_box[3] + 2] = False
        insides[panel] = inside

    # Pass 1: fit every marker. Pass 2 decides, since criterion (iii) needs the series' median size.
    fits = {}
    for panel, ax in panels.items():
        for s in SERIES:
            for n_cells in N_SAMPLES:
                c0 = float(ax.col(n_cells))
                window = np.zeros_like(dark)
                window[:, int(round(c0)) - 13 : int(round(c0)) + 14] = True
                o = outlines[s.name] & insides[panel] & window
                if o.sum() < 10:
                    fits[panel, s.name, n_cells] = (c0, None, 0.0, int(o.sum()), None)
                    continue
                rows, _ = np.nonzero(o)
                p, rms, npx = fit_marker(o, (c0, float(np.median(rows)), 9.0), s.shape)
                fits[panel, s.name, n_cells] = (c0, p, rms, npx, coverage(p, s.shape, o))
    median_size = {s.name: float(np.median([f[1][2] for k, f in fits.items() if k[1] == s.name and f[1] is not None])) for s in SERIES}
    for s in SERIES:
        sizes = [f[1][2] for k, f in fits.items() if k[1] == s.name and f[1] is not None]
        report.say(f"   {s.label} data markers: fitted size {min(sizes):.2f}-{max(sizes):.2f} px, median {median_size[s.name]:.2f} px "
                   f"(the legend marker is drawn smaller, {legend_size[s.name]:.2f} px)")

    for panel, ax in panels.items():
        atol_pct = 2 * ax.y_per_px
        for s in SERIES:
            for n_cells in N_SAMPLES:
                c0, p, rms, npx, cov = fits[panel, s.name, n_cells]
                ident = f"v10-{s.name}-{panel}-n{n_cells:03d}"
                reason = []
                if p is None:
                    reason.append(f"only {npx} outline pixels found")
                    hidden.append({"id": ident, "panel": panel, "series": s.label, "N": str(n_cells),
                                   "status": "not read", "reason": "; ".join(reason), "covered_by": "not located"})
                    report.say(f"   {ident}: NOT READ ({reason[0]})")
                    continue
                vis, xs, ys, ang = cov
                top_sector = (ang <= 45) | (ang >= 315)
                bottom_sector = (ang >= 135) & (ang <= 225)
                # An invisible sample on the marker's own line only is free; on other ink, or on nothing identified, it is not.
                def on(mask: np.ndarray) -> np.ndarray:
                    r = np.clip(np.round(ys).astype(int), 0, height - 1)
                    c = np.clip(np.round(xs).astype(int), 0, width - 1)
                    return mask[r, c]
                own = on(cover_masks[OWN_LINE[s.name]])
                other = np.zeros_like(vis)
                for what, cm in cover_masks.items():
                    if what != OWN_LINE[s.name]:
                        other |= on(cm)
                free = vis | (own & ~other)
                if free.mean() < 0.5:
                    reason.append(f"{free.mean():.0%} of the outline free of other series")
                if free[top_sector].mean() < 0.5:
                    reason.append(f"top of the outline {free[top_sector].mean():.0%} free of other series")
                if free[bottom_sector].mean() < 0.5:
                    reason.append(f"bottom of the outline {free[bottom_sector].mean():.0%} free of other series")
                if abs(p[2] - median_size[s.name]) > 1.0:
                    reason.append(f"fitted size {p[2]:.2f} px against the series median {median_size[s.name]:.2f} px")
                if abs(p[0] - c0) > 3.0:
                    reason.append(f"fitted centre {p[0] - c0:+.2f} px from the column of N")
                # What lies where the outline is not visible (a sample can be on several).
                covered_by = []
                for what, cm in cover_masks.items():
                    hit = [cm[int(round(y)), int(round(x))] for x, y in zip(xs[~vis], ys[~vis])
                           if 0 <= int(round(y)) < height and 0 <= int(round(x)) < width]
                    frac = float(np.sum(hit)) / vis.size
                    if frac > 0:
                        covered_by.append(f"{what} {frac:.0%}")
                cover_text = "; ".join(covered_by) if covered_by else "nothing identified"
                value_pct = float(ax.y(p[1]))
                diag = (f"centre col {p[0]:.2f} ({p[0] - c0:+.2f} px from N), row {p[1]:.2f}, size {p[2]:.2f} px, "
                        f"rms {rms:.2f} px over {npx} px; outline {vis.mean():.0%} visible, {free.mean():.0%} free of other series (top {free[top_sector].mean():.0%}, "
                        f"bottom {free[bottom_sector].mean():.0%}); invisible part of the outline on: {cover_text}")
                if reason:
                    hidden.append({"id": ident, "panel": panel, "series": s.label, "N": str(n_cells),
                                   "status": "not read", "reason": "; ".join(reason), "covered_by": cover_text})
                    report.say(f"   {ident}: NOT READ ({'; '.join(reason)}); {diag}")
                    draw.rectangle([p[0] - 12, p[1] - 12, p[0] + 12, p[1] + 12], outline=(128, 128, 128), width=2)
                    continue
                report.readings.append(Reading(
                    id=ident, target="V10", source="Figure 9a, p. 4258",
                    quantity=f"CO2 {panel} at cyclic steady state",
                    conditions=f"{s.label}, N = {n_cells}, base case of V5 (U10)",
                    value=value_pct / 100, unit="1", atol=atol_pct / 100,
                    basis=f"digitisation: 2 px in {panel} ({atol_pct:.4f} percentage points)",
                    note=f"centre of the {s.label} marker ({s.shape}) fitted to its visible outline"))
                report.say(f"   {ident}: {value_pct:.3f} % +/- {atol_pct:.4f}; {diag}")
                mark(draw, p[0], p[1], 3, colours[s.name])
                draw.line([(x, y) for x, y in zip(xs, ys)] + [(xs[0], ys[0])], fill=colours[s.name], width=1)

    # Check only: the dashed WENO N=1000 line against V5's printed value.
    for panel, ax in panels.items():
        dash = components(m["black"] & insides[panel], 30)
        dl, _ = ndimage.label(dash, structure=np.ones((3, 3)))
        whole = [sl for sl in ndimage.find_objects(dl) if sl[0].stop - sl[0].start <= 8 and 12 <= sl[1].stop - sl[1].start <= 22]
        keep = np.zeros_like(dash)
        for sl in whole:  # a whole dash, with nothing of the black mask crossing it
            keep[sl] = dash[sl]
        dcols, centre, extent = column_centres(keep)
        thick = extent == np.median(extent)
        level = float(np.median(centre[thick]))
        report.say(f"   check, {panel}: dashed WENO N=1000 line at row {level:.2f} (median centre of the black pixels over {thick.sum()} columns "
                   f"of {len(whole)} whole dashes, {np.median(extent):.0f} px thick, column centres {centre[thick].min():.2f}-{centre[thick].max():.2f}) "
                   f"= {ax.y(level):.3f} %; V5 prints {PRINTED_V5[panel]:.2f} % "
                   f"(difference {ax.y(level) - PRINTED_V5[panel]:+.3f} %, {(ax.y(level) - PRINTED_V5[panel]) / ax.y_per_px:+.2f} px)")
        # Second estimate: darkness-weighted, over the dash rows +/- 2 px (adjacent coloured
        # lines can add to the darkness there, so this one is the less clean of the two).
        weighted = []
        for c in dcols[thick]:
            rws = np.arange(int(level) - 4, int(level) + 5)
            w = darkness[rws, c].astype(float)
            weighted.append(float((rws * w).sum() / w.sum()))
        level_w = float(np.median(weighted))
        report.say(f"   check, {panel}: darkness-weighted dash centre at row {level_w:.2f} (column values {min(weighted):.2f}-{max(weighted):.2f}) "
                   f"= {ax.y(level_w):.3f} %; difference from V5 {ax.y(level_w) - PRINTED_V5[panel]:+.3f} %, {(ax.y(level_w) - PRINTED_V5[panel]) / ax.y_per_px:+.2f} px")
    overlay.save(out_dir / "overlay_figure9a.png")
    return hidden


# ----------------------------------------------------------------------------------------
