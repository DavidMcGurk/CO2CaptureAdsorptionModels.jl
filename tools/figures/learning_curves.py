"""Draw the learning curves of the PSE Gaussian processes from a figure-data run.

Usage: python learning_curves.py <figure-data run directory> <output directory>

The run directory is one written by experiments/gp_learning_curve_figure.jl
(docs/plans/pse-gaussian-processes.md, Sec. 7, Figure). This script draws only what its
figure_data.csv holds: one panel per output (rows) and measure (columns) against n, one
line per mismatched plant (its mean over run orders) with the minimum-to-maximum range over
run orders as a light band, and on each coverage panel a horizontal line at its nominal
level. The n axis is symmetric-log (linear from 0 to the smallest positive n, logarithmic
above), so that n = 0, the nominal fit, is shown with the others.

Writes learning_curves_M1.pdf, learning_curves_M1.png and figure_sources.txt (the
figure-data run ID and its commit from provenance.toml, the learning runs it read from
sources.toml, the SHA-256 of figure_data.csv, this script's git commit and whether the
script differs from it, and the Python, numpy and matplotlib versions).
"""

import csv
import hashlib
import math
import pathlib
import platform
import re
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HEADER = ["output", "plant", "n", "measure", "mean", "min", "max"]
OUTPUTS = ["Pu", "Re", "beta"]
MEASURES = ["mean_nlpd", "rmse", "coverage_0.9", "coverage_0.95"]
MEASURE_LABELS = {
    "mean_nlpd": "mean NLPD (nats)",
    "rmse": "RMSE (unit of the output)",
    "coverage_0.9": "coverage at 0.9",
    "coverage_0.95": "coverage at 0.95",
}
OUTPUT_LABELS = {"Pu": "Pu", "Re": "Re", "beta": "\N{GREEK SMALL LETTER BETA}"}
NOMINAL = {"coverage_0.9": 0.9, "coverage_0.95": 0.95}
FAMILIES = {
    # Colour family per kind of plant; the line style tells the families apart in greyscale
    # and the marker the plants (each family has its own markers).
    "mild": {"cmap": "Blues", "linestyle": "-", "markers": ["o", "s", "^", "D"]},
    "severe": {"cmap": "Oranges", "linestyle": "--", "markers": ["v", "P", "X", "*"]},
}
FIGURE_NAME = "learning_curves_M1"


def read_figure_data(path):
    """Rows of figure_data.csv keyed by (output, plant, n, measure) -> (mean, min, max)."""
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        if header != HEADER:
            sys.exit(f"{path}: header {header}, expected {HEADER}")
        data = {}
        plants = []
        for k, row in enumerate(reader, start=2):
            if len(row) != len(HEADER):
                sys.exit(f"{path}: line {k} has {len(row)} fields")
            output, plant, n, measure = row[0], row[1], int(row[2]), row[3]
            if output not in OUTPUTS or measure not in MEASURES:
                sys.exit(f"{path}: line {k}: output {output} or measure {measure} unknown")
            values = tuple(float(v) for v in row[4:])
            if not all(math.isfinite(v) for v in values):
                sys.exit(f"{path}: line {k}: non-finite value")
            key = (output, plant, n, measure)
            if key in data:
                sys.exit(f"{path}: line {k}: {key} twice")
            data[key] = values
            if plant not in plants:
                plants.append(plant)
    sizes = sorted({key[2] for key in data})
    for output in OUTPUTS:
        for plant in plants:
            for n in sizes:
                for measure in MEASURES:
                    if (output, plant, n, measure) not in data:
                        sys.exit(f"{path}: no row for {output}, {plant}, n = {n}, {measure}")
    return data, plants, sizes


def plant_styles(plants):
    """Colour, line style and marker of each plant: shades of its family's colour map."""
    styles = {}
    for family, spec in FAMILIES.items():
        members = [p for p in plants if p.startswith(family)]
        cmap = plt.get_cmap(spec["cmap"])
        for k, plant in enumerate(members):
            shade = 0.45 + 0.5 * (k / max(len(members) - 1, 1))
            styles[plant] = {
                "color": cmap(shade),
                "linestyle": spec["linestyle"],
                "marker": spec["markers"][k % len(spec["markers"])],
            }
    unknown = [p for p in plants if p not in styles]
    if unknown:
        sys.exit(f"plants {unknown} are neither mild nor severe")
    return styles


def draw(data, plants, sizes):
    """The figure: rows are outputs, columns measures."""
    styles = plant_styles(plants)
    positive = [n for n in sizes if n > 0]
    linthresh = min(positive) if positive else 1
    fig, axes = plt.subplots(
        len(OUTPUTS), len(MEASURES), figsize=(15, 9.5), sharex=True, squeeze=False
    )
    x = np.array(sizes, dtype=float)
    for i, output in enumerate(OUTPUTS):
        for j, measure in enumerate(MEASURES):
            ax = axes[i][j]
            for plant in plants:
                values = np.array([data[(output, plant, n, measure)] for n in sizes])
                s = styles[plant]
                ax.fill_between(x, values[:, 1], values[:, 2], color=s["color"], alpha=0.15, linewidth=0)
                ax.plot(
                    x, values[:, 0], color=s["color"], linestyle=s["linestyle"], marker=s["marker"],
                    markersize=3.5, linewidth=1.2, label=plant,
                )
            if measure in NOMINAL:
                ax.axhline(NOMINAL[measure], color="black", linestyle=":", linewidth=1.0, label="nominal level")
            if measure in NOMINAL:
                ax.set_ylim(0.0, 1.02)
            ax.set_xscale("symlog", linthresh=linthresh, linscale=0.5)
            ax.set_xticks(sizes)
            ax.set_xticklabels([str(n) for n in sizes], rotation=90, fontsize=7)
            ax.minorticks_off()
            ax.grid(True, linewidth=0.3, alpha=0.5)
            if i == 0:
                ax.set_title(MEASURE_LABELS[measure])
            if j == 0:
                ax.set_ylabel(OUTPUT_LABELS[output], fontsize=12)
            if i == len(OUTPUTS) - 1:
                ax.set_xlabel("n (plant cycles added)")
    handles, labels = axes[0][len(MEASURES) - 1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=min(len(labels), 9), frameon=False)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    return fig


def toml_strings(path, key):
    """Every string value of `key = "..."` in a TOML file written by Julia's TOML.print."""
    pattern = re.compile(rf'^\s*{re.escape(key)}\s*=\s*"([^"]*)"\s*$')
    return [m.group(1) for line in pathlib.Path(path).read_text().splitlines() if (m := pattern.match(line))]


def toml_value(path, key):
    """The raw value of the top-level `key = value` line of a TOML file, or None."""
    pattern = re.compile(rf"^{re.escape(key)}\s*=\s*(.+?)\s*$")
    for line in pathlib.Path(path).read_text().splitlines():
        m = pattern.match(line)
        if m:
            return m.group(1).strip('"')
    return None


def git(script_dir, *args):
    """Output of git in the script's repository; safe.directory for a mounted checkout."""
    return subprocess.run(
        ["git", "-c", "safe.directory=*", "-C", str(script_dir), *args],
        check=True, capture_output=True, text=True,
    ).stdout.strip()


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    run_dir = pathlib.Path(sys.argv[1])
    out_dir = pathlib.Path(sys.argv[2])
    data_path = run_dir / "figure_data.csv"
    provenance = run_dir / "provenance.toml"
    sources = run_dir / "sources.toml"
    for p in (data_path, provenance, sources):
        if not p.is_file():
            sys.exit(f"{p}: not found")
    data, plants, sizes = read_figure_data(data_path)
    fig = draw(data, plants, sizes)
    # Read the script's commit before drawing, so that a failing git call leaves no figure
    # without its sources file.
    script = pathlib.Path(__file__).resolve()
    script_dir = script.parent
    commit = git(script_dir, "rev-parse", "HEAD")
    changed = git(script_dir, "status", "--porcelain", "--", script.name)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{FIGURE_NAME}.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(out_dir / f"{FIGURE_NAME}.png", dpi=200)
    plt.close(fig)

    lines = [
        f"figure: {FIGURE_NAME}.pdf, {FIGURE_NAME}.png",
        f"figure_data_run: {run_dir.resolve().name}",
        f"figure_data_run_commit: {toml_value(provenance, 'commit')}",
        f"figure_data_run_dirty: {toml_value(provenance, 'dirty')}",
        f"figure_data_sha256: {hashlib.sha256(data_path.read_bytes()).hexdigest()}",
        "learning_runs: " + ", ".join(toml_strings(sources, "run_id")),
        f"script: tools/figures/{script.name}",
        f"script_commit: {commit}",
        f"script_differs_from_commit: {'yes' if changed else 'no'}",
        f"python: {platform.python_version()}",
        f"numpy: {np.__version__}",
        f"matplotlib: {matplotlib.__version__}",
        f"n_axis: symlog, linear below n = {min([n for n in sizes if n > 0], default=1)}",
    ]
    (out_dir / "figure_sources.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
