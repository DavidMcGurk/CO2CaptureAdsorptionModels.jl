# Figure tooling

Scripts that draw the paper figures from the outputs of tested experiments. They only read numbers that a Julia experiment computed and wrote to a run directory; they compute nothing that is plotted (docs/plans/pse-gaussian-processes.md, Sec. 7, Figure, and question 15). They are run by hand. Nothing here is used by the package or by its tests.

## Files

- `learning_curves.py` draws the learning curves of the PSE Gaussian processes from a figure-data run of `experiments/gp_learning_curve_figure.jl`: one panel per output (rows: Pu, Re, beta) and measure (columns: mean NLPD, RMSE, coverage at 0.9 and at 0.95) against n, one line per mismatched plant (the mean over run orders) with its minimum-to-maximum range over run orders as a light band, and a dotted line at the nominal level on each coverage panel. Mild plants are drawn in blues with solid lines, severe plants in oranges with dashed lines, so the two kinds stay apart in greyscale; markers tell the plants of a kind apart. The n axis is symmetric-log: linear from 0 to the smallest positive n and logarithmic above, so that n = 0 (the nominal fit) is shown. It checks the header of `figure_data.csv` and that every output, plant, n and measure has one row. It writes `learning_curves_M1.pdf`, `learning_curves_M1.png` and `figure_sources.txt`: the figure-data run's ID (its directory name) with the commit and dirty flag of its `provenance.toml`, the learning runs named in its `sources.toml`, the SHA-256 of `figure_data.csv`, the script's git commit and whether the script differs from it, and the Python, numpy and matplotlib versions.
- `Dockerfile` pins the environment the scripts run in: the base image of `tools/reference/Dockerfile` (Python 3.13), git, and matplotlib with every package it installs at fixed versions.

## Drawing the M1 learning curves

From the repository root. First write the figure data (a run under `results/`, with provenance):

```sh
julia --project experiments/gp_learning_curve_figure.jl experiments/configs/gp/learning_figure_M1.toml
```

Build the environment once, then draw from that run directory into a directory of your choice:

```sh
docker build -t co2-figure-tools tools/figures
docker run --rm -v "$PWD":/repo -w /repo co2-figure-tools \
    python -I tools/figures/learning_curves.py results/gp_learning_curve_figure_<timestamp>_<commit> <output directory>
```

The figure and `figure_sources.txt` go to the output directory; the run directory is only read. Kept figures go to `figures/<figure>_<figure-data run ID>/` (git-ignored like `results/`; decided by the user, 2026-12-29), for example `figures/learning_curves_M1_gp_learning_curve_figure_<timestamp>_<commit>`, so each figure stays with its `figure_sources.txt` and names the run it was drawn from. A figure can always be redrawn from its run. The output directory must be a relative path inside the repository (only the repository is mounted; an absolute host path is written inside the container and lost). Run from the main checkout, not from a git worktree: a worktree's `.git` file points to a host path that is not mounted, so the script cannot read its commit and stops before drawing.
