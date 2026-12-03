# Reference-value tooling

The scripts that produced `test/reference/haghpanah2013.toml`, with the readings they took from the paper's figures, so that the file can be regenerated and audited. They are run by hand. Nothing here is used by the package or by its tests.

## Files

- `digitise_haghpanah2013.py` reads validation targets V1, V2, V6, V9, V10 and V11 off Figures 3, 4, 8, 9a and 12 of Haghpanah et al. 2013, from the images embedded in the PDF. Figures 9a and 12 are read by `haghpanah2013_figure9a.py` and `haghpanah2013_figure12.py`, which it imports. It writes `readings.csv`, `figure8_hidden.csv`, `figure9a_hidden.csv`, `digitisation_log.txt` and one overlay image per figure, with every reading marked on the original.
- `digitise_ward2022.py` reads validation targets V1 and V2 off Figure S1 of the supporting information of Ward and Pini 2022. It writes `readings.csv`, `figureS1_hidden.csv`, `digitisation_log.txt` and `overlay_figureS1.png`.
- `ward2022_u2_ratios.py` computes the evidence for ward2022 U2 from the committed readings: the ratio of each orange productivity bar of Figure S1 to the minimum-energy productivity of Haghpanah et al.'s Figure 12, and to V8 at 0.02 bar. Its output is `ward2022/u2_ratios.txt` (run it as `docker run --rm -v "$PWD":/repo co2-reference-tools python /repo/tools/reference/ward2022_u2_ratios.py /repo`).
- `digitise_common.py` holds what both scripts share: linear axes, readings, the log, pixel helpers, the tick-mark check and the CSV of readings.
- `build_reference_draft.py` writes the reference file of either paper from the spec's validation rows (printed values, converted to SI) and from `readings.csv` (digitised values). It stops if a printed value does not stand in its verified spec row. It also writes the `excluded` entries, with their reason. With `--new-only <reference.toml>` as its first arguments it writes only the entries whose id is not in that file, for the maintainer to review and add.
- `haghpanah2013/` and `ward2022/` hold the output of the scripts for the PDFs named below, as used for the reference files.
- `Dockerfile` pins the environment the scripts run in.

The overlay images are not kept in git, because they reproduce figures from the papers. Regenerate them to check a reading against its figure.

## Regenerating

From the repository root, with the papers in `docs/papers/`. Build the environment once:

```sh
docker build -t co2-reference-tools tools/reference
```

Then read the figures:

```sh
docker run --rm -e PYTHONPATH=/repo/tools/reference -v "$PWD":/repo -w /repo co2-reference-tools \
    python tools/reference/digitise_haghpanah2013.py \
    "docs/papers/Haghpanah et al. - 2013 - Multiobjective Optimization of a Four-Step Adsorption Process (Paper).pdf" \
    docs/papers/digitised/haghpanah2013
docker run --rm -e PYTHONPATH=/repo/tools/reference -v "$PWD":/repo -w /repo co2-reference-tools \
    python tools/reference/digitise_ward2022.py "docs/papers/Ward and Pini - 2022 (SI).pdf" docs/papers/digitised/ward2022
diff -r -x '*.png' docs/papers/digitised/haghpanah2013 tools/reference/haghpanah2013
diff -r -x '*.png' docs/papers/digitised/ward2022 tools/reference/ward2022
```

Build the reference drafts and compare them with the committed files:

```sh
docker run --rm -v "$PWD":/repo -w /repo co2-reference-tools python tools/reference/build_reference_draft.py \
    docs/specs/haghpanah2013.md tools/reference/haghpanah2013/readings.csv \
    tools/reference/haghpanah2013/figure8_hidden.csv tools/reference/haghpanah2013/figure9a_hidden.csv \
    docs/papers/digitised/haghpanah2013.toml
docker run --rm -v "$PWD":/repo -w /repo co2-reference-tools python tools/reference/build_reference_draft.py \
    docs/specs/ward2022.md tools/reference/ward2022/readings.csv tools/reference/ward2022/figureS1_hidden.csv \
    docs/papers/digitised/ward2022.toml
diff docs/papers/digitised/haghpanah2013.toml test/reference/haghpanah2013.toml
diff docs/papers/digitised/ward2022.toml test/reference/ward2022.toml
```

All four `diff` commands print nothing when the committed readings and the committed reference files are reproduced. `docs/papers/` is ignored by git, so what is written there stays local. The builder never writes into `test/reference/`: the maintainer copies its output there.

## Method

Each axis is calibrated from the two frame lines whose values the tick labels give, and the other tick marks are read back as a check (`digitisation_log.txt`). A reading is the centre of the drawn line. Its tolerance is two pixels in the value plus the local slope times two pixels in the abscissa, and is fixed before any comparison with a model. A curve or marker that another series covers is not read there, with one exception: a sample point of Figure 8 hidden behind another curve is read as the value of the covering curve, with half the sum of the two line widths plus 1 px for their blended edges added to the tolerance, since the hidden line can lie anywhere under the covering one or show at its edge. Near the feed end of Figure 8 (Z = 0.01 and 0.025) a point is read only where the curve is seen whole, is straight within 1 px over the 3 px reading window, and has the same slope within 3 px and within 8 px to 0.25 px per px, so that the slope in its tolerance is the local one; a hidden point there is not read. Figure 9a's markers are fitted to their visible outline, Figure 12's to the outline of their legend marker, and a bar of Figure S1 is read at the centre of its top outline.

## Environment used

The `Dockerfile`: Python 3.13.18 (`python:3.13-slim` at digest `sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7`), numpy 2.5.3, scipy 1.18.1, Pillow 12.3.0, poppler 25.03.0 (`pdfimages`). The readings of Figures 3, 4 and 8 were first taken with poppler 24.02.0 outside Docker; this environment reproduces them byte for byte.

PDFs: Haghpanah et al. 2013, the version of record, 17 pages, SHA-256 `6961ab83b0b47f26986e66f1eb36e27db5f00fa8cd83cf285d16753041311905`. Ward and Pini 2022, supporting information, 22 pages, SHA-256 `45516b5e6abc5c82175e0323b126e9e2b6758ffc55b69b8b6de0d08004162c7b`.
