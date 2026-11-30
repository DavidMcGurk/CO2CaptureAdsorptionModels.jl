# Reference-value tooling

The scripts that produced `test/reference/haghpanah2013.toml`, with the readings they took from the paper's figures, so that the file can be regenerated and audited. They are run by hand. Nothing here is used by the package or by its tests.

## Files

- `digitise_haghpanah2013.py` reads validation targets V1, V2, V6 and V9 off Figures 3, 4 and 8 of Haghpanah et al. 2013, from the images embedded in the PDF. It writes `readings.csv`, `figure8_hidden.csv`, `digitisation_log.txt` and one overlay image per figure, with every reading marked on the original.
- `build_reference_draft.py` writes the reference file from the spec's validation rows (printed values, converted to SI) and from `readings.csv` (digitised values). It stops if a printed value does not stand in its verified spec row.
- `haghpanah2013/` holds the output of the first script for the PDF named below, as used for the reference file.

The overlay images are not kept in git, because they reproduce figures from the paper. Regenerate them to check a reading against its figure.

## Regenerating

From the repository root, with the paper in `docs/papers/`:

```sh
python tools/reference/digitise_haghpanah2013.py \
    "docs/papers/Haghpanah et al. - 2013 - Multiobjective Optimization of a Four-Step Adsorption Process (Paper).pdf" \
    docs/papers/digitised/haghpanah2013
diff -r -x '*.png' docs/papers/digitised/haghpanah2013 tools/reference/haghpanah2013

python tools/reference/build_reference_draft.py docs/specs/haghpanah2013.md \
    tools/reference/haghpanah2013/readings.csv tools/reference/haghpanah2013/figure8_hidden.csv \
    /tmp/haghpanah2013.toml
diff /tmp/haghpanah2013.toml test/reference/haghpanah2013.toml
```

Both `diff` commands print nothing when the committed readings and the committed reference file are reproduced. `docs/papers/` is ignored by git, so the overlays written there stay local. The second script never writes into `test/reference/`: the maintainer copies its output there.

## Method

Each axis is calibrated from the two frame lines whose values the tick labels give, and the other tick marks are read back as a check (`digitisation_log.txt`). A reading is the centre of the drawn line. Its tolerance is two pixels in the value plus the local slope times two pixels in the abscissa, and is fixed before any comparison with a model. A curve hidden behind another one is not read there.

## Environment used

Python 3.13.18, numpy 2.5.3, scipy 1.18.1, Pillow 12.3.0, poppler 24.02.0 (`pdfimages`). PDF: the version of record, 17 pages, SHA-256 `6961ab83b0b47f26986e66f1eb36e27db5f00fa8cd83cf285d16753041311905`.
