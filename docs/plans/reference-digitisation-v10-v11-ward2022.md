# Plan: digitising haghpanah2013 V10, V11 and ward2022 V1, V2

Status: approved 2026-12-01. Branch `reference/digitise-v10-v11-ward2022`, started from the verified spec branch (1646299). 

The targets are verified in `docs/specs/haghpanah2013.md` (V10, V11) and `docs/specs/ward2022.md` (V1, V2). This plan only reads their values off the figures. The method is the one in `tools/reference/README.md`: each axis is calibrated from the two frame lines whose values the tick labels give, the other ticks are read back as a check, and the tolerance is fixed before any comparison with a model.

## 1. What is read

| Target | Figure (embedded image) | Read | Entries | Unit (SI) | Check, logged and not entered |
|---|---|---|---|---|---|
| haghpanah2013 V10 | Figure 9a, PDF page 10 (1000 × 1515 px, 300 ppi) | centre of each "UDS" (green diamond) and "WENO" (magenta circle) marker at N = 10, 20, 30, 50, 75, 100, 200, 300, on the purity and the recovery panel | up to 32 | 1 (percent ÷ 100) | the dashed "WENO N=1000" line, against V5's printed 88.74 % and 35.83 % |
| haghpanah2013 V11 | Figure 12, PDF page 13 (1000 × 681 px, 300 ppi) | centre of the leftmost marker of each of the five series (the lowest-energy point, spec V11) | 5 | mol m⁻³ s⁻¹ | its energy coordinate against Table 6 (V7); at 0.02 bar its productivity against V8's printed 0.49 |
| ward2022 V1 | Figure S1 left panel, SI page 9 (1475 × 770 px, 268 ppi, with an alpha mask) | top of each blue and orange bar | 10 | mol m⁻³ s⁻¹ | bar bottoms read back as 0 |
| ward2022 V2 | Figure S1 right panel | as V1 | 10 | J kg⁻¹ (kWh/t × 3600) | as V1 |

- **Tolerances**, as in the existing readings: two pixels in the value. For V11 the productivity is the abscissa, so two pixels in x. For V10 N is known exactly, so only the value is uncertain.
- **Hidden markers.** A marker covered by another series is not read and is listed with what covers it, as for Figure 8. In Figure 9a the WENO circles lie on or near the van Leer and Superbee markers for N ≥ 30, so some will be hidden. Figure 12's leftmost markers look free, except at 0.02 bar inside the dotted "VSA" box, whose dots must be masked first.
- **Bar tops.** Figure S1's bars are drawn with a black outline. The value is taken at the centre of the top outline stroke, the convention that the bottoms (value 0) are used to check.
- **V11 energies** are not entered: Table 6 prints them (V7). They check the reading only.

## 2. Code (tools only; nothing in `src/` or `test/`)

- `tools/reference/digitise_haghpanah2013.py`: add readers for Figure 9a and Figure 12, and widen the extracted page range to 5–13. The existing readings must come out byte-identical: rerun and `diff` against the committed `tools/reference/haghpanah2013/`.
- `tools/reference/digitise_ward2022.py`: new, for Figure S1. The `Axes`, `Reading` and `Report` classes move to a small shared module `tools/reference/digitise_common.py` rather than being copied.
- `tools/reference/build_reference_draft.py`:
  - order targets naturally (V1, V2, …, V10, V11), not as strings;
  - build a draft for either bibkey (`haghpanah2013`, `ward2022`) from its spec and readings;
  - write the `excluded` field. The builder does not write it today, while `test/reference/haghpanah2013.toml` has three entries excluded under D006, entered by hand. So the README's regenerate-and-diff check cannot come out empty at present. The builder takes the exclusions from a short list that cites D006, so the check comes out empty again.
- **Outputs:** `tools/reference/haghpanah2013/` (updated) and `tools/reference/ward2022/` (new): readings, hidden markers, log. Overlays go under `docs/papers/digitised/`, which is not in git.
- **`tools/reference/README.md`:** the new scripts, the commands, and the environment of section 4.

## 3. Checking and entering the values

Every reading is checked on its overlay; the drafts are then copied into `test/reference/haghpanah2013.toml` (updated) and `test/reference/ward2022.toml` (new). Nothing is written to `test/reference/` by the tools.

## 4. Environment

This Mac has no Python 3.13; the system Python is 3.9. The scripts run in a Docker `python:3.13` image with poppler and the versions in `tools/reference/README.md` (numpy 2.5.3, scipy 1.18.1, Pillow 12.3.0). The image digest is recorded in the README, so the run can be repeated. Nothing is installed on the Mac. The alternative is Homebrew `python@3.13` with a virtual environment.

## 5. After the readings

- **U2 (ward2022):** for each $p_L$, the ratio of the orange productivity bar (V1) to the Figure 12 minimum-energy productivity (V11), with its tolerance carried through. A ratio near $1-\varepsilon$ = 0.63 supports reading (c), one near 1 reading (d). At 0.02 bar the ratio is also computed against V8's printed 0.49. The result is the evidence for resolving U2 in the spec.
- **M5 lead** in `docs/setup-todo.md`: updated with the same numbers.

## 6. Not in this branch

No model runs and no changes to `src/` or `test/`. The comparison of the model with these values belongs to the validation tests of track A.
