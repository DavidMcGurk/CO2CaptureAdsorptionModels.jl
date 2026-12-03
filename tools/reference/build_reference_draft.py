"""Draft test/reference/<bibkey>.toml from a spec's validation targets.

    python build_reference_draft.py [--new-only <reference.toml>] <docs/specs/<bibkey>.md> <readings.csv> <hidden.csv>... <output.toml>

The bibkey is the spec's file name: haghpanah2013 or ward2022. Printed targets
(haghpanah2013 V3, V4, V5, V7, V8) are entered here and each printed number is checked to
occur in the spec's own row for that target, so a typing slip stops the script. Digitised
targets come from readings.csv, written by digitise_<bibkey>.py; each hidden.csv lists
the points of one figure that another curve covers, and is only counted. Entries this
project cannot test carry `excluded` with the reason (test/reference/README.md). Values
are converted to SI with exact decimal arithmetic.

With --new-only, only the entries whose id is not in the given reference file are written,
under a short header, for the maintainer to review and add to that file.
"""

import csv
import json
import sys
import tomllib
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

J_PER_KG_PER_KWH_PER_T = Decimal(3600)  # 1 kWh/t = 3.6e6 J / 1e3 kg, spec 8.6


@dataclass(frozen=True)
class Printed:
    id: str
    target: str
    quantity: str
    conditions: str
    printed: str
    spec_row: str
    spec_text: str
    factor: Decimal
    unit: str
    half_last_digit: Decimal
    source: str
    basis: str
    note: str = ""
    bound: str = ""


PERCENT = Decimal("0.01")
PRINTED = [
    Printed("v3-tau-co2-front", "V3", "time of the breakthrough of the CO2 front at the column exit",
            "V3: breakthrough of 7.1, WENO, N = 2000", "520", "| V3 |", "t ∼ 520 s", Decimal(1), "s", Decimal(5),
            'Sec. 5, p. 4254 ("t ∼ 520 s")', "printed as approximate, to the nearest 10 s: half the last printed digit",
            "the level of the front that this time refers to is not stated; the v2-tau-y entries give the front at fixed levels"),
    Printed("v4-tau-heat-front", "V4", "time of the second transition at the column exit, the elution of the heat front",
            "V4: breakthrough of 7.1, WENO, N = 2000", "3600", "| V4 |", "around 3600 s", Decimal(1), "s", Decimal(50),
            'Sec. 5, p. 4254 ("around 3600 s")', "printed as approximate, to the nearest 100 s: half the last printed digit",
            "the level of the front that this time refers to is not stated; the v2-tau-y entries give the front at fixed levels"),
    Printed("v5-purity", "V5", "CO2 purity at cyclic steady state",
            "V5: base case of Table 4, WENO, N = 1000, 500 cycles", "88.74", "| V5 |", "88.74 %; 35.83 %", PERCENT, "1", Decimal("0.005"),
            "Sec. 6.1, p. 4257 (88.74 %)", "rounding of the printed value: half the last printed digit"),
    Printed("v5-recovery", "V5", "CO2 recovery at cyclic steady state",
            "V5: base case of Table 4, WENO, N = 1000, 500 cycles", "35.83", "| V5 |", "88.74 %; 35.83 %", PERCENT, "1", Decimal("0.005"),
            "Sec. 6.1, p. 4257 (35.83 %)", "rounding of the printed value: half the last printed digit"),
]
for p_low, energy in (("0.005", "213.22"), ("0.01", "176.14"), ("0.02", "148.96"), ("0.03", "201.50"),
                      ("0.05", "298.92"), ("0.07", "388.68"), ("0.1", "499.65")):
    PRINTED.append(Printed(
        f"v7-energy-pl{p_low}bar", "V7", "total energy per mass of CO2 captured, Eq. (70)",
        f"V7: Table 6 row P_L = {p_low} bar (spec 8.6), PVSA, t_press = 20 s", energy, f"| $P_L$ = {p_low} bar |", f"| {energy} |  DM ",
        J_PER_KG_PER_KWH_PER_T, "J/kg", Decimal("0.005"), f"Table 6, p. 4261 ({energy} kWh/t)",
        "rounding of the printed value: half the last printed digit, 0.005 kWh/t"))
    for name in ("purity", "recovery"):
        PRINTED.append(Printed(
            f"v7-{name}-min-pl{p_low}bar", "V7", f"CO2 {name} at cyclic steady state, lower bound",
            f"V7: Table 6 row P_L = {p_low} bar (spec 8.6), PVSA, t_press = 20 s", "90", "| V7 |",
            "purity ≥ 90 % and recovery ≥ 90 %", PERCENT, "1", Decimal("0.5"), f"Sec. 7.2 and Table 6, p. 4261 ({name} ≥ 90 %)",
            "rounding of the printed value: half the last printed digit, 0.5 percentage points",
            "one-sided: the result must be at least value - atol", "lower"))
PRINTED += [
    Printed("v8-energy-min", "V8", "minimum energy per mass of CO2 captured",
            "V8: VSA, Table 6 row P_L = 0.02 bar", "149", "| V8 |", "149 kWh/t of CO2 captured", J_PER_KG_PER_KWH_PER_T, "J/kg", Decimal("0.5"),
            "Sec. 8, item 2, p. 4262 (149 kWh/t)", "rounding of the printed value: half the last printed digit, 0.5 kWh/t",
            "needs M5 (molar mass of CO2)"),
    Printed("v8-productivity", "V8", "productivity, Eq. (71)",
            "V8: VSA, Table 6 row P_L = 0.02 bar", "0.49", "| V8 |", "0.49 mol of CO2/m3 of adsorbent/s", Decimal(1), "mol/(m3 s)", Decimal("0.005"),
            "Sec. 8, item 2, p. 4262 (0.49 mol of CO2 per m3 of adsorbent per s)", "rounding of the printed value: half the last printed digit",
            "needs M6 (the adsorbent volume in Eq. 71)"),
    Printed("v8-energy-penalty", "V8", "energy penalty, Eq. (72)",
            "V8: VSA, Table 6 row P_L = 0.02 bar", "11", "| V8 |", '"11%"', PERCENT, "1", Decimal("0.5"),
            "Sec. 8, item 2, p. 4262 (11 %)", "rounding of the printed value: half the last printed digit, 0.5 percentage points",
            "needs M7 (the basis of the energy penalty)"),
]

HEADER = """\
# Reference values for docs/specs/haghpanah2013.md, validation targets V1 to V11.
#
# Generated by build_reference_draft.py. Printed values are taken from the spec's rows
# and converted to SI. Digitised values come from digitise_haghpanah2013.py, which reads
# the figure images embedded in the PDF and marks every reading on an overlay of the figure.
#
# Notes:
#   1. Every tolerance covers only how exactly the value is known from the paper: rounding
#      for printed values, reading error for digitised ones. None allows for a model
#      whose discretisation and time integration differ from the source (deviations
#      D003, D004).
#   2. {n_4bc} of the {n_v2} V2 entries come from the close-ups in Figure 4b and 4c, where the
#      N = 2000 curve is read from a bundle of curves. The {n_v9} V9 entries are the UDS curve
#      (N = 200) of the same panels, the paper's result for the scheme of deviation D003.
#   3. The {n_bound} V7 purity and recovery entries are lower bounds, marked bound = "lower"
#      (README.md): the result must be at least value - atol.
#   4. V3 and V4 are printed as approximate and without the level that defines the front;
#      the v2-tau-y entries give the same fronts at fixed levels.
#   5. All targets except V1 depend on the heat of adsorption (M1). V8 also needs M5 to M7;
#      V11 needs M6 (the adsorbent volume in Eq. 71).
#   6. {n_hidden} points of the pressurisation curves in Figure 8 are hidden behind other curves.
#      {n_covering} are read from the covering curve, with the half widths of both lines and 1 px
#      for blended edges added to the tolerance (each says so in its note). Hidden points without
#      an entry: {n_hidden_unread}. Near the feed end (Z = 0.01, 0.025) a curve is read only where
#      the image resolves it; the points not read, and why, are in digitisation_log.txt.
#      The UDS curve has no entry where the other curves cover it.
#   7. V2 and V9 times are the figure's dimensionless time (unit 1); V3 and V4 are in
#      seconds. The two are numerically equal for this case (spec A3).
#   8. The {n_v10} V10 entries are the UDS and WENO markers of Figure 9a, for the V5 base case
#      (spec U10). {n_hidden_9a} markers covered by another scheme have no entry. The dashed
#      WENO N = 1000 line was read only as a check against V5 (digitisation_log.txt).
#   9. The {n_v11} V11 entries are the productivities of the lowest-energy point of each Figure 12
#      curve. Their energies are printed in Table 6 (V7) and were read only as a check.
#  10. The {n_excluded} entries with `excluded` are not tested; each gives its reason (deviation D006).
"""

HEADER_WARD2022 = """\
# Reference values for docs/specs/ward2022.md, validation targets V1 and V2.
#
# Generated by build_reference_draft.py. The values come from digitise_ward2022.py, which
# reads Figure S1 of the supporting information from the image embedded in the PDF and
# marks every reading on an overlay of the figure.
#
# Notes:
#   1. Every tolerance covers only how exactly the value is read from the figure: two
#      pixels in the value. A bar's value is the centre of its top outline.
#   2. Blue bars are Ward and Pini's model; orange bars are "the modelling of Haghpanah et
#      al. (2013)" (caption, SI p. 9): its Table 6 energies, and the productivities of the
#      minimum-energy points of its Figure 12 multiplied by 1 - epsilon, on the bed volume
#      of SI Eq. (39) (spec U2).
#   3. V2 energies are converted from kWh/tonne to J/kg (x 3600).
"""

D006 = "D006: P_L = 500 Pa is below Mocca.jl's fixed pressure floor of 1000 Pa"
EXCLUDED = {
    "haghpanah2013": {f"v7-{name}-pl0.005bar": D006 for name in ("energy", "purity-min", "recovery-min")},
    "ward2022": {},
}


def target_order(target: str) -> tuple[str, int]:
    """V1, V2, ..., V9, V10, V11: by number, not as strings."""
    return target[0], int(target[1:])


def entry(fields: dict[str, str | Decimal], note: str, excluded: str = "") -> list[str]:
    lines = ["", "[[reference]]"]
    for key, value in fields.items():
        lines.append(f"{key} = {value}" if isinstance(value, Decimal) else f"{key} = {json.dumps(value, ensure_ascii=False)}")
    if note:
        lines.append(f"# {note}")
    if excluded:
        lines.append(f"excluded = {json.dumps(excluded, ensure_ascii=False)}")
    return lines


def number(value: Decimal) -> Decimal:
    """A TOML float: plain notation with a decimal point."""
    value = value.normalize()
    return value.quantize(Decimal("0.1")) if value == value.to_integral() else Decimal(format(value, "f"))


def main(spec_path: str, readings_path: str, hidden_paths: list[str], out_path: str, known_path: str = "") -> None:
    bibkey = Path(spec_path).stem
    known = {e["id"] for e in tomllib.loads(Path(known_path).read_text(encoding="utf-8"))["reference"]} if known_path else set()
    if bibkey not in EXCLUDED:
        raise SystemExit(f"unknown bibkey {bibkey!r}: expected one of {', '.join(EXCLUDED)}")
    excluded = EXCLUDED[bibkey]
    printed = PRINTED if bibkey == "haghpanah2013" else []
    spec_lines = Path(spec_path).read_text(encoding="utf-8").splitlines()
    by_target: dict[str, list[list[str]]] = {}
    sources: list[tuple[str, str]] = []
    n_covering = 0

    for p in printed:
        rows = [line for line in spec_lines if line.startswith(p.spec_row) and "DM " in line]
        if len(rows) != 1 or p.spec_text not in rows[0] or p.printed not in p.spec_text:
            raise SystemExit(f"{p.id}: {p.spec_text!r} not found in exactly one verified spec row starting {p.spec_row!r}")
        fields = {
            "id": p.id, "quantity": p.quantity, "conditions": p.conditions,
            "value": number(Decimal(p.printed) * p.factor), "bound": p.bound, "unit": p.unit, "rtol": Decimal("0.0"),
            "atol": number(p.half_last_digit * p.factor), "source": p.source, "obtained": "printed",
            "tolerance_basis": p.basis,
        }
        if not p.bound:
            del fields["bound"]
        if p.id not in known:
            by_target.setdefault(p.target, []).append(entry(fields, p.note, excluded.get(p.id, "")))

    with open(readings_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            fields = {
                "id": r["id"], "quantity": r["quantity"], "conditions": f"{r['target']}: {r['conditions']}",
                "value": number(Decimal(r["value"])), "unit": r["unit"], "rtol": Decimal("0.0"),
                "atol": number(Decimal(r["atol"])), "source": r["source"], "obtained": "digitised",
                "tolerance_basis": r["tolerance_basis"],
            }
            if r["id"] not in known:
                by_target.setdefault(r["target"], []).append(entry(fields, r["note"], excluded.get(r["id"], "")))
            sources.append((r["target"], r["source"]))
            n_covering += r["note"].startswith("read from the covering curve")

    n_hidden = {}
    for hidden_path in hidden_paths:
        with open(hidden_path, newline="", encoding="utf-8") as fh:
            n_hidden[Path(hidden_path).stem] = sum(1 for _ in csv.DictReader(fh))
    v2 = [source for target, source in sources if target == "V2"]
    open_rows = []
    for target in sorted(by_target, key=target_order):
        rows = [line for line in spec_lines if line.startswith(f"| {target} |")]
        if len(rows) != 1:
            raise SystemExit(f"the spec does not have exactly one row for {target}")
        if "DM " not in rows[0] or (bibkey == "haghpanah2013" and target == "V2" and "| Figure 4a–c |" not in rows[0]):
            open_rows.append(target)
    if known_path:
        header = (f"# Draft entries for docs/specs/{bibkey}.md that are not in {Path(known_path).name}.\n#\n"
                  "# Generated by build_reference_draft.py --new-only, for the maintainer to review and add.\n")
    elif bibkey == "haghpanah2013":
        header = HEADER.format(n_v2=len(v2), n_4bc=sum(not source.startswith("Figure 4a") for source in v2),
                               n_hidden=n_hidden["figure8_hidden"], n_covering=n_covering,
                               n_hidden_unread=n_hidden["figure8_hidden"] - n_covering, n_hidden_9a=n_hidden.get("figure9a_hidden", 0),
                               n_v9=sum(target == "V9" for target, _ in sources),
                               n_v10=sum(target == "V10" for target, _ in sources),
                               n_v11=sum(target == "V11" for target, _ in sources),
                               n_bound=sum(bool(p.bound) for p in PRINTED), n_excluded=len(excluded))
    else:
        header = HEADER_WARD2022
    lines = [header, f'bibkey = "{bibkey}"', f'spec = "docs/specs/{bibkey}.md"']
    for target in sorted(by_target, key=target_order):
        lines += ["", f"# ---- {target} " + "-" * 70]
        for block in by_target[target]:
            lines += block
    Path(out_path).write_text("\n".join(lines) + "\n", encoding="utf-8")

    parsed = tomllib.loads(Path(out_path).read_text(encoding="utf-8"))["reference"]
    ids = [e["id"] for e in parsed]
    if len(set(ids)) != len(ids):
        raise SystemExit("duplicate ids")
    missing = set() if known_path else set(excluded) - set(ids)
    if missing:
        raise SystemExit(f"excluded ids with no entry: {sorted(missing)}")
    counts = {t: len(by_target[t]) for t in sorted(by_target, key=target_order)}
    print(f"{len(parsed)} entries written and parsed back: {counts}")
    if open_rows:
        print(f"spec rows without a verification mark, to be verified before these entries are entered: {', '.join(open_rows)}")


if __name__ == "__main__":
    args, known_path = sys.argv[1:], ""
    if args[:1] == ["--new-only"]:
        known_path, args = args[1], args[2:]
    if len(args) < 4:
        raise SystemExit(__doc__)
    main(args[0], args[1], args[2:-1], args[-1], known_path)
