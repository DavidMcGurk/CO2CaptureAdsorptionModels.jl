"""Evidence for ward2022 U2: the ratio of each orange productivity bar of Ward and Pini's
Figure S1 (ward2022 V1) to the productivity of the minimum-energy point of the same p_L in
Haghpanah et al.'s Figure 12 (haghpanah2013 V11), and at 0.02 bar to the productivity
printed in haghpanah2013 V8.

    python ward2022_u2_ratios.py <repository root>

Reads the committed readings (tools/reference/*/readings.csv), the bed voidage from the
signed row of docs/specs/haghpanah2013.md, Sec. 8.2, and V8 from
test/reference/haghpanah2013.toml. The tolerance of a ratio is the worst case of its two
readings' tolerances: r (a_1/v_1 + a_2/v_2). Prints a table; changes nothing.
"""

import csv
import sys
import tomllib
from pathlib import Path

P_L = ("0.02", "0.03", "0.05", "0.07", "0.1")


def spec_bed_voidage(spec: Path) -> float:
    rows = [line for line in spec.read_text(encoding="utf-8").splitlines()
            if line.startswith("| $\\varepsilon$ | \"column void fraction\"") and "DM " in line]
    if len(rows) != 1:
        raise SystemExit("haghpanah2013 spec: no single signed row for the column void fraction")
    return float(rows[0].split("|")[5])


def readings(path: Path) -> dict[str, tuple[float, float]]:
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["id"]: (float(r["value"]), float(r["atol"])) for r in csv.DictReader(fh)}


def ratio(num: tuple[float, float], den: tuple[float, float]) -> tuple[float, float]:
    r = num[0] / den[0]
    return r, r * (num[1] / num[0] + den[1] / den[0])


def main(root: str) -> None:
    base = Path(root)
    eps = spec_bed_voidage(base / "docs/specs/haghpanah2013.md")
    hag = readings(base / "tools/reference/haghpanah2013/readings.csv")
    ward = readings(base / "tools/reference/ward2022/readings.csv")
    ref = {e["id"]: e for e in tomllib.loads((base / "test/reference/haghpanah2013.toml").read_text(encoding="utf-8"))["reference"]}
    v8 = (ref["v8-productivity"]["value"], ref["v8-productivity"]["atol"])

    print(f"1 - epsilon = {1 - eps:.2f} (epsilon = {eps}, haghpanah2013 Table 3, spec 8.2)")
    print(f"{'p_L [bar]':>9} {'orange V1':>10} {'V11':>8} {'ratio':>7} {'tolerance':>9}  within tolerance of 1 - epsilon")
    for p in P_L:
        orange = ward[f"v1-productivity-orange-pl{p}bar"]
        v11 = hag[f"v11-productivity-pl{p}bar"]
        r, tol = ratio(orange, v11)
        print(f"{p:>9} {orange[0]:10.4f} {v11[0]:8.3f} {r:7.3f} {tol:9.3f}  {abs(r - (1 - eps)) <= tol}")
    r, tol = ratio(ward["v1-productivity-orange-pl0.02bar"], v8)
    print(f"0.02 bar against V8 (printed {v8[0]} ± {v8[1]}): ratio {r:.3f} ± {tol:.3f}, within tolerance of 1 - epsilon: {abs(r - (1 - eps)) <= tol}")
    for p in P_L:
        orange, blue = ward[f"v1-productivity-orange-pl{p}bar"], ward[f"v1-productivity-blue-pl{p}bar"]
        print(f"blue / orange at {p} bar: {blue[0] / orange[0]:.3f}")


if __name__ == "__main__":
    main(sys.argv[1])
