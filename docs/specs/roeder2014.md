# roeder2014: Part-load flue-gas CO2 content and flue-gas mass flow of a hard-coal plant

Status: verified

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: V. Roeder and A. Kather, "Part Load Behaviour of Power Plants with a Retrofitted Post-Combustion CO2 Capture Process", Energy Procedia 51 (2014) 207–216. 7th Trondheim CCS Conference, TCCS-7, June 5-6 2013, Trondheim, Norway.
- DOI: 10.1016/j.egypro.2014.07.024
- Supporting information: none.
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Roeder and Kather (2013) Paper.pdf` (10 PDF pages).

Page references use the journal's page numbers (207–216), followed by the PDF page of the local copy in brackets. In the local copy, p. 207 is PDF page 1 and p. 216 is PDF page 10.

The local copy is the version of record: its masthead reads "Energy Procedia 51 (2014) 207 – 216" (p. 207 [PDF p. 1]), every running header reads "Volker Roeder and Alfons Kather / Energy Procedia 51 (2014) 207 – 216", and the footer prints "doi:10.1016/j.egypro.2014.07.024" (p. 207 [PDF p. 1]). The copyright line reads "© 2013 Published by Elsevier Ltd." (p. 207 [PDF p. 1]); the year 2013 is the conference year and the copyright year, not the volume year, which is 2014. Journal, volume, pages and DOI agree with the expected citation.

## 2. Scope
Only what an MPC training-data design needs to relate the feed to capture to the load of the emitting plant: the flue-gas CO2 content and flue-gas mass flow against load (Figure 3), used as ratios to their full-load values; the definition of load; the minimum load considered and why; and the reference plant they describe. From Sec. 3, 3.1 and 4.1 and Figure 3 (pp. 209–211 [PDF pp. 3–5]).

Not transcribed: the steam-cycle parameters and model details (live steam and reheat parameters, condenser pressure, feed-water pre-heating, IP/LP crossover pressure, mill and air pre-heater arrangement, turbine and heat-exchanger characteristic lines, the load-dependent leakage of the regenerative heat exchangers, the environment, coal and cooling-water temperatures, p. 210 [PDF p. 4]); the flue-gas temperatures downstream of the economiser and behind the air pre-heater versus load (p. 210 [PDF p. 4]); the CCS specification at each load level, that is the capture rate, the CO2 purity and the compression pressure, and the capture rate in general (p. 209 [PDF p. 3]); the maximum overall net efficiency of today's hard-coal plants (p. 208 [PDF p. 2]); the PCC process design, solvent, L/G optimisation and its results (Sec. 2.2 from Figure 1 on, Sec. 3.2, Sec. 4.2, Figures 4–9); CO2 compression (Sec. 3.2, 4.4, Figures 12–13); the IP/LP crossover pressure study (Sec. 4.3, Figures 10–11); balancing power and reduced capture rate (Sec. 4.5, Figures 14–15); efficiencies and auxiliary power of the conventional plant (p. 208, p. 211, Figure 2); the fuel, coal composition, lower calorific value and gross electric output (pp. 208, 210); the air ratio (p. 210); the flue-gas constituents and the typical CO2 content of hard-coal plants (p. 208); the specific CO2 emissions with and without PCC (p. 212 [PDF p. 6], Figure 5); Sec. 5 Summary and Outlook (p. 215 [PDF p. 9]).

The paper gives no flue-gas water content, no ramp rates and no load patterns (M1–M3). It reports steady-state simulations only (Section 9.1).

## 3. Nomenclature
Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n), (SI Table n); (3) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $`k_i`$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted.

The paper has no Nomenclature section and no numbered equations. The rows name quantities the paper describes in words.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| load | "The part load of the power plant is defined as the thermal input at part load divided by the nominal thermal input at full load." (p. 209 [PDF p. 3]); see 10.1 | — (fraction; paper: %) | `load` | DM 14/12/26|
| CO2 content of the flue gas | "the CO2 content of the flue gas" (p. 211 [PDF p. 5]); "CO2 content in vol%" (Figure 3, axis label). Paper quantity: a volume fraction (vol%). Spec wording: converted to a mole fraction under the ideal-gas assumption (assumption 1 in Section 4). Basis: "(wet)" is printed for the full-load value (p. 211), not for the part-load value or the Figure 3 series (U1); the basis is given per row in 8.2 | mol/mol (paper: vol%) | `y_CO2` | DM 14/12/26|
| flue gas mass flow | "The flue gas mass flow" (p. 211 [PDF p. 5]); "flue gas mass flow in kg/s" (Figure 3, axis label) | kg/s | `m_dot_flue_gas` | DM 14/12/26|

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | Spec wording: a volume fraction in vol% is converted to a mole fraction by dividing by 100, which assumes ideal-gas behaviour of the flue gas. The paper does not state this. | — | DM 14/12/26|
| 2 | Part-load operating points are steady states: "the steady-state simulations" (p. 209 [PDF p. 3]); "The steady state part load behaviour of post-combustion CO2 capture with MEA has been evaluated under realistic boundary conditions." (p. 215 [PDF p. 9]) | 209, 215 | DM 14/12/26|

## 5. Governing equations
None in scope. The paper has no numbered equations.

## 6. Constitutive relations and correlations
None in scope.

## 7. Boundary and initial conditions
None in scope.

## 8. Parameters
The paper has no tables; every value below is from the running text. Percentages of a quantity are converted to fractions by dividing by 100.

### 8.1 Reference plant (Sec. 3.1)

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| — | Plant: "The model is based on data of the concept study “Reference Power Plant North Rhine-Westphalia” [8]." Ref. [8]: "Meier, H-J et al (2004): Reference Power Plant North Rhine Westphalia (RPP NRW). VGB PowerTech, 5/2004, 76–89" | — | — | — | — | text, p. 210 [PDF p. 4]; ref. list p. 216 [PDF p. 10] | DM 14/12/26|

### 8.2 Flue gas: full-load and part-load values (Sec. 4.1, Figure 3)

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| — | CO2 content of the flue gas at full load (100 % load): "At full load the CO2 content of the flue gas, shown in Figure 3, is 13.6vol% (wet)" | 13.6 | vol% (wet) | 13.6/100 = 0.136 (assumption 1) | mol/mol, wet basis | text, p. 211 [PDF p. 5]; Figure 3 | DM 14/12/26|
| — | CO2 content of the flue gas at 40 % load: "reduces in part load due to higher air ratio and higher leakages in the air pre-heater to 10.3vol%" (basis not restated, U1) | 10.3 | vol% | 10.3/100 = 0.103 (assumption 1) | mol/mol | text, p. 211 [PDF p. 5]; Figure 3 | DM 14/12/26|
| — | Load at which 10.3 vol% applies: not stated in the sentence; Figure 3 shows about 10.3 vol% at its lowest load point, 40 % (U4) | 40 | % | 0.40 | — (fraction of nominal thermal input) | Figure 3, p. 211 [PDF p. 5] | DM 14/12/26|
| — | Flue-gas mass flow at full load: "The flue gas mass flow is 564.7 kg/s at full load" (location in the flue-gas path not stated, U2) | 564.7 | kg/s | 564.7 | kg/s | text, p. 211 [PDF p. 5]; Figure 3 | DM 14/12/26|
| — | Flue-gas mass flow at 40 % load, as a fraction of the full-load value: "and reduces to 52.9% at 40 % load" | 52.9 | % (of the full-load value) | 52.9/100 = 0.529 | — (fraction of full-load flue-gas mass flow) | text, p. 211 [PDF p. 5]; Figure 3 | DM 14/12/26|
| — | CO2 content and flue-gas mass flow at 50, 60, 70, 80 and 90 % load: plotted in Figure 3, not printed; see 11.1 | digitise | vol%; kg/s | — | mol/mol; kg/s | Figure 3, p. 211 [PDF p. 5] | DM 14/12/26|

### 8.3 Load range (Sec. 3)

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| — | Minimum load considered: "Operation below the once-through minimum load (approx. 40%) of the boiler is not considered." | approx. 40 | % | 40/100 = 0.40 | — (fraction of nominal thermal input) | text, p. 209 [PDF p. 3] | DM 14/12/26|
| — | Load points studied: 40, 50, 60, 70, 80, 90, 100 % (spec wording: the load-axis points of Figures 2–5, 8, 9, 13 and 15; Figure 11 plots only 40, 60, 80 and 100 %) | 40, 50, 60, 70, 80, 90, 100 | % | 0.40, 0.50, …, 1.00 | — | Figures 2, 3, p. 211 [PDF p. 5] | DM 14/12/26|

### 8.4 Derived values
Not printed in the paper; each is computed from printed values by the formula given (spec wording). The numerical values are computed in code, not copied here.

| Symbol | Description | Formula | Inputs | SI unit | Verified |
|---|---|---|---|---|---|
| — | Ratio of flue-gas CO2 content at 40 % load to full load | `y_CO2` at 40 % load / `y_CO2` at 100 % load | 0.103 and 0.136 (8.2); valid only if both are on the same basis (U1) | — | DM 14/12/26|

### 8.5 Not given in the paper
Each row cites its open item in section 12.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| — | Flue-gas water content, at any load (needed for a wet-to-dry conversion) | not given (M1) | — | — | — | — | DM 14/12/26|
| — | Load ramp rates | not given (M2) | — | — | — | — | DM 14/12/26|
| — | Load patterns (durations at load levels) | not given (M3) | — | — | — | — | DM 14/12/26|

## 9. Numerical method used in the source

### 9.1 Steady-state simulation tools
- Page: 209 [PDF p. 3]
- Verified: DM 14/12/26

- "For each sub-process the most suitable simulation tools for the steady-state simulations are chosen, Ebsilon®Professional for the overall power plant and the CO2 compression and Aspen Plus® for the CO2 capture process." (p. 209 [PDF p. 3])
- No transient or ramping behaviour is simulated (spec wording); the part-load results are a sequence of steady states (assumption 2).

## 10. Reported quantities and their definitions

### 10.1 Load

| Quantity | Definition | Eq. | Page | Verified |
|---|---|---|---|---|
| part load | "The part load of the power plant is defined as the thermal input at part load divided by the nominal thermal input at full load." Spec wording: load is a thermal-input fraction, not an electrical-output fraction. | — | 209 [PDF p. 3] | DM 14/12/26|

## 11. Validation targets
Results that the MPC training-data design can cite. The conventional plant (no PCC) is the case: Figure 3 is "CO2 content in flue gas and flue gas mass flow in the conventional power plant in dependence on the load." (p. 211 [PDF p. 5]).

### 11.1 Flue gas versus load, conventional plant (Figure 3)

| ID | Figure or Table | Operating conditions | Quantity | Value | Printed or digitised | Page | Verified |
|---|---|---|---|---|---|---|---|
| V1 | Text, Figure 3 | 100 % load | CO2 content of the flue gas | 13.6 vol% (wet) | printed | 211 [PDF p. 5] | DM 14/12/26|
| V2 | Text, Figure 3 | 40 % load (U4) | CO2 content of the flue gas | 10.3 vol% (basis U1) | printed | 211 [PDF p. 5] | DM 14/12/26|
| V3 | Figure 3 | 50, 60, 70, 80, 90 % load | CO2 content of the flue gas | — | digitise (left axis 9–14 vol%, gridlines every 1 vol%; filled squares) | 211 [PDF p. 5] | DM 14/12/26|
| V4 | Text, Figure 3 | 100 % load | flue-gas mass flow | 564.7 kg/s | printed | 211 [PDF p. 5] | DM 14/12/26|
| V5 | Text, Figure 3 | 40 % load | flue-gas mass flow, fraction of full-load value | 52.9 % | printed | 211 [PDF p. 5] | DM 14/12/26|
| V6 | Figure 3 | 50, 60, 70, 80, 90 % load | flue-gas mass flow | — | digitise (right axis 200–700 kg/s, gridlines every 100 kg/s; open circles) | 211 [PDF p. 5] | DM 14/12/26|

Notes: Figure 3 has two y axes; the CO2 content series (filled squares, legend "CO2 content") is read on the left axis and the flue-gas mass flow series (open circles, legend "flue gas mass flow") on the right axis. Both series are plotted at 40, 50, …, 100 % load. Digitised values at 100 % and 40 % should be checked against V1, V2, V4 and V5.

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

### 12.1 Errata (E)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|

### 12.2 Ambiguities (A)

None.

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Basis (wet or dry) of the part-load CO2 contents, p. 211 [PDF p. 5]; Figure 3 | "(wet)" is printed for 13.6 vol% at full load, but not for 10.3 vol%; the Figure 3 axis label "CO2 content in vol%" names no basis. | (a) wet, as at full load; (b) dry | (a): wet, as at full load. Evidence: the sentence says the CO2 content "reduces in part load ... to 10.3vol%" (p. 211), continuing from the full-load value 13.6 vol% (wet); Figure 3 plots every load as one series on one axis with one label. | DM 14/12/26|
| U2 | Location of the flue gas to which the CO2 content and mass flow refer, p. 211 [PDF p. 5] | Not stated whether the values are at the boiler or economiser outlet, after the air pre-heater, after the FGD, or at the absorber inlet. The air pre-heater leakage named as a cause of the CO2 decrease (p. 211) implies a point downstream of the air pre-heater; the FGD is "wet" (p. 208), so the water content, and with it the wet CO2 fraction and the mass flow, differ before and after it. | (a) downstream of the air pre-heater, before flue-gas treatment; (b) after the wet FGD / absorber inlet; (c) other | (a): downstream of the air pre-heater, before flue-gas treatment. Evidence: the paper explains the part-load decrease by "higher leakages in the air pre-heater" (p. 211), which acts only downstream of the pre-heater. The disturbance design uses Figure 3 only as ratios to the full-load value, so the location enters only through the change of those ratios between locations. | DM 14/12/26|
| U3 | Whether flue-gas mass flow is wet, p. 211 [PDF p. 5] | Not stated; spec wording: presumably the total (wet) mass flow, since the CO2 content is given wet, but the paper does not say. | (a) wet total mass flow; (b) dry | (a): wet total mass flow. Evidence is weak: no direct statement; consistent with the CO2 content being given wet. The wet and dry flow ratios between loads differ if the flue-gas water mass fraction changes with load; the size of that difference is not known, since no water content is given (M1). | DM 14/12/26|
| U4 | Load at which the CO2 content is 10.3 vol%, p. 211 [PDF p. 5] | The text says the CO2 content "reduces in part load ... to 10.3vol%" without naming the load; the next sentence names 40 % for the mass flow. Figure 3 shows the lowest CO2 point at 40 % load, at about 10.3 vol%. Text and figure do not disagree; the load is only unstated in the text. | (a) 40 % load, the lowest load studied (Figure 3; minimum load p. 209); (b) another part-load point | (a): 40 % load. Evidence: Figure 3's lowest-load point is at 40 % and about 10.3 vol%; the next sentence names 40 % for the mass flow (p. 211); 40 % is the minimum load studied (p. 209). | DM 14/12/26|

### 12.4 Missing (M)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| M1 | Flue-gas water content | No H2O content of the flue gas is given at any load, so the wet CO2 contents (8.2) cannot be converted to a dry basis from this paper. | open | Not needed: the disturbance design uses the Figure 3 CO2 content only as ratios to the full-load value, all on the wet basis (U1), so no wet-to-dry conversion is made. If an absolute dry value is ever needed, the full-load water content is in [ieaghg2012, 8.5, stream 6]. | DM 14/12/26|
| M2 | Load ramp rates | Not given. The paper only says that renewables "will lead to larger amplitudes of load changes" and that "their frequency of load changes will increase [2]" (p. 208 [PDF p. 2]). Ref. [2]: "Ziems, C et al (2012): VGB-Studie 333: Kraftwerksbetrieb bei Einspeisung von Windparks und Photovoltaikanlagen: VGB-Konferenz Keli 2012, Berlin, Germany" (p. 216 [PDF p. 10]). | open; [2] may hold them | Taken from [ieaghg2012, 8.2 (Table 3-1; the same values in Overview Table 1)], ramp rates by load band. Ref. [2] (Ziems et al. 2012, VGB-Studie 333) not obtained. | DM 14/12/26|
| M3 | Load patterns (durations at load levels) | Not given. The paper says plants "will thus have to operate more frequently in part load than in the past" (p. 208 [PDF p. 2]) without durations. | open | Taken from [ieaghg2012, 8.4]. | DM 14/12/26|
