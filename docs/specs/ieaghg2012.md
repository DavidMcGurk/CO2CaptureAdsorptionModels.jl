# ieaghg2012: Load range, ramp rates, load patterns and flue gas of a USC-PC plant with post-combustion capture

Status: verified

## 1. Source
The citation is authoritative: every reference in this spec resolves against the document it identifies.

- Citation: IEAGHG, "Operating Flexibility of Power Plants with CCS", Report: 2012/6, June 2012 (cover, PDF p. 1). Prepared by Foster Wheeler Italiana; principal researchers Noemi Ferrari, Luca Mancuso, Paolo Cotone; IEAGHG manager John Davison (Acknowledgements and citations, PDF p. 3). Copyright IEA Environmental Projects Ltd. (IEAGHG) 2012 (PDF p. 2). The report asks to be cited as: "‘Operating Flexibility of Power Plants with CCS, 2012/6, June, 2012.’" (PDF p. 3). The contractor's main report inside carries its own cover: "Operating Flexibility of Power Plants with CCS", "FINAL REPORT", "Job FWI No. 1-BD-0530 A", "November 2011" (PDF p. 18); its section sheets are dated October 2011 (e.g. Section C, PDF p. 123).
- DOI: none. The report has no DOI.
- Supporting information: none.
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/IEAGHG (2012) Report.pdf` (817 PDF pages).

Page references use the report's own printed labels, with the PDF page in brackets. The IEAGHG overview is numbered i–xiv (PDF pp. 4–17). The contractor's report is numbered by section, as "Sheet n of N" in each page header, cited here as e.g. (Section C, Sheet 20 [PDF p. 123]). A few pages print no label (landscape tables, drawings); they are cited by PDF page and their neighbours.

## 2. Scope
Only what an MPC training-data design needs about the source of the flue gas, an ultra-supercritical pulverised-coal (USC-PC) plant: how its load can change and what flue gas it emits. The report's plant captures CO2 after combustion by amine scrubbing; this project's case study is post-combustion capture by cyclic adsorption, so only what bears on how the feed to capture might vary is used, and the limits and operating conditions of the amine unit and the CO2 compressor are not. In scope: minimum load of the boiler (8.1); ramp rates by load band (8.2, 8.3); the weekly load pattern (8.4); and the composition of the flue gas sent to capture at full load (8.5), with what the report says about part load (8.6). Where a source table prints NGCC, IGCC or oxy-combustion in the same rows, only the USC-PC rows are transcribed.

Not transcribed: everything on NGCC, IGCC and oxy-combustion plants; start-up sequences and start-up times; efficiencies and part-load efficiency penalties; solvent, CO2, oxygen and hydrogen storage designs and their sizes; turning capture off; CO2 transport and storage; costs; utility consumptions; equipment lists; energy storage techniques (Section J); the coal and natural gas specifications; emissions limits; the daily and solvent-storage load patterns (Cases 3b, 3c and 3e), whose boiler levels are set by the amine unit's regeneration; the steam turbine's minimum load; power-output responses from steam storage; the absolute flow, temperature, pressure and component flows of the flue gas at full load, and the upstream streams; net and gross power along the Case 3a ramp; the amine unit's minimum load, absorber limits, start-up and solvent, absorber and regenerator operating conditions; the CO2 compressor; the composition after the amine plant's direct contact cooler. Pages read are listed in the closing summary to the caller, not here.

## 3. Nomenclature
Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n), (SI Table n); (3) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $`k_i`$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted.

The report has no nomenclature and uses no symbols for these quantities; its list of abbreviations (General Index, Sheets 12–13 [PDF pp. 30–31]) defines only acronyms. The symbols below are spec wording, introduced so the items can be referred to; the meaning column quotes the report's words.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`L`$ | spec wording: plant or boiler load as a fraction of its full-load value. Printed as "Load range" in "% load" (Section C, Table 3-1), "boiler load" and "plant load" (Section H, Sheet 24); basis per item, see A2, A3 | — (paper: %) | `load` | DM 14/12/26|
| $`r`$ | "Ramp rates", "% rated power / min" (Section C, Table 3-1) | 1/s (paper: %/min) | `ramp_rate` | DM 14/12/26|
| $`y_{\mathrm{CO_2}}`$, $`y_{\mathrm{H_2O}}`$, $`y_{\mathrm{O_2}}`$, $`y_{\mathrm{N_2}}`$ | "Composition", "%v/v,wet" (Section E.3, Sheet 12, stream 6); used per component as $`y_i`$ | — (paper: %v/v, wet) | `y_CO2_wet`, `y_H2O_wet`, `y_O2_wet`, `y_N2_wet` | DM 14/12/26|
| $`y_{i}^{\mathrm{dry}}`$ | spec wording: mole fraction of component $`i`$ on a dry basis, derived in 8.7 | — | `y_CO2_dry` etc. | DM 14/12/26|
| $`L_{\min}`$ | spec wording: minimum load as a fraction of full load. Printed as "Minimum load, %" (Table 1, p. ii) and "minimum stable operating load" (Section B, Sheet 12); basis per item, see A1 | — (paper: %) | `load_min` | DM 14/12/26|

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | Spec wording: compositions printed in %v/v are taken as mole fractions, i.e. the flue gas is treated as an ideal-gas mixture. The report does not state this. | Section E.3, Sheet 12 [PDF p. 313] | DM 14/12/26|

## 5. Governing equations
None in scope.

## 6. Constitutive relations and correlations
None in scope.

## 7. Boundary and initial conditions
None in scope.

## 8. Parameters
SI conversions: % to fraction, $`x/100`$; %/min of rated power to fraction of rated power per s, $`x/100/60`$; h to s, $`x \times 3600`$; kmol/h to mol/s, $`x \times 1000/3600`$; t/h to kg/s, $`x \times 1000/3600`$.

### 8.1 Minimum load (Section B 2.6.3, design basis)
- Page: Section B, Sheet 12 [PDF p. 84]
- Verified: DM 14/12/26

"The minimum stable operating load of the boiler is 30% as far as duty is concerned." (Section B, Sheet 12 [PDF p. 84]).

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`L_{\min}`$ | minimum stable boiler load, basis "duty" | 30 | % | 30/100 | — | Section B 2.6.3, Sheet 12 [PDF p. 84] | DM 14/12/26|

The same minimum is printed elsewhere as 30 % or 25–30 % without a basis; those printings are listed in A1.

### 8.2 Ramp rates by load band (Section C Table 3-1)
- Page: Section C, Sheet 20 [PDF p. 123]
- Verified: DM 14/12/26

Introduced as: "Typical load change rates for a supercritical PC boiler power plant are reported in Table 3-1, over a wide load range from minimum to full load (i.e. from about 25-30% to 100% output)." (Section C, Sheet 20 [PDF p. 123]). Plant without CCS. The same bands and rates are printed in Overview Table 1 (p. ii [PDF p. 5]) and in the Section D summary table [PDF p. 159], which gives the ramp rates of the plant with CCS as "Same as plant w/o CCS".

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`r`$ | "30% to 50% load" | 2–3 | % rated power / min | 2/100/60 – 3/100/60 | 1/s | Table 3-1, Section C, Sheet 20 [PDF p. 123] | DM 14/12/26|
| $`r`$ | "50% to 90% load" | 4–8 | % rated power / min | 4/100/60 – 8/100/60 | 1/s | Table 3-1, Section C, Sheet 20 [PDF p. 123] | DM 14/12/26|
| $`r`$ | "90% to 100% load" | 3–5 | % rated power / min | 3/100/60 – 5/100/60 | 1/s | Table 3-1, Section C, Sheet 20 [PDF p. 123] | DM 14/12/26|

Related statement:
- "subcritical plants use drum-type boilers ... This limits the load change rates generally to 3% per minute. On the other hand, supercritical or ultrasupercritical facilities use once through steam generators that can achieve quick load changes, even up to 8% when the turbine is suitable designed" (Section C, Sheet 19 [PDF p. 122]); no unit is printed after "8%" (A3).

### 8.3 Section H Case 3a: Boiler ramp rates used for the plant ramp-up
- Page: Section H, Sheet 8 [PDF p. 623]
- Verified: DM 14/12/26

"Figure 2.2-1 shows the plant performance during this transient event, assuming a ramp-up from 55% to 100% of boiler load, corresponding to a plant ramp-up from 50% to 100% of the overall power production, as required by the cycling demand trend shown in section 1. The following typical values have been considered:" (Section H, Sheet 8 [PDF p. 623]). Plant with CCS.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`r`$ | "Boiler ramp rate", "(50-90% load)" | 5 | % /min | 5/100/60 | 1/s | Section H, Sheet 8 [PDF p. 623] | DM 14/12/26|
| $`r`$ | "Boiler ramp rate", "(90-100% load)" | 4 | % /min | 4/100/60 | 1/s | Section H, Sheet 8 [PDF p. 623] | DM 14/12/26|

Figure 2.2-1 shows, before the "Boiler ramp up" interval (time 0 to about 9.5 min), an "Offpeak hours operation" interval and then a further interval at the same constant boiler load, drawn from about −3 to 0 min (Section H, Sheet 8 [PDF p. 623]).

Conclusion printed with it: "the ramp-up and down capacity of USC PC power plants is not limited by the introduction of the CO2 capture units" (Section H, Sheet 8 [PDF p. 623]).

### 8.4 Weekly load pattern (Section H Figure 1-1 "USC-PC plant load operation")
- Page: p. viii [PDF p. 11]; Section H, Sheets 4–6, 24 [PDF pp. 619–621, 639]
- Verified: DM 14/12/26

Figure 1-1 (Section H, Sheet 4 [PDF p. 619]) is titled "Plant load (Monady to Friday^1)" [sic], with "Note 1: 50% load operation during the week-end". It shows a step profile over hours 0–24: 50 % ("Off peak hours") from 0 to 7 h, 100 % ("Peak hours") from 7 to 23 h, 50 % from 23 to 24 h. The breakpoints are read from the plotted line, not printed as numbers; the levels are on gridlines. Text: "the USC-PC plants will be maintained at base load for 80 hours per week, while 50% of their overall net power production capacity shall be generated during the remaining 88 hours." (Section H, Sheet 4 [PDF p. 619]).

The overview states the same pattern as the PC weekly storage scenario: "PC plant: Operation at peak load for 16 hours during weekdays and operation at 50% load during 8 hours of night-time and all weekend." (p. viii [PDF p. 11]).

| Level | Duration as printed | Basis as printed | SI duration | Source | Verified |
|---|---|---|---|---|---|
| 100 % ("Peak hours"; "base load") | 16 h per weekday; "80 hours per week" | "Plant load"; "base load" | 16 × 3600 s; 80 × 3600 s | Figure 1-1 and text, Section H, Sheet 4 [PDF p. 619]; p. viii [PDF p. 11] | DM 14/12/26|
| 50 % ("Off peak hours") | 8 h per weekday night and the weekend; "the remaining 88 hours" | "50% of their overall net power production capacity" | 8 × 3600 s; 88 × 3600 s | as above | DM 14/12/26|

Boiler load at the 50 % level, Case 3a (Section H, Sheet 24 [PDF p. 639]), which prints two separate columns at the same coal flow, 146.4 t/h ("55.0%"): "Off-peak operation", "55% plant load", gross 434.9 MWe, net incl. CO2 recovery 332.9 MWe; and "time: 0.00", "55% boiler load", "100%MEA circulation", gross 409.7 MWe, net incl. CO2 recovery 306.8 MWe. Base load: gross 827.0 MWe, net 665.6 MWe. The ramp of 8.3 starts from the "time: 0.00" column. See A2.

### 8.5 Section E.3 heat and material balance: flue gas to CO2 capture at full load (stream 6)
- Page: Section E.3, Sheet 12 [PDF p. 313]; Sheet 14 [PDF p. 315] (stream name only); Block Flow Diagram, Drawing E8 [PDF p. 305]
- Verified: DM 14/12/26

Stream 6 is the flue gas from "Unit 300 FGD & Handling Plant" to "Unit 600 CO2 Recovery" (Block Flow Diagram, Drawing E8, unlabelled page between Sheets 10 and 11 [PDF p. 305]); on Sheet 14 it is "Flue Gas to DCC", with "Note 4: This stream matches stream 6 on boiler island mass balance table". Spec wording (inferred, not stated on Sheets 11–14): the balance is taken as base-load operation; Sheet 11 [PDF p. 312] says only "The Heat and Material Balance, referring to the Block Flow diagram attached in the previous paragraph, is attached hereafter." Sheet 12 is an image table; values read digit by digit.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`y_{\mathrm{O_2}}`$ | stream 6 | 4.20 | %v/v,wet | 4.20/100 | — | Sheet 12 [PDF p. 313] | DM 14/12/26|
| $`y_{\mathrm{CO_2}}`$ | stream 6 | 12.22 | %v/v,wet | 12.22/100 | — | Sheet 12 [PDF p. 313] | DM 14/12/26|
| $`y_{\mathrm{H_2O}}`$ | stream 6 | 13.31 | %v/v,wet | 13.31/100 | — | Sheet 12 [PDF p. 313] | DM 14/12/26|
| $`y_{\mathrm{N_2}}`$ | stream 6 | 70.19 | %v/v,wet | 70.19/100 | — | Sheet 12 [PDF p. 313] | DM 14/12/26|

### 8.6 Part load: what the report states
- Page: Section D, Sheet 7 [PDF p. 145]; Section E.3, Sheet 23 [PDF p. 324]; Section H, Sheets 7, 24 [PDF pp. 622, 639]
- Verified: DM 14/12/26

- "When the boiler is required to operate at partial load, then flue gas mass flow and composition vary with respect to the base load operation. At lower load, the flue gas mass flow decreases and, as a consequence of the increased air ratio in the boiler, CO2 content decreases while oxygen content increases." (Section D, Sheet 7 [PDF p. 145]).
- "For the duration of a transient operation of the boiler, the resulting flue gases entering the absorption column have different characteristics, like flow rate and composition" (Section H, Sheet 7 [PDF p. 622]).
- No flue-gas flow or composition is printed for any part-load case (M1). What is printed per load is the coal flow:

| Case | Load label as printed | Coal flowrate (fresh, air dried basis), t/h | Net power output incl. CO2 recovery, MWe | Source | Verified |
|---|---|---|---|---|---|
| E.3 | "Base load" | 266.3 | 665.6 | Section E.3, Sheet 23 [PDF p. 324] | DM 14/12/26|
| E.3 | "50% NPO" | 146.4 | 332.9 | Section E.3, Sheet 23 [PDF p. 324] | DM 14/12/26|
| H Case 3a | "55% plant load", "Off-peak operation" | 146.4 (row below: 55.0%) | 332.9 | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|
| H Case 3a | "time: 0.00", "55% boiler load", "100%MEA circulation" | 146.4 (55.0%) | 306.8 | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|
| H Case 3a | "time: 2.50", "67.5% boiler load" | 179.7 (67.5%) | 410.9 | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|
| H Case 3a | "time: 5.00", "80% boiler load" | 213.0 (80.0%) | 511.6 | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|
| H Case 3a | "time: 7.00", "90% boiler load" | 239.6 (90.0%) | 594.0 | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|
| H Case 3a | "time: 8.25", "95% boiler load" | 252.9 (95.0%) | 631.6 | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|
| H Case 3a | "time: 9.50", "Base load operation" | 266.3 (100.0%) | 665.6 | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|

SI: t/h × 1000/3600 to kg/s; MWe × 10⁶ to W. The "time" header carries no unit on Sheet 24; Figure 2.2-1 plots the same ramp against "time [min]" (Section H, Sheet 8 [PDF p. 623]).

### 8.7 Derived values
Not printed in the paper; each is computed from printed values by the formula given (spec wording). The numerical values are computed in code, not copied here.

| Symbol | Description | Formula | Inputs | SI unit | Verified |
|---|---|---|---|---|---|
| $`y_{i}^{\mathrm{dry}}`$ | dry-basis mole fraction of component $`i`$ in stream 6, under Assumption 1 | $`y_{i}^{\mathrm{dry}} = \dfrac{y_{i}}{1 - y_{\mathrm{H_2O}}}`$ | $`y_i`$, $`y_{\mathrm{H_2O}}`$ from 8.5 (Sheet 12) | — | DM 14/12/26|

### 8.8 Not given in the paper
Each row cites its open item in section 12.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`\dot{m}(L)`$, $`y_i(L)`$ | flue-gas flow and composition at part load | not printed; taken from [roeder2014, 8.2, V3, V6] (M1) | — | — | — | M1 | DM 14/12/26|
| — | ramp-down rates distinct from ramp-up | not printed | — | — | — | U1 | DM 14/12/26|

## 9. Numerical method used in the source
None in scope.

## 10. Reported quantities and their definitions
None in scope.

## 11. Validation targets
Results this project could reproduce with a load-trajectory or feed-condition generator. Not model outputs.

### 11.1 Case 3a boiler ramp-up (Section H)

| ID | Figure or Table | Operating conditions | Quantity | Value | Printed or digitised | Page | Verified |
|---|---|---|---|---|---|---|---|
| T1 | Case 3a performance table | ramp from "55% boiler load", "100%MEA circulation" at "time: 0.00" to "Base load operation" at "time: 9.50", with the rates of 8.3; preceded by about 3 min at constant boiler load (Figure 2.2-1) | boiler load (coal flow as % of base) at times 0.00, 2.50, 5.00, 7.00, 8.25, 9.50 | 55.0, 67.5, 80.0, 90.0, 95.0, 100.0 % | printed | Section H, Sheet 24 [PDF p. 639] | DM 14/12/26|

### 11.2 Weekly load pattern (Section H)

| ID | Figure or Table | Operating conditions | Quantity | Value | Printed or digitised | Page | Verified |
|---|---|---|---|---|---|---|---|
| T2 | Figure 1-1 and text | weekly demand curve | hours per week at base load; hours per week at 50 % net output | 80 h; 88 h | printed | Section H, Sheet 4 [PDF p. 619] | DM 14/12/26|

### 11.3 Flue gas to capture at full load (Section E.3)

| ID | Figure or Table | Operating conditions | Quantity | Value | Printed or digitised | Page | Verified |
|---|---|---|---|---|---|---|---|
| T3 | H&M balance, stream 6 | base load | CO2 and H2O, %v/v wet | 12.22; 13.31 | printed | Section E.3, Sheet 12 [PDF p. 313] | DM 14/12/26|

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

### 12.1 Errata (E)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| A1 | Minimum load of the USC-PC boiler/plant | Printed as "30" (Table 1, p. ii [PDF p. 5]); "30% as far as duty is concerned" for the boiler and "around 30%" overall (Section B, Sheet 12 [PDF p. 84]); "about 25-30%" (Section C, Sheet 20 [PDF p. 123]); "about 30%" (Section C, Sheet 21 [PDF p. 124]); "Minimum boiler load: 25-30%" (Section D, [PDF p. 159]). Only Section B states a basis (boiler duty). | (a) 30 % of boiler duty, the study's design basis; (b) 25–30 % as a range | (a): 30 % of boiler duty. Evidence: Section B 2.6.3 is the only printing that states a basis, and it is the study's design basis (Section B, Sheet 12 [PDF p. 84]); the other printings (30, 25–30, about 30 %) are consistent with it. The design's lower load is in any case bounded at 40 % by the flue-gas relation of [roeder2014, 8.3]. | DM 14/12/26|
| A2 | Basis of the 50 % off-peak level | "50% load" (p. viii [PDF p. 11]; Figure 1-1 note, Section H, Sheet 4 [PDF p. 619]); "50% of their overall net power production capacity" (Section H, Sheet 4); Sheet 24 [PDF p. 639] prints two columns at coal 146.4 t/h (55.0 %): "Off-peak operation", "55% plant load", net 332.9 MWe, and "time: 0.00", "55% boiler load", "100%MEA circulation", net 306.8 MWe (against 665.6 MWe at base load); "a ramp-up from 55% to 100% of boiler load, corresponding to a plant ramp-up from 50% to 100% of the overall power production" (Section H, Sheet 8 [PDF p. 623]). | (a) 50 % of net output, boiler about 55 % (Case 3a); (b) 50 % of boiler load, as "50% load" reads | (a): 50 % of net output, about 55 % boiler load; the feed follows the boiler load, 55 %. Evidence: on Sheet 24 the "Off-peak operation" column has coal 146.4 t/h, 55.0 % of the base-load 266.3 t/h, at net 332.9 MWe, half of 665.6 MWe; Sheet 8 states "55% to 100% of boiler load, corresponding to a plant ramp-up from 50% to 100% of the overall power production". | DM 14/12/26|
| A3 | Basis of ramp rates and their load bands | Table 3-1 gives "% rated power / min" for bands in "% load" (Section C, Sheet 20 [PDF p. 123]), for a plant without CCS; Case 3a uses "Boiler ramp rate" 5 %/min (50–90 % load) and 4 %/min (90–100 % load) and applies them from 55 % boiler load (Section H, Sheet 8 [PDF p. 623]), i.e. on boiler load. Section C, Sheet 19 [PDF p. 122] prints "even up to 8%" without a unit. Section D gives "Same as plant w/o CCS" for the plant with CCS [PDF p. 159]. | (a) rates in % of rated (gross) power per min, bands in power; (b) rates and bands in boiler load, as Case 3a applies them | (b): rates and bands in boiler load, as Case 3a applies them. Evidence: Case 3a is the report applying the rates to this plant, on boiler load (Section H, Sheet 8 [PDF p. 623]), and its rates lie inside the Table 3-1 bands (5 in 4–8, 4 in 3–5 %/min). Table 3-1 prints "% rated power"; reading it on boiler load assumes power and firing change in proportion, which part-load efficiency changes make approximate. | DM 14/12/26|

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Ramp-down rates | Table 3-1 and Table 1 print one "Ramp rate" per band without direction; Case 3a gives ramp-up only and states "the ramp-up and down capacity ... is not limited by the introduction of the CO2 capture units" (Section H, Sheet 8 [PDF p. 623]). | (a) same rates up and down; (b) not given | (a): the same rates up and down. Evidence: the tables print one "Ramp rate" per band without direction, and Case 3a's statement covers "ramp-up and down capacity" together (Section H, Sheet 8 [PDF p. 623]). Evidence is weak: no ramp-down rate is printed. | DM 14/12/26|
| U2 | Shape and length of transitions in the load patterns | Transitions are drawn as steps in Figure 1-1 (Section H, Sheet 4 [PDF p. 619]); the Case 3a ramp of 8.3 takes about 9.5 min (Section H, Sheet 24 [PDF p. 639]), preceded by about 3 min at constant boiler load (Figure 2.2-1, Sheet 8 [PDF p. 623]). | (a) steps; (b) ramps at the rates of 8.2 or 8.3 | (b): ramps, at rates within the bands of 8.2; 8.3 is one point inside them. Evidence: the Case 3a transition from 55 to 100 % boiler load takes about 9.5 min (Section H, Sheet 24 [PDF p. 639]), not a step; Figure 1-1 is a 24-hour demand curve, on which a ramp of minutes is not visible. The rate within each band is a design input. | DM 14/12/26|

### 12.4 Missing (M)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| M1 | Flue-gas flow and composition at part load | Only the qualitative statement of Section D, Sheet 7 [PDF p. 145] (8.6) is given: flow decreases, CO2 content decreases, O2 content increases as load falls. No part-load stream table is printed for the USC-PC case in Sections E.3 or H (the Section H ramp table, Sheet 24, gives coal flow and power only). The report states no proportionality between flue-gas flow and coal flow or boiler load. | open in this report; candidate proxies, not stated in the report: flue-gas flow proportional to coal flow (8.6); composition from another source | Taken from [roeder2014, 8.2, V3 and V6]: flue-gas CO2 content and mass flow as ratios to their full-load values, against thermal-input load, 40–100 %. The report's qualitative statement (8.6) agrees in direction: as load falls, the flow and the CO2 content decrease. The coal-flow proxy is not needed. | DM 14/12/26|
