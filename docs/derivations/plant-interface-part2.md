# Plant interface, part 2: the energy conserved by the plant-to-controller mapping, and the measurement definitions

Status: verified, 2026-12-17. Part 2 of the derivation asked for by question 1 of `docs/plans/mpc-interface-and-training-data.md`; part 1 is `docs/derivations/plant-interface.md` (verified 2026-12-10). Question 22 of that plan was answered (ii) on 2026-12-16: the mapping conserves the bed energy defined in Sec. 2 below.

This document defines what the plant-to-controller state mapping (plan Sec. 2.8, A3) conserves, derives the mapped state in closed form, and writes down the measurement signals (plan Sec. 2.7, A6) as the training data records them. No verified spec item defines any of them. They are built from verified items of `docs/specs/haghpanah2013.md`, from part 1, from logged deviations, and from statements about Mocca at 27b7e6d and Jutul 0.5.2 read from their installed source. Those statements are not spec items: they are listed as assumptions PB1–PB11 in Sec. 5, each with the file and lines it was read from and the test that checks it, or a statement that no test checks it yet. No numerical result is given here.

M = `~/.julia/packages/Mocca/9V8b5/src`; J = `~/.julia/packages/Jutul/1svOo/src`; P = this repository's `src/`.

## 1. Items used

| Item | Use |
|---|---|
| Part 1, (INV-1), PA1, PA2, PA5, PA6 | Cell volumes; the gas concentration with Mocca's gas constant $`R_M`$; the stored values of a cell; device orientation |
| E1 (a): $`q_i`$ per unit particle volume | The adsorbed term carries $`(1-\varepsilon)`$ |
| Table 3: $`L`$, $`\varepsilon`$, $`\rho_s`$, $`C_{p,s}`$, $`C_{p,g}`$, $`C_{p,a}`$, $`\rho_w`$, $`C_{p,w}`$, $`r_{in}`$, $`r_{out}`$ | The heat capacities of the energy; the wall's area |
| D002 | The heat of adsorption $`\Delta H_i = \Delta U_{b,i} - R T`$, with $`R`$ = 8.314 from the parameter struct, which makes the sorption term of Mocca's energy balance temperature-dependent (Sec. 2) |
| D005 | $`R_M`$ in Mocca's gas concentration. Its use in the pressure and pressure-flux terms of Mocca's energy balance is read from source (PB1, PB6) and is not yet listed in D005 (Sec. 6, question 4) |
| `docs/conformance/haghpanah2013-mocca.md` (verified), row "Column energy balance, Eq. (4), (A.8)" | Mocca's column energy balance as documented, matched to [haghpanah2013, Eq. (A.8)]; Sec. 2 and PB1–PB5 restate it from the source at the level of one cell and one step |
| D006 | Mocca's bounds on the stored values |
| [haghpanah2013, Eq. (A.8)] | The energy balance whose gas constant $`R`$ = 8.314 Mocca replaces by $`R_M`$ (Sec. 6, question 4) |
| D008, D009 | Device flows and the composition of their upstream port (Sec. 4) |
| Plan Sec. 2.7 (question 12 (a)) and Sec. 2.8 | The signals and the mapping this document defines |

## 2. The energy of a cell

**Notation.** Cell $`j`$ has the volume $`\Delta V = A L / N`$ (part 1, PA1), the fluid volume $`V_f = \varepsilon\thinspace \Delta V`$ and the solid volume $`V_s = (1-\varepsilon)\thinspace \Delta V`$. $`\mathrm{div}(\cdot)`$ is Mocca's discrete divergence of face fluxes over the cell, so every term of the balances below is a rate per cell, in W. Components are indexed $`i`$ = 1 (CO2), 2 (N2); $`c_{pg,i}`$ and $`c_{pa,i}`$ are the molar heat capacities of component $`i`$ in the gas and the adsorbed phase; $`T_w`$ is the wall temperature; $`S_{wall}`$ is the exchange with the wall.

**Mocca's energy balance.** Per cell, Mocca writes the bed's energy balance in temperature form (PB1):

```math
C_{eff}\thinspace \frac{\partial T}{\partial t}
+ \frac{C^M_{pg}}{R_M}\thinspace V_f\thinspace \frac{\partial P}{\partial t}
- \mathrm{div}(\mathcal K)
+ \frac{C^M_{pg}}{R_M}\thinspace \mathrm{div}(\mathcal V)
- S = 0 ,
```

where

- $`C_{eff} = V_s\thinspace (\rho_s C_{p,s} + C^M_{pa}\sum_i q_i)`$, the heat capacities of the solid and of the adsorbed phase (PB2), with $`C^M_{pa}\sum_i q_i = \sum_i c_{pa,i}\thinspace q_i`$;
- $`C^M_{pg} = \sum_i y_i\thinspace c_{pg,i}`$, the molar heat capacity of the gas in the cell, from the stored mole fractions (PB3);
- $`\mathcal K`$ the conductive face flux and $`\mathcal V = v\thinspace P_{face}`$ the pressure flux, with $`v = -T_f\thinspace \nabla_f P/\mu`$ the face's Darcy flux (face transmissibility $`T_f`$, upwinded viscosity $`\mu`$) and $`P_{face}`$ the upwinded pressure (PB6);
- $`S`$, the energy sources: the heat of sorption and, with a wall, the exchange with it (PB5, PB7); and, in the two end cells only, the enthalpy a device's stream brings through its port (PB11). The rearrangement below is written for a cell without a port; at an end cell the stream term is one more flux on the right and changes nothing in (MAP-1), which has no flux in it.

$`C^M_{pa}`$ and $`C^M_{pg}`$ are Mocca's per-cell mixture values (its variables `C_pa` and `C_pg`); the constants of Table 3 are written $`C_{p,a}`$ and $`C_{p,g}`$ (the spec's and this package's `C_pa` and `C_pg`). $`\partial/\partial t`$ of a stored value is its backward difference over the step, divided by the step length times `TimeScale`, which is 1 here (part 1, PA6), and $`C_{eff}`$, $`C^M_{pg}`$, $`T`$ and $`\Delta H_i`$ in the other terms are taken at the new level (PB1, PB5).

In this package every component has the same constant molar heat capacity, $`c_{pg,i} = C_{p,g}`$ (Table 3), and the adsorbed phase takes the gas's, $`c_{pa,i} = c_{pg,i}`$ (Table 3: $`C_{p,a} = C_{p,g}`$; PB3, PB4). Then $`C^M_{pa} = C_{p,g}`$ and $`C^M_{pg} = C_{p,g}\thinspace (y_1 + y_2)`$.

**The heat of sorption.** With $`c_{pa,i} = c_{pg,i}`$ the excess enthalpy of the adsorbed phase is zero (PB4), and the sorption source is (PB5)

```math
S_{sorp} = -V_s \sum_i \left( C^M_{pg}\thinspace T + \Delta H_i \right) \frac{\partial q_i}{\partial t} .
```

**Energy (ii).** Define the energy of cell $`j`$ as

```math
E_j = V_s \left( \rho_s C_{p,s} + C_{p,g} \sum_i q_{i,j} \right) T_j \;+\; \frac{C^M_{pg,j}}{R_M}\thinspace V_f\thinspace P_j ,
\qquad C^M_{pg,j} = C_{p,g}\thinspace (y_{1,j} + y_{2,j}) , \qquad\text{(MAP-1)}
```

the sensible heat of the solid and the adsorbed phase (option (i) of the plan) plus the gas term of the same equation (option (ii)). With $`c_{i,j} = y_{i,j} P_j / (R_M T_j)`$ the gas concentrations of part 1 (mol per m³ of fluid), the gas term is $`C_{p,g}\thinspace V_f \sum_i c_{i,j}\thinspace T_j`$, so

```math
E_j = C_j\thinspace T_j ,
\qquad
C_j = V_s \left( \rho_s C_{p,s} + C_{p,g} \sum_i q_{i,j} \right) + V_f\thinspace C_{p,g} \sum_i c_{i,j} : \qquad\text{(MAP-2)}
```

the energy of a cell is its total heat capacity (solid, adsorbed moles and gas moles, each at $`C_{p,g}`$) times its temperature, in J. (MAP-2) is an identity for any stored state, including one whose two mole fractions do not sum exactly to one.

**Why this quantity.** Write $`s = y_1 + y_2`$. Where $`s = 1`$ at both time levels, so that $`C^M_{pg} = C_{p,g}`$ and does not change in time, the product rule gives

```math
\frac{\partial E}{\partial t}
= C_{eff}\thinspace \frac{\partial T}{\partial t}
+ V_s\thinspace C_{p,g}\thinspace T \sum_i \frac{\partial q_i}{\partial t}
+ \frac{C^M_{pg}}{R_M}\thinspace V_f\thinspace \frac{\partial P}{\partial t} ,
```

and, with the sorption source written out, Mocca's balance becomes

```math
\frac{\partial E}{\partial t}
+ V_s \sum_i \Delta H_i\thinspace \frac{\partial q_i}{\partial t}
- \mathrm{div}(\mathcal K)
+ \frac{C^M_{pg}}{R_M}\thinspace \mathrm{div}(\mathcal V)
- S_{wall} = 0 .
```

The condition matters. For any $`s`$, the rearranged balance carries two further terms on its left,

```math
+V_s\thinspace C_{p,g}\thinspace (s-1)\thinspace T \sum_i \frac{\partial q_i}{\partial t}
\;-\; \frac{C_{p,g}}{R_M}\thinspace V_f\thinspace P\thinspace \frac{\partial s}{\partial t} ,
```

the first because the adsorbed term of $`\partial E/\partial t`$ carries $`C_{p,g}`$ while the sorption source gives back $`C^M_{pg} = C_{p,g}\thinspace s`$, the second because Mocca's pressure term has no $`\partial s/\partial t`$. Jutul adds one Newton increment to $`y_1`$ and subtracts it from $`y_2`$, so $`s`$ changes within a solve only by accumulated round-off (PB10; plan Sec. 2.1, item 8). Both terms are then of the order of round-off, except over the first step after a state is set from outside with $`s \ne 1`$: a fresh simulator starts its iterate from $`y_2 = 1 - y_1`$ while the previous level keeps the stored $`y_2`$ (part 1, PA5), so $`\partial s/\partial t \ne 0`$ over that one step.

So (MAP-1) is the quantity whose rate of change the accumulation terms of Mocca's equation form, apart from the $`\Delta H_i`$ part of the heat of sorption (its $`C^M_{pg}\thinspace T`$ part is absorbed into $`\partial E/\partial t`$). With D002, $`\Delta H_i = \Delta U_{b,i} - R\thinspace T`$. The part $`V_s\thinspace \Delta U_{b,i}\thinspace \partial q_i/\partial t`$ is the rate of change of $`V_s\thinspace \Delta U_{b,i}\thinspace q_i`$, which the mapping conserves with the loadings (Sec. 3). The part $`-V_s\thinspace R\thinspace T\thinspace \partial q_i/\partial t`$ is not the rate of change of any function of the state, so no mapping can conserve "the" energy of Mocca's equation exactly; this is the sense of the plan's statement that its accumulation terms are not the differential of a state function. Option (i) would leave out the gas term of the same equation, so the mapped state would not hold the energy whose rate that equation forms; option (iii) would conserve the mean pressure instead of the energy. The gas term is written with $`C^M_{pg}`$, not the heat capacity at constant volume, because Mocca's equation has it so (PB1); (MAP-1) follows Mocca's equation, not a thermodynamic textbook form (Sec. 6, question 1).

The statement above is about the continuous equation. Mocca's discrete accumulation is $`C_{eff}`$ at the new level times the temperature difference (PB1), whose product rule is not exact, so $`E`$ is not conserved by a time step to round-off even without fluxes. The mapping does not need that: it is applied to one state at one instant.

**Wall.** The wall's balance has the accumulation $`A_w\thinspace \Delta x\thinspace \rho_w C_{p,w}\thinspace \partial T_w/\partial t`$ per cell, with $`A_w`$ the wall's cross-sectional area (Mocca's `WallCrossSectionArea`, from $`r_{in}`$ and $`r_{out}`$ of Table 3), one $`A_w`$, $`\rho_w`$, $`C_{p,w}`$ for the unit and the cell length $`\Delta x`$ (PB7). Its energy is

```math
E_{w,j} = A_w\thinspace \Delta x\thinspace \rho_w C_{p,w}\thinspace T_{w,j} , \qquad\text{(MAP-3)}
```

in J, linear in $`T_{w,j}`$.

## 3. The mapping

**Weights.** Let the fine grid (plant) have $`N_f`$ cells of volume $`\Delta V_{fine} = A L/N_f`$ and the coarse grid (controller) $`N_c`$ cells of volume $`\Delta V_{coarse} = A L/N_c`$, both uniform over the same column. In units of $`L/(N_f N_c)`$, fine cell $`j`$ spans $`[(j-1)N_c,\ jN_c]`$ and coarse cell $`c`$ spans $`[(c-1)N_f,\ cN_f]`$, so their overlap $`O_{cj}`$ is an integer. A coarse cell's mean of a quantity $`x`$ per unit of a volume that is the same fraction of every cell (cell, fluid or solid volume, since the porosity is uniform) is

```math
\bar x_c = \sum_{j} w_{cj}\thinspace x_j ,
\qquad w_{cj} = \frac{O_{cj}}{N_f} ,
\qquad \sum_j w_{cj} = 1 , \qquad\text{(MAP-4)}
```

exact as fractions. For $`N_f = 100`$, $`N_c = 30`$ the matrix $`O`$ is the 3 × 10 block of test PI27 repeated ten times along the diagonal.

**Conserved per coarse cell.** Six quantities: the loadings (mol per m³ of particle), the gas concentrations (mol per m³ of fluid), the bed energy per unit cell volume (J m⁻³) and the wall temperature (K), whose mean is the wall energy per cell divided by the constant $`A_w \rho_w C_{p,w}`$ and the cell length:

```math
\bar q_{i,c} = \sum_j w_{cj}\thinspace q_{i,j} ,
\qquad
\bar c_{i,c} = \sum_j w_{cj}\thinspace \frac{y_{i,j} P_j}{R_M T_j} ,
\qquad
\bar e_c = \sum_j w_{cj}\thinspace \frac{E_j}{\Delta V_{fine}} ,
\qquad
\bar T_{w,c} = \sum_j w_{cj}\thinspace T_{w,j} , \qquad\text{(MAP-5)}
```

for $`i`$ = CO2, N2. Conserving each mean is conserving the corresponding total over the coarse cell: moles of each component in each phase, the bed energy (MAP-1) and the wall energy (MAP-3).

**Closed form.** The values (MAP-5) fix $`q_{i,c}`$, $`T_c`$ and $`T_{w,c}`$, and the products $`y_{i,c} P_c`$; with $`y_{1,c} + y_{2,c} = 1`$ imposed, the coarse state $`(P_c, y_{i,c}, q_{i,c}, T_c, T_{w,c})`$ that holds them is unique and is

```math
q_{i,c} = \bar q_{i,c} ,
\qquad
T_c = \frac{\bar e_c}{\bar C_c} ,
\qquad
\bar C_c = (1-\varepsilon)\left( \rho_s C_{p,s} + C_{p,g} \sum_i \bar q_{i,c} \right) + \varepsilon\thinspace C_{p,g} \sum_i \bar c_{i,c} ,
```

```math
y_{i,c} = \frac{\bar c_{i,c}}{\sum_k \bar c_{k,c}} ,
\qquad
P_c = R_M\thinspace T_c \sum_k \bar c_{k,c} ,
\qquad
T_{w,c} = \bar T_{w,c} . \qquad\text{(MAP-6)}
```

Check: $`y_{i,c} P_c / (R_M T_c) = \bar c_{i,c}`$, and (MAP-1) of the coarse cell divided by $`\Delta V_{coarse}`$ is $`\bar C_c\thinspace T_c = \bar e_c`$ by (MAP-2). Each line of (MAP-6) is a function of the quantities above it, so the mapping needs no iteration. Units: $`\bar C_c`$ in J K⁻¹ m⁻³, $`T_c`$ in K, $`P_c`$ in Pa.

**Properties.** Let $`n_j = P_j/(R_M T_j)`$, the total gas concentration of fine cell $`j`$ (mol per m³ of fluid; part 1's $`n_j^{g}`$ is $`V_f\thinspace n_j`$), and $`s_j = y_{1,j} + y_{2,j}`$. For states Mocca produced from a state with $`s = 1`$, $`s_j = 1`$ to accumulated round-off (PB10); a state set from outside may differ from one by up to the setter's tolerance.

1. **Inventory.** The coarse cell's gas and adsorbed moles of each component, and hence (INV-1) of part 1 summed over the column, equal the fine grid's in exact arithmetic, with the same $`R_M`$ in both.
2. **Temperature.** $`\bar C_c = \sum_j w_{cj}\thinspace C_j/\Delta V_{fine}`$, because $`C_j`$ is linear in the loadings and concentrations and $`\sum_j w_{cj} = 1`$, so $`T_c = \sum_j w_{cj} C_j T_j / \sum_j w_{cj} C_j`$: the heat-capacity-weighted mean of the fine temperatures (plan Sec. 2.8). It lies between the smallest and largest fine temperature of the cell.
3. **Composition.** $`y_{i,c} = \sum_j w_{cj}\thinspace n_j\thinspace y_{i,j} / \sum_j w_{cj}\thinspace n_j\thinspace s_j`$, the mean of $`y_{i,j}/s_j`$ weighted by $`w_{cj}\thinspace n_j\thinspace s_j`$. Where $`s_j = 1`$ it is the gas-mole-weighted mean of the $`y_{i,j}`$ and lies between the smallest and largest fine value; otherwise it lies between the smallest and largest $`y_{i,j}/s_j`$. In every case $`y_{1,c} + y_{2,c} = 1`$ to round-off.
4. **Loadings and wall temperature** are plain means and lie between the fine values.
5. **Pressure** is derived: $`P_c = \sum_j w_{cj}\thinspace P_j\thinspace (T_c/T_j)\thinspace s_j`$, so $`P_c - \sum_j w_{cj} P_j = \sum_j w_{cj} P_j\thinspace (s_j T_c/T_j - 1)`$. It is not the mean pressure: it differs from it through the spread of the temperatures within the coarse cell (and through $`s_j - 1`$), and it can lie outside the range of the fine pressures. It is therefore checked against Mocca's lower bound, not guaranteed (plan Sec. 2.8; test PI29).
6. **What is not conserved.** The mean pressure; the cell values themselves; and, as Sec. 2 shows, nothing that would make the $`-R\thinspace T\thinspace \partial q/\partial t`$ part of the heat of sorption exact. Each conserved quantity is a sum of cell totals, and every fine cell is split among the coarse cells without remainder ($`\sum_c O_{cj} = N_c`$), so conservation per coarse cell gives conservation over the column.
7. **Same grid.** For $`N_c = N_f`$, $`w`$ is the identity and (MAP-6) gives $`q`$, $`T`$ and $`T_w`$ unchanged, $`y_{i,c} = y_{i,j}/s_j`$ and $`P_c = P_j\thinspace s_j`$: the input to round-off where $`s_j = 1`$ to round-off.

Properties 2–4 hold in exact arithmetic. In floating point a mean of values that sit on a bound can come out one ulp outside it. The code (W16, not yet written) will therefore write each weighted mean as the lower bound $`b`$ plus the weighted mean of the distances from it (plan Sec. 2.8), which is the same quantity in exact arithmetic and cannot fall below $`b`$, since every distance and weight is non-negative (PB9 gives the bounds $`b_q`$, $`b_T`$, $`b_{T_w}`$, $`b_y`$):

```math
q_{i,c} = b_q + \sum_j w_{cj}\thinspace (q_{i,j} - b_q) ,
\qquad
T_c = b_T + \frac{\sum_j w_{cj} C_j (T_j - b_T)}{\sum_j w_{cj} C_j} ,
\qquad
T_{w,c} = b_{T_w} + \sum_j w_{cj}\thinspace (T_{w,j} - b_{T_w}) .
```

The mole fractions have a bound on each side, $`b_y \le y \le 1 - b_y`$, and a lower-bound form alone does not keep the larger fraction at or below $`1 - b_y`$ (where every fine value is at $`1 - b_y`$, $`b_y`$ plus a weighted mean of the distances $`1 - 2b_y`$ can round above $`1 - b_y`$). The code will therefore form in this way only the fraction $`m`$ with the smaller $`\sum_j w_{cj}\thinspace n_j\thinspace y_{i,j}`$, the numerator of the form below, and set the other, $`o`$, to one minus it:

```math
y_{m,c} = b_y + \frac{\sum_j w_{cj}\thinspace n_j\thinspace (y_{m,j} - b_y)}{\sum_j w_{cj}\thinspace n_j} ,
\qquad
y_{o,c} = 1 - y_{m,c} .
```

Note that in floating point $`1 - (1 - b_y)`$ rounds below $`b_y`$, so a stored pair on the upper bound is $`(1 - b_y,\ b_y)`$, whose sum exceeds one by a fraction of an ulp in exact arithmetic and rounds to exactly 1.0, not $`(1 - b_y,\ 1 - (1 - b_y))`$, which the setter refuses. A pair with $`y_1 = 1 - b_y`$ comes only from a state set from outside: within a solve Jutul limits $`y_1`$ to $`[b_y,\ 1 - 3b_y]`$. $`y_2`$ has no limit of its own within a solve (PB10), so it can reach $`1 - b_y`$, or pass it by rounding, where $`y_1`$ sits at $`b_y`$; such a fine state is outside the bounds, which the next sentence assumes. For fine states inside the bounds, $`y_{m,c} \ge b_y`$ by construction, $`y_{o,c} \ge \tfrac12 - O(\max_j |s_j - 1|) \ge b_y`$, since $`m`$ has the smaller numerator and the two numerators add up to $`\sum_j w_{cj}\thinspace n_j\thinspace s_j`$, and $`y_{o,c} \le 1 - b_y`$ because rounding is monotone and $`1 - b_y`$ is formed the same way as Mocca's bound (PB9). This form and (MAP-6) share the numerator $`\sum_j w_{cj}\thinspace n_j\thinspace y_{m,j}`$ and differ in the denominator, $`\sum_j w_{cj}\thinspace n_j`$ against $`\sum_j w_{cj}\thinspace n_j\thinspace s_j`$ (property 3), so it equals (MAP-6) where $`s_j = 1`$, and the gas moles of each component are conserved to a relative $`O(\max_j |s_j - 1|)`$ rather than to round-off. For states Mocca produced, $`|s_j - 1|`$ is accumulated round-off (PB10), which this document does not bound further; a test state drawn at random must set $`y_{2,j} = 1 - y_{1,j}`$, and a simulated state needs its $`\max_j |s_j - 1|`$ to be within PI28's tolerance (Sec. 6, question 6). $`P_c`$ has no such form (property 5). A mapped state that Mocca's setter still refuses is reported, not clamped.

## 4. Measurements

Signals are instantaneous values of one stored state (plant or mapped) at the end of a solver ministep; positions are in metres from the feed end, $`z = 0`$. The step of a state is the step whose segment produced it. The product device is open in adsorption and blowdown, the extract device in evacuation, the feed device in pressurisation and adsorption. These are the definitions the training data records (P/plant/measurement.jl, `measure`; plan Sec. 2.7; question 12 (a)); this section states them for verification.

| | Signal | Definition | Available |
|---|---|---|---|
| MEAS-1 | Outlet CO2 fraction at $`z = L`$ and at $`z = 0`$ | With device primaries: the CO2 fraction of the bed-side port of the product (at $`z = L`$) or extract (at $`z = 0`$) device, the composition its flow carries when it flows out of the bed (D008, D009; PB8). Without them (a mapped state, a sigma point before propagation): $`y_{1}`$ of the end cell, $`N`$ or 1 | With primaries: while the device is open and its flow $`F > 0`$. Without: while it is open, since the sign of $`F`$ is then unknown; this replaces plan Sec. 2.7's "with outflow" for that case (Sec. 6, question 3) |
| MEAS-2 | Outlet molar flow at $`z = L`$ and $`z = 0`$ | The device's molar flow $`F`$ (mol s⁻¹), positive out of the bed (part 1, PA2; PB8) | While the device is open and the state carries device primaries (plan Sec. 2.7 states only the second condition; test PI25 asserts both) |
| MEAS-3 | Feed CO2 fraction and feed molar flow | The applied feed's CO2 fraction; the feed device's molar flow, positive into the bed (PB8) | In pressurisation and adsorption; the flow only with primaries |
| MEAS-4 | Column pressure at $`z`$ | $`P_j`$ of the cell that contains $`z`$: in exact arithmetic cell $`j`$ spans $`((j-1)L/N,\ jL/N]`$ and $`z = 0`$ is in cell 1. Not interpolated | Always |
| MEAS-5 | Bed temperature, and the wall temperature if configured, at $`z`$ | Linear interpolation of $`T_j`$ (or $`T_{w,j}`$) between the cell centres $`(j - \tfrac12)L/N`$ of the measured state's grid. A position outside the range of those centres is refused, not extrapolated | Always |

- Unavailable values are recorded as not available (NaN with a flag), never as zero.
- In MEAS-4 and MEAS-5, $`L`$ is the `MeasurementSet`'s column length (P/plant/measurement.jl:144), which the training config reader sets to the column's $`L`$ (experiments/mpc_training.jl:421); `measure` does not check it against the state.
- MEAS-4 computes the cell as $`\min(N, \max(1, \lceil N z / L \rceil))`$ in floating point (`cell_containing`, P/plant/measurement.jl:97), so a position on an interior cell face can fall in the next cell by one ulp of $`N z/L`$. With $`L`$ = 1 m (Table 3), $`N z/L`$ is exact at the launch's pressure positions, $`z = 0`$ and $`z = L`$, which give the end cells on every grid; for another $`L`$ the computed quotient $`N z / L`$ at $`z = L`$ can round above $`N`$, and the cell is then limited to $`N`$, since `MeasurementSet` accepts every $`z`$ in $`[0, L]`$ (Sec. 6, question 7 (a)). A pressure position inside the column would, on a coarse grid, be a value over a longer cell than on the plant's grid.
- MEAS-5 is refused on the grid of the state measured, and the training config reader refuses temperature positions outside the plant grid's centres when it reads the config (experiments/mpc_training.jl:428-432). Plan Sec. 2.7 refuses positions outside the coarser grid's centres. The two agree for every position inside the coarse grid's centres, which includes the launch's temperature positions, 0.1 to 0.9 m (PROVISIONAL; tools/mpc_training_design_launch.toml:102), on a controller grid of 30 cells, whose centres run from L/60 to 59L/60 (Sec. 6, question 3).
- On a mapped state MEAS-4 gives the derived $`P_c`$ of (MAP-6), not a mean pressure, and MEAS-1 the end cell's mapped composition.
- Sample times are step-local: the positive multiples of the sampling interval in $`(0, t_{step}]`$, measured from the start of the step (P/plant/driver.jl:208-224). A step's initial state is not sampled, and its final state is sampled only when the step length is a multiple of the interval. The configured interval must be a multiple of `max_dt` on the step grid (the driver's `check_sampling`), so every sample time is a report-step end (plan Sec. 2.7).
- The noise is added by a separate function (plan Sec. 2.7) and is not part of these definitions.

## 5. Assumptions read from source

| | Statement | Read from | Checked by |
|---|---|---|---|
| PB1 | The bed's energy balance per cell is $`C_{eff}\thinspace \partial T/\partial t + (C^M_{pg}/R_M)\thinspace V_f\thinspace \partial P/\partial t - \mathrm{div}(\mathcal K) + (C^M_{pg}/R_M)\thinspace \mathrm{div}(\mathcal V) - S`$. $`\partial T/\partial t`$ and $`\partial P/\partial t`$ are backward differences over the step of copies of the stored temperature and pressure; $`C_{eff}`$ (the sum of the system's heat-capacity terms) and $`C^M_{pg}`$ are the cell's at the new level; $`R_M`$ is Mocca's `GAS_CONSTANT` | M/balances/energy.jl:1-11, 16-24, 44-48, 92-129 (coefficient line 116, heat-capacity sum line 121, $`\partial T/\partial t`$ line 125; step length scaled by `TimeScale`, line 102, which is 1 by part 1, PA6); M/fixedbeds/select.jl:35-44; M/framework/types.jl:3; J/conservation/conservation.jl:94-100 | CL34 (test/plant/mocca_assumptions.jl): the column energy budget over one ministep of the N = 10 `Adiabatic` fixture (choice 5 (b) of `docs/plans/mpc-closed-loop-harness.md`); PI28 checks the mapping's own identity |
| PB2 | For a fixed bed the heat-capacity terms are the solid, $`V_s\thinspace \rho_s C_{p,s}`$, and the adsorbed phase, $`V_s\thinspace C^M_{pa}\sum_i q_i`$, with $`C^M_{pa}`$ (`AdsorbedMolarHeatCapacity`) the loading-weighted mean of the adsorbed components' molar heat capacities, so $`C^M_{pa}\sum_i q_i = \sum_i c_{pa,i}\thinspace q_i`$ | M/fixedbeds/system.jl:96-98; M/fixedbeds/select.jl:43; M/balances/sorbent.jl:115-141, 222-239 | CL34 (test/plant/mocca_assumptions.jl): the column energy budget over one ministep of the N = 10 `Adiabatic` fixture (choice 5 (b) of `docs/plans/mpc-closed-loop-harness.md`) |
| PB3 | $`C^M_{pg}`$ of a cell is $`\sum_i y_i\thinspace c_{pg,i}`$ over the stored mole fractions. This package builds the gas with constant molar heat capacities $`(C_{p,g}, C_{p,g})`$ | M/balances/gas.jl:147-152; M/physics/thermodynamics/thermodynamics.jl:56-73; M/physics/thermodynamics/ideal_gas.jl:13-20; P/haghpanah2013/builders.jl:66-67 | CL34 (test/plant/mocca_assumptions.jl): the column energy budget over one ministep of the N = 10 `Adiabatic` fixture (choice 5 (b) of `docs/plans/mpc-closed-loop-harness.md`) |
| PB4 | With no adsorbed heat capacity given, the adsorbed phase takes the gas's thermodynamics, and the excess enthalpy $`\Delta h_i`$ of the sorption source is zero. This package passes none and refuses $`C_{p,a} \ne C_{p,g}`$ | M/interface/materials.jl:204-205; M/interface/builder.jl:80-81; M/fixedbeds/system.jl:65-67; M/balances/sorbent.jl:212-220 ($`\Delta h_i`$ exactly zero because the two thermodynamics are the same object, line 217); P/haghpanah2013/builders.jl:76-93 | CL34 (test/plant/mocca_assumptions.jl): the column energy budget over one ministep of the N = 10 `Adiabatic` fixture (choice 5 (b) of `docs/plans/mpc-closed-loop-harness.md`); CL35, the refusal of $`C_{p,a} \ne C_{p,g}`$ |
| PB5 | The bed's energy sources are the heat of sorption and, with a wall, the wall exchange. The sorption source is $`-V_s\sum_i (C^M_{pg}\thinspace T + \Delta h_i + \Delta H_i)\thinspace \partial q_i/\partial t`$, with $`\partial q_i/\partial t`$ the backward difference of a copy of the stored loadings and $`T`$, $`C^M_{pg}`$, $`\Delta H_i`$ at the new level | M/fixedbeds/system.jl:99-101; M/balances/sorbent.jl:20-34, 99-113 ($`\Delta H_i`$ a secondary variable of the new level's concentrations and temperature), 178-210 (new level: 195-197); M/fixedbeds/select.jl:42; P/haghpanah2013/isotherm.jl:141-145 (D002's $`\Delta H_i(T)`$ through `compute_enthalpy`) | CL34 (test/plant/mocca_assumptions.jl): the column energy budget over one ministep of the N = 10 `Adiabatic` fixture (choice 5 (b) of `docs/plans/mpc-closed-loop-harness.md`) |
| PB6 | The face fluxes of the energy balance are the conduction and $`v\thinspace P_{face}`$, both functions of the face only. In a sum over cells conduction cancels; the pressure flux cancels only where the two cells of a face have the same $`C^M_{pg}`$, as here where $`c_{pg,1} = c_{pg,2}`$ and $`y_1 + y_2 = 1`$ | M/balances/energy.jl:50-90, 116, 128 | not tested directly: CL34's budget leaves the face fluxes out, so it relies on it; not needed by the mapping; question 4 relies on it |
| PB7 | The wall's balance per cell has the accumulation $`A_w\thinspace \Delta x\thinspace \rho_w C_{p,w}\thinspace \partial T_w/\partial t`$ with one $`A_w`$, $`\rho_w`$, $`C_{p,w}`$ for the unit, and the axial conduction flux $`-A_w\thinspace \mathrm{div}(\mathcal K_w)/\Delta x`$; its sources are the exchange with the bed, the ambient loss and the end conduction | M/balances/wall.jl:8-14, 16-33, 35-64; M/fixedbeds/system.jl:102; M/balances/unit_parameters.jl:87-93 ($`A_w = \pi (r_{out}^2 - r_{in}^2)`$) | no test yet (question 5) |
| PB8 | A flow device's primaries hold the pressure, temperature and composition of its inlet and outlet ports and its molar flow, positive from inlet to outlet. The product and extract devices have the bed on their inlet side, the feed device on its outlet side | M/devices/device.jl:31 (the sign of $`F`$); M/networks/ports.jl:136-138 (the bed-side port copies the cell's fractions but the last, so the CO2 fraction MEAS-1 reads), 163-168 (the upstream port by the sign of $`F`$); P/plant/state.jl:118-152 (`DeviceState`); M/interface/builder.jl:181 (`INLET_ROLES`), 216-221; P/haghpanah2013/builders.jl:135 (`add_device!`); P/haghpanah2013/builders.jl:232 (feed and extract at the bottom, $`z = 0`$; product at the top, $`z = L`$); P/plant/state.jl:14-20 (`PLANT_DEVICES`, the device order); P/plant/measurement.jl:151-163 (its use); part 1 PA2; D008, D009 | PI3 (test/plant/state.jl, \"rebuilt $device\", 224-251) for the port each device sits on; the PI25 measurement tests check only availability |
| PB9 | Mocca's bounds on pressure, mole fractions (lower $`b_y`$ = 1e-12 and upper $`1 - b_y`$) and loadings are those D006 states; gas and wall temperature are bounded below by 200 K (D006). A stored value outside them is moved to the bound when a state is set up and refused by `set_state`; within a solve the limits are those of PB10 for the fractions | part 1 PA5; D006; M/framework/variables.jl:20-24, 35-60; M/fixedbeds/select.jl:7-12; M/balances/sorbent.jl:11-13 | PI2 (test/plant/state.jl:114); PI29 (test/plant/mapping.jl) for mapped states |
| PB10 | Mole fractions are Mocca's `GasMoleFractions`, a Jutul fraction variable with declared bounds $`b_y`$ and $`1 - b_y`$, to which a state is clamped when it is set up. Within a solve a Newton update limits $`y_1`$ to $`[b_y,\ 1 - 3b_y]`$ and changes $`y_2`$ by minus the same increment, with no limit of its own. A simulator built fresh starts its iterate from $`y_2 = 1 - y_1`$; a Newton update adds one increment to $`y_1`$ and subtracts it from $`y_2`$, so it keeps the iterate's sum up to the rounding of each update (plan Sec. 2.1, item 8: "only to accumulated round-off"); a state given to a reused simulator, or the state restored after a cut step, carries its stored $`y_2`$. So $`y_1 + y_2 = 1`$ to accumulated round-off within a solve that starts from a state with $`s = 1`$ | M/framework/variables.jl:43-60; M/fixedbeds/select.jl:7; J/variables/utils.jl:259-272, 384-399, 401-427, 489-500; J/simulator/simulator.jl:683-688; J/models.jl:1104-1129; M/operation/simulator.jl:72-81 | CL36 (test/plant/mocca_assumptions.jl) |
| PB11 | At a cell with a device port, the energy balance has one more term, $`-F_{in}\thinspace h`$, with $`F_{in}`$ the stream's molar flow into the cell and $`h = C^M_{pg}\thinspace T_{cell} + \sum_i y_i\thinspace (h_i(T_{port}) - h_i(T_{cell}))`$ at the upstream port's composition; a stream leaving through its own port takes $`C^M_{pg}\thinspace T_{cell}`$ | M/networks/ports.jl:121-140 (`PortStateCT`: the bed-side port holds the cell's temperature and its first N-1 fractions), 163-168 (`_stream_into_unit`: $`F_{in}`$ and the upstream port by the sign of $`F`$), 183-214; M/balances/energy.jl:8-9 | CL34 (test/plant/mocca_assumptions.jl): the column energy budget over one ministep of the N = 10 `Adiabatic` fixture (choice 5 (b) of `docs/plans/mpc-closed-loop-harness.md`) |

## 6. Open questions

1. **Gas term with $`C^M_{pg}`$, not $`C_{v}`$.** (MAP-1) follows Mocca's equation, whose gas term $`(C^M_{pg}/R_M)\thinspace V_f P = C_{p,g}\thinspace n^g T`$ (with $`s = 1`$, and $`n^g`$ the cell's gas moles, part 1's $`n_j^{g}`$) is the gas's enthalpy at constant $`c_p`$, not its internal energy. Conserving the quantity of Mocca's equation is what keeps the controller's first step consistent with the plant's balance. (a) Keep (MAP-1) as it is; (b) use $`C_{v} = C_{p,g} - R_M`$ for the gas. Recommendation: (a): the mapping should conserve what the model integrates; (b) would conserve a quantity neither model holds. **Answer (2026-12-17): (a).**
2. **The pressure check (property 5).** (a) Check the mapped $`P_c`$ against Mocca's lower bound and report a refusal (plan Sec. 2.8; PI29); (b) additionally report the largest difference between $`P_c`$ and the coarse cell's mean pressure per mapping, as a diagnostic in the closed-loop records. Recommendation: (b): it costs one line per mapping and shows how far the conserved state is from a pressure-preserving one, which bears on question 24 of the plan: the choice of transforms there depends on how near the bounds mapped states come, and $`P_c`$ is the one mapped value not bounded by construction. **Answer (2026-12-17): (b).**
3. **Pressure as a cell value; the grid a temperature position is refused on; availability of MEAS-1 and MEAS-2.** MEAS-4 takes the containing cell's pressure while MEAS-5 interpolates temperatures, and MEAS-5 refuses positions on the measured state's own grid rather than, as plan Sec. 2.7 says, on the coarser grid. (a) Keep both as recorded in the launch's training data, and record the plan's wording as superseded by this definition, for pressure positions too (read literally, the plan's rule would refuse the pressure positions $`z = 0`$ and $`z = L`$, which MEAS-4 accepts; the plan's amended PI25 (plan Sec. 4, stage 2 rows agreed 2026-12-11) states the $`[0, L]`$ rule `MeasurementSet` enforces (P/plant/measurement.jl:33-38), so (a) reconciles Sec. 2.7 with it), for MEAS-1's availability without device primaries, and for MEAS-2's condition that the device be open; (b) change the code to the plan's wording, so that a configured position that a coarse grid would refuse is also refused on the plant's grid. Recommendation: (a): the launch's data are recorded this way, its pressure positions are the column ends, and its temperature positions lie inside the planned controller grid's centres, so (b) would change no recorded value; a check at config time that every temperature position lies inside the controller grid's centres covers the case (b) is meant for. That check would be new: today's reader checks against the plant grid only (experiments/mpc_training.jl:428-432), and the closed-loop reader (W27 of `docs/plans/mpc-closed-loop-harness.md`) would add the controller grid. **Answer (2026-12-17): (a).**
4. **D005 and the energy balance.** Mocca's $`R_M`$ also appears in the pressure and pressure-flux terms of its energy balance (PB1, PB6), which D005 does not list; [haghpanah2013, Eq. (A.8)] has R = 8.314 there. (a) Add these uses to D005's list, without changing anything else; (b) leave D005 as it is. Recommendation: (a): every use of $`R_M`$ in place of the paper's R should be in the one entry. **Answer (2026-12-17): (a).**
5. **Tests for PB1–PB5, PB7, PB10, PB11.** PI28 checks that the mapping conserves this document's quantities, an identity between two states; it cannot detect a wrong statement about Mocca's equation. (a) Add, in the PR that adds W16 (PR B of `docs/plans/mpc-closed-loop-harness.md`), one fast-tier test and two assertions. The test: over one solver step of the N = 10 fixture, form the energy budget from (MAP-1), the face fluxes, the sources, the stream terms of the end cells (PB11) and the wall terms as this document states them, and compare with the cell's energy residual read from Mocca, within the nonlinear tolerance; it would fail if a term or a time level stated here were wrong. Two assertions: building the Haghpanah adsorbent with $`C_{p,a} \ne C_{p,g}`$ is refused (PB4); and over a solve of the fixture started from a state with $`y_2 = 1 - y_1`$, $`|y_1 + y_2 - 1|`$ stays at accumulated round-off in every cell and step (PB10). (b) Rely on review of the source. Recommendation: (a), as part of PR B's test list. **Answer (2026-12-17): (a).**
6. **States in PI28.** The floating-point form of the mole fractions (Sec. 3) conserves the gas moles of each component to a relative $`O(\max_j |s_j - 1|)`$: for a state drawn at random that is up to the setter's tolerance, and for PI28's simulated mid-cycle state it is accumulated round-off, which this document does not bound. (a) Draw PI28's random in-bounds state with $`y_{2,j} = 1 - y_{1,j}`$; for the simulated state, compute $`\max_j |s_j - 1|`$ from the state in the test and allow that relative difference for the per-component gas moles (all other quantities keep PI28's tolerance); (b) form $`y_{m,c} = b_y + \sum_j w_{cj} n_j s_j (y_{m,j}/s_j - b_y) / \sum_j w_{cj} n_j s_j`$, which equals (MAP-6) for any stored state, at the cost of the lower bound holding only to a relative $`O(|s_j - 1|)`$ of $`b_y`$. Recommendation: (a): the bounds are what the setter enforces. Either way, PI29's mutation "y renormalised before averaging" means, under this derivation, a plain or $`w`$-weighted mean of $`y_{i,j}/s_j`$ in place of the gas-mole-weighted form; under (b) the correct form itself averages $`y_{i,j}/s_j`$ (with gas-mole weights), so PI29's mutation would have to be restated as the unweighted mean. **Answer (2026-12-17): (a).**
7. **A pressure position at $`z = L`$ for $`L \ne 1`$ m.** `cell_containing` can return $`N + 1`$ there (Sec. 4), and `measure` would fail with an index error. It does not arise with this project's $`L`$ = 1 m, so it changes no recorded value. (a) Fix it in the PR that adds W16 (PR B), by limiting the cell to $`N`$ and adding a test at a length, found by search, where the computed quotient exceeds $`N`$; (b) leave it. Recommendation: (a): an input the set accepts should not end a run. **Answer (2026-12-17): (a).**
