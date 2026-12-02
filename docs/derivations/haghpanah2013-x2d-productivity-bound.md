# X2d: upper bound on the CO2 recovered per cycle, and the productivity basis (M5)

Status: verified, 2026-12-02. Analysis X2d of `docs/plans/haghpanah2013-reproduction.md` (Sec. 2, A5), for decision 8 (M5).

Every equation, parameter and condition below is an item of `docs/specs/haghpanah2013.md` marked verified. Nothing comes from outside the spec. No numerical values are given here: the experiment computes them, and they are read from its run directory.

## 1. The question, and what the answer can show

Eq. (71) defines productivity as $`\text{mole}_{out,CO_2}\vert_{evac}`$ divided by the "total volume of the adsorbent" times the cycle time. M5 lists three readings of that volume:
- (a) the bed volume $`V_{bed} = \pi r_{in}^2 L`$;
- (b) the solid volume $`(1-\varepsilon)V_{bed}`$;
- (c) another volume.

At the Table 6 row $`P_L`$ = 0.02 bar the paper prints a productivity of 0.49 mol m⁻³ s⁻¹ (V8). At the rows $`P_L`$ = 0.03, 0.05, 0.07 and 0.1 bar, the productivities are digitised from Figure 12 (V11). Each reading therefore implies an amount of CO2 recovered per cycle at each row (Sec. 3). The derivation is written for one row and applies to each row with that row's Table 6 values. X2d compares that amount with an upper bound on what the paper's model can recover per cycle at that operating point (Sec. 4). The bound is computed without simulating the model.

What this can and cannot show:
- **One-sided.** An upper bound can exclude a reading, never confirm one. A reading that survives is "not excluded".
- **Conditional.** The bound needs four assumptions that no verified item proves (B1–B4, Sec. 4.6). The most important, B3, is a lower bound on temperature, and no verified item gives one. The result is therefore reported as a break-even temperature for each reading (Sec. 5), not as a verdict.
- **Continuous model.** The bound is derived for the paper's continuous model (Eqs. A.2, 8, 9). The paper's productivities come from its discretised model (Secs. 9.6, 9.7). Applying the bound to them is assumption B4 (Sec. 4.6).
- **Joint with other open items.** The comparison holds the following at their spec resolutions: E3 (a) and E4 (b) (Sec. 3); the feed amount as stated, which is hypothesis H1 of the plan (interstitial $`v_{feed}`$, $`\varepsilon`$, $`A`$, $`t_{ads}`$, $`y_{feed}`$), on which X2a, X2c and X3 also bear; and the capacity basis E1 (a) with $`\rho_s`$, on which X2c bears. A different resolution of any of these moves the result.
- **Rounding of the row values.** The productivity carries an interval, $`\mathrm{Pr} \pm \mathrm{atol}`$ from its reference entry (question 2 of the test list). $`v_{feed}`$ and $`P_H`$ also carry half their last printed digit as intervals (question 5 of the test list); the step times are used as printed, since their relative rounding is far smaller.

## 2. Spec items used

| Item | Use |
|---|---|
| Eq. (71); M5 (readings); U9 (cycle time); A4 ($`t_{press}`$ = 20 s for V7 and V8, i.e. every Table 6 row) and Sec. 9.7 ($`t_{press}`$ fixed at 20 s in the runs behind Table 6) | Sec. 3 |
| E3 (a) (Eqs. 62–64 times $`L/v_0`$, amounts in mol); E4 (b) (Eq. 64 net outflow, positive towards $`Z=0`$) | Sec. 3 |
| V8: 0.49 mol m⁻³ s⁻¹ at $`P_L`$ = 0.02 bar; V11: Figure 12 minimum-energy productivities at 0.03–0.1 bar, digitised, whose operating conditions are the Table 6 rows; the five Table 6 rows at 0.02, 0.03, 0.05, 0.07 and 0.1 bar (Sec. 8.6) | Sec. 3, 4 |
| Table 3: $`L`$, $`r_{in}`$, $`\varepsilon`$, $`\rho_s`$, $`R`$, and the rules $`P_0 = P_H`$, $`v_0 = v_{feed}`$; U6 (a): $`P_0 = P_H`$ of each design; Sec. 8.4: $`A`$; Table 4 via Sec. 9.7: $`y_{feed,CO_2}`$ at every row | Sec. 3, 4 |
| Eq. (A.2) with Assumption 2 and Eq. (54) (ideal gas): conservative inventory form | Sec. 4.1 |
| Eq. (8)/(A.10): inlet condition; Eq. (14): inlet velocity; Eq. (13): pressure at $`Z=1`$ in adsorption | Sec. 4.2, 4.4, 4.6 |
| Eqs. (66)–(67) and Sec. 10.3: the only place $`P_f`$ enters | Sec. 4.4 |
| Sec. 7.2 and the 7.6 rows ($`\bar P_{N+0.5} = \bar P_N`$, $`y_{N+0.5} = y_N`$) with Eq. (35); Eq. (9): closed end in pressurisation | Sec. 4.5 |
| Eq. (A.4) (LDF) with $`k_i > 0`$ (Eq. 40); Eqs. (37), (38); Table 2 N2 row; E1 (a) | Sec. 4.5 |
| U5: initial temperature and loading | Sec. 4.5, 5 |
| Sec. 9.7 / U7 (iii): CSS criterion, "a mass balance error of less than 0.5%", undefined in the paper; U7 (a): its definition, applied to CO2 (logged as D001); Eqs. (62)–(64) | Sec. 4.3, 4.6 |
| Eqs. (57), (58): pressure ramps at the open ends in pressurisation and blowdown; Eq. (6): pressure drop; Eq. (A.8): energy balance | Sec. 4.6 (B1, B3) |
| U4: face values not stated, including the face $`\bar P/\bar T`$ of the dispersion term | Sec. 4.2, 4.6 (B4) |

## 3. Amount of CO2 per cycle implied by each reading

With E3 (a), $`\text{mole}_{out,CO_2}\vert_{evac}`$ (Eq. 64) is an amount in mol. With E4 (b), it is the net outflow over the evacuation. Inverting Eq. (71):

```math
n_{req} = \mathrm{Pr}\; V_{ads}\; t_{cycle}, \qquad t_{cycle} = t_{press} + t_{ads} + t_{bd} + t_{evac}\ \text{(U9)},\ t_{press} = 20\ \text{s (A4, Sec. 9.7)},
```

with $`V_{ads} = V_{bed}`$ for (a) and $`(1-\varepsilon)V_{bed}`$ for (b). Hence $`n_{req}(a)/n_{req}(b) = 1/(1-\varepsilon)`$ exactly. $`t_{ads}`$, $`t_{bd}`$ and $`t_{evac}`$ are those of the row. U9's resolution names V8 only for $`t_{press}`$; A4 (V7 and V8) and Sec. 9.7 fix $`t_{press}`$ = 20 s at every Table 6 row.

For any basis, including (c), a volume with $`V_{ads} > n_{max}/(\mathrm{Pr}\,t_{cycle})`$ is excluded under the same conditions as below.

Companion case, E3 as printed. If the paper's code evaluated Eq. (64) without $`L/v_0`$, its printed productivity is the amount divided by $`L/v_0`$ (in s). The amount implied by each reading is then $`n_{req}\cdot(L/v_0)/(1\ \text{s})`$, with $`v_0 = v_{feed}`$ of the row (Table 3 rule; U6 (a) applies the Table 3 reference rules to each design). This case is reported alongside, labelled as the rejected reading of E3.

## 4. Upper bound on the CO2 recovered per cycle

### 4.1 Inventories

Multiplying Eq. (A.2) by $`P/(RT)`$ (Assumption 2, Eq. 54) gives the conservative form, with inventory per component

```math
I_i(t) = \int_0^L A\left[\varepsilon\, c_i + (1-\varepsilon)\, q_i\right]\mathrm dz, \qquad c_i = \frac{y_i P}{RT},
```

and $`q_i`$ per unit particle volume (E1 (a)). This is not taken from Eq. (A.1) as printed, which carries erratum E2. The gas holdup is $`\varepsilon`$ only: $`\varepsilon_p`$ enters only Eq. (40), not Eqs. (1)–(3) or (A.2)–(A.3).

### 4.2 The inflow has feed composition

From Eq. (8)/(A.10), the dispersive flux at $`Z=0`$ is $`\varepsilon A\, v\, c\,(y_{i,feed} - y_i)`$. Added to the convective flux $`\varepsilon A\, v\, c\, y_i`$, it gives a total flux of component $`i`$ into the bed of $`\varepsilon A\, v\, c\, y_{i,feed}`$, for either sign of $`v`$. So in both feed steps

```math
n_{in,CO_2} = \frac{y_{feed}}{1 - y_{feed}}\; n_{in,N_2}.
```

This rests on the continuous condition Eq. (8). The half-cell form of SI Table 2 gives the same identity only if the dispersion term at face 0.5 uses the same face $`P/T`$ as the convective term, which U4 leaves unstated. The bound itself is derived for the continuous model and does not need it. Applying the bound to the paper's productivities, which come from its discretised model, does need it: that is assumption B4 (Sec. 4.6).

### 4.3 Cyclic steady state

Over one cycle the CO2 balance is

```math
n_{evac} = n_{in}(\text{press}) + n_{in}(\text{ads}) - n_{out}(\text{ads}) - n_{out}(\text{bd}) - \Delta I_{CO_2}(\text{cycle}),
```

with every flow net and signed in its step's direction (E4 (b)). At exact periodicity $`\Delta I_{CO_2}(\text{cycle}) = 0`$.

The Table 6 runs did not stop at exact periodicity. They stopped at criterion (iii) of U7, "a mass balance error of less than 0.5%" for five consecutive cycles (Sec. 9.7, p. 4258). The paper does not define that error (U7). The U7 resolution (logged as D001) defines it for CO2 over one cycle as

```math
e_{CO_2} = \frac{\left\lvert m_{in} - m_{out} \right\rvert}{m_{in}}, \qquad
m_{in} = n_{in}(\text{press}) + n_{in}(\text{ads}), \qquad
m_{out} = n_{out}(\text{ads}) + n_{out}(\text{bd}) + n_{evac},
```

with $`m_{in}`$ from Eq. (62) and $`m_{out}`$ from Eqs. (63) and (64), E3 (a) and E4 (b) applied. The criterion $`e_{CO_2} < s`$, with $`s = 0.005`$, gives $`m_{out} < (1+s)\,m_{in}`$, that is

```math
n_{evac} < (1 + s)\left[n_{in}(\text{press}) + n_{in}(\text{ads})\right] - n_{out}(\text{ads}) - n_{out}(\text{bd}).
```

With B1 (Sec. 4.6), $`n_{out}(\text{ads}) \ge 0`$ and $`n_{out}(\text{bd}) \ge 0`$, so

```math
n_{evac} \le (1 + s)\left[n_{in}(\text{press}) + n_{in}(\text{ads})\right], \qquad s = 0.005.
```

Secs. 4.4 and 4.5 bound $`n_{in}`$ as the total CO2 inflow at $`Z=0`$, advective and dispersive (Eq. 8, Sec. 4.2). The printed Eq. (62) is the advective term at the face composition $`y_{0.5}`$. The two are equal only when $`y_{0.5} = y_{feed}`$. Using the criterion with $`m_{in}`$ the total inflow is part of assumption B2.

### 4.4 Adsorption step

The inlet velocity is $`v_{feed}`$ of the row: Eq. (14) sets $`\bar v = 1`$ at $`Z=0`$, and $`v_0 = v_{feed}`$ of each design (Table 3 rule, U6 (a)). Likewise Eq. (13) sets $`\bar P = 1`$ at $`Z=1`$, which is $`P_H`$ of the row since $`P_0 = P_H`$ of each design (U6 (a)). Nothing in Secs. 4.4–4.5 assumes $`P_H`$ = 1 bar or VSA mode. $`P_f`$ enters only Eqs. (66)–(67) (Sec. 10.3), so the feed compression at the PVSA rows ($`P_H > P_f`$) changes the energies, not Eqs. (8), (14) or (57), and does not change the bound. With 4.2:

```math
n_{in,CO_2}(\text{ads}) = y_{feed}\,\varepsilon A\, v_{feed}\int_0^{t_{ads}}\frac{P(0,t)}{R\,T(0,t)}\,\mathrm dt \;\le\; y_{feed}\,\varepsilon A\, v_{feed}\, t_{ads}\,\frac{P_{max}}{R\,T_{min}}.
```

### 4.5 Pressurisation step

$`Z=1`$ is closed: zero face velocity (Sec. 7.2; the 7.6 row $`\bar P_{N+0.5} = \bar P_N`$ with Eq. 35) and zero dispersive flux (Eq. 9; $`y_{N+0.5} = y_N`$). The only flow is at $`Z=0`$, so

```math
n_{in,N_2}(\text{press}) = I_{N_2}(\text{end}) - I_{N_2}(\text{start}) \le I_{N_2}(\text{end}),
```

since $`c_{N_2}, q_{N_2} \ge 0`$. Non-negativity is a property of the continuous model, which is what the bound concerns; a discrete scheme can violate it by round-off. $`I_{N_2}(\text{end})`$ is bounded term by term:
- **Gas:** $`c_{N_2} \le P/(RT) \le c_{max} = P_{max}/(R\,T_{min})`$.
- **Solid, LDF:** with $`\partial q/\partial t = k(q^* - q)`$ and $`k > 0`$ (Eq. A.4), $`q(t) \le \max\left(q(t_0),\ \sup_{t_0 \le s \le t} q^*(s)\right)`$. This needs no periodicity. The initial loading of U5 (equilibrium with N2 at $`P_L`$, $`T_{feed}`$) lies below the same bound when $`T_{min} \le T_{feed}`$. For $`T_{min} > T_{feed}`$ the bound is not shown to hold, and B3 cannot hold there either (Sec. 5).
- **Solid, isotherm:** with $`d_{N_2} = q_{sd,N_2} = 0`$ (Table 2), Eq. (37) gives $`q^*_{N_2} = q_{sb,N_2}\, b_{N_2} c_{N_2}/(1 + b_{CO_2}c_{CO_2} + b_{N_2}c_{N_2}) \le q_{sb,N_2}\, b_{N_2} c_{N_2}/(1 + b_{N_2}c_{N_2})`$. This is increasing in $`b_{N_2}c_{N_2}`$. Because $`\Delta U_{b,N_2} < 0`$, $`b_{N_2}`$ (Eq. 38) increases as $`T`$ falls.

Hence, with $`q_{sb,N_2}`$ on the particle-volume basis of E1 (a), the solid loading is bounded by

```math
q_{N_2}^{max}(T_{min}, P_{max}) = \frac{q_{sb,N_2}\, b_{N_2}(T_{min})\, c_{max}}{1 + b_{N_2}(T_{min})\, c_{max}},
```

and

```math
I_{N_2}^{max} = V_{bed}\left[\varepsilon\, c_{max} + (1-\varepsilon)\,q_{N_2}^{max}(T_{min}, P_{max})\right],
\qquad
n_{in,CO_2}(\text{press}) \le \frac{y_{feed}}{1-y_{feed}}\, I_{N_2}^{max}.
```

### 4.6 Result and its assumptions

```math
n_{max}(T_{min}, P_{max}) = (1+s)\left[y_{feed}\,\varepsilon A\, v_{feed}\, t_{ads}\,\frac{P_{max}}{R\,T_{min}} + \frac{y_{feed}}{1-y_{feed}}\, I_{N_2}^{max}(T_{min}, P_{max})\right].
```

$`n_{max}`$ decreases as $`T_{min}`$ rises and increases with $`P_{max}`$. $`n_{evac} \le n_{max}`$ holds under:
- **B1, no net CO2 import at $`Z=1`$.** The net CO2 outflow at $`Z=1`$ is non-negative over the adsorption step and over the blowdown step. The spec does not prove this. Backflow at $`Z=1`$ is possible at the start of adsorption, where Eq. (13) fixes $`\bar P = 1`$ while the closed end still lags after Eq. (57), and in blowdown if the interior falls below the Eq. (58) boundary value. Physically, a net import of CO2 through the light-product end is implausible, but that is a judgement, not a derivation. The backflow per step at each valve is measured in X1 (plan A3; D008, D009) for this package's model.
- **B2, CSS.** The paper's criterion (iii), "a mass balance error of less than 0.5%", is undefined (U7). B2 assumes that the paper's runs met a CO2 balance of the U7 resolution's form (D001, Sec. 4.3), relative to the total CO2 inflow at $`Z=0`$ (Eq. 8). That inflow equals the amount of the printed Eq. (62) only when $`y_{0.5} = y_{feed}`$. This is a choice of this project, not a statement of the paper: an error on total moles or on N2 would not give the CO2 inequality. B2 is carried as the factor $`1+s`$.
- **B3, temperature and pressure bounds.** Throughout the run up to the cycle considered, $`T \ge T_{min}`$ and $`P \le P_{max}`$ everywhere in the column. Neither is bounded by a verified item. Desorption cools the bed in blowdown and evacuation (Eq. A.8). The inlet pressure in adsorption exceeds $`P_H`$ by the Eq. (6) pressure drop, which depends on a local velocity that can exceed $`v_{feed}`$. Both therefore stay free: $`T_{min}`$ is scanned, and $`P_{max} = P_H(1+\delta)`$ with $`\delta \ge 0`$ swept. Since U5 starts the run at $`T = T_{feed}`$, B3 can hold only for $`T_{min} \le T_{feed}`$.
- **B4, discretised results.** The bound is derived for the continuous model (Eqs. A.2, 8, 9). Applying it to the paper's printed and digitised productivities, which come from its discretised model (WENO, $`N`$ = 30 in the optimisation, Secs. 9.6, 9.7), assumes that its face values at 0.5 satisfy the inflow identity of Sec. 4.2. That requires the same face $`P/T`$ in the dispersion and convection terms at face 0.5, which U4 leaves unstated. The inflow identity is the step of this derivation that depends on a face value U4 leaves open, so B4 is stated for it.

## 5. What X2d reports

For each row, at the two corners that span the range of $`T^*`$ over the productivity interval (the reference entry's value ± atol: rounding for V8, digitisation for V11) and the rounding intervals of $`v_{feed}`$ and $`P_H`$, for each reading, and for the E3-as-printed companion:
- $`n_{req}`$;
- $`n_{max}`$ on a grid of $`T_{min}`$ for each $`\delta`$;
- the break-even temperature $`T^*`$, solving $`n_{max}(T^*, P_{max}) = n_{req}`$, searched in a bracket $`[T_{lo}, T_{hi}]`$.

$`n_{max}`$ is evaluated at $`T_{lo}`$ and $`T_{hi}`$ first, and both values are reported. When $`n_{req}`$ lies outside $`[n_{max}(T_{hi}), n_{max}(T_{lo})]`$ there is no root in the bracket, and the outcome is one-sided (under the conditions of the reading of the result below):
- $`n_{req} > n_{max}(T_{lo})`$: $`T^* < T_{lo}`$, reported as "below $`T_{lo}`$". The reading would need a bed colder than $`T_{lo}`$ to be possible. It is excluded unless the minimum temperature over the run is below $`T_{lo}`$.
- $`n_{req} < n_{max}(T_{hi})`$: $`T^* > T_{hi}`$, reported as "above $`T_{hi}`$". The reading is not excluded at any minimum temperature up to $`T_{hi}`$.

**Above the feed temperature.** U5 starts the run at $`T = T_{feed}`$, so the minimum temperature over the run is at most $`T_{feed}`$, and B3 cannot hold for $`T_{min} > T_{feed}`$. A $`T^*`$ above $`T_{feed}`$, which holds exactly when $`n_{req} < n_{max}(T_{feed}, P_{max})`$, therefore means "not excluded", and is reported as such, not as a bare number. This also covers "above $`T_{hi}`$" whenever $`T_{hi} > T_{feed}`$.

**Reading of the result.** Under B1, B2 and B4, a reading is excluded at a row if the model's minimum temperature over the run exceeds $`T^*(\mathrm{Pr} - \mathrm{atol}, \delta)`$ for a $`\delta`$ with $`P \le P_H(1+\delta)`$ throughout the run. Otherwise it is not excluded. $`T^*(\mathrm{Pr} - \mathrm{atol})`$ is the larger end of the interval, because a smaller required amount needs a less cold bed. Whether the minimum temperature and the pressure meet these conditions is outside this derivation. Any evidence on them, such as the minimum temperature of a simulation at this row, is model output and must be labelled as such.
