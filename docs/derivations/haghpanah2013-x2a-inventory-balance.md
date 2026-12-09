# X2a: inventory balance of the Figure 8 step-end profiles

Status: verified, 2026-12-03. Analysis X2a of `docs/plans/haghpanah2013-reproduction.md` (Sec. 2, A5). The test list that implements it is `docs/plans/haghpanah2013-reproduction-x2a-tests.md`.

Every equation, parameter and condition below is an item of `docs/specs/haghpanah2013.md` marked verified. Nothing comes from outside the spec. Where the analysis needs something no verified item gives, it is named as an assumption (IA1–IA10, Sec. 8) or left to an open question of the test list. No numerical results are given here: the experiment computes them, and they are read from its run directory. The few numbers in the text are hand estimates, labelled as such, used only to judge which assumptions matter. The symbols shared with X2b and X2c ($`N_i`$, $`I_i`$, $`J_i`$, $`K_D`$, $`\bar u`$, $`\Xi_x`$, $`\Xi_g`$, $`h_\varepsilon`$) are defined once, in Sec. 8 of the X2b derivation, `docs/derivations/haghpanah2013-x2b-exit-velocity.md`.

## 1. The question, and what the answer can show

Figure 8 (V6) shows, for the base-case cycle after 500 cycles, the profiles of $`T/T_0`$, $`q_{CO_2}/q_{s,0}`$ and $`y_{CO_2}`$ along the bed at the end of each of the four steps. The reference file holds them as readings at eight positions $`Z`$. With a pressure profile and the N2 loading, which Figure 8 does not give, they determine the amount of CO2 and N2 in the column at the end of each step. The change between two consecutive step ends is what crossed the open end or ends of the column during the step. X2a compares these amounts with what the step's boundary conditions and the stated inputs require:

- **IC1, pressurisation.** Only $`Z=0`$ is open, and the inflow there has the feed composition. The CO2 and N2 gained must be in the ratio $`y_{feed} : (1-y_{feed})`$. This needs no velocity.
- **IC2, adsorption, one-sided.** The CO2 and N2 gained cannot exceed what the stated feed brings in, if there is no net import through $`Z=1`$ (IA8).
- **IC3, blowdown and evacuation, signs.** Each has one open end, so the inventory loss is the net outflow through it. It must be non-negative for each component, if there is no net import through that end over the step (IA8).
- **IC4, the adsorption feed through V5's recovery.** With the printed recovery, the inventory changes of pressurisation and evacuation imply how much CO2 entered in adsorption. Comparing that with the stated feed is the only two-sided test of the feed amount (hypothesis H1 of the plan).
- **IC5, purity through V5.** The CO2 and N2 lost in evacuation give a purity, compared with the printed purity.
- **IC6, Figure 8b against Eq. (37).** The read loading against the equilibrium loading at the read composition and temperature.

What this can and cannot show:
- **Calibration fit only.** V5 and V6 are "already seen" (plan Sec. 1). Agreement is reported as calibration fit, never as confirmation.
- **One combination of inputs.** Only the adsorption step brings the feed velocity in. Its own balance holds the outflow at $`Z=1`$, which end-of-step profiles do not give, so on its own it yields only the one-sided IC2. The two-sided relation is IC4: through V5's recovery, Eq. (61) gives the CO2 fed in adsorption from inventory changes alone, and comparing that with the stated feed fixes one combination of two dimensionless groups, $`\psi`$ and $`\tau_{ads}`$, a line in their plane (Sec. 4.3). It cannot separate $`v_{feed}`$, $`t_{ads}`$ or $`L`$ from $`\rho_s`$, $`q_{s,0}`$ or $`\varepsilon`$, nor the interstitial reading of $`v_{feed}`$ from a superficial one (H1). The other three steps are driven by the pressure ramps, so their balances do not involve $`v_{feed}`$ at all.
- **IC6 cannot test $`\rho_s`$ or the loading basis.** It uses $`q/q_{s,0}`$ only, and $`\rho_s`$ cancels from $`q^*/q_{s,0}`$ (E1). Nor is $`x = x^*`$ expected, since the LDF rate is finite (Eq. 3).
- **Conditional.** The result holds under assumptions IA1–IA10 (Sec. 8). Several are not proved by any verified item: the pressure inside the bed, the N2 loading, the profile between and outside the reading positions, the direction of the net flow at the outlets, and that the paper's discretised result obeys the continuous model's boundary identities.
- **No test of periodicity.** The four step changes sum to zero by construction, so a cycle closure computed from the readings says nothing about whether the paper's cycle had reached a periodic state.
- **Method bias.** The method check (Sec. 9) measures the bias of the whole procedure on this package's own profiles, where the truth is known. Those profiles are first order in space (D003) and smoother than the paper's WENO $`N`$ = 1000 profiles, so the bias at the paper's profiles may differ.

## 2. Spec items used

| Item | Use |
|---|---|
| V6, Sec. 11.2 (Figure 8, p. 4258): step-end profiles of $`T/T_0`$, $`q_{CO_2}/q_{s,0}`$, $`y_{CO_2}`$; common conditions of V5 and V6 (7.5–7.9, Table 3, Table 4); WENO, $`N`$ = 1000; $`n_{cycle}`$ = 500 | The data (Sec. 3) |
| V5, Sec. 11.2: purity and recovery of the same base case at CSS | IC4, IC5 (Sec. 5.6) |
| Sec. 7.5: step sequence; the end state of a step is the initial state of the next | Step changes (Sec. 5) |
| Sec. 9.6 and U7 (a): 500 cycles; CSS definition; Figure 8 labelled $`n_{cycle}`$ = 500 | IA1 |
| Sec. 6.4: $`x_i = q_i/q_{s,0}`$, $`x_i^* = q_i^*/q_{s,0}`$ | Sec. 3.2, 5.7 |
| E1 (a): $`q`$ per unit particle volume, $`\rho_s`$ times the mass-based value | Sec. 3.2, 4.1, 5.7 |
| Eq. (37), Eqs. (38), (39), Table 2 (all twelve entries); $`c_i = y_i P/(RT)`$ (Assumption 2, note to Eq. 37) | N2 loading (IA7), IC6 |
| Table 3: $`L`$, $`r_{in}`$, $`\varepsilon`$, $`\rho_s`$, $`R`$, $`T_{feed}`$, $`P_H`$, $`v_{feed}`$, and the rules $`P_0 = P_H`$, $`T_0 = T_{feed}`$, $`v_0 = v_{feed}`$, $`q_{s,0} = q_{sb,N_2}`$; Sec. 8.3: $`P_I`$, $`P_L`$; Sec. 8.4: $`A = \pi r_{in}^2`$, $`y_{N_2,feed} = 1 - y_{CO_2,feed}`$ | Sec. 3, 4 |
| Table 4 and A4: step times (with $`t_{press}`$ = 15 s for V5, V6), $`y_{feed,CO_2}`$, $`\lambda`$, $`v_{feed}`$, pressure ranges | Sec. 3.3, 5.2 |
| Table 3: $`r_p`$, $`\mu`$; Eq. (6) / (A.6) | Direction of the pressure gradient (Sec. 3.3); pressure margin from a mean bed velocity (Sec. 3.3); hand estimates of its size |
| Table 3: $`\varepsilon_p`$, $`\tau'`$, $`D_m`$; Eq. (40) with U2 (a); Eq. (41) | Hand estimate behind IA7 only |
| Eq. (A.2) with Assumption 2 and Eq. (54); Eq. (42) and its note ($`D_L`$ uses $`v_0`$, so it is constant along the bed); E2 | Inventory identity (Sec. 4.1) |
| Eq. (A.3), with $`\sum y_i = 1`$ | Binary closure $`y_{N_2} = 1 - y_{CO_2}`$ in the column |
| Eqs. (1), (2); Sec. 6.9 (SI Table 1): $`\psi`$ with A1, and $`Pe = v_0 L/D_L`$; SI Table 1 ($`\bar P`$, $`\bar T`$, $`\tau`$, $`Z`$) | Dimensionless form (Sec. 4.2, 4.3); dimensional form of the inlet flux (Sec. 5.1) |
| Eq. (3), Eq. (A.4) | Reading of IC6; IA7 |
| Assumptions 2, 5, 6, 8, 15, 17 | Ideal gas; one temperature for both phases; 1-D integral; uniform $`\varepsilon`$ and $`\rho_s`$; reverse steps; feed composition |
| Sec. 7.1 rows Eq. (8)/(A.10), Eq. (9), Eq. (13), Eq. (14), SI Table 2 rows; Sec. 7.7 | Adsorption step (Sec. 5.2) |
| Sec. 9.3, Eq. (36): inlet pressure from the inlet velocity | IA9 |
| Sec. 7.2 rows ($`\bar v\vert_{Z=1} = 0`$, Eq. 15, Eq. 9); Sec. 7.6 rows incl. Eq. (57) | Pressurisation (Sec. 5.1) |
| Sec. 7.3 rows ($`\bar v\vert_{Z=0} = 0`$, Eqs. 16, 18); Sec. 7.8 rows incl. Eq. (58) | Blowdown (Sec. 5.3) |
| Sec. 7.4; Sec. 7.9 rows incl. Eq. (59); notes to 7.9 and U11 (a) | Evacuation (Sec. 5.4); step-end boundary pressures |
| A2: $`\bar T_{0.5}`$ includes $`\bar T_{feed}`$ | Inlet temperature in adsorption (IA9) |
| Eqs. (60)–(64); E3 (a); E4 (b); M3 | Sec. 5.4, 5.6 |
| Eq. (A.8) | Cooling by desorption (Sec. 3.3, IA8) |
| U4: face values not stated | IA2, IA10 |
| Sec. 9.1, Eq. (19): cell averages | IA3 |
| Nomenclature: $`v`$ interstitial velocity, $`\varepsilon`$, $`\rho_s`$, $`q_{s,0}`$, $`Z`$, $`\tau`$ | Sec. 4.3 |

Not used:
- The sentence under the Sec. 11.2 table, "the CO2 front reaches the light-product end of the column at the end of the adsorption step" (p. 4257). It has no Verified cell of its own.
- M1 and D002 ($`\Delta H_i`$). X2a reads $`T`$ from Figure 8a and does not solve the energy balance.

One source that is not a spec item is cited: deviation D009 (`docs/deviations.md`), which records backflow through an outlet valve in this package's model (as revised 2026-12-09: through the product valve in the blowdown, at two Table 6 rows at cyclic steady state). It is model output, not a verified item. It is used only to show that a direction of flow at a step end cannot be taken for granted (Sec. 3.3, IA6, IA8), never as a value.

The inventory identity (Sec. 4.1) and the inflow identity (Sec. 5.1) are those of the verified X2d derivation, `docs/derivations/haghpanah2013-x2d-productivity-bound.md`, Secs. 4.1 and 4.2, with the same convention: $`N_i`$ is the molar flow through the whole cross-section, including the factor $`\varepsilon A`$. They are restated here so that this derivation can be read on its own.

## 3. The readings and what is derived from them

### 3.1 Readings

The V6 entries of `test/reference/haghpanah2013.toml` have ids `v6-<panel>-<step>-z<Z>`, with panel `a` ($`T/T_0`$), `b` ($`q_{CO_2}/q_{s,0}`$) or `c` ($`y_{CO_2}`$) and step `press`, `adsor`, `blowd` or `evacu`. The positions are $`Z`$ = 0.05, 0.10, 0.20, 0.30, 0.40, 0.60, 0.80 and 0.98. Each entry gives a value and an absolute tolerance `atol`, with `rtol` = 0, unit `1` and `obtained = "digitised"`. The tolerance is "2 px in the value plus slope times 2 px in $`Z`$" (its `tolerance_basis`).

Two parts of the bed have no reading:
- **Hidden pressurisation points.** 11 points of the pressurisation curves are covered by other curves and have no entry (note 6 of the reference file): Figure 8a at $`Z`$ = 0.10, 0.40, 0.80, 0.98; Figure 8b at 0.20, 0.60, 0.80, 0.98; Figure 8c at 0.60, 0.80, 0.98.
- **End regions.** $`0 \le Z < 0.05`$ and $`0.98 < Z \le 1`$.

### 3.2 Conversion to SI

At each reading position:
- $`T = T_0\,\bar T`$ with $`\bar T`$ the Figure 8a reading and $`T_0 = T_{feed}`$ (Table 3; SI Table 1). By Assumption 5 the gas and the solid share this temperature.
- $`q_{CO_2} = q_{s,0}\,x_{CO_2}`$ with $`x_{CO_2}`$ the Figure 8b reading (Sec. 6.4). By E1 (a), $`q`$ is per unit particle volume, so $`q_{s,0} = \rho_s\,q_{sb,N_2}`$ with $`q_{sb,N_2}`$ from Table 2 in mol kg⁻¹ (Table 3 rule $`q_{s,0} = q_{sb,N_2}`$).
- $`y_{N_2} = 1 - y_{CO_2}`$, with $`y_{CO_2}`$ the Figure 8c reading. Eq. (A.3) is obtained "subject to the conditions $`\sum y_i = 1`$" (p. 4262), and the system has two components.
- $`c_i = y_i P/(RT)`$ (Assumption 2; note to Eq. 37; Eq. 54).

### 3.3 Pressure at the step ends

Figure 8 has no pressure panel. The verified items give the pressure at the open end at the end of each step, with $`\tau`$ in Eqs. (57)–(59) measured from the start of the step (U11 (a)) and $`\lambda\tau L/v_0 = \lambda t`$:

```math
\begin{aligned}
P_b(\text{press}) &= P_H - (P_H - P_L)\,e^{-\lambda t_{press}} && \text{at } Z = 0,\ \text{Eq. (57)},\\
P_b(\text{ads}) &= P_H && \text{at } Z = 1,\ \text{Eq. (13)},\\
P_b(\text{bd}) &= P_I + (P_H - P_I)\,e^{-\lambda t_{bd}} && \text{at } Z = 1,\ \text{Eq. (58)},\\
P_b(\text{evac}) &= P_L + (P_I - P_L)\,e^{-\lambda t_{evac}} && \text{at } Z = 0,\ \text{Eq. (59)}.
\end{aligned}
```

Inside the bed, Darcy's law (Eq. 6 / A.6) gives $`-\partial P/\partial z = \mu v/K_D`$ with $`K_D = \tfrac{4}{150}\left(\tfrac{\varepsilon}{1-\varepsilon}\right)^2 r_p^2 > 0`$, so the pressure falls in the direction of flow. Integrated along the bed with constant $`\mu`$ and $`K_D`$, the pressure difference between the two ends is $`\mu L \bar u/K_D`$, with $`\bar u`$ the mean of $`v`$ over the bed.

If, at the end of a step, the gas moved everywhere in the step's own direction (towards the closed end in pressurisation, towards the open end in the other three steps), then $`P(Z) \le P_b`$ at the end of pressurisation and $`P(Z) \ge P_b`$ at the end of the other three. That direction cannot be assumed. Deviation D009 records, for this package's model, that the product valve flows back during the blowdown in recorded steady-state runs at the Table 6 rows at 0.02 and 0.1 bar. That is model output, not a verified item. (Until 2026-12-09 D009 also recorded backflow through the extract valve near the end of the evacuation, attributed to the bed cooling and re-adsorbing; that came from unrecorded exploratory runs, was not borne out in the recorded steady-state runs, and has been withdrawn.) Cooling by desorption (Eq. A.8) is part of the paper's model, and nothing in a verified item rules out that it lowers the pressure below the boundary's at the end of the blowdown or the evacuation. No verified item excludes a reversed flow at the end of the pressurisation or the adsorption either.

Assumption IA6 therefore takes a band about $`P_b`$ at every step end, two-sided, without assuming the pressure uniform:

```math
P_{lo}(\text{step}) \le P(Z) \le P_{hi}(\text{step}) \quad \text{for all } Z,
\qquad
\begin{aligned}
\text{press:}&\quad P_{lo} = P_b - \Delta P_{fwd}, & P_{hi} &= P_b + \Delta P_{rev},\\
\text{ads, bd, evac:}&\quad P_{lo} = P_b - \Delta P_{rev}, & P_{hi} &= P_b + \Delta P_{fwd},
\end{aligned}
```

with $`\Delta P_{fwd} \ge 0`$ the margin on the side that flow in the step's own direction implies, and $`\Delta P_{rev} \ge 0`$ the margin on the side of a reversed flow. How the margins are set, and their values, are defaults D2 and D3 of the test list. The two forms considered are a margin relative to $`P_b`$, $`\Delta P = \delta P_b`$, and a margin from a mean bed velocity $`\bar u`$, $`\Delta P = \mu L \bar u/K_D`$ (the Darcy relation above), which gives the same velocity the same margin at every step end. One setting of the margins is used per run and applied at every step end. Within their bands, the pressures at the four step ends are independent of each other.

How far $`P`$ departs from $`P_b`$ needs the local velocity, which no verified item gives. A hand estimate from Eq. (6) with Table 3 values: at a uniform $`v = v_{feed}`$ the pressure drop over the bed is about 2 % of $`P_H`$. A margin relative to $`P_b`$, $`\Delta P = \delta P_b`$, therefore stands for a mean velocity 5 to 10 times smaller at the ends of the blowdown and the evacuation, where $`P_b`$ is close to $`P_I`$ or $`P_L`$, than at the ends of the pressurisation and the adsorption. Hand estimates of the mean bed velocity that $`\delta`$ = 0.01, 0.02 and 0.05 stand for: at the ends of the pressurisation and the adsorption ($`P_b \approx P_H`$) about 0.5, 1 and 2.5 $`v_{feed}`$; at the end of the blowdown ($`P_b \approx P_I = 0.2 P_H`$) about 0.1, 0.2 and 0.5 $`v_{feed}`$; at the end of the evacuation ($`P_b \approx P_L = 0.1 P_H`$) about 0.05, 0.1 and 0.25 $`v_{feed}`$. The margin from a mean bed velocity avoids this, since the same $`\bar u`$ gives the same margin at every step end. At the ends of the three valve steps the ramps of Eqs. (57)–(59) have nearly finished, so the flow is expected to be smaller there, but that is not shown.

Both the gas inventory and the equilibrium N2 loading increase with $`P`$ at fixed $`y`$ and $`T`$ (Sec. 3.4), and the CO2 solid term does not depend on $`P`$. So, at each point and hence for any profile $`P(Z)`$ within the band, each component's inventory at a step end lies between its values at uniform $`P_{lo}`$ and at uniform $`P_{hi}`$. This holds for each component separately. A non-uniform profile can put $`I_{CO_2}`$ and $`I_{N_2}`$ at different points of their intervals, for example a higher $`P`$ where $`y_{CO_2}`$ is high. A quantity that combines inventories is therefore bounded over the box of the component intervals (Sec. 5.8), not by evaluating it at uniform pressures.

### 3.4 N2 loading

Figure 8 gives no N2 loading. Assumption IA7 takes it at equilibrium, $`x_{N_2} = x_{N_2}^*`$, with Eq. (37) and $`d_{0,N_2} = q_{sd,N_2} = 0`$ (Table 2):

```math
q_{N_2} = q_{N_2}^* = \frac{q_{sb,N_2}\, b_{N_2} c_{N_2}}{1 + b_{CO_2} c_{CO_2} + b_{N_2} c_{N_2}},
\qquad b_i = b_{0,i}\,e^{-\Delta U_{b,i}/RT}\ \text{(Eq. 38)},
```

with $`q_{sb,N_2}`$ on the particle-volume basis of E1 (a). At fixed $`y`$ and $`T`$, $`c_i \propto P`$, and $`q^*_{N_2} = \alpha P/(1 + \kappa P)`$ with $`\alpha, \kappa > 0`$ increases with $`P`$.

The LDF (Eq. A.4) with a finite $`k_{N_2}`$ (Eq. 40, evaluated at the local state, U2 (a)) allows $`q_{N_2}`$ to lag behind $`q_{N_2}^*`$. A hand estimate of Eq. (40) at the feed state gives an N2 time constant of the order of hundredths of a second, against tens of seconds for CO2. IA7 neglects the N2 lag. The method check measures its effect, since the model writes $`q_{N_2}`$.

## 4. Inventories

### 4.1 Identity

Multiplying Eq. (A.2) by $`\varepsilon P/(RT)`$, with Assumption 2 (Eq. 54), constant $`\varepsilon`$ (Assumption 8) and constant $`D_L`$ (Eq. 42 and its note: $`D_L`$ uses $`v_0`$, not the local $`v`$), gives the conservative form

```math
A\,\frac{\partial}{\partial t}\Big[\varepsilon c_i + (1-\varepsilon)\, q_i\Big] + \frac{\partial N_i}{\partial z} = 0,
\qquad N_i = \varepsilon A\left(c_i v - D_L\, c\,\frac{\partial y_i}{\partial z}\right),\quad c = \frac{P}{RT}.
```

The dispersion term of (A.2), $`(T/P)\,D_L\,\partial_z\!\left[(P/T)\,\partial_z y_i\right]`$, becomes $`\partial_z\!\left(D_L\, c\,\partial_z y_i\right)`$ after multiplication only because $`D_L`$ does not depend on $`z`$. $`N_i`$ is the molar flow of component $`i`$ through the cross-section at $`z`$, in mol s⁻¹, as in X2d and X2c. It is taken from (A.2), not from (A.1) as printed, which carries erratum E2. The gas holdup is $`\varepsilon`$ only. With no radial gradients (Assumption 6), integrating over the bed gives

```math
\frac{\mathrm d I_i}{\mathrm d t} = N_i(0) - N_i(L),
\qquad
I_i = A L \int_0^1 \left[\varepsilon\, \frac{y_i P}{RT} + (1-\varepsilon)\, q_i\right]\mathrm dZ .
```

### 4.2 Dimensionless form

With $`\bar P = P/P_0`$, $`\bar T = T/T_0`$, $`x_i = q_i/q_{s,0}`$ (SI Table 1) and $`\psi = \dfrac{R T_0 q_{s,0}}{P_0}\dfrac{1-\varepsilon}{\varepsilon}`$ (Sec. 6.9 with A1; here $`P_0 = P_H`$):

```math
I_i = A L\,\varepsilon\,\frac{P_0}{R T_0}\; J_i,
\qquad
J_i = \int_0^1\left[\frac{y_i \bar P}{\bar T} + \psi\, x_i\right]\mathrm dZ .
```

The time derivative of the integrand, $`\partial_\tau(y_i\bar P/\bar T) + \psi\,\partial_\tau x_i`$, is the accumulation part of Eq. (1) multiplied by $`\bar P/\bar T`$.

### 4.3 What the balances identify

Write $`\hat n`$ for an amount divided by $`A L \varepsilon P_0/(R T_0)`$, and $`\Delta_s`$ for the change over step $`s`$ (Sec. 5).

**The adsorption balance on its own identifies nothing two-sided.** By Sec. 5.2,

```math
\psi\,\Delta_{ads}\!\int_0^1 x_{CO_2}\,\mathrm dZ + \Delta_{ads}\!\int_0^1 \frac{y_{CO_2}\bar P}{\bar T}\,\mathrm dZ
= \hat n_{in,CO_2}(\text{ads}) - \hat n_{out,CO_2}(\text{ads}).
```

The outflow at $`Z=1`$ is not known from end-of-step profiles (Sec. 5.2). With it unknown, the balance gives only the inequality IC2 under IA8, and fixes neither a ratio nor a line in the plane of the two groups below.

**IC4 fixes one combination.** Eq. (61) with V5's recovery $`\mathrm{Re}`$, under IA1 and IA10 (Sec. 5.6), gives the CO2 fed in adsorption from the pressurisation and evacuation changes alone, $`n_{in,CO_2}^{impl}(\text{ads}) = n_{out,CO_2}(\text{evac})/\mathrm{Re} - n_{in,CO_2}(\text{press})`$, with no outflow of the adsorption step in it. By Secs. 5.1, 5.4 and 4.2:

```math
\hat n_{in,CO_2}^{impl}(\text{ads}) = -\frac{\Delta_{evac} J_{CO_2}}{\mathrm{Re}} - \Delta_{press} J_{CO_2} = \psi\, \Xi_x + \Xi_g,
```

```math
\Xi_x = -\frac{1}{\mathrm{Re}}\,\Delta_{evac}\!\int_0^1 x_{CO_2}\,\mathrm dZ - \Delta_{press}\!\int_0^1 x_{CO_2}\,\mathrm dZ,
\qquad
\Xi_g = -\frac{1}{\mathrm{Re}}\,\Delta_{evac}\!\int_0^1 \frac{y_{CO_2}\bar P}{\bar T}\,\mathrm dZ - \Delta_{press}\!\int_0^1 \frac{y_{CO_2}\bar P}{\bar T}\,\mathrm dZ .
```

The term $`n_{in,CO_2}(\text{press})`$ is subtracted, so $`\Xi_x`$ (solid) and $`\Xi_g`$ (gas) each combine two read changes. The stated feed (Sec. 5.2), with $`\mathrm dt = (L/v_0)\,\mathrm d\tau`$, $`v_0 = v_{feed}`$ (Table 3) and $`\tau_{ads} = t_{ads}v_{feed}/L`$, is

```math
\hat n_{in,CO_2}(\text{ads}) = y_{feed}\int_0^{\tau_{ads}}\frac{\bar P}{\bar T}\bigg\vert_{Z=0}\mathrm d\tau = y_{feed}\,\bar F\,\tau_{ads},
```

with $`\bar F`$ the mean of $`\bar P/\bar T`$ at $`Z=0`$ over the step, bounded under IA9. The ratio of Sec. 5.6 is then

```math
\rho_{feed} = \frac{\psi\, \Xi_x + \Xi_g}{y_{feed}\,\bar F\,\tau_{ads}},
\qquad\text{and}\qquad
\rho_{feed} = 1 \iff y_{feed}\,\bar F\,\tau_{ads} = \psi\, \Xi_x + \Xi_g .
```

The readings fix $`x`$, $`y`$ and $`\bar T`$. The step-end $`\bar P`$ is held at its IA6 band and the inlet $`\bar F`$ at its IA9 interval. These carry stated inputs of their own: $`P_b/P_0`$ carries $`P_L/P_H`$, $`P_I/P_H`$, $`\lambda`$ and the step times, $`\Xi_g`$ carries $`\mathrm{Re}`$, and $`\bar F`$ carries $`T_{lo}`$, $`T_{hi}`$ and the IA9 pressure band; $`y_{feed}`$ and $`\mathrm{Re}`$ enter directly. With those held at their stated values, the remaining inputs enter only through $`\psi`$ and $`\tau_{ads}`$:
- only through $`\tau_{ads}`$: $`v_{feed}`$, $`t_{ads}`$, $`L`$;
- through $`\psi`$: $`\rho_s`$ and $`q_{sb,N_2}`$ (through $`q_{s,0}`$, E1 (a)), $`(1-\varepsilon)/\varepsilon`$, and $`T_0`$, $`P_0`$ ($`P_0`$ also enters $`\bar P`$ through the ratios above).

At the stated inputs, $`\rho_{feed} = 1`$ is the line $`\tau_{ads} = (\psi \Xi_x + \Xi_g)/(y_{feed}\bar F)`$ in the $`(\psi, \tau_{ads})`$ plane. Where the solid term dominates the gas term, $`\lvert \Xi_g\rvert \ll \psi\lvert \Xi_x\rvert`$, it fixes their ratio,

```math
\frac{\tau_{ads}}{\psi} = \frac{\varepsilon\, v_{feed}\, t_{ads}\, P_0/(R T_0)}{L\,(1-\varepsilon)\,\rho_s\, q_{sb,N_2}} = \frac{\Xi_x}{y_{feed}\,\bar F}.
```

This is the plan's group $`v\,t\,\varepsilon/(L(1-\varepsilon)\rho_s\,\Delta q)`$, with $`\Delta q`$ read as $`q_{sb,N_2}\,\Xi_x`$, the combination $`\Xi_x`$ of read changes on the mass basis (so that $`\rho_s\,\Delta q = q_{s,0}\,\Xi_x`$), and with the feed concentration $`y_{feed}\bar F P_0/(RT_0)`$ made explicit. A factor $`f`$ on $`v_{feed}`$ together with the same factor on $`\rho_s`$ leaves $`\tau_{ads}/\psi`$ unchanged. If $`v_{feed}`$ were superficial rather than interstitial (the Nomenclature and Table 3 say interstitial), the interstitial velocity would be $`v_{feed}/\varepsilon`$: a factor $`1/\varepsilon`$ on $`\tau_{ads}`$, which IC4 cannot tell from a move of $`\psi`$ along the line (a factor $`\varepsilon`$ on $`\rho_s`$ where the solid term dominates). The gas term $`\Xi_g`$ involves neither group, so it does not separate them either; it only makes the identified set a line in the $`(\psi, \tau_{ads})`$ plane rather than a ratio.

## 5. Step balances

Write $`I_i^{s}`$ for the inventory at the end of step $`s`$ and use the step order of Sec. 7.5. Under IA1 the state at the start of pressurisation is the state at the end of evacuation. The step changes are

```math
\Delta I_i(\text{press}) = I_i^{press} - I_i^{evac},\quad
\Delta I_i(\text{ads}) = I_i^{ads} - I_i^{press},\quad
\Delta I_i(\text{bd}) = I_i^{bd} - I_i^{ads},\quad
\Delta I_i(\text{evac}) = I_i^{evac} - I_i^{bd}.
```

Their sum is zero identically, whatever the readings (Sec. 1, no test of periodicity).

A closed end carries no flux: the velocity is zero there and so is the dispersive flux (zero gradient of $`y_i`$). Each statement below names its rows. Every amount is net over the step, with the flow counted positive in the step's own direction (E4 (b)).

### 5.1 Pressurisation

$`Z=1`$ is closed: $`\bar v\vert_{Z=1} = 0`$ (Sec. 7.2; the 7.6 row $`\bar P_{N+0.5} = \bar P_N`$) and $`\partial y_i/\partial Z\vert_{Z=1} = 0`$ (Eq. 9; the 7.6 row $`y_{i,N+0.5} = y_{i,N}`$). So

```math
n_{in,i}(\text{press}) = \Delta I_i(\text{press}).
```

From Eq. (8)/(A.10), $`\partial y_i/\partial Z\vert_{Z=0} = -\bar v\,Pe\,(y_{i,feed} - y_i)`$. With $`Pe = v_0 L/D_L`$ (Sec. 6.9) and $`\partial/\partial z = (1/L)\,\partial/\partial Z`$, the dispersive flow at $`Z=0`$, $`-\varepsilon A D_L c\,\partial y_i/\partial z`$, is $`\varepsilon A v c\,(y_{i,feed} - y_i)`$. Added to the convective flow $`\varepsilon A v c\, y_i`$ it gives $`N_i(0) = \varepsilon A v c\, y_{i,feed}`$, for either sign of $`v`$. Hence $`N_{CO_2}(0)/N_{N_2}(0) = y_{feed}/(1-y_{feed})`$ at every instant, and

```math
\textbf{IC1:}\qquad
\phi_{press} \equiv \frac{\Delta I_{CO_2}(\text{press})}{\Delta I_{CO_2}(\text{press}) + \Delta I_{N_2}(\text{press})} = y_{feed}.
```

No velocity and no stated feed amount enter IC1. It tests the readings together with IA1 (the end-of-evacuation state is the start of pressurisation), IA2, IA3 and IA4–IA7.

### 5.2 Adsorption

Both ends are open (Sec. 7.1 rows via Sec. 7.7). $`\bar v\vert_{Z=0} = 1`$ (Eq. 14), so the inlet velocity is $`v_{feed}`$, and by Sec. 5.1 the inflow has the feed composition. $`\bar P\vert_{Z=1} = 1`$ (Eq. 13), that is $`P_H`$. At $`Z=1`$, $`\partial y_i/\partial Z = 0`$ (Eq. 9), so the outflow there is convective only. The balance is

```math
n_{in,i}(\text{ads}) - n_{out,i}(\text{ads}) = \Delta I_i(\text{ads}),
\qquad
n_{in,CO_2}(\text{ads}) = y_{feed}\,\varepsilon A\, v_{feed}\int_0^{t_{ads}}\frac{P(0,t)}{R\,T(0,t)}\mathrm dt,
\qquad
n_{in,N_2}(\text{ads}) = \frac{1-y_{feed}}{y_{feed}}\,n_{in,CO_2}(\text{ads}).
```

The inlet pressure and temperature histories are not in Figure 8. Under IA9, $`P_{in,lo} \le P(0,t) \le P_{in,hi}`$ and $`T_{lo} \le T(0,t) \le T_{hi}`$, so

```math
y_{feed}\,\varepsilon A\, v_{feed}\, t_{ads}\,\frac{P_{in,lo}}{R\,T_{hi}}
\;\le\; n_{in,CO_2}(\text{ads}) \;\le\;
y_{feed}\,\varepsilon A\, v_{feed}\, t_{ads}\,\frac{P_{in,hi}}{R\,T_{lo}},
```

and the N2 interval is $`(1-y_{feed})/y_{feed}`$ times the CO2 interval. The outflow at $`Z=1`$ is not known from end-of-step profiles. Under IA8 ($`n_{out,i}(\text{ads}) \ge 0`$):

```math
\textbf{IC2:}\qquad \Delta I_i(\text{ads}) \le n_{in,i}(\text{ads}),\qquad i = CO_2, N_2,
```

with $`n_{in,i}`$ at its upper bound. The slack $`n_{in,i}(\text{ads}) - \Delta I_i(\text{ads})`$, which equals the implied outflow $`n_{out,i}(\text{ads})`$, is reported as an interval for each component (Sec. 5.8).

### 5.3 Blowdown

$`Z=0`$ is closed: $`\bar v\vert_{Z=0} = 0`$ (Sec. 7.3) and $`\partial y_i/\partial Z\vert_{Z=0} = 0`$ (Eq. 16; the 7.8 row $`y_{i,0.5} = y_{i,1}`$). So

```math
n_{out,i}(\text{bd}) = -\Delta I_i(\text{bd}).
```

### 5.4 Evacuation

$`Z=1`$ is closed (Sec. 7.4 with the 7.3 conditions interchanged; the 7.9 rows $`\bar P_{N+0.5} = \bar P_N`$, $`y_{i,N+0.5} = y_{i,N}`$). At the open end $`Z=0`$, $`\partial y_i/\partial Z = 0`$ (Eq. 9 with the ends interchanged; the 7.9 row $`y_{i,0.5} = y_{i,1}`$), so the outflow is convective only and equals the amount of Eq. (64) with E3 (a) and E4 (b), and with $`y_{N_2}`$ for N2 (M3). So

```math
n_{out,i}(\text{evac}) = -\Delta I_i(\text{evac}).
```

Under IA8, which covers the net outflow at $`Z=1`$ over the blowdown and the net outflow at $`Z=0`$ over the evacuation:

```math
\textbf{IC3:}\qquad n_{out,i}(\text{bd}) \ge 0,\qquad n_{out,i}(\text{evac}) \ge 0,\qquad i = CO_2, N_2.
```

In evacuation nothing can enter through the closed end. E4's resolution shows that its readings (a) and (b) agree while $`\bar v_{0.5} \le 0`$ throughout the step. It does not exclude backflow late in the step (Sec. 3.3), although the recorded steady-state runs of this package's model show none in the evacuation (D009, revised 2026-12-09). A net negative $`n_{out}(\text{evac})`$ over the whole step would still be implausible, but that is assumption IA8, not a result. A negative value therefore points at the readings or at one of the assumptions.

### 5.5 Outflow compositions

The CO2 fractions of the blowdown and evacuation outflows, $`n_{out,CO_2}/(n_{out,CO_2} + n_{out,N_2})`$, and of the implied adsorption outflow, are reported as intervals (Sec. 5.8). They are not compared with the readings at the outlet ($`Z`$ = 0.98 or 0.05): that would need the outlet composition over the whole step, and Figure 8 gives only its end value.

### 5.6 With V5

V5 is the same base case at CSS after 500 cycles (Sec. 11.2), so under IA1 it describes the same periodic state as Figure 8.

**IC5, purity (Eq. 60, M3).** From Sec. 5.4:

```math
\mathrm{Pu} = \frac{n_{out,CO_2}(\text{evac})}{n_{out,CO_2}(\text{evac}) + n_{out,N_2}(\text{evac})},
```

compared with `v5-purity`. It depends on the N2 inventories, so mainly on IA6 and IA7. It involves no feed amount.

**IC4, the adsorption feed (Eq. 61).** Eq. (61) divides the evacuation CO2 by the CO2 fed in pressurisation and adsorption, each the amount of Eq. (62). Eq. (62) is the convective term at the face composition $`y_{0.5}`$, while the balances of Secs. 5.1 and 5.2 use the total inflow, convective and dispersive. The two are equal only when $`y_{0.5} = y_{feed}`$. Under IA10 they are taken equal. Then, with the printed recovery $`\mathrm{Re}`$ (`v5-recovery`):

```math
n_{in,CO_2}^{impl}(\text{ads}) = \frac{n_{out,CO_2}(\text{evac})}{\mathrm{Re}} - n_{in,CO_2}(\text{press}),
\qquad
\rho_{feed} = \frac{n_{in,CO_2}^{impl}(\text{ads})}{n_{in,CO_2}(\text{ads})},
```

with the denominator the stated-input interval of Sec. 5.2. In terms of the step-end inventories, the numerator is $`I_{CO_2}^{bd}/\mathrm{Re} - (1/\mathrm{Re} - 1)\,I_{CO_2}^{evac} - I_{CO_2}^{press}`$: $`I_{CO_2}^{evac}`$ enters both terms and is one variable of the bounding box (Sec. 5.8). At the stated inputs $`\rho_{feed} = 1`$ is expected. A value away from 1 is the factor by which the adsorption feed, or by Sec. 4.3 the combination of $`\psi`$ and $`\tau_{ads}`$, would have to change. It does not say which input. IC4 rests on IA1 (the start of pressurisation, and V5 describing the same state), IA10, IA2–IA7 and IA9. It needs $`I^{press}`$, so it depends on the hidden pressurisation points (Sec. 6.3).

### 5.7 Figure 8b against Eq. (37)

At each reading position and step end,

```math
x_{CO_2}^* = \frac{q_{CO_2}^*(c_{CO_2}, c_{N_2}, T)}{q_{s,0}}
= \frac{1}{q_{sb,N_2}}\left[\frac{q_{sb,CO_2}\, b_{CO_2} c_{CO_2}}{1 + \sum_j b_j c_j} + \frac{q_{sd,CO_2}\, d_{CO_2} c_{CO_2}}{1 + \sum_j d_j c_j}\right]
```

(Eqs. 37–39; Sec. 6.4), with $`c_i`$ from the read $`y`$, $`T`$ and the pressure of IA6, reported at both ends of the band. Every saturation capacity is multiplied by the same $`\rho_s`$ (E1 (a)), which cancels: the Table 2 values in mol kg⁻¹ can be used directly. **IC6** reports $`x_{CO_2} - x_{CO_2}^*`$ at each point.

By Eq. (3), $`\Delta x = \alpha \int (x^* - x)\,\mathrm d\tau`$ over a step, so a non-zero difference is expected wherever the loading is still changing. Without the history between step ends no criterion follows from the verified items, so IC6 is a report, not a test, and it cannot bear on $`\rho_s`$ or the loading basis.

### 5.8 Bounding combined quantities

Each reported quantity is written as a function of the step-end component inventories it uses, $`I_i^{s}`$, and, where it enters, of $`n_{in,i}(\text{ads})`$. It is written in these variables directly, not in step changes, so that an inventory used twice is one variable: $`I_{CO_2}^{evac}`$ in IC4 (Sec. 5.6), $`I^{press}`$ in a combination of pressurisation and adsorption. Each variable has an interval: an inventory from the IA6 band (Sec. 3.3) at the readings, or over the reading tolerances as well in step 1 (Sec. 7.1); $`n_{in,i}(\text{ads})`$ from IA9 (Sec. 5.2).

The quantities are of two kinds:
- **Linear with coefficients of fixed sign**: the step changes and implied flows, the IC2 slack and the IC4 numerator.
- **Ratios** $`a/(a+b)`$ or $`a/d`$, with $`a`$, $`b`$, $`d`$ linear in the variables: IC1, IC5, the outflow compositions of Sec. 5.5, and $`\rho_{feed}`$ (whose denominator $`n_{in,CO_2}(\text{ads})`$ is positive).

With the other variables fixed, each quantity is monotone in each variable, as long as its denominator does not vanish on the box: $`\partial_a [a/(a+b)] = b/(a+b)^2`$ and $`\partial_b [a/(a+b)] = -a/(a+b)^2`$ keep their sign for fixed $`b`$ or $`a`$. A function with that property takes its extremes over a box at corners of the box: from any point, each variable in turn can be moved to an end of its interval without lowering (or raising) the function. So a quantity of $`k`$ variables is bounded by its minimum and maximum over the $`2^k`$ corners. A denominator is linear, so its range over the box is also found at the corners. Where that range contains zero, the ratio is reported as unbounded.

The box treats the CO2 and N2 inventories at one step end as independent, although they share one pressure profile. The interval is therefore an outer bound: it may be wider than the set the assumptions allow, never narrower.

**Rounding of $`\varepsilon`$.** Under the rounding rule shared by X2a–X2c (test list, default D9), $`\varepsilon`$ carries half its last printed digit, $`h_\varepsilon`$. Every quantity is bounded at each of the two corners $`\varepsilon \pm h_\varepsilon`$, and the hull of the two intervals is reported. At fixed readings and pressure, each inventory (Sec. 4.1) and the stated feed (Sec. 5.2) are affine in $`\varepsilon`$, so every quantity, linear in them or a ratio of two such linear forms, is monotone in $`\varepsilon`$ where its denominator does not vanish, and its extremes over $`\varepsilon`$ lie at the two corners. The pressure margins are taken at the stated $`\varepsilon`$, since they are a chosen range, not a cover.

## 6. Positions without readings

### 6.1 Between reading positions

The positions are up to 0.2 apart in $`Z`$. Assumption IA4 takes each panel's profile piecewise linear between that panel's reading positions (default D1 of the test list). For the readings as entered, the three panels share their positions, and the integrand is integrated by the trapezoidal rule on them.

After a calibration draw (Sec. 7) each panel's positions are shifted by its own amount, so the panels no longer share positions. The integrand is then evaluated on the union of the three panels' shifted positions, together with the nominal end positions $`Z_1`$ and $`Z_n`$ and the bed ends 0 and 1, each panel taken from its own piecewise-linear profile, or from its end-region rule (Sec. 6.2) outside the range of its positions. It is integrated by the trapezoidal rule on that union. Without shifts the union is the set of reading positions plus 0 and 1, and the rule is the one above. A part of the integrand that is linear in one panel's values, such as the CO2 solid part in Figure 8b, is integrated exactly for that panel's piecewise-linear profile.

### 6.2 End regions

Boundary conditions fix only the slope at the end points:
- At $`Z=1`$, in all four steps, $`\partial y_i/\partial Z = 0`$ and $`\partial \bar T/\partial Z = 0`$ (Eqs. 9, 11; in evacuation Eqs. 16, 17 with the ends interchanged, Sec. 7.4).
- At $`Z=0`$, in blowdown and evacuation, the same holds (Eqs. 16, 17; Eqs. 9, 11 interchanged).
- At $`Z=0`$, at the end of pressurisation and adsorption, Eq. (8) and A2 place $`y(0)`$ between $`y(0^+)`$ and $`y_{feed}`$, and $`T(0)`$ between $`T(0^+)`$ and $`T_{feed}`$, when $`\bar v\vert_{Z=0} > 0`$.
- No condition applies to $`x`$ at either end.

None of these bounds the profile across $`[0, Z_1]`$ or $`[Z_n, 1]`$. Assumption IA5 sets a rule for each panel's profile in these regions, pending question 4 of the test list. Two rules are named:
- **constant**: the panel's value at its nearest reading position, held constant to the bed end;
- **linear**: the line through the panel's two nearest readings, extended to the bed end.

The drafted use:
- **$`[Z_n, 1]`$, $`Z_n`$ = 0.98:** constant. This agrees with the zero slope of $`y`$ and $`T`$ at $`Z = 1`$, and the region is 0.02 wide.
- **$`[0, Z_1]`$, $`Z_1`$ = 0.05:** both rules, their contributions reported separately from the interior. The range between them is a sensitivity range, not a bound: neither rule follows from a verified item, and the truth can lie outside both. The digitisation log (`tools/reference/haghpanah2013/digitisation_log.txt`) records a check reading of Figure 8b close to $`Z = 0`$ at the end of the adsorption that lies above the values both rules give there from the readings at 0.05 and 0.10. The approved plan asks for bounds on this region; question 4 of the test list flags the range as a change to the plan.

The inlet region matters. A hand estimate from the Figure 8b readings, with the profile flat below $`Z = 0.05`$, puts roughly 15 % of the evacuation step's change in the CO2 loading in this region.

### 6.3 Hidden pressurisation points

$`I^{press}`$ enters IC1, IC2 (through $`\Delta I(\text{ads})`$) and IC4. Without the 11 hidden points, the positions where all three panels have a pressurisation reading are $`Z`$ = 0.05 and 0.30, and beyond 0.40 only Figure 8a has one (at $`Z`$ = 0.60). The end-of-pressurisation inventory is therefore not determined by the reference file. The test list asks how to supply the hidden points (question 3). Without them, only these remain:
- blowdown and evacuation (IC3, IC5);
- the combined pressurisation and adsorption change $`I^{ads} - I^{evac}`$, a one-sided statement, since it holds the unknown $`n_{out}(\text{ads})`$;
- IC6 at the end of the adsorption, the blowdown and the evacuation.

## 7. Uncertainty of the readings

The plan asks for two parts: an independent reading error per point, and a calibration error common to each panel. The test list (question 2) proposes to take them in two steps. Step 1 bounds every quantity over the reading tolerances alone, deterministically, with no calibration model and no sampling (Sec. 7.1). Step 2 adds the calibration error and samples both parts by Monte Carlo, if step 1 is inconclusive (Sec. 7.2). Sec. 7.2 keeps the full design of step 2.

### 7.1 Step 1: interval bounds from the reading tolerances

Each reading, with value $`V_k`$ ($`V`$ for a digitised value, as in X2b; $`v`$ stays the interstitial velocity), is taken anywhere in $`[V_k - \mathrm{atol}_k,\ V_k + \mathrm{atol}_k]`$, independently of the others, reading `atol` as a bound, as the reference README does for two-sided entries. No calibration error is added, and nothing is sampled.

The panel values at each evaluation point of Sec. 6.1 are linear in the readings: at a reading position, the reading itself; between positions and in the end regions, a combination with the interpolation or extrapolation weights $`w_k`$ of the rule (Sec. 6.2). Over the box of the readings, each panel value therefore lies within $`\sum_k \lvert w_k\rvert\,\mathrm{atol}_k`$ of its value at the readings.

The integrand of Sec. 4.1 at each point is a sum of parts, each a function of the panel values ($`y_{CO_2}`$, $`\bar T`$, $`x_{CO_2}`$) and of $`P`$:
- CO2 gas, $`\varepsilon\, y P/(R T_0 \bar T)`$: increasing in $`y`$ and $`P`$, decreasing in $`\bar T`$;
- CO2 solid, $`(1-\varepsilon)\, q_{s,0}\, x`$: increasing in $`x`$;
- N2 gas, $`\varepsilon\,(1 - y) P/(R T_0 \bar T)`$: decreasing in $`y`$ and $`\bar T`$, increasing in $`P`$;
- N2 solid under IA7, $`(1-\varepsilon)\, q_{sb,N_2} B_N/(1 + B_C + B_N)`$ with $`B_C = b_{CO_2} c_{CO_2}`$ and $`B_N = b_{N_2} c_{N_2}`$ (Sec. 3.4): increasing in $`B_N`$ and decreasing in $`B_C`$. $`B_N`$ decreases with $`y`$ and with $`T`$ ($`\Delta U_{b,N_2} < 0`$, Table 2; Eq. 38) and increases with $`P`$; $`B_C`$ increases with $`y`$ and $`P`$ and decreases with $`T`$ ($`\Delta U_{b,CO_2} < 0`$). The N2 loading as a whole need not be monotone in $`T`$, so $`B_C`$ and $`B_N`$ are bounded separately and then combined as independent arguments.

Each part is then monotone in each of its arguments, and its range over the box of its arguments is found at the corners. Summing these ranges with the trapezoid weights, which are positive, gives for each component inventory at each step end an interval that contains every value the reading box and the IA6 band allow. It is an outer bound: neighbouring evaluation points share readings, and $`B_C`$ and $`B_N`$ share $`y`$ and $`T`$, but they are treated as independent. For a part linear in one panel's readings (the CO2 solid part in Figure 8b, and the CO2 gas part in Figure 8c at fixed $`\bar T`$ and $`P`$), the interval is exact: its half-width is the worst case $`\sum_k \lvert w_k\rvert\,\mathrm{atol}_k`$ of that part.

These inventory intervals take the place of those of Sec. 3.3, which carry the band alone, as the intervals of the box of Sec. 5.8, and every reported quantity is bounded over that box as there. IC6 is bounded in the same way, with $`x^*_{CO_2}`$ of Sec. 5.7 written in $`B_C`$, $`B_N`$ and $`d_{CO_2} c_{CO_2}`$, each monotone in $`y`$, $`T`$ and $`P`$.

Step 1 does not carry the calibration error. An interval that contains the expected value does not exclude it. An interval that excludes it does so only under the reading tolerances, and a calibration error might close the gap, which step 1 cannot show. Step 1 is therefore called inconclusive for a check whose interval contains both the expected value and a value that a rival of H1 would give, or excludes the expected value by a margin that a calibration error could plausibly close. The test list (question 2) states how step 2 follows.

### 7.2 Step 2: calibration error and Monte Carlo

Two parts, following the plan:
- **Per-point reading error** $`e_k`$, independent between points, on the scale of each entry's `atol`. The distribution is held, with the other choices of step 2, for the questions asked when step 2 starts (test list, Sec. 10, item 1).
- **Calibration error per panel**, common to the four curves of a panel and independent between panels a, b and c, which were calibrated separately. On the value axis, an offset $`o_p`$ and a relative gain $`\gamma_p`$ about a pivot $`V_{piv,p}`$; on the $`Z`$ axis, a shift $`s_p`$. A reading of value $`V`$ at nominal position $`Z`$ becomes

```math
V' = V_{piv,p} + (1 + \gamma_p)\,(V - V_{piv,p}) + o_p + e_k \quad\text{at position}\quad Z + s_p .
```

The pivot is the midpoint of the two ticks on which the panel's value axis was calibrated, and $`\gamma_p`$ is the relative error of the span between those ticks. With independent errors of equal size at the two ticks, the error at their midpoint and the error of their span are uncorrelated, so $`o_p`$ and $`\gamma_p`$ can be drawn independently there; about any other pivot, such as the axis origin, they would be correlated, and for a panel whose values lie far from the pivot a gain would act almost as a second offset. Form and magnitudes are held for step 2 (test list, Sec. 10, items 2 and 3).

What follows from the form, before any sampling:
- **Offset and gain.** For the step change of a part linear in one panel's values, $`\Delta V' = (1 + \gamma_p)\,\Delta V`$ at each point, whatever the pivot: the offset and the pivot term cancel exactly when the two curves are integrated in the same way, and the gain scales the change by $`(1 + \gamma_p)`$. In an absolute inventory they do not cancel: each value moves by $`\gamma_p\,(V - V_{piv,p}) + o_p`$.
- **Shift.** With each panel's own shift and the rule of Sec. 6.1, a part linear in panel $`p`$'s values is the integral of that panel's piecewise-linear profile moved by $`s_p`$. With constant end values, $`\int_0^1 f(Z - s)\,\mathrm dZ = \int_0^1 f(Z)\,\mathrm dZ + s\,[f(Z_1) - f(Z_n)]`$ as long as $`\lvert s\rvert < \min(Z_1, 1 - Z_n)`$, so that the shifted positions stay inside $`[0, 1]`$. For the solid CO2 part, a shift $`s_b`$ therefore changes $`\Delta\!\int x\,\mathrm dZ`$ by exactly $`s_b\left[\Delta x(Z_1) - \Delta x(Z_n)\right]`$, with $`Z_1`$ = 0.05 and $`Z_n`$ = 0.98, whatever the shifts of panels a and c. A shift bound of $`\min(Z_1, 1 - Z_n)`$ or more is refused.
- The Figure 8a and 8c calibration errors do not cancel in the gas term or in $`x_{N_2}^*`$, because $`P`$ differs between step ends. They enter IC6 directly.
- The solid CO2 part of each inventory is exactly linear in the Figure 8b readings, and the gas CO2 part is linear in the Figure 8c readings at fixed $`T`$ and $`P`$. For such a linear part the worst case over independent errors bounded by `atol` is $`\sum_k \lvert w_k\rvert\,\mathrm{atol}_k`$, with $`w_k`$ its weights, and it is reported beside the sampled distribution.

The distribution of each reported quantity is sampled by Monte Carlo with `StableRNG(seed)`, the seed and the sample size in the config (test list, Sec. 10, item 4). In each draw, the box of Sec. 5.8 gives a lower and an upper end of each quantity; the quantiles of the lower ends and of the upper ends are reported separately, each with its Monte Carlo standard error.

## 8. Assumptions

None of IA1–IA10 is proved by a verified item. Each result is reported under them.

- **IA1, periodicity.** Figure 8 ($`n_{cycle}`$ = 500) and V5 describe one exactly periodic state: the state at the start of pressurisation equals the state at the end of evacuation. The spec states only that 500 cycles were run "to ensure the attainment of CSS" (Sec. 9.6, U7 (a)). Not testable here (Sec. 5).
- **IA2, discretised source.** The paper's WENO $`N`$ = 1000 result obeys the identities of the continuous model used here: zero flux at closed ends and feed-composition inflow at $`Z=0`$. U4 leaves the face values unstated, including the face $`\bar P/\bar T`$ of the dispersion term at face 0.5. This is the analogue of X2d's B4. The closed-end identities also hold for the half-cell rows of SI Table 2 as printed; the inflow identity needs the unstated face value.
- **IA3, readings.** Each reading, with its uncertainty model (Sec. 7), is the value of the step-end profile at its position. The plotted curve is taken to be the cell-average profile of the paper's 1000-cell solution (Sec. 9.1, Eq. 19; Sec. 9.6); no verified item states whether Figure 8 plots cell averages, values interpolated between cells, or face values. The cell width of that solution is far below the reading spacing.
- **IA4, quadrature.** Each panel's profile between its reading positions is as the chosen rule takes it, and perturbed panels are combined as in Sec. 6.1.
- **IA5, end regions.** Each panel's profile in $`[0, Z_1]`$ and $`[Z_n, 1]`$ is as the chosen rule takes it (Sec. 6.2).
- **IA6, pressure.** At each step end, $`P(Z)`$ lies within the band $`[P_{lo}, P_{hi}]`$ of Sec. 3.3 everywhere in the bed, with the margins of the run's setting. It assumes nothing about the direction of flow beyond the size of the margins.
- **IA7, N2 at equilibrium.** $`q_{N_2} = q_{N_2}^*`$ at the step ends (Sec. 3.4).
- **IA8, no net import at an outlet.** The net outflow of each component is non-negative at $`Z=1`$ over the adsorption step and over the blowdown step, and at $`Z=0`$ over the evacuation step. Backflow during part of a step is not excluded: X2d's B1 describes it at the start of the adsorption, and D009 records it in this package's model in the blowdown (revised 2026-12-09; the evacuation backflow it recorded earlier was withdrawn). IA8 assumes only that it does not outweigh the outflow over the whole step. Physically plausible, not derived. Used only by the one-sided IC2 and IC3.
- **IA9, inlet in adsorption.** $`P_{in,lo} \le P(0,t) \le P_{in,hi}`$ and $`T_{lo} \le T(0,t) \le T_{hi}`$ throughout the step, with $`P_{in,lo} = P_b(\text{press}) - \Delta P_{fwd}`$, the lower edge of the end-of-pressurisation band, and $`P_{in,hi} = P_H + \Delta P_{fwd}`$, the margins as in IA6. The lower edge allows for the start of the step: Eq. (13) sets $`P_H`$ at $`Z=1`$ while the bed is still at the end-of-pressurisation pressure, gas enters through $`Z=1`$ (X2d's B1), and the inlet pressure of Eq. (36) can lie below $`P_H`$. IA9 assumes that it never falls below the bed's lowest pressure at the start of the step. A hand estimate: at $`\lambda t_{press}`$ = 7.5, $`P_b(\text{press})`$ lies within about 0.05 % of $`P_H`$, so this lower edge differs little from $`P_H - \Delta P_{fwd}`$. The upper edge assumes the Darcy drop between the inlet and $`Z=1`$ stays within the forward margin. A2 makes $`T(0,t)`$ a convex combination of $`T_1(t)`$ and $`T_{feed}`$, but $`T_1(t)`$ is unknown between the step ends, so $`[T_{lo}, T_{hi}]`$ is a choice (default D5 of the test list).
- **IA10, inflow form.** For IC4 only: the amounts of Eq. (62) in Eq. (61) equal the total inflows of Secs. 5.1 and 5.2 ($`y_{0.5} = y_{feed}`$ in effect). As in X2d's B2, this is this project's reading, not a statement of the paper.

## 9. Method check

The same code runs on this package's own step-end profiles at cyclic steady state (`step_end_profiles.csv` of `experiments/cycle.jl`, which holds $`Z`$, $`y_{CO_2}`$, $`y_{N_2}`$, $`T`$, $`P`$, $`q_{CO_2}`$, $`q_{N_2}`$ per cell). There the truth is known. The profiles are subsampled at the reading positions with `profile_at`, which interpolates linearly between cell centres and does not extrapolate. The first and last positions must therefore lie between the outer cell centres: $`1 - 1/(2N) \ge Z_n`$, which for $`Z_n`$ = 0.98 needs $`N \ge 25`$, and $`1/(2N) \le Z_1`$, which needs $`N \ge 10`$ for $`Z_1`$ = 0.05 and $`N \ge 50`$ for $`Z_1`$ = 0.01 (question 4 of the test list).

The results are compared with the model's own inventories, summed over all cells:

```math
I_i^{model} = A\,\Delta z \sum_{j=1}^{N}\left[\varepsilon\,\frac{y_{i,j} P_j}{R\,T_j} + (1-\varepsilon)\, q_{i,j}\right],
```

the cell-average form of Sec. 4.1 (Eq. 19). $`R`$ is the spec's 8.314 (Table 3), as in the pipeline, so that the stages below compare like with like. The model itself computes its concentration with Mocca's $`R`$ (D005), a relative difference of 5.5e-5; this offset enters only the comparison with the model's flows in `performance.csv` below, where it is stated, not corrected.

**Cycle pairing.** The pipeline is run on the four step-end profiles of one cycle $`n`$, with the start of its pressurisation taken as the end of its own evacuation, as IA1 does for Figure 8. The model's truth for that cycle has its pressurisation start at the end of the evacuation of cycle $`n-1`$. The difference $`I_i^{evac}(n) - I_i^{evac}(n-1)`$ is reported beside the comparison as the model's own periodicity residual, so both cycles' profiles must be in the file.

The comparison is made in three stages, so that each assumption's bias is measured on its own:
1. subsampled $`y`$, $`T`$, $`x_{CO_2}`$, with the model's own $`P`$ and $`q_{N_2}`$ at the same positions: the bias of IA4 and IA5;
2. as 1, with $`P`$ from the IA6 band: whether the band's inventory interval contains the stage-1 value, and its width; the model's own largest departures of $`P`$ above and below $`P_b`$ at each step end are reported beside it;
3. as 2, with $`q_{N_2}`$ from IA7: the full procedure.

IC4 is also checked against the model itself. The implied adsorption feed is computed from the model's recovery and the subsampled inventories, and compared with the model's own CO2 fed in adsorption (`performance.csv`). That comparison also carries the model's flow evaluation (D007–D009).

Limits of the method check:
- The model's profiles are first-order upwind (D003) on a coarse grid, smoother than the paper's. Runs at finer grids (X1) show whether the bias grows as the profiles sharpen.
- `experiments/cycle.jl` keeps the accepted state closest to each step end. That is exact only when a solver step ends at the step end.
- The method check measures bias where the model's own state is the truth. It does not test whether the paper's profiles obey IA1, IA2 or IA8.
- It cannot measure the bias of IA10, the assumption behind IC4. The model's CO2 fed in `performance.csv` is Mocca's total inflow $`F\,y_{feed}`$ (D008 (c)), which satisfies IA10 by construction, and D008 (c) records that the difference from the printed Eq. (62) does not vanish under refinement. Plan A3's bed-end flow evaluation, the paper's integrands of Eqs. (62)–(64) on each run's own face values, sizes that difference for this package's model.

## 10. What X2a reports

For each setting of the pressure margins (defaults D2 and D3) and each end-region rule, as the hull over the two rounding corners of $`\varepsilon`$ (Sec. 5.8):
- the inventories $`I_i^{s}`$ of CO2 and N2 at each step end, at both edges of the IA6 band, split into gas and solid parts, interior and end regions;
- the step changes $`\Delta I_i`$ and the implied flows of Secs. 5.1–5.4, as intervals over the box of Sec. 5.8;
- IC1: $`\phi_{press} - y_{feed}`$, as an interval;
- IC2: the slack $`n_{in,i}(\text{ads}) - \Delta I_i(\text{ads})`$ for CO2 and N2, as an interval over the box including the IA9 feed interval;
- IC3: the four outflows and their signs, and the outflow compositions (Sec. 5.5), as intervals;
- IC4: $`n_{in,CO_2}^{impl}(\text{ads})`$ and $`\rho_{feed}`$, as intervals, labelled calibration fit, with IA10 stated;
- IC5: the interval of Pu against `v5-purity`, labelled calibration fit;
- IC6: $`x_{CO_2} - x_{CO_2}^*`$ at every point, at both edges of the band, labelled as a report;
- for every quantity, the interval at the readings; in step 1, the interval over the box of the reading tolerances (Sec. 7.1) and, where the quantity is linear in the readings, the worst-case bound; in step 2 only, the Monte Carlo quantiles of its lower and upper ends with their standard errors (Sec. 7.2).

From the method check, for the same quantities: the pipeline's value, the model's value and the difference at each of the three stages, the model's departures of $`P`$ from $`P_b`$, and its periodicity residual.

Whether a difference is significant is judged against the reading uncertainty and the method bias together. The run does not combine them into a verdict.
