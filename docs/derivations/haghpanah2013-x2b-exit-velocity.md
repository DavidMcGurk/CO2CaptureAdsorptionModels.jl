# X2b: steady-state exit velocity of the breakthrough, and the Darcy group (H3)

Status: verified, 2026-12-03. Analysis X2b of `docs/plans/haghpanah2013-reproduction.md` (Sec. 2, A5), for hypothesis H3 (Sec. 2, A6).

Every equation, parameter and condition below is an item of `docs/specs/haghpanah2013.md` marked verified. Nothing comes from outside the spec. No results are given here: the experiment computes them, and they are read from its run directory. Orders of magnitude marked "hand estimate" are rough arithmetic for orientation, not results. The symbols shared by X2a, X2b and X2c are defined once, in Sec. 8.

## 1. The question, and what the answer can show

Figure 4a plots $`v/v_0`$ at the exit of the column during the breakthrough of spec Sec. 7.1 (V2). V4 places the second transition, "corresponding to the elution of the heat front", "around 3600 s". The reference entry `v2-v-tau6000` ("v/v0 at the column exit, after the heat front") reads the curve at $`\tau`$ = 6000, and it is the only exit-velocity reading after that transition. X2b asks whether the stated inputs reproduce that value, and whether the rival "$`r_p`$ halved everywhere" of H3 does.

Once nothing in the column changes in time, the paper's model has a steady state that can be solved in closed form (Secs. 3, 4). Its exit velocity depends on the inputs through one dimensionless group, $`\beta`$, the coefficient of Eq. (6). X2b compares this closed form with the reading, and inverts it to give the interval of $`\beta`$ that the reading admits.

What this can and cannot show:
- **Calibration only.** The Figure 4a exit velocities are in the plan's "already seen" set (plan Sec. 1). Agreement is a calibration fit, never a confirmation.
- **One group.** The steady exit velocity depends on the inputs only through $`\beta`$ (Sec. 4.4). X2b cannot tell apart changes that give the same $`\beta`$: $`r_p`$ halved everywhere, $`r_p`$ halved in Eq. (6) only, $`\mu`$ times 4, or matching changes of $`v_{feed}`$, $`L`$, $`P_H`$ or $`\varepsilon`$. It constrains $`\beta`$ as one equivalence class (plan Sec. 1): it reports an interval of $`\beta`$ only, attributes no misfit to any single input, and cannot tell a change of the inputs from a failure of SS1 or SS2 (Sec. 5). It does not depend on $`\Delta H_i`$ (M1, D002), the isotherm, E1, $`\rho_s`$ or the LDF coefficient (Eq. 40, U2). The note of spec Sec. 11.3, that every target except V1 depends on M1, therefore does not apply to the steady-state value, only to how closely the paper's run had reached it (SS1). X2b is orthogonal to H2 and H4.
- **Darcy's law only.** The pressure drop is Eq. (6) as stated (Assumption 4). No other law is considered (plan decision 6). If no plausible $`\beta`$ explains the reading, the miss is reported as unexplained.
- **Conditional.** The comparison needs two assumptions that no verified item proves, SS1 and SS2 (Sec. 5). The most important, SS1, is that the column is at steady state at $`\tau`$ = 6000.
- **Only the last reading.** The closed form does not apply to `v2-v-tau250`, `v2-v-tau1500` or `v2-v-tau2500`, at which the column is not at steady state (Sec. 6).

## 2. Spec items used

| Item | Use |
|---|---|
| Eq. (2): total mass balance | Secs. 3.3, 6 |
| Eq. (54): ideal-gas density; Assumption 2 | Sec. 3.3 |
| Eq. (3): LDF; Eqs. (1), (2), (4): the sorption terms in $`\partial x_i/\partial\tau`$ | Sec. 3.2 |
| Eq. (1), written for CO2 (5.1 note); Eqs. (8), (9), (14); SI Table 1: $`Pe`$; Eq. (42); Table 3: $`D_m`$; 8.4: $`d_p = 2r_p`$ | Sec. 3.4 |
| Eq. (4); Eqs. (10), (11), (14); $`\bar T_{feed}`$ = 1 (nomenclature, A2); SI Table 1: $`\Omega_1`$, $`\Omega_2`$, $`\Omega_4`$, $`Pe_h`$; U1; Table 3: $`K_z`$, $`C_{p,g}`$ | Sec. 3.5 |
| 7.1 row $`h_{in} = h_{out} = 0`$; Assumption 12; Eq. (5); Eq. (12); SI Table 1: $`\Pi_1`$–$`\Pi_3`$; Table 3: $`K_w`$, $`\rho_w`$, $`C_{p,w}`$, $`T_a`$ | Secs. 3.5, 3.6 |
| Eqs. (6), (7); Eqs. (A.6), (A.7); Assumptions 4, 8, 9 | Secs. 4.1, 4.2 |
| Eq. (13); Eq. (14), with the 7.1 note "the inlet pressure is calculated from eq 6 using a known inlet velocity" | Secs. 4.2, 4.3, 6 |
| Table 3: $`r_p`$, $`\varepsilon`$, $`\mu`$, $`L`$, $`v_{feed}`$, $`P_H`$, $`T_{feed}`$, and the rules $`P_0 = P_H`$, $`v_0 = v_{feed}`$, $`T_0 = T_{feed}`$ | Secs. 4.1, 4.4, 7 |
| Nomenclature: $`v`$ (interstitial), $`\bar v = v/v_0`$, $`v_{feed}`$ (interstitial), $`P`$, $`\bar P`$, $`Z`$, $`\tau`$, $`r_p`$, $`\mu`$, $`\varepsilon`$ | Secs. 4, 5 |
| V2 (Figure 4a, WENO, $`N`$ = 2000); A3 (Figure 4 time axis is $`\tau`$, numerically $`t`$ in s); V4; Sec. 9.5 (DCB complete only after the heat front exits; reference solution WENO, $`N`$ = 2000) | Sec. 5 |
| Eqs. (33)–(36) and the SI Table 2 inlet-pressure row; U4 (face reconstruction unstated) | Sec. 5 (SS2) |
| SI Table 1: $`\psi`$ | Sec. 6 |
| Sec. 11.3 note: all targets except V1 depend on M1 | Sec. 1 |

## 3. The full steady state of the breakthrough

### 3.1 Definition

The breakthrough has the boundary conditions of spec Sec. 7.1 and an adiabatic column: $`h_{in} = h_{out} = 0`$ (7.1 row; Assumption 12). A full steady state is a solution of Eqs. (1)–(7) under these conditions in which every time derivative vanishes for all $`Z`$:

```math
\frac{\partial y_i}{\partial \tau} = \frac{\partial \bar P}{\partial \tau} = \frac{\partial \bar T}{\partial \tau} = \frac{\partial x_i}{\partial \tau} = \frac{\partial \bar T_w}{\partial \tau} = 0 .
```

Secs. 3.2–3.6 show that it is the feed state at the feed temperature, with a pressure profile set by Eq. (6). No assumption is added in this section.

### 3.2 No uptake

With $`\partial x_i/\partial\tau = 0`$, the sorption terms of Eqs. (1), (2) and (4), which carry $`\psi`$, $`\Omega_3`$ and $`\sigma_i`$, vanish, since each multiplies $`\partial x_i/\partial\tau`$. Eq. (3) then gives $`x_i = x_i^*`$ wherever $`\alpha_i > 0`$, but neither the loading nor the LDF coefficient enters what follows. Hence $`y`$, $`\bar T`$, $`\bar T_w`$, $`\bar P`$ and $`\bar v`$ at steady state, and with them the exit velocity, do not depend on the isotherm, $`\Delta H_i`$, $`\rho_s`$ or Eq. (40); only the loading does.

### 3.3 Uniform molar flux

Eq. (2) with zero time derivatives reads $`0 = -\bar T\,\partial(\bar P\bar v/\bar T)/\partial Z`$. Temperature and pressure are absolute, so $`\bar T > 0`$ and $`\bar P > 0`$ (the latter is used in Secs. 3.4 and 4.3). Dividing by $`\bar T`$,

```math
G \equiv \frac{\bar P\,\bar v}{\bar T} \quad \text{is uniform in } Z .
```

By Eq. (54), the molar flux per unit cross-section of the bed is $`\varepsilon\, v\, \rho_g = \varepsilon\, v_0\, \dfrac{P_0}{R T_0}\, G`$, so $`G`$ is the dimensionless molar flux (Assumption 2).

### 3.4 Uniform composition

Eq. (1) for CO2 (the spec's note to 5.1: it is solved for $`y_{CO_2}`$ only, with $`y_{N_2} = 1 - y_{CO_2}`$), with zero time derivatives and multiplied by $`\bar P/\bar T`$, gives, with $`G`$ uniform,

```math
\frac{1}{Pe}\frac{\mathrm d}{\mathrm dZ}\left(\frac{\bar P}{\bar T}\frac{\mathrm dy}{\mathrm dZ}\right) = G\,\frac{\mathrm dy}{\mathrm dZ}.
```

Integrating from $`Z`$ to 1 and using Eq. (9), $`\mathrm dy/\mathrm dZ = 0`$ at $`Z = 1`$:

```math
\frac{\bar P}{\bar T}\frac{\mathrm dy}{\mathrm dZ} = Pe\, G\,\left(y - y\vert_{Z=1}\right).
```

Since $`\bar P/\bar T > 0`$ (Sec. 3.3), $`w = y - y\vert_{Z=1}`$ solves a linear homogeneous first-order equation with $`w(1) = 0`$, and $`w \equiv 0`$: the composition is uniform. Then $`\mathrm dy/\mathrm dZ = 0`$ at $`Z = 0`$, and Eq. (8), with $`\bar v\vert_{Z=0} = 1`$ (Eq. 14) and $`Pe = v_0 L/D_L > 0`$ (SI Table 1; $`D_L > 0`$ by Eq. (42) with $`D_m`$ of Table 3 and $`d_p = 2r_p`$ of 8.4), gives $`y = y_{feed}`$ throughout.

### 3.5 Uniform temperature

Eq. (4) with zero time derivatives, and with $`\Omega_4 = 0`$ because $`h_{in} = 0`$ (SI Table 1), reads $`\Omega_1 \bar T'' = \Omega_2 (\bar v\bar P)'`$. By Sec. 3.3, $`\bar v\bar P = G\bar T`$, so $`(\bar v\bar P)' = G\,\bar T'`$. $`\Omega_1`$ and $`\Omega_2`$ vary with $`Z`$ through $`\sum_i x_i`$ (5.4 note), but they share the same denominator (SI Table 1). Multiplying by it:

```math
\frac{K_z}{v_0\,\varepsilon\,L}\,\bar T'' = \frac{C_{pg}}{R}\frac{P_0}{T_0}\, G\, \bar T'.
```

With $`K_z > 0`$ (Table 3), $`u = \bar T'`$ solves a linear homogeneous first-order equation with $`u(1) = 0`$ (Eq. 11), so $`\bar T' \equiv 0`$. Eq. (10), with $`\bar v\vert_{Z=0} = 1`$ (Eq. 14) and $`Pe_h > 0`$ (SI Table 1, with $`\rho_g > 0`$, U1, and $`K_z`$, $`C_{p,g}`$ of Table 3), then gives $`\bar T = \bar T_{feed} = 1`$ throughout. The term $`-\Omega_2 (\bar v\bar P)'`$ vanishes with it, consistently.

So the steady state is isothermal at the feed temperature without any added assumption. This holds because the DCB column is adiabatic: with $`h_{in} > 0`$, the term $`\Omega_4(\bar T - \bar T_w)`$ would remain.

### 3.6 Wall

With $`h_{in} = h_{out} = 0`$, $`\Pi_2 = \Pi_3 = 0`$ (SI Table 1), and $`\Omega_4 = 0`$: Eq. (5) and the column equations do not couple. At steady state Eq. (5) reduces to $`\Pi_1\,\bar T_w'' = 0`$. With $`\Pi_1 > 0`$ (SI Table 1, from $`K_w`$, $`\rho_w`$ and $`C_{p,w}`$ of Table 3) and Eq. (12), $`\bar T_w = \bar T_a`$. The wall does not affect the velocity.

The full steady state is therefore $`y = y_{feed}`$, $`\bar T = 1`$, $`\partial x_i/\partial\tau = 0`$, $`\bar T_w = \bar T_a`$, and a uniform flux $`G`$. Only $`\bar P(Z)`$ and $`\bar v(Z)`$ remain.

## 4. Pressure, velocity and the closed form

### 4.1 The Darcy group

Eq. (6) reads $`-\partial\bar P/\partial Z = \beta\,\bar v`$, with

```math
\beta = \frac{150}{4}\,\frac{1}{r_p^2}\left(\frac{1-\varepsilon}{\varepsilon}\right)^2 \frac{v_0\, L}{P_0}\,\mu
      = \frac{\mu\, v_0\, L}{P_0\, K_D},
\qquad K_D = \frac{4}{150}\left(\frac{\varepsilon}{1-\varepsilon}\right)^2 r_p^2 ,
```

where $`K_D`$ (m²) is the coefficient of Eq. (A.7), $`v = -(K_D/\mu)\,\partial P/\partial z`$. Substituting $`P = P_0\bar P`$, $`z = L Z`$ and $`v = v_0\bar v`$ into Eq. (A.6) gives the same $`\beta`$, which is dimensionless (Pa s · m s⁻¹ · m / (Pa · m²)). The spec gives this group no symbol; $`\beta`$ is this derivation's name, and the plan calls it "the Darcy group" (A6). $`K_D`$ is the name the package already uses for the coefficient of Eq. (A.7) (`darcy_coefficient` in `src/haghpanah2013/parameters.jl`), which is why the group is not called $`K_D`$. $`\beta`$ is the same at every $`Z`$: the bed is uniform (Assumption 8), and $`\mu`$ is independent of temperature (Assumption 9) and is given as one value for the gas (Table 3). Eq. (7) is the same relation solved for $`\bar v`$.

### 4.2 Pressure profile

With $`\bar T = 1`$, Sec. 3.3 gives $`\bar v = G/\bar P`$, and Eq. (6) becomes $`-\bar P\,\mathrm d\bar P/\mathrm dZ = \beta\, G`$, that is $`\mathrm d(\bar P^2)/\mathrm dZ = -2\beta G`$. With Eq. (13), $`\bar P = 1`$ at $`Z = 1`$:

```math
\bar P(Z) = \sqrt{1 + 2\beta G\,(1 - Z)}, \qquad \bar v(Z) = \frac{G}{\bar P(Z)} .
```

### 4.3 Inlet condition and the exit velocity

Eq. (14) sets $`\bar v = 1`$ at $`Z = 0`$, so $`G = \bar P(0)`$; the 7.1 note says the inlet pressure follows from Eq. (6). Hence $`\bar P(0)^2 = 1 + 2\beta\,\bar P(0)`$. Its positive root (the other root gives $`\bar P(0) < 0`$) is

```math
\bar P(0) = G = \beta + \sqrt{1 + \beta^2}.
```

At the exit $`\bar P(1) = 1`$, so

```math
\bar v(1) = \beta + \sqrt{1 + \beta^2}. \qquad \text{(X2b-1)}
```

At steady state the exit velocity equals the inlet pressure, both dimensionless. The gas leaves faster than it enters because it expands as the pressure falls, at constant molar flux and temperature. $`\bar v(1)`$ is unique, strictly increasing in $`\beta`$, equal to 1 at $`\beta = 0`$, and $`\bar v(1) = 1 + \beta + \beta^2/2 + O(\beta^4)`$ for small $`\beta`$. Writing $`V = \bar v(1)`$, $`(V - \beta)^2 = 1 + \beta^2`$ gives the inverse

```math
\beta = \frac{V^2 - 1}{2V}, \qquad V \ge 1. \qquad \text{(X2b-2)}
```

A reading below 1 admits no $`\beta \ge 0`$.

### 4.4 What the group depends on, and the rival

With the Table 3 rules $`v_0 = v_{feed}`$ and $`P_0 = P_H`$,

```math
\beta \;\propto\; \frac{\mu\, v_{feed}\, L\,(1-\varepsilon)^2}{P_H\,\varepsilon^2\, r_p^2},
```

and no other input enters (Secs. 3.2–3.6). $`v_{feed}`$ also sets the time scale $`\tau = t v_0/L`$, but the steady state does not depend on time. A factor $`f`$ on $`\beta`$ is produced by any one of: $`\mu`$, $`v_{feed}`$ or $`L`$ times $`f`$; $`P_H`$ times $`1/f`$; $`r_p`$ times $`f^{-1/2}`$; or the $`\varepsilon`$ that solves $`((1-\varepsilon)/\varepsilon)^2 = f\,((1-\varepsilon_{spec})/\varepsilon_{spec})^2`$, with $`\varepsilon_{spec}`$ the Table 3 value.

The rival "$`r_p`$ halved everywhere" is not a spec item. It is a labelled departure (plan decision 9): $`r_p`$ of the bed (Eqs. 6, 42) and of the LDF coefficient (Eq. 40) each times 0.5. X2b sees only $`\beta`$, which it multiplies by 4. X2b therefore gives the same result for "$`r_p`$ halved in Eq. (6) only" and for any change with the same $`\beta`$. H2's "$`r_p`$ in Eq. (40) only" leaves $`\beta`$, and X2b, unchanged.

## 5. Comparison with Figure 4a, and its assumptions

The ordinate of Figure 4a is $`v/v_0`$, which is $`\bar v`$ (nomenclature; $`v`$ and $`v_0 = v_{feed}`$ both interstitial), at the column exit, against $`\tau`$ (A3). The reading is `v2-v-tau6000`, with value $`V`$ and tolerance atol (digitisation, from its entry). The comparison rests on two assumptions, which X2c shares: SS1 is part of X2c's J1, and SS2 is X2c's J5 (iv) (X2c derivation, Sec. 6).
- **SS1, steady state at $`\tau`$ = 6000.** The exit state of the paper's breakthrough at $`\tau`$ = 6000 equals that of the full steady state of Secs. 3–4, within a small fraction of atol. By the identity of Sec. 6, $`\bar v(1) = \bar T(1)\,[\bar P(0)/\bar T(0) - \mathrm dJ/\mathrm d\tau]`$ has three terms: the exit temperature, the inlet flux and the rate of change of the column's inventory. $`\bar T(1) = 1`$ is part of SS1 as stated and is necessary for it. Given that, $`\bar v(1)`$ has its steady value if the inventory no longer changes and the inlet flux has its steady value $`G`$. These two conditions are sufficient, not necessary: a residual in one term can offset a residual in another.
  - *Exit temperature.* At a given flux $`\bar v(1)`$ is proportional to $`\bar T(1)`$, so a residual excess $`\delta`$ in $`\bar T(1)`$ raises $`\bar v(1)`$ by about $`\delta`$, since $`\bar v(1)`$ is close to 1 (hand estimate). The verdict on an input set (below) changes only if $`\delta`$ is comparable to the gap between its $`\bar v(1)`$ and the nearer end of $`V \pm \mathrm{atol}`$.
  - *Inventory and inlet flux.* $`\mathrm dJ/\mathrm d\tau`$, whose loading part is weighted by $`\psi`$, and $`\bar P(0)/\bar T(0)`$, which depends through Eq. (6) on the temperature profile of the whole column, are not estimated here. The size and sign of an SS1 residual in $`\bar v(1)`$ are therefore not determined.
  - *Support, not proof.* The paper does not say that the column is at steady state at $`\tau`$ = 6000. Supporting it are V4 ("around 3600 s"); `v2-tau-T1.100-second` and `v2-tau-v1.125-second`, which place the second transition at the exit near $`\tau`$ = 3600; `v2-y-tau4200`, at which the exit composition is already close to $`y_{feed}`$; and spec Sec. 9.5, by which the breakthrough "is considered complete only after the heat front exits the column". Each of these describes the exit, so none bears on the interior terms, $`\mathrm dJ/\mathrm d\tau`$ and $`\bar P(0)/\bar T(0)`$.
- **SS2, continuous model.** Secs. 3–4 solve the continuous equations. The curve of Figure 4a comes from the paper's discretised model, WENO with $`N`$ = 2000 (V2, Sec. 9.5), whose face reconstruction is unstated (U4) and whose inlet pressure comes from the half-cell form of Eq. (36) and SI Table 2. SS2 assumes that the discrete steady state of that scheme differs from the continuous one by much less than atol. At steady state $`\bar v`$ changes along the column only by about $`\beta`$ (Sec. 4.2), so a discretisation error or a half-cell offset of order $`\Delta Z`$ changes $`\bar v(1)`$ by about $`\beta\,\Delta Z`$, of order $`10^{-5}`$ at $`N`$ = 2000 (hand estimate). The same estimate covers the question of which exit velocity Figure 4a plots, the face value $`\bar v_{N+0.5}`$ of Eq. (35) or the value in cell $`N`$, which the paper does not say.

**Reading of the result.** Under SS1 and SS2, a set of inputs is excluded as an explanation of the reading if the interval of $`\bar v(1)`$ that its $`\beta`$ gives (over the rounding of the inputs, if carried; Sec. 7) and the interval $`V \pm \mathrm{atol}`$ are disjoint. Otherwise it is not excluded, and the agreement is a calibration fit (Sec. 1). Since (X2b-2) is strictly increasing, the values of $`\beta \ge 0`$ consistent with the reading form the interval $`[\beta_{lo},\ \beta(V + \mathrm{atol})]`$, with $`\beta_{lo} = \beta(V - \mathrm{atol})`$ for $`V - \mathrm{atol} \ge 1`$, as for `v2-v-tau6000`, and $`\beta_{lo} = 0`$ for $`V - \mathrm{atol} < 1`$. A reading with $`V + \mathrm{atol} < 1`$ admits no $`\beta \ge 0`$ (Sec. 4.3). Unlike the bound of X2d, the comparison is two-sided: an input set can be excluded for predicting too low or too high a velocity.

## 6. What the closed form does not cover

Eq. (2) divided by $`\bar T`$ is, exactly,

```math
\frac{\partial}{\partial\tau}\left(\frac{\bar P}{\bar T}\right) + \psi\sum_i \frac{\partial x_i}{\partial\tau} = -\frac{\partial}{\partial Z}\left(\frac{\bar P\,\bar v}{\bar T}\right),
```

with $`\psi`$ a constant (SI Table 1). Integrating over $`0 \le Z \le 1`$, and using Eq. (13) at $`Z = 1`$ and Eq. (14) at $`Z = 0`$:

```math
\bar v(1,\tau) = \bar T(1,\tau)\left[\frac{\bar P(0,\tau)}{\bar T(0,\tau)} - \frac{\mathrm dJ}{\mathrm d\tau}\right],
\qquad
J(\tau) = \int_0^1\left(\frac{\bar P}{\bar T} + \psi\sum_i x_i\right)\mathrm dZ = \sum_i J_i .
```

$`J`$ is the dimensionless total inventory, the sum over both components of the $`J_i`$ of the shared notation (Sec. 8), since $`\sum_i y_i = 1`$. This holds at every $`\tau`$ for the continuous model, with no assumption beyond the spec. At the full steady state, $`\bar T = 1`$, $`\mathrm dJ/\mathrm d\tau = 0`$ and $`\bar P(0) = G`$, which is Sec. 4.3. The other three exit-velocity entries are not at that state:
- **`v2-v-tau1500`, `v2-v-tau2500`** lie between the two transitions. The exit is at the plateau temperature (the `v2-T` entries), and the second front is still inside the column, so the column upstream of it holds a different inventory from the column downstream, and $`\mathrm dJ/\mathrm d\tau`$ need not vanish. No verified item gives $`\mathrm dJ/\mathrm d\tau`$, nor the position of the front, which sets $`\bar P(0)`$ through the temperature profile in Eq. (6). The equilibrium theory of X2e gives both (plan A5). Treating these entries with Eq. (6) alone would put the unknown uptake term into $`\beta`$.
- **`v2-v-tau250`** lies before the CO2 front reaches the exit. There $`\mathrm dJ/\mathrm d\tau`$ is set mainly by the uptake at the CO2 front, and Eq. (6) is a small correction. This is also X2e.

These entries are therefore left out of X2b (test list, question 2).

## 7. What X2b reports

For each set of inputs, the stated inputs and the rival (a labelled departure, Sec. 4.4):
- $`\beta`$ at the nominal values, and at the two corners of the rounding intervals of $`r_p`$, $`\varepsilon`$ and $`\mu`$, whose half-digits are $`h_{r_p}`$, $`h_\varepsilon`$ and $`h_\mu`$, one for each input (test list, Sec. 2, the rounding rule shared by X2a–X2c). $`\beta`$ falls as $`r_p`$ or $`\varepsilon`$ rises and rises with $`\mu`$, and $`\bar v(1)`$ rises with $`\beta`$, so the range of $`\bar v(1)`$ is spanned by ($`r_p + h_{r_p}`$, $`\varepsilon + h_\varepsilon`$, $`\mu - h_\mu`$), the lowest, and ($`r_p - h_{r_p}`$, $`\varepsilon - h_\varepsilon`$, $`\mu + h_\mu`$), the highest;
- $`\bar v(1)`$ from (X2b-1) at each;
- the reading: its reference id, $`V`$, atol and whether printed or digitised;
- $`(\bar v(1) - V)/\mathrm{atol}`$ at each, and whether $`\lvert\bar v(1) - V\rvert \le \mathrm{atol}`$;
- whether the set of inputs is excluded in the sense of Sec. 5: the interval of $`\bar v(1)`$ between the two corners and $`V \pm \mathrm{atol}`$ are disjoint;
- the interval $`[\beta_{lo},\ \beta(V + \mathrm{atol})]`$ of Sec. 5, from (X2b-2), and the same interval as factors on the nominal $`\beta`$ of the run (test list, default D1), labelled as calibration on seen data and as one equivalence class (Sec. 4.4);
- the departures of the run, and the label "seen data: calibration fit, not confirmation".

Every result is conditional on SS1 and SS2 (Sec. 5).

## 8. Notation shared by X2a, X2b and X2c

The three derivations use one set of symbols, given here once. A symbol not in this table belongs to the one derivation that defines it (for example $`\Theta`$, $`r`$, $`\varphi`$, $`g`$ and $`E`$ in X2c, and $`\hat n`$, $`\rho_{feed}`$ and the calibration offset $`o_p`$, gain $`\gamma_p`$ and shift $`s_p`$ of panel $`p`$ in X2a). Where the spec has a symbol, it is the spec's; the others are the derivations' own names, since the spec gives these quantities none.

| Symbol | Meaning | Unit | Defined in |
|---|---|---|---|
| $`\beta`$ | the Darcy group, the coefficient of Eq. (6): $`\mu\, v_0 L/(P_0 K_D)`$ (plan A6: "the Darcy group"); code `darcy_group` | 1 | X2b Sec. 4.1 |
| $`K_D`$ | the coefficient of Eq. (A.7), $`\tfrac{4}{150}\left(\tfrac{\varepsilon}{1-\varepsilon}\right)^2 r_p^2`$; code `darcy_coefficient` | m² | X2b Sec. 4.1 |
| $`G`$ | the uniform dimensionless molar flux $`\bar P\bar v/\bar T`$ of a steady state | 1 | X2b Sec. 3.3 |
| $`c`$, $`c_i`$, $`c_0`$ | $`P/(RT)`$, $`y_i c`$, and $`P_0/(R T_0)`$ | mol m⁻³ | Assumption 2, Eq. (54) |
| $`N_i`$ | molar flow of component $`i`$ through the cross-section at $`z`$, $`\varepsilon A\left(c_i v - D_L\, c\,\partial y_i/\partial z\right)`$, positive towards $`z = L`$ | mol s⁻¹ | X2a Sec. 4.1; X2c (X2c-1); as X2d Sec. 4.2 |
| $`I_i`$ | inventory of component $`i`$ in the column, $`A\int_0^L\left[\varepsilon c_i + (1-\varepsilon) q_i\right]\mathrm dz`$, with $`\mathrm dI_i/\mathrm dt = N_i(0) - N_i(L)`$ | mol | X2a Sec. 4.1; X2c (X2c-1) |
| $`J_i`$ | dimensionless inventory, $`I_i/(\varepsilon A L\, c_0) = \int_0^1\left[y_i\bar P/\bar T + \psi x_i\right]\mathrm dZ`$ | 1 | X2a Sec. 4.2 |
| $`J`$ | $`\sum_i J_i`$, the dimensionless total inventory | 1 | X2b Sec. 6 |
| $`q_i`$, $`q_i^*`$ | loading and equilibrium loading per unit particle volume (E1 (a)) | mol m⁻³ | spec |
| $`\hat q_i^*`$ | equilibrium loading per kg of adsorbent, Eq. (37) with the Table 2 values per kg, so that $`q_i^* = \rho_s\,\hat q_i^*`$ under E1 (a) | mol kg⁻¹ | X2c Sec. 4 |
| $`\chi`$ | factor of the capacity basis on the E1 (a) capacity; 1 under E1 (a); code `capacity_basis_factor` | 1 (m³ kg⁻¹ for the no-density reading) | X2c Sec. 4 |
| $`\Xi_x`$, $`\Xi_g`$ | the solid and gas combinations of read step changes in IC4 | 1 | X2a Sec. 4.3 |
| $`v`$ | interstitial velocity; never a reading value | m s⁻¹ | spec |
| $`\bar u`$ | the mean of $`v`$ over the bed | m s⁻¹ | X2a Sec. 3.3 |
| $`h_{r_p}`$, $`h_\varepsilon`$, $`h_\mu`$ | half the last printed digit of $`r_p`$, $`\varepsilon`$, $`\mu`$; config keys `h_r_p`, `h_eps`, `h_mu` | m, 1, Pa s | X2b test list, Sec. 2 |
| $`V`$, atol | value and absolute tolerance of a digitised reading: in X2b the reading compared, in X2a each reading $`V_k`$ of a Figure 8 panel | 1 | X2b Sec. 5; X2a Sec. 7 |

Assumption labels are separate from symbols: SS1, SS2 (X2b), IA1–IA10 (X2a), J1–J6 (X2c), and B1–B4 (X2d).
