# X2c: stoichiometric time of the breakthrough, and the capacity basis (E1)

Status: verified, 2026-12-03. Analysis X2c of `docs/plans/haghpanah2013-reproduction.md` (Sec. 2, A5), on hypothesis H1 (capacity basis and $`\rho_s`$; spec E1).

Every equation, parameter and condition below is an item of `docs/specs/haghpanah2013.md` marked verified, or a result of the X2b derivation, `docs/derivations/haghpanah2013-x2b-exit-velocity.md`, which is itself built from verified items only and is verified with or before this one. Nothing comes from outside the spec. "Stoichiometric time" is not a spec item: it is defined here (Secs. 3.4 and 4). No numerical values are given: the experiment computes them, and they are read from its run directory. The hand estimates that frame the open questions and the proposed defaults are in the test list, `docs/plans/haghpanah2013-reproduction-x2c-tests.md`, labelled as such. The symbols shared with X2a and X2b ($`\beta`$, $`G`$, $`N_i`$, $`I_i`$, $`J_i`$, $`\hat q^*_i`$, $`\chi`$, $`c_0`$, $`h_\varepsilon`$) are defined once, in Sec. 8 of the X2b derivation.

## 1. The question, and what the answer can show

The plan asks for the stoichiometric (mass-balance) time of the CO2 front in the breakthrough of spec 7.1, from the feed rate and the bed capacity, to constrain $`\rho_s`$ and the loading basis of E1 separately from X2a.

X2c answers it with the CO2 balance of the whole breakthrough, integrated over the column and over time, from the initial state, which holds no CO2 (U3), until the column has reached its final state after both transitions at the exit (Sec. 9.5). The balance is an identity (Sec. 3): the CO2 fed minus the CO2 that left equals the CO2 the column holds at the end. The final state is the full steady state of the breakthrough, which the X2b derivation derives from the verified balances: it is uniform at the feed composition and the feed temperature (Sec. 4). The CO2 it holds is therefore the gas and the adsorbed phase of Eq. (37) at the feed state, on a given basis for $`q`$. Divided by the CO2 feed rate and written in $`\tau`$, it is the stoichiometric time $`\Theta_f`$ ((X2c-5), (X2c-6)). The other side of the identity is read from the V2 exit curves (Sec. 5). Comparing the two tests the capacity basis.

What this can and cannot show:
- **One group.** $`\Theta_f`$ depends on the inputs only through the gas holdup, the group $`\frac{1-\varepsilon}{\varepsilon}\,\chi\,\rho_s\,\hat q^*_{CO_2}/(y_{feed}\,c_0)`$ and the pressure range of (X2c-6) (Sec. 4), with $`\hat q^*`$ the Eq. (37) loading per kg and $`\chi`$ the factor of the basis ($`\chi = 1`$ under E1 (a)). It cannot tell $`\rho_s`$ from $`\varepsilon`$, from $`\chi`$ or from the Table 2 capacities. $`q_{s,0}`$ cancels exactly (Sec. 3.4). It enters only if the paper's code used it inconsistently, which is one of the rival readings (test list, default D1). $`\Theta_P(P_H)`$ of (X2c-5) does not depend on $`v_{feed}`$. $`\Theta_f`$ depends on it only through the upper end of the pressure range of (X2c-6), weakly ((X2c-7)). X2c therefore complements X2a, whose group contains $`v\,t`$. Nor does $`\Theta_f`$ depend on $`k_i`$ (Eq. 40, U2), $`Pe`$, $`Pe_h`$, $`\Delta H_i`$ (M1, D002), the wall, or the face reconstruction (U4) of the continuous model.
- **Not the time of the CO2 front.** $`\Theta_f`$ is not a crossing time of the exit curve. What V2 gives is $`\Theta_{V2}`$ of (X2c-8). Under J1 and J3, $`\varphi/r_f`$ rises from 0 (U3) to 1 at $`\tau_e`$, so $`\Theta_{V2} = r_f\int_0^{\tau_e}\left(1 - \varphi/r_f\right)\mathrm d\tau`$ is $`r_f`$ times the mean of the distribution whose cumulative distribution function is $`\varphi/r_f`$. It covers both transitions, and it equals $`\Theta_f`$ only when the break-even excess $`E^*`$ of Sec. 5.1 is 0. In this adiabatic column the CO2 front is followed by a hot plateau: at the exit, $`T/T_0`$ lies above 1 (`v2-T-tau1500`, `v2-T-tau2500`) and $`y_{CO_2}`$ below $`y_{feed}`$ (`v2-y-tau1500`, `v2-y-tau2500`), each by more than its tolerance. At a given pressure, that state holds less CO2 per unit volume than the feed state, because Eq. (37) for CO2 decreases with $`T`$ and increases with $`y`$ (Sec. 4). The column reaches the feed state only after the second transition (Sec. 4; Assumption 12; Sec. 9.5). The hand estimates of the test list (question 2) put $`\Theta_f`$ between the two transitions. That is an expectation, not a result derived here. The crossing times of the CO2 front (V3; `v2-tau-y0.020` to `v2-tau-y0.120`) do not measure $`\Theta_f`$. Predicting the time of the CO2 front from the capacity needs the plateau state and the speed of the heat front, which is equilibrium theory, X2e. X2c uses no front speed and no plateau state as a capacity.
- **Conditional on the inflow.** The CO2 fed depends on the pressure and the temperature at the inlet face at each time (Sec. 3.2), and V2 gives neither. The balance separates the part that V2 fixes from a transient excess of the inflow, $`E`$, which no verified item bounds (Sec. 5.1). The result is reported as the excess each reading needs to close the balance (Sec. 7), not as a verdict.
- **The final exit velocity, and X2b.** The final exit velocity $`r_f`$ enters both sides of the balance ((X2c-6), (X2c-9)). X2c takes it from `v2-v-tau6000` (test list, question 3). By (X2b-1) the same quantity follows from the Darcy group $`\beta`$ and the Table 3 inputs; comparing the two is X2b's analysis (X2b derivation, Secs. 5 and 7), and X2c does not repeat it. X2b reports only an interval of $`\beta`$, as one equivalence class of inputs: it cannot tell $`\varepsilon`$, $`r_p`$, $`\mu`$, $`v_{feed}`$, $`L`$ or $`P_H`$ apart, nor a change of the inputs from a failure of its SS1 or SS2 (X2b derivation, Secs. 1, 4.4). X2c therefore depends on no finding of X2b about $`\varepsilon`$. $`\varepsilon`$ enters both $`\beta`$, as $`((1-\varepsilon)/\varepsilon)^2`$, and the capacity group of (X2c-5), as $`(1-\varepsilon)/\varepsilon`$. X2c's result holds at the stated $`\varepsilon`$ with its rounding; if a later analysis (X3) changes $`\varepsilon`$, X2c is run again at that value.
- **Conditional on the reconstruction.** The V2 entries are sparse readings of digitised curves. Their integral is bounded under two assumptions on the shape of the exit curves, J3 and J4 (Secs. 5.3, 6).
- **Continuous model.** The identity and the final state are derived for the paper's continuous model (Eqs. A.2, 8, 9; X2b Secs. 3–4). The V2 curves come from its discretised model (WENO, $`N`$ = 2000, Sec. 9.5). Applying the identity to them is assumption J5 (Sec. 6), as B4 is for X2d.
- **Joint with other open items.** The comparison is joint with the other inputs of H1 that enter the group above ($`\varepsilon`$, the Table 2 capacities). Unlike X2a and X2d, it involves no step times, and the feed velocity only through $`r_f`$.

## 2. Spec items used

| Item | Use |
|---|---|
| Eq. (A.2), with Assumption 2 and Eq. (54) (ideal gas); E2 (a) (sign of the dispersion term; the balance is not taken from Eq. (A.1) as printed) | Sec. 3.1 |
| Assumptions 6 (no radial gradients) and 8 (uniform adsorbent properties and voidage); E1 (a) ($`q`$ per unit particle volume, $`\rho_s`$ times the per-kg value) | Sec. 3.1, 4 |
| Eq. (8)/(A.10) (inlet condition on $`y_i`$); Eq. (14)/(A.17) ($`\bar v = 1`$ at $`Z = 0`$) with the Table 3 rule $`v_0 = v_{feed}`$; Eq. (6)/(A.6) and the SI Table 2 row for $`\bar P_{0.5}`$ (cf. Eq. 36); Eq. (10)/(A.12) (inlet temperature) | Sec. 3.2, 5.1 |
| Eq. (9)/(A.11); Eq. (13)/(A.16); the SI Table 2 outlet rows $`y_{N+0.5} = y_N`$, $`\bar T_{N+0.5} = \bar T_N`$, $`\bar P_{N+0.5} = 1`$; Eq. (35) (exit face velocity); Eq. (63) with E3 (a) | Sec. 3.3, 6 (J5) |
| Eq. (1); SI Table 1: $`\tau = t v_0/L`$, $`\bar P`$, $`\bar T`$, $`\bar v`$, $`Z`$, $`x_i = q_i/q_{s,0}`$, $`\psi`$; A1 ($`\psi`$ with $`P_0`$); Sec. 6.4 ($`x^* = q^*/q_{s,0}`$); Table 3 rules $`P_0 = P_H`$, $`T_0 = T_{feed}`$, $`v_0 = v_{feed}`$, $`q_{s,0} = q_{sb,N_2}`$ | Sec. 3.4, 4 |
| Assumption 13 and the 7.1 initial-condition rows, with U3 ($`y_{CO_2} = 0`$, $`x_{CO_2} = 0`$ uniformly) | Sec. 3.4 |
| The X2b derivation, Secs. 3 and 4: the full steady state of the breakthrough and (X2b-1), from the items its Sec. 2 lists (Eqs. (1)–(14), (A.6), (A.7), SI Table 1, the 7.1 row $`h_{in} = h_{out} = 0`$, Assumptions 4, 8, 9 and 12, U1, and the Table 3 values) | Sec. 4 |
| Eq. (3); Eq. (40) with U2; Eq. (41); the Table 3 values of $`\varepsilon_p`$, $`D_m`$, $`\tau'`$ and $`r_p`$ ($`\alpha_i > 0`$) | Sec. 4 |
| Eqs. (37)–(39); Table 2 (all twelve rows, including the signs of $`\Delta U_{b,i}`$ and $`\Delta U_{d,CO_2}`$ and $`d_{0,N_2} = 0`$); 7.1 feed rows ($`y_{CO_2,feed}`$ = 0.15, $`T_{feed}`$); Sec. 8.4 ($`y_{N_2,feed} = 1 - y_{CO_2,feed}`$, $`A`$); Table 3 ($`\varepsilon`$, $`\rho_s`$, $`R`$, $`P_H`$, $`T_{feed}`$) | Sec. 1, 4 |
| Sec. 9.5: WENO, $`N`$ = 2000; "The breakthrough of CO2 is considered complete only after the heat front exits the column." (p. 4254); Sec. 9.4 (`ode23s`, tolerances not stated) | Sec. 1, 6 (J1, J5) |
| Sec. 9.1, Eqs. (20)–(23) (discretised balances); Sec. 9.2, Eq. (30) (WENO face value) | Sec. 6 (J5) |
| V2: Figure 4a–c, exit $`y_{CO_2}`$, $`T/T_0`$, $`v/v_0`$ against time; A3 (the time axis is $`\tau`$) | Sec. 1, 5 |
| U4: face values not stated, including the face $`\bar P/\bar T`$ of the dispersion term | Sec. 6 (J5) |

M1 and D002 ($`\Delta H_i`$) are not used: the final state and the identity do not depend on $`\Delta H_i`$ (Sec. 4; X2b Sec. 3.2). The V2 curves contain the paper's $`\Delta H_i`$, but X2c reads them as data.

## 3. The CO2 balance over the breakthrough

### 3.1 Conservative form and inventory

The left side of Eq. (A.2), multiplied by $`P/(RT)`$ (Assumption 2, Eq. 54; $`R`$ constant), is $`\partial(y_i P/RT)/\partial t`$. Multiplying the whole of Eq. (A.2) by $`P/(RT)`$ therefore gives the conservative form

```math
\frac{\partial c_i}{\partial t} = \frac{\partial}{\partial z}\left(D_L\, c\,\frac{\partial y_i}{\partial z}\right) - \frac{\partial}{\partial z}\left(c_i\, v\right) - \frac{1-\varepsilon}{\varepsilon}\frac{\partial q_i}{\partial t}, \qquad c = \frac{P}{RT}, \quad c_i = y_i\, c.
```

This is Eq. (A.1) with the dispersion sign of E2 (a). It is taken from Eq. (A.2), not from Eq. (A.1) as printed. $`D_L`$ is constant, since Eq. (42) uses $`v_0`$. Multiplying by $`\varepsilon A`$ and integrating over $`0 \le z \le L`$ (Assumption 6: one-dimensional; Assumption 8: uniform $`\varepsilon`$) gives

```math
\frac{\mathrm d I_i}{\mathrm d t} = N_i(0,t) - N_i(L,t), \qquad
I_i(t) = A\int_0^L\left[\varepsilon\, c_i + (1-\varepsilon)\, q_i\right]\mathrm dz, \qquad
N_i = \varepsilon A\left(c_i\, v - D_L\, c\,\frac{\partial y_i}{\partial z}\right), \qquad\text{(X2c-1)}
```

with $`q_i`$ per unit particle volume (E1 (a)): the factor $`(1-\varepsilon)`$ is the one of Eq. (A.2), and no other is applied. The gas holdup is $`\varepsilon`$ alone: $`\varepsilon_p`$ enters only Eq. (40). $`I_i`$ and $`N_i`$ are the inventory and the molar flow of the shared notation, as in X2a and X2d.

### 3.2 Inflow at $`Z = 0`$

With $`Pe = v_0 L/D_L`$, $`Z = z/L`$ and $`\bar v = v/v_0`$ (SI Table 1), Eq. (8)/(A.10) reads, in dimensional form,

```math
D_L\left.\frac{\partial y_i}{\partial z}\right\vert_{z=0} = -\,v(0,t)\left(y_{i,feed} - y_i(0,t)\right).
```

So the total flux of component $`i`$ into the bed, convective plus dispersive, carries the feed composition, $`N_i(0,t) = \varepsilon A\, v(0,t)\, c(0,t)\, y_{i,feed}`$, as in X2d (Sec. 4.2). With $`\bar v = 1`$ at $`Z = 0`$ (Eq. 14) and $`v_0 = v_{feed}`$ (Table 3 rule):

```math
N_{CO_2}(0,t) = \varepsilon A\, v_{feed}\, y_{feed}\,\frac{P(0,t)}{R\,T(0,t)}. \qquad\text{(X2c-2)}
```

$`P(0,t)`$ differs from $`P_H`$ by the pressure drop of Eq. (6) (SI Table 2 row for $`\bar P_{0.5}`$, cf. Eq. 36), which depends on the velocity profile at that time. $`T(0,t)`$ is set by Eq. (10), which allows $`T(0,t) \neq T_{feed}`$ while the temperature gradient at the inlet is not zero. V2 gives neither. The printed Eq. (62), the advective term at $`y_{0.5}`$, is not used for the inflow.

### 3.3 Outflow at $`Z = 1`$

Eq. (9)/(A.11) makes the dispersive flux vanish at $`z = L`$, and Eq. (13) sets $`P(L,t) = P_H`$. So

```math
N_{CO_2}(L,t) = \varepsilon A\, v(L,t)\, y(L,t)\,\frac{P_H}{R\,T(L,t)}. \qquad\text{(X2c-3)}
```

This is the integrand of Eq. (63) at face $`N+0.5`$ with E3 (a), and the SI Table 2 outlet rows give the same form in the discretised model. Eq. (63) is printed for the cycle steps; using its form at the DCB outlet is this analysis's choice, and (X2c-3) follows from Eqs. (9) and (13) without it.

### 3.4 Dimensionless form

Let $`c_0 = P_0/(R T_0) = P_H/(R T_{feed})`$ (Table 3 rules). Integrate (X2c-1) for CO2 from $`0`$ to $`t_e`$, change to $`\tau = t v_0/L`$ ($`\mathrm dt = (L/v_0)\,\mathrm d\tau`$), and divide by $`\varepsilon A L\, c_0\, y_{feed}`$. With (X2c-2), (X2c-3), $`\bar v(0,\tau) = 1`$ and $`\bar P(1,\tau) = 1`$:

```math
\int_0^{\tau_e}\left[r(\tau) - \varphi(\tau)\right]\mathrm d\tau = \frac{I_{CO_2}(\tau_e) - I_{CO_2}(0)}{\varepsilon A L\, c_0\, y_{feed}},
\qquad
r = \frac{\bar P(0,\tau)}{\bar T(0,\tau)}, \qquad
\varphi = \frac{\bar v(1,\tau)\; y(1,\tau)}{y_{feed}\;\bar T(1,\tau)}. \qquad\text{(X2c-4)}
```

$`r`$ and $`\varphi`$ are the CO2 flows in and out in units of the nominal feed flow $`\varepsilon A\, v_{feed}\, y_{feed}\, c_0`$. In the variables of Eq. (1), with $`\psi = R T_0\, q_{s,0}\,(1-\varepsilon)/(P_0\,\varepsilon)`$ (SI Table 1, A1) and $`x = q/q_{s,0}`$ (SI Table 1, Sec. 6.4), the right side is $`J_{CO_2}/y_{feed}`$, with $`J_{CO_2}`$ the dimensionless inventory of the shared notation:

```math
\frac{I_{CO_2}}{\varepsilon A L\, c_0\, y_{feed}} = \frac{J_{CO_2}}{y_{feed}} = \frac{1}{y_{feed}}\int_0^1\left[\frac{y\,\bar P}{\bar T} + \psi\, x_{CO_2}\right]\mathrm dZ,
\qquad
\psi\, x_{CO_2} = \frac{1-\varepsilon}{\varepsilon}\,\frac{q_{CO_2}}{c_0},
```

so $`q_{s,0}`$ cancels from the inventory: it scales $`\psi`$ and divides $`x`$. This is also the integral of Eq. (1) multiplied by $`\bar P/\bar T`$, which is its conservative form,
$`\partial_\tau(y\bar P/\bar T) + \psi\,\partial_\tau x = Pe^{-1}\,\partial_Z\!\left((\bar P/\bar T)\,\partial_Z y\right) - \partial_Z(y\bar P\bar v/\bar T)`$.

Initially $`y_{CO_2} = 0`$ and $`x_{CO_2} = 0`$ everywhere (Assumption 13, 7.1 rows, U3), so $`I_{CO_2}(0) = 0`$. The initial $`T`$ and $`T_w`$, which U3 also fixes, do not enter.

## 4. The final state

The final state is the full steady state of the breakthrough, in which every time derivative vanishes. The X2b derivation derives it from the verified items (its Secs. 3 and 4, from Eqs. (1)–(14) under the 7.1 conditions, with $`h_{in} = h_{out} = 0`$), and X2c uses that result as it stands, without deriving it again:
- $`y = y_{feed}`$ and $`\bar T = 1`$, that is $`T = T_{feed}`$, everywhere (X2b Secs. 3.4, 3.5); $`\bar T_w = \bar T_a`$, which does not couple to the column (X2b Sec. 3.6); neither $`\Delta H_i`$, $`h_{out}`$ nor $`T_w`$ enters;
- $`\partial x_i/\partial\tau = 0`$, and $`x_i = x_i^*`$ wherever $`\alpha_i > 0`$ (X2b Sec. 3.2);
- a uniform dimensionless molar flux $`G = \bar P\bar v/\bar T`$ (X2b Sec. 3.3), and $`\bar P(Z) = \sqrt{1 + 2\beta G(1-Z)}`$ with $`\beta`$ the Darcy group (X2b Secs. 4.1, 4.2), so that $`P`$ falls monotonically from $`P_{in,f} = P_H\,\bar P(0)`$ at the inlet to $`P_H`$ at the exit (Eq. 13);
- $`G = \bar P(0) = \bar v(1) = \beta + \sqrt{1+\beta^2}`$, which is (X2b-1) (X2b Sec. 4.3).

How closely the run has reached this state by $`\tau_e`$ is assumption J1 (Sec. 6).

X2c adds one step, for the solid. $`\alpha_i = k_i L/v_0`$ (Eq. 3; SI Table 1) is positive because $`k_i > 0`$: Eq. (40) with $`c_i/q_i^*`$ evaluated as in U2, the reciprocal of a positive sum, and $`D_p = D_m/\tau'`$ (Eq. 41), with $`\varepsilon_p`$, $`D_m`$, $`\tau'`$ and $`r_p`$ positive (Table 3). So $`x_i = x_i^*`$, that is $`q_i = q_i^*`$, everywhere.

The final state is therefore $`y = y_{feed}`$, $`T = T_{feed}`$ and $`q = q^*(y_{feed}, P(z), T_{feed})`$, with $`P_H \le P(z) \le P_{in,f}`$, whatever the path to it. $`T_{feed}`$ is thus the temperature of the capacity in the integral balance: it is the only temperature at which the balance closes.

With $`\bar T = 1`$, the final inventory of (X2c-4) is $`\Theta_f = \int_0^1 \Theta_P(P(Z))\,\mathrm dZ`$, where

```math
\Theta_P(P) = \frac{P}{P_H} + \frac{1-\varepsilon}{\varepsilon}\;\frac{\chi\,\rho_s\,\hat q^*_{CO_2}(y_{feed}, P, T_{feed})}{y_{feed}\, c_0} \qquad\text{(X2c-5)}
```

is the stoichiometric time of a column held uniformly at pressure $`P`$: the CO2 it holds at the feed state, gas and adsorbed, in units of the CO2 fed per unit of $`\tau`$. $`\hat q^*_{CO_2}`$ is Eq. (37) with Eqs. (38), (39) and the Table 2 values per kg, at $`c_{CO_2} = y_{feed} P/(R T_{feed})`$ and $`c_{N_2} = (1 - y_{feed}) P/(R T_{feed})`$, competitive through the sums over both components. $`\chi`$ is the factor of the capacity basis: $`\chi = 1`$ under E1 (a), so that $`\chi\rho_s\hat q^*_{CO_2} = q^*_{CO_2}`$; the rival bases of the test list (default D1) change only $`\chi`$. At $`P = P_H`$,

```math
\Theta_P(P_H) = 1 + \frac{\psi\, x^*_{CO_2}}{y_{feed}},
```

where 1 is the gas holdup, one bed void volume, and $`\psi x^*/y_{feed}`$ the adsorbed part. At fixed $`y`$ and $`T`$, each term of Eq. (37) for CO2 has the form $`aP/(1 + sP)`$ with $`a > 0`$, $`s \ge 0`$, so $`\Theta_P`$ increases strictly with $`P`$, and

```math
\Theta_P(P_H) \;\le\; \Theta_f \;\le\; \Theta_P(P_{in,f}). \qquad\text{(X2c-6)}
```

**Dependence on temperature and composition.** At fixed $`P`$, the CO2 that Eq. (37) and the gas phase hold per unit volume decreases with $`T`$ and increases with $`y = y_{CO_2}`$. The gas term $`yP/(RT)`$ does so directly. For the first site, write $`\hat q^*_{b,CO_2} = q_{sb,CO_2}\big/\left(1 + B\right)`$ with

```math
B = \frac{1 + b_{N_2} c_{N_2}}{b_{CO_2} c_{CO_2}} = \frac{1}{b_{CO_2} c_{CO_2}} + \frac{b_{0,N_2}}{b_{0,CO_2}}\;\frac{1-y}{y}\;\exp\!\left(-\frac{\Delta U_{b,N_2} - \Delta U_{b,CO_2}}{RT}\right).
```

$`b_{CO_2} c_{CO_2}`$ falls with $`T`$ ($`\Delta U_{b,CO_2} < 0`$, Eq. 38, Table 2; $`c_{CO_2} = yP/(RT)`$) and rises with $`y`$. $`\Delta U_{b,N_2} - \Delta U_{b,CO_2} > 0`$ (Table 2), so the exponential rises with $`T`$. $`B`$ therefore rises with $`T`$ and falls with $`y`$. For the second site, $`d_{0,N_2} = 0`$ (Table 2), so $`\hat q^*_{d,CO_2} = q_{sd,CO_2}\, d_{CO_2} c_{CO_2}/(1 + d_{CO_2} c_{CO_2})`$, which increases with $`d_{CO_2} c_{CO_2}`$. That product falls with $`T`$ ($`\Delta U_{d,CO_2} < 0`$, Eq. 39) and rises with $`y`$. Sec. 1 uses this result.

**Final exit flow.** At the final state $`\varphi_f = \bar v(1)`$ ($`y = y_{feed}`$, $`\bar T = 1`$) and $`r_f = \bar P(0)/\bar T(0) = \bar P(0)`$. By X2b Sec. 4.3 both equal $`G`$:

```math
r_f = \varphi_f = G = \bar v(1)\big\vert_{final} = \frac{P_{in,f}}{P_H}. \qquad\text{(X2c-7)}
```

The final exit velocity measures both the final inflow and the upper end of the pressure range in (X2c-6). By (X2b-1) it is fixed by $`\beta`$, which contains $`v_0 = v_{feed}`$; that is the only route by which $`v_{feed}`$ enters $`\Theta_f`$ (Sec. 1). V2 gives the same quantity through `v2-v-tau6000`. As drafted (test list, question 3), X2c takes $`r_f`$ from that entry, on both sides of the balance. The comparison of (X2b-1) with the entry is X2b's; X2c neither repeats it nor re-implements (X2b-1).

## 5. What V2 gives

### 5.1 The final inflow, and the transient excess

Let $`\tau_e`$ be the time of `v2-v-tau6000`, the last V2 entry. Write the inventory at $`\tau_e`$ as $`I_{CO_2}(\tau_e)/(\varepsilon A L\, c_0\, y_{feed}) = \Theta_f - \delta_I`$, where $`\delta_I`$ is the residual of the unfinished approach to the final state (J1 takes it to be small). Splitting $`r = r_f + (r - r_f)`$, (X2c-4) gives

```math
\Theta_f = \Theta_{V2} + E + \delta_I, \qquad
\Theta_{V2} = \int_0^{\tau_e}\left(r_f - \varphi\right)\mathrm d\tau, \qquad
E = \int_0^{\tau_e}\left(\frac{\bar P(0,\tau)}{\bar T(0,\tau)} - r_f\right)\mathrm d\tau. \qquad\text{(X2c-8)}
```

$`\Theta_{V2}`$ needs only quantities at the exit, which V2 gives, and $`r_f`$. $`E`$ is the excess of the inflow over its final value, accumulated up to $`\tau_e`$. If the column were exactly at the final state from some $`\tau_c \le \tau_e`$ on, $`\delta_I`$ would be 0, $`E`$ would equal $`\int_0^{\tau_c}(r - r_f)\,\mathrm d\tau`$, and neither $`\Theta_{V2}`$ nor $`E`$ would change with $`\tau_e`$. In the continuous model, with dispersion and LDF, the approach is asymptotic, so this holds only approximately (J1). $`E/\tau_e`$ is the mean departure of the inflow factor $`r`$ from $`r_f`$ over $`[0, \tau_e]`$. Over a transient that ends at $`\tau_c \le \tau_e`$ the mean departure is $`E/\tau_c`$, which is larger in magnitude. At each time, Eq. (6) ties $`\bar P(0) - 1`$ to the integral of $`\bar v`$ over the column, and Eq. (10) ties $`\bar T(0)`$ to the temperature gradient at the inlet. V2 gives neither profile, and no verified item bounds $`E`$ (J2).

The break-even excess of Sec. 7, $`E^* = \Theta_f - \Theta_{V2} = E + \delta_I`$, is therefore the inflow excess plus the residual of the unfinished approach.

### 5.2 The exit flow from the V2 entries

$`\varphi = g\, y/y_{feed}`$, where $`g = \bar v/\bar T`$ at $`Z = 1`$ is the total exit molar flow in units of $`\varepsilon A\, v_0\, c_0`$ ($`\bar P = 1`$). V2 gives $`y`$ densely across both transitions, as fixed-time entries (`v2-y-tau*`) and as crossing times at fixed levels (`v2-tau-y*`). It gives $`\bar v`$ and $`\bar T`$ only on the plateaus (`v2-v-tau250`, `v2-v-tau1500`, `v2-v-tau2500`, `v2-v-tau6000`; `v2-T-tau1500`, `v2-T-tau2500`) and at one crossing per front (`v2-tau-T1.100-first`, `-second`; `v2-tau-v1.060-first`; `v2-tau-v1.125-second`). At $`\tau_e`$, $`g = r_f`$: `v2-v-tau6000` with $`\bar T = 1`$ and $`y = y_{feed}`$ (J1, (X2c-7)). $`g`$ is taken on up to five regions, with two windows $`W_1`$ and $`W_2`$ around the transitions (J3, J4):
- before $`W_1`$: $`g_0`$, from `v2-v-tau250` with $`\bar T = 1`$;
- in $`W_1`$: between the lower end of $`g_0`$ and the upper end of $`g_p`$ (J3);
- between $`W_1`$ and $`W_2`$: $`g_p`$, from the plateau entries. The $`v/v_0`$ and $`T/T_0`$ entries at the same $`\tau`$ form a pair, and each pair gives an interval of $`g`$ (Sec. 5.3). The pairs at $`\tau`$ = 1500 and 2500 give two intervals, and $`g_p`$ is their hull, from the smaller lower end to the larger upper end (test list, default D9);
- in $`W_2`$: between the lower end of $`g_p`$ and $`r_f`$ (J3, with $`g(\tau_e) = r_f`$);
- after $`W_2`$, only if $`W_2`$ ends before $`\tau_e`$: $`r_f`$. This needs J6 (test list, default D8). As drafted, $`W_2`$ ends at $`\tau_e`$ and this region is empty.

Each window must contain the $`T/T_0`$ and $`v/v_0`$ crossing intervals of its front, $`\tau \pm`$ atol, from their lower to their upper ends; the run refuses a config in which one does not. The window ends are config values (test list, defaults D3 and D8).

### 5.3 Bounds between the entries

Under J3, $`y(1,\tau)`$ and $`g(\tau)`$ do not decrease with time. For a fixed-time entry $`(\tau_j, y_j)`$ with tolerance $`a_j`$, and a crossing entry with level $`\ell_k`$ at $`\tau_k`$ with tolerance $`a_k`$ (the `atol` of each entry), $`y`$ then lies between two step functions:

```math
y^-(\tau) = \max\left\{0;\; y_j - a_j \text{ for } \tau_j \le \tau;\; \ell_k \text{ for } \tau_k + a_k \le \tau\right\},
\qquad
y^+(\tau) = \min\left\{y_{feed};\; y_j + a_j \text{ for } \tau_j \ge \tau;\; \ell_k \text{ for } \tau_k - a_k \ge \tau\right\}.
```

$`y \le y_{feed}`$ follows from J3 and J1. The envelopes are evaluated on the open intervals between their breakpoints. Entries that conflict only at a single breakpoint, such as a fixed-time entry and a crossing entry at the same $`\tau`$, do not conflict with J3, since a monotone curve can jump there, and they do not change the integrals. Likewise $`g^-`$ and $`g^+`$ on each region of Sec. 5.2, with each entry pair giving $`\left[(\bar v - a_v)/(\bar T + a_T),\ (\bar v + a_v)/(\bar T - a_T)\right]`$. Since all four are step functions, their integrals are exact sums, and

```math
r_f\,\tau_e - \int_0^{\tau_e}\frac{g^+ y^+}{y_{feed}}\,\mathrm d\tau \;\le\; \Theta_{V2} \;\le\; r_f\,\tau_e - \int_0^{\tau_e}\frac{g^- y^-}{y_{feed}}\,\mathrm d\tau. \qquad\text{(X2c-9)}
```

$`r_f`$ is one quantity, the final exit velocity (X2c-7), and it enters (X2c-9) both directly and as the upper end of $`g`$ in $`W_2`$. (X2c-9) is therefore evaluated at each end of the interval of `v2-v-tau6000`. The interval of $`\Theta_{V2}`$ is the hull of the two results, from the smaller lower end to the larger upper end. This is conservative: every entry sits at the end of its tolerance at once. If J3 cannot hold for the entries as read, for example if a later entry's upper end lies below an earlier entry's lower end, the envelopes cross on an interval; the run refuses such data and names the entries.

## 6. Assumptions

The identity (X2c-4) and the final state (Sec. 4, with X2b Secs. 3–4) follow from verified items. The comparison with V2 needs five assumptions that no verified item proves, and a sixth only under the alternative of the test list's default D8:
- **J1, complete breakthrough (approximate).** At $`\tau_e`$ the column is at the final state of Sec. 4 to within a residual that is small next to the width of the $`\Theta_{V2}`$ interval: its inventory is $`\Theta_f`$, and the exit state is $`y = y_{feed}`$, $`\bar T = 1`$, with exit flow $`r_f`$. J1 contains X2b's SS1, that the exit state at $`\tau`$ = 6000 is that of the steady state (X2b derivation, Sec. 5), and adds the inventory of the whole column. In the continuous model the approach to the steady state is asymptotic, so J1 cannot hold exactly. The residual $`\delta_I`$ enters $`E^*`$ (Sec. 5.1). Sec. 9.5 ("complete only after the heat front exits the column") supports J1 but does not prove it. X2b Secs. 3–4 determine the steady state uniquely, each of its quantities in turn; that the run approaches it is assumed. V2 has no $`y`$ or $`T/T_0`$ entry at $`\tau_e`$; the last $`y`$ entry, `v2-y-tau4200`, lies below $`y_{feed}`$ as a point value, by less than its tolerance.
- **J2, the inflow.** $`E`$ in (X2c-8) is not bounded by any verified item. It is reported as the break-even value each reading needs (Sec. 7).
- **J3, monotone exit.** $`y(1,\tau)`$ and $`g(\tau) = \bar v/\bar T`$ at $`Z = 1`$ do not decrease with time on $`[0, \tau_e]`$: no roll-up of $`y`$ above $`y_{feed}`$, and no overshoot of the total exit molar flow above $`r_f`$. The exit velocity $`\bar v`$ itself is not assumed monotone, and is not: V2 shows it above its final value on the plateau.
- **J4, regions of $`g`$.** Before $`W_1`$, the exit $`\bar T`$ is 1, the initial temperature of U3, which the bed ahead of the CO2 front is taken to keep, and the exit $`\bar v`$ lies within the interval of `v2-v-tau250`. Between $`W_1`$ and $`W_2`$, $`g`$ lies within $`g_p`$, the hull of the intervals of the plateau pairs; $`g`$ is not taken to be constant there. The data support the windows only through the crossing entries they contain.
- **J5, discretised results.** The V2 curves come from the paper's discretised model (WENO, $`N`$ = 2000, Sec. 9.5; `ode23s`, tolerances not stated, Sec. 9.4). The identity and the final state carry over if (i) the face values at 0.5 satisfy the inflow identity of Sec. 3.2, which requires the same face $`\bar P/\bar T`$ in the dispersion and convection terms (U4, unresolved), as X2d's B4; (ii) the plotted exit values are those of the outflow at face $`N+0.5`$, as the SI Table 2 outlet rows give for $`y`$ and $`\bar T`$, and Eq. (35) for $`\bar v`$; (iii) the time integration keeps the discrete CO2 balance to well within the tolerances of the V2 entries; and (iv) the discretised Eqs. (20)–(23) with the SI Table 2 rows have the counterpart of the final state of Sec. 4 as their steady state: $`y = y_{feed}`$, $`\bar T = 1`$ and $`x = x^*`$ in every cell, with $`\bar P\bar v/\bar T`$ equal at every face. Eq. (30) returns a constant field unchanged at the faces, since both candidate stencils do and the weights are normalised. How the face products are formed is U4, so (iv) is assumed, not shown. Part (iv) contains X2b's SS2, that the discrete steady state is close to the continuous one (X2b derivation, Sec. 5); its pressure part, that the discrete final inlet pressure agrees with (X2b-1), X2c needs only under option (b) of the test list's question 3.
- **J6, steady exit flow before $`\tau_e`$ (used only under the alternative of default D8).** From the end of $`W_2`$ to $`\tau_e`$, $`g = r_f`$. This is stronger than J1, which puts the final state only at $`\tau_e`$, and no entry supports it: V2 gives no $`\bar v`$ or $`\bar T`$ between the second front and $`\tau_e`$.

## 7. What X2c reports

For each reading of the basis (test list, default D1) and each of the two rounding corners of $`\varepsilon`$ (test list, default D5; the corners of X2b's `rounding_corners`, which here differ in $`\varepsilon`$ only):
- $`\Theta_P(P_H)`$, and $`\Theta_P(r_f P_H)`$ at each end of $`r_f`$, which give the interval of $`\Theta_f`$ from (X2c-6) at that end;
- the interval of $`\Theta_{V2}`$ from (X2c-9) at each end of $`r_f`$, and their hull, which are the same for every reading;
- the break-even excess $`E^* = \Theta_f - \Theta_{V2}`$: at each end $`r_k`$ of $`r_f`$, the interval $`\left[\Theta_P(P_H) - \Theta_{V2}^{hi}(r_k),\ \Theta_P(r_k P_H) - \Theta_{V2}^{lo}(r_k)\right]`$, so that one value of $`r_f`$ is used on both sides; then the hull of the two; and $`E^*/\tau_e`$;
- the envelopes $`y^\pm`$ and $`g^\pm`$, for plotting against Figure 4a.

X2c does not report (X2b-1) or its comparison with `v2-v-tau6000`; that is X2b's result, in X2b's run directory.

$`E^*`$ is the inflow excess $`E`$ plus the residual $`\delta_I`$ of the unfinished approach (Sec. 5.1).

**Reading of the result.** Under J1 and J3–J5 (and J6 if chosen), a reading closes the CO2 balance exactly when $`E + \delta_I`$ lies in its $`E^*`$. A reading whose $`E^*`$ contains 0 is consistent with V2 even at an inflow equal to its final value throughout. A reading whose $`E^*`$ excludes 0 needs the inflow to depart from its final value, on average over $`[0, \tau_e]`$, by at least the smaller end of $`|E^*|/\tau_e`$, in the sign of $`E^*`$, or J1's residual to be of that size. Over a transient shorter than $`\tau_e`$ the departure needed is larger. Whether the inflow can do so is outside this derivation: $`E`$ depends on the velocity profile through Eq. (6) and on the inlet temperature through Eq. (10). Any estimate of it from a simulation is model output and must be labelled as such. The result holds at the stated $`\varepsilon`$ with its rounding (Sec. 1).
