# X2e and X2f: equilibrium theory of the adiabatic breakthrough, and the constant-pattern LDF front width

Status: draft, 2026-12-03, for verification. Analyses X2e and X2f of `docs/plans/haghpanah2013-reproduction.md` (Sec. 2, A5; decision 6). X2e bears on hypotheses H4 ($`\Delta H_i`$) and H1 (capacity) and is to serve as a tier-2 test of this package's model; X2f is a scaling check of H2 (LDF coefficient), whose width H7 also affects.

Every equation, parameter and condition below is an item of `docs/specs/haghpanah2013.md` marked verified, or a result of the verified X2b and X2c derivations (`docs/derivations/haghpanah2013-x2b-exit-velocity.md`, `docs/derivations/haghpanah2013-x2c-front-time.md`), cited by section and equation number. No physical formulation is taken from outside the spec. The constructions of equilibrium theory used here (the jump condition at a moving discontinuity, self-similar waves, the coherence condition, the constant-pattern profile) are not quoted from the literature: each is derived from the spec's balances, so that every step can be checked. The one exception is the characteristic inequalities of Sec. 4.9 (a), a general result that is quoted, not derived, and listed in Sec. 2 as a source outside the spec. Where a step needs a criterion that the balances do not supply (how a non-conservative term jumps, which of several solutions applies, how a sharp front of the limit is compared with a dispersed curve, how the pressure drop is treated, how a rival capacity basis acts on the energy balance), it is listed as an open question with options and a recommendation (Sec. 10), not chosen. No results are given: the analysis computes them, and they are read from its run directory. Numbers marked "hand estimate" are rough arithmetic from spec values, for orientation only. Symbols shared with X2a–X2c are those of X2b Sec. 8; the new ones are listed in Sec. 12.

## 1. The questions, and what the answers can show

### 1.1 X2e

The breakthrough of spec Sec. 7.1 shows two transitions at the column exit (V2; V3, V4): the CO2 front, after which the exit is hot and below the feed composition (the plateau entries `v2-T-tau1500`, `v2-y-tau1500` and their pairs at 2500), and the second transition, "corresponding to the elution of the heat front" (V4). X2e takes the limit of the paper's balances, Eqs. (1)–(4), in which the mass-transfer resistance and every dispersive term vanish (Sec. 4.1). In that limit the column holds constant states separated by waves, and the states and the wave speeds follow from the balances and the isotherm alone (Sec. 4.8). X2e predicts:
- the plateau state between the two transitions: composition, temperature and molar flux;
- the molar flux, and hence the exit velocity, ahead of the CO2 front;
- the speeds of the two waves, and hence their arrival times at the exit, in $`\tau`$.

What this can and cannot show:
- **Calibration only.** V2 is in the plan's "already seen" set (plan Sec. 1). Agreement is a calibration fit. A reading of $`\Delta H_i`$ or of the capacity basis can be excluded, never confirmed.
- **Groups.** The predictions depend on the inputs only through the capacity group $`\Upsilon`$ (which contains $`\varepsilon`$, $`\rho_s`$ and the basis factor $`\chi`$ of X2c), the heat-capacity ratios $`\Gamma_s`$ and $`\Gamma_a`$, the reduced heats of adsorption $`\Lambda_i`$, the isotherm, and the feed state (Sec. 7). They do not depend on the LDF coefficient (Eq. 40, H2), on $`Pe`$ or $`K_z`$, on the wall, or, in $`\tau`$, on $`v_{feed}`$ and $`L`$. X2e is therefore independent of H2, and of H3 except through the pressure correction of Sec. 4.12.
- **A limit, not the paper's run.** The paper's curves come from a model with LDF resistance and dispersion (WENO, $`N`$ = 2000). A sharp front of the limit is compared with a dispersed curve only through a rule that the balances do not supply (question 5).
- **Isobaric.** With Darcy's law kept, the limit has no closed form, because $`\beta`$ introduces a length scale (Sec. 4.12). The plan's limit removes only mass-transfer resistance and dispersion; removing the pressure drop as well is a further step (question 1).
- **Heat of adsorption.** The spec's $`\Delta H_i`$ (M1, D002) depends on the local temperature, which makes the energy balance non-conservative. Across a sharp front its jump is then not fixed by the limit alone (Sec. 4.7, question 2).
- **Wave structure not assumed.** Whether each transition is a sharp front (shock) or a spreading wave (simple wave, fan) follows from the conditions of Sec. 4.9, part of which the balances do not supply (question 4). The derivation gives the equations for each structure of each wave, including a plateau without CO2 behind a leading thermal wave (Sec. 4.8).
- **Conditional.** Assumptions EA1–EA7 (Sec. 6).

### 1.2 X2f

X2f asks how wide the CO2 front is when the LDF resistance of Eq. (3) is kept and dispersion is not: the constant-pattern profile of the LDF model between the end states of an X2e shock (Sec. 5). Its width in $`\tau`$ scales exactly as $`1/\nu`$ when every $`\alpha_i`$ is multiplied by one factor $`\nu`$, which is how each reading of H2 acts (Sec. 5.3).
- **Scaling check only.** By plan decision 6, X2f is never used to identify H2. It shows whether the width of the V2 front is of the order that the stated coefficient gives, or of the order that a reading of H2 gives.
- **Approximate.** The breakthrough has dispersion ($`Pe`$, Eq. 42) and conduction ($`K_z`$); the profile may not have reached its constant pattern by $`Z = 1`$; and the end states depend on the readings of H1 and H4. X2f neglects dispersion and conduction; question 6 asks whether to estimate the dispersive width separately.
- **H7.** Numerical dispersion widens a front in the same way. X2f is compared with V2 (WENO, $`N`$ = 2000) only, never with V9 (UDS, $`N`$ = 200), whose width is what H7 concerns.

## 2. Spec items used

| Item | Use |
|---|---|
| Eq. (1), written for CO2 (5.1 note); Eq. (2); conservative forms as in X2c Sec. 3.4 and X2b Sec. 6 | Sec. 3.2 |
| Eq. (3); Sec. 6.4 ($`x_i = q_i/q_{s,0}`$, $`x_i^* = q_i^*/q_{s,0}`$) | Secs. 3.2, 4.1, 5.1 |
| Eq. (4) and its notes (5.4); SI Table 1: $`\psi`$, $`\Omega_1`$–$`\Omega_4`$, $`\sigma_i`$, $`Pe`$, $`Pe_h`$; A1 ($`\psi`$ with $`P_0`$) | Sec. 3.3 |
| Eq. (5); SI Table 1: $`\Pi_2`$, $`\Pi_3`$; the 7.1 row $`h_{in} = h_{out} = 0`$; Assumption 12; X2b Sec. 3.6 | Sec. 3.4 |
| Eqs. (37)–(39); Table 2 (all twelve rows, including the signs of $`\Delta U_{b,i}`$, $`\Delta U_{d,CO_2}`$ and $`d_{0,N_2} = q_{sd,N_2} = 0`$); note to Eq. (37) ($`c_i = y_i P/(RT)`$, Assumption 2) | Secs. 3.1, 4.5 |
| E1 (a): $`q`$ per unit particle volume; the basis factor $`\chi`$ of X2c Sec. 4 for the rival readings | Sec. 3.1 |
| M1 and its resolution: $`\Delta H_i = \Delta U_{b,i} - RT`$ at the local $`T`$ (D002) | Secs. 3.1, 4.7 |
| Eqs. (8), (10) with (A.10), (A.12) and U1; Eqs. (9), (11), (13), (14); X2c Sec. 3.2 (inflow identity) | Sec. 4.2 |
| Assumption 13 and the 7.1 initial rows with U3; 7.1 feed rows ($`y_{CO_2,feed}`$ = 0.15, $`T_{feed}`$); Sec. 8.4 ($`y_{N_2,feed}`$) | Sec. 4.2 |
| Assumptions 1, 2, 3, 5, 6, 8 (plug flow, ideal gas, LDF, one temperature for gas and solid, one-dimensional, uniform bed) | Secs. 3, 4 |
| Eq. (6); Eq. (7); Assumptions 4 and 9; X2b Sec. 4.1 ($`\beta`$), (X2b-1), X2b Sec. 6 (exit-velocity identity) | Secs. 4.11, 4.12 |
| Eq. (40) with U2 (a); Eq. (41); Eq. (42) and its note; Sec. 8.4 ($`d_p = 2r_p`$) | Secs. 5.1, 5.3, 5.4 |
| Table 3: $`\varepsilon`$, $`\varepsilon_p`$, $`r_p`$, $`\tau'`$, $`\rho_s`$, $`C_{p,g}`$, $`C_{p,a}`$, $`C_{p,s}`$, $`\mu`$, $`D_m`$, $`K_z`$, $`R`$, $`v_{feed}`$, $`T_{feed}`$, $`P_H`$, and the rules $`P_0 = P_H`$, $`T_0 = T_{feed}`$, $`v_0 = v_{feed}`$, $`q_{s,0} = q_{sb,N_2}`$ | throughout |
| X2c Sec. 3.4 and (X2c-4), (X2c-5): the CO2 balance of the breakthrough and $`\Theta_P(P_H)`$ | Sec. 4.11 |
| V2 (Figure 4a–c; WENO, $`N`$ = 2000); V3; V4; A3 (the time axis is $`\tau`$); Sec. 9.5 | Sec. 8 |
| V9 (Figure 4b, c; UDS, $`N`$ = 200) | Sec. 5.4: not used, and why |
| Sec. 9.1–9.2 (discretised balances, WENO); U4 | EA6, CP5 |

Three sources that are not spec items are cited, the first two only as a formula for a rival reading or as an order of size, the third as a candidate criterion:
- the conformance table, `docs/conformance/haghpanah2013-mocca.md`, row 'Heat of adsorption' (signed 30/11/26), which states Mocca's built-in $`\Delta H_i`$ as a formula. X2e evaluates that formula as one of the H4 readings (question 3). No Mocca code is used.
- deviation D003 (`docs/deviations.md`), for the size of the numerical dispersion of an upwind scheme (Sec. 5.4).
- the admissibility theory of hyperbolic conservation laws, for the characteristic inequalities of Sec. 4.9 (a). They are a general result, quoted here without a cited source and not derived from the spec's balances, so they are not a spec item. Question 4 (a) states what choosing them as the criterion would need.

## 3. The balances in conservative form

### 3.1 Groups and variables

The derivation uses the following names; the spec gives these quantities none.
- $`m_i = \psi\,x_i`$, the adsorbed amount of component $`i`$ per unit void volume in units of $`c_0 = P_0/(RT_0)`$, and $`m = \sum_i m_i`$. With $`\psi = \frac{RT_0\,q_{s,0}}{P_0}\frac{1-\varepsilon}{\varepsilon}`$ (SI Table 1, A1) and $`x_i = q_i/q_{s,0}`$ (Sec. 6.4), $`m_i = \frac{1-\varepsilon}{\varepsilon}\,\frac{q_i}{c_0}`$, so $`q_{s,0}`$ cancels, as in X2c Sec. 3.4.
- At equilibrium, $`m_i^* = \psi\,x_i^* = \Upsilon\,\hat q_i^*`$ with

```math
\Upsilon = \frac{1-\varepsilon}{\varepsilon}\,\frac{\chi\,\rho_s}{c_0},
```

  where $`\hat q_i^*`$ is Eq. (37) with Eqs. (38), (39) and the Table 2 values per kg, at $`c_i = c_0\,y_i\bar P/\bar T`$ and $`T = T_0\bar T`$, and $`\chi = 1`$ under E1 (a) (X2c Sec. 4). $`m_i^*`$ is a function of $`y = y_{CO_2}`$, $`\bar T`$ and $`\bar P`$, competitive through the sums of Eq. (37).
- $`G = \bar P\bar v/\bar T`$, the local dimensionless molar flux. X2b's $`G`$ is its uniform value at steady state.
- The heat-capacity ratios and the reduced heats of adsorption:

```math
\Gamma_s = \frac{1-\varepsilon}{\varepsilon}\,\frac{\rho_s\,C_{p,s}}{c_0\,C_{p,g}}, \qquad
\Gamma_a = \frac{C_{p,a}}{C_{p,g}}, \qquad
\Lambda_i = \frac{-\Delta H_i}{C_{p,g}\,T_0}.
```

  Under D002 (M1), $`-\Delta H_i = -\Delta U_{b,i} + R T_0\bar T`$, so $`\Lambda_i = \Lambda_i^0 + (R/C_{p,g})\,\bar T`$ with $`\Lambda_i^0 = -\Delta U_{b,i}/(C_{p,g}T_0)`$. Under the constant readings of question 3, $`\Lambda_i`$ is a constant.

Hand estimate at the stated inputs: $`\Gamma_s`$ is about 1.7e3; $`\Gamma_a = 1`$ exactly, since $`C_{p,a} = C_{p,g}`$ (Table 3); $`R/C_{p,g}`$ is about 0.27; $`\Lambda^0_{CO_2}`$ is about 4.0.

### 3.2 Mass balances

Eq. (1) multiplied by $`\bar P/\bar T`$ is the conservative form of X2c Sec. 3.4; Eq. (2) divided by $`\bar T`$ is that of X2b Sec. 6; Eq. (3) multiplied by $`\psi`$ is the LDF in $`m_i`$. With the variables of Sec. 3.1:

```math
\frac{\partial}{\partial\tau}\left(\frac{y\bar P}{\bar T} + m_1\right) + \frac{\partial}{\partial Z}\left(y\,G\right) = \frac{1}{Pe}\frac{\partial}{\partial Z}\left(\frac{\bar P}{\bar T}\frac{\partial y}{\partial Z}\right), \qquad\text{(X2e-1)}
```

```math
\frac{\partial}{\partial\tau}\left(\frac{\bar P}{\bar T} + m\right) + \frac{\partial G}{\partial Z} = 0, \qquad\text{(X2e-2)}
```

```math
\frac{\partial m_i}{\partial\tau} = \alpha_i\left(m_i^* - m_i\right). \qquad\text{(X2e-3)}
```

Index 1 is CO2 and 2 is N2. The N2 balance is (X2e-2) minus (X2e-1), with $`y_{N_2} = 1 - y`$.

### 3.3 Energy balance

Let $`\mathcal D = \rho_s C_{p,s} + q_{s,0} C_{p,a}\sum_i x_i`$, the common factor of the denominators of $`\Omega_1`$–$`\Omega_4`$ and $`\sigma_i`$ (SI Table 1). Multiply Eq. (4) by $`\frac{1-\varepsilon}{\varepsilon}\,\mathcal D/(C_{p,g}\,c_0)`$, which is $`1/\Omega_2`$. Term by term, from SI Table 1 and $`\psi = (1-\varepsilon)\,q_{s,0}/(\varepsilon\,c_0)`$:
- the factor itself is $`\Gamma_s + \Gamma_a\,m`$;
- $`\Omega_2`$ times it is 1;
- $`\Omega_3`$ times it is $`\Gamma_a\,\psi`$, so the term $`-\Omega_3\bar T\sum_i\partial x_i/\partial\tau`$ becomes $`-\Gamma_a\bar T\,\partial m/\partial\tau`$;
- $`\sigma_i`$ times it is $`\psi\,\Lambda_i`$, so $`\sigma_i\,\partial x_i/\partial\tau`$ becomes $`\Lambda_i\,\partial m_i/\partial\tau`$;
- $`\Omega_1`$ times it is $`\tilde\Omega_1 = K_z/(v_0\,\varepsilon L\,c_0 C_{p,g})`$, and $`\Omega_4`$ times it is $`\tilde\Omega_4 = 2h_{in}L/(r_{in}v_0\,\varepsilon\,c_0 C_{p,g})`$.

Since $`(\Gamma_s + \Gamma_a m)\,\partial\bar T/\partial\tau + \Gamma_a\bar T\,\partial m/\partial\tau = \partial[(\Gamma_s + \Gamma_a m)\bar T]/\partial\tau`$ ($`\Gamma_s`$ and $`\Gamma_a`$ are constants), and $`\bar v\bar P = G\bar T`$, Eq. (4) becomes

```math
\frac{\partial}{\partial\tau}\left[\left(\Gamma_s + \Gamma_a m\right)\bar T + \bar P\right] - \sum_i \Lambda_i\,\frac{\partial m_i}{\partial\tau} + \frac{\partial}{\partial Z}\left(G\,\bar T\right) = \tilde\Omega_1\,\frac{\partial^2\bar T}{\partial Z^2} - \tilde\Omega_4\left(\bar T - \bar T_w\right). \qquad\text{(X2e-4)}
```

The bracket is the energy per unit void volume of solid, adsorbed phase and gas, in units of $`c_0 C_{p,g} T_0`$: the gas term $`\bar P`$ is $`C_{p,g}\,cT`$ with $`cT = P/R`$ (Eq. A.8 writes it as $`(C_{p,g}/R)\,P`$). When every $`\Lambda_i`$ is constant, (X2e-4) is a conservation law for $`(\Gamma_s + \Gamma_a m)\bar T + \bar P - \sum_i\Lambda_i m_i`$. Under D002 it is not: the term $`(R/C_{p,g})\,\bar T\,\partial m/\partial\tau`$ remains a product (Sec. 4.7).

### 3.4 Wall

With $`h_{in} = h_{out} = 0`$ (7.1 row; Assumption 12), $`\tilde\Omega_4 = 0`$ and $`\Pi_2 = \Pi_3 = 0`$, so Eq. (5) and the column equations do not couple (X2b Sec. 3.6). The wall's heat capacity therefore enters neither X2e nor X2f, and no choice about it is needed.

## 4. X2e: the equilibrium limit

### 4.1 Definition

The limit (EA1) is taken in (X2e-1)–(X2e-4), with the other inputs fixed:
- (i) $`\alpha_i \to \infty`$ for each $`i`$: (X2e-3) gives $`m_i = m_i^*`$, that is $`x_i = x_i^*`$;
- (ii) $`Pe \to \infty`$: the right side of (X2e-1) vanishes;
- (iii) $`K_z \to 0`$: $`\tilde\Omega_1 \to 0`$, and $`Pe_h \to \infty`$ (SI Table 1);
- (iv) uniform pressure $`\bar P \equiv \bar P_e`$, with $`\bar P_e = 1`$ by Eq. (13). This is the limit $`\beta \to 0`$ of Eq. (6). It is not part of the plan's definition; question 1 asks whether to take it, and Sec. 4.12 gives the correction that the recommended option adds.

The gas-phase holdup ($`y\bar P/\bar T`$, $`\bar P/\bar T`$, $`\bar P`$) and the adsorbed-phase heat capacity ($`\Gamma_a`$) are kept: they are neither mass-transfer nor dispersive terms. Dropping them would be a further approximation, which is not proposed.

The limit is formal. In the paper $`\alpha_i`$, $`Pe`$ and $`K_z`$ are fixed by Eqs. (40)–(42) and Table 3; here they are treated as independent parameters. In this package's model they can be changed only as labelled departures (plan decision 9), which matters for the tier-2 test (question 7).

### 4.2 Boundary and initial conditions in the limit

- **Inlet composition.** By Eq. (8), the total CO2 flux into the bed, convective plus dispersive, carries the feed composition (X2c Sec. 3.2). With no dispersion the flux is convective only, so $`y(0^+,\tau) = y_F`$, with $`y_F = y_{CO_2,feed}`$ (7.1).
- **Inlet temperature.** By (A.12), $`K_z\,\partial_z T\vert_{z=0} = -\varepsilon v\,\rho_g C_{p,g}\,(T_{feed} - T\vert_{z=0})`$ (U1). With $`K_z \to 0`$, $`\bar T(0^+,\tau) = \bar T_{feed} = 1`$.
- **Inlet flux.** Eq. (14), $`\bar v = 1`$ at $`Z = 0`$, gives $`G(0,\tau) = G_F = \bar P_e`$.
- **Outlet.** Eqs. (9) and (11) do not constrain the limit when every wave moves towards $`Z = 1`$ (EA3): the exit is then an outflow boundary. Eq. (13) gives $`\bar P_e = 1`$.
- **Initial state** (Assumption 13, U3): $`y = 0`$, $`\bar T = 1`$, $`\bar P = 1`$, $`m_i = m_i^*`$, uniformly.

Three states recur. F, the feed state: $`y = y_F`$, $`\bar T = 1`$, $`G = G_F`$. B, the initial bed: $`y = 0`$, $`\bar T = 1`$, with $`m_{1,B} = 0`$ and $`m_{2,B} = m_2^*(0, 1)`$, and a flux $`G_B`$ to be found. M, the intermediate state between the two waves (Sec. 4.8).

### 4.3 The limit system

With $`m_i = m_i^*(y,\bar T)`$ at $`\bar P = \bar P_e`$, (X2e-1), (X2e-2) and (X2e-4) become

```math
\frac{\partial\mathcal U_k}{\partial\tau} + \frac{\partial\mathcal F_k}{\partial Z} = 0 \quad (k = 1, 2), \qquad
\frac{\partial}{\partial\tau}\left[\left(\Gamma_s + \Gamma_a m\right)\bar T\right] - \sum_i\Lambda_i\frac{\partial m_i}{\partial\tau} + \frac{\partial\left(G\bar T\right)}{\partial Z} = 0, \qquad\text{(X2e-5)}
```

```math
\mathcal U_1 = \frac{y\bar P_e}{\bar T} + m_1, \quad \mathcal F_1 = y\,G; \qquad
\mathcal U_2 = \frac{\bar P_e}{\bar T} + m, \quad \mathcal F_2 = G; \qquad
\mathcal U_3 = \left(\Gamma_s + \Gamma_a m\right)\bar T - \sum_i\Lambda_i m_i, \quad \mathcal F_3 = G\,\bar T,
```

where $`\mathcal U_3`$ and $`\mathcal F_3`$ apply when every $`\Lambda_i`$ is constant, and the energy equation is then $`\partial_\tau\mathcal U_3 + \partial_Z\mathcal F_3 = 0`$. The unknowns are $`y`$, $`\bar T`$ and $`G`$. $`G`$ has no accumulation term: it is fixed by $`k = 2`$ and $`G(0,\tau) = G_F`$.

### 4.4 Self-similarity, and homogeneity in the feed flux

**Self-similarity.** (X2e-5) has constant coefficients and contains no length or time scale; the inlet data are constant and the initial data uniform. So if $`(y, \bar T, G)(Z,\tau)`$ is a solution, so is $`(y, \bar T, G)(kZ, k\tau)`$ for every $`k > 0`$, with the same data. If the admissible solution is unique (EA2), it equals all its rescalings, so it depends on $`Z`$ and $`\tau`$ only through $`\xi = Z/\tau`$.

**Homogeneity.** $`G`$ enters every flux linearly and no accumulation. If $`(y, \bar T, G)(Z,\tau)`$ solves (X2e-5) with inlet flux $`G_F`$, then $`(y, \bar T, cG)(Z, c\tau)`$ solves it with inlet flux $`cG_F`$: every $`\partial_\tau`$ term gains the factor $`c`$, and so does every $`\partial_Z`$ term. Hence

```math
\text{the states do not depend on } G_F; \text{ every flux is proportional to } G_F; \text{ every time is proportional to } 1/G_F. \qquad\text{(X2e-6)}
```

This holds for the non-conservative energy term too, since it is a $`\partial_\tau`$ term.

### 4.5 Smooth waves: the coherence condition and the characteristic speeds

Substitute $`y = \hat y(\xi)`$, $`\bar T = \hat T(\xi)`$, $`G = \hat G(\xi)`$ into (X2e-5). With $`\partial_\tau = -(\xi/\tau)\,\mathrm d/\mathrm d\xi`$ and $`\partial_Z = (1/\tau)\,\mathrm d/\mathrm d\xi`$:

```math
\mathrm d\mathcal F_k = \xi\,\mathrm d\mathcal U_k \quad (k = 1,2), \qquad
\mathrm d\left(G\bar T\right) = \xi\,\mathrm d\mathcal U_3, \quad
\mathrm d\mathcal U_3 := \left(\Gamma_s + \Gamma_a m\right)\mathrm d\bar T + \Gamma_a\bar T\,\mathrm dm - \sum_i\Lambda_i\,\mathrm dm_i ,
```

where $`\mathrm d\mathcal U_3`$ is the differential of $`\mathcal U_3`$ when the $`\Lambda_i`$ are constant, and is defined by this expression otherwise. With $`k = 2`$, $`\mathrm dG = \xi\,\mathrm d\mathcal U_2`$. Substituting it into the other two, $`G\,\mathrm dy = \xi\,(\mathrm d\mathcal U_1 - y\,\mathrm d\mathcal U_2)`$ and $`G\,\mathrm d\bar T = \xi\,(\mathrm d\mathcal U_3 - \bar T\,\mathrm d\mathcal U_2)`$. From the definitions,

```math
\mathrm d\mathcal U_1 - y\,\mathrm d\mathcal U_2 = \frac{\bar P_e}{\bar T}\,\mathrm dy + (1-y)\,\mathrm dm_1 - y\,\mathrm dm_2 ,
\qquad
\mathrm d\mathcal U_3 - \bar T\,\mathrm d\mathcal U_2 = \left(\Gamma_s + \Gamma_a m + \frac{\bar P_e}{\bar T}\right)\mathrm d\bar T - \sum_i e_i\,\mathrm dm_i ,
```

with $`e_i = \Lambda_i - (\Gamma_a - 1)\bar T`$. The gas terms in $`\mathrm d\bar T`$ cancel in the first. Writing $`\mathrm dm_i = m_{i,y}\,\mathrm dy + m_{i,T}\,\mathrm d\bar T`$ (partial derivatives of $`m_i^*`$ at constant $`\bar P_e`$):

```math
\mathcal C\begin{pmatrix}\mathrm dy\\ \mathrm d\bar T\end{pmatrix} = \frac{G}{\xi}\begin{pmatrix}\mathrm dy\\ \mathrm d\bar T\end{pmatrix},
\qquad
\mathcal C = \begin{pmatrix}
\dfrac{\bar P_e}{\bar T} + (1-y)\,m_{1,y} - y\,m_{2,y} & (1-y)\,m_{1,T} - y\,m_{2,T}\\[1ex]
-\sum_i e_i\,m_{i,y} & \Gamma_s + \Gamma_a m + \dfrac{\bar P_e}{\bar T} - \sum_i e_i\,m_{i,T}
\end{pmatrix}. \qquad\text{(X2e-7)}
```

A smooth wave therefore exists only where $`y`$ and $`\bar T`$ change together along an eigenvector of $`\mathcal C`$: both travel at the same $`\xi`$, which is the coherence condition. With eigenvalues $`\kappa_1 > \kappa_2`$ of $`\mathcal C`$, the characteristic speeds are

```math
\xi_k = \frac{G}{\kappa_k}, \qquad k = 1 \text{ (slow)},\ 2 \text{ (fast)}. \qquad\text{(X2e-8)}
```

$`\mathcal C`$ depends on $`y`$ and $`\bar T`$ only, not on $`G`$. Under the stated inputs $`\Gamma_a = 1`$, so $`e_i = \Lambda_i`$.

**A simple wave** (fan) of family $`k`$ follows an integral curve of the right eigenvector of $`\mathcal C`$ for $`\kappa_k`$ through the state space of $`(y, \bar T)`$. Along it $`\mathrm dG = \xi_k\,\mathrm d\mathcal U_2 = (G/\kappa_k)\,\mathrm d\mathcal U_2`$, so

```math
\frac{\mathrm dG}{G} = \frac{\mathrm d\mathcal U_2}{\kappa_k}. \qquad\text{(X2e-9)}
```

Each point of the curve occupies the single ray $`Z/\tau = \xi_k`$, so a fan exists only if $`\xi_k`$ increases monotonically from its upstream end (nearer the inlet) to its downstream end.

**At the initial state B** ($`y = 0`$), $`m_1^* \equiv 0`$ for every $`\bar T`$, so $`m_{1,T} = 0`$ and $`\mathcal C_{12} = 0`$. The eigenvalues are $`\mathcal C_{11} = \bar P_e + m_{1,y}`$, the CO2 isotherm slope at infinite dilution, and $`\mathcal C_{22}`$, with eigenvector $`(0, 1)`$: a pure temperature change at $`y = 0`$. Hand estimate at the stated inputs under D002: $`\mathcal C_{11}`$ is about 1.3e4 and $`\mathcal C_{22}`$ about 1.9e3. At B, then, the fast family is the pure thermal one, while the faster of the two transitions observed at the exit is the CO2 front. Which family each transition belongs to is therefore decided by the computed states (Sec. 4.9), not assumed.

**On the line $`y = 0`$.** The argument at B holds at every $`\bar T`$: on $`y = 0`$, $`m_1^* \equiv 0`$, so $`\mathcal C_{12} = 0`$ and $`(0, 1)`$ is an eigenvector of $`\mathcal C`$ with eigenvalue $`\mathcal C_{22}`$. On a stretch of the line where $`\mathcal C_{22} < \mathcal C_{11}`$, which includes B by the hand estimate above, that eigenvector belongs to family 2, so the line itself is the family-2 integral curve through B there. A fan of family 2 that ends at B therefore lies on $`y = 0`$: it is a pure thermal fan, and carries no CO2. Where $`\mathcal C_{11}`$ and $`\mathcal C_{22}`$ cross on the line, EA3 fails and the run refuses a candidate that passes there.

### 4.6 Shocks: the jump conditions

Let a discontinuity sit at $`Z_s(\tau)`$, moving at $`s = \mathrm dZ_s/\mathrm d\tau`$, with state L upstream ($`Z < Z_s`$) and R downstream, each constant near it. Integrate a conservation law $`\partial_\tau\mathcal U + \partial_Z\mathcal F = 0`$ over a fixed interval $`[a, b]`$ that contains $`Z_s`$ and no other discontinuity: $`\int_a^b\mathcal U\,\mathrm dZ = \mathcal U_L(Z_s - a) + \mathcal U_R(b - Z_s)`$, whose rate of change is $`s(\mathcal U_L - \mathcal U_R)`$, and this equals $`\mathcal F_L - \mathcal F_R`$. Hence, with $`\Delta(\cdot) = (\cdot)_R - (\cdot)_L`$,

```math
s\,\Delta\mathcal U_k = \Delta\mathcal F_k, \qquad k = 1, 2, \text{ and } k = 3 \text{ when every } \Lambda_i \text{ is constant}. \qquad\text{(X2e-10)}
```

From $`k = 2`$, $`G_R = G_L + s\,\Delta\mathcal U_2`$. Substituting into $`k = 1`$ and $`k = 3`$:

```math
G_L\,\Delta y = s\left(\Delta\mathcal U_1 - y_R\,\Delta\mathcal U_2\right), \qquad
G_L\,\Delta\bar T = s\left(\Delta\mathcal U_3 - \bar T_R\,\Delta\mathcal U_2\right). \qquad\text{(X2e-11)}
```

Both give the same $`s/G_L`$: the coherence condition of a shock.

### 4.7 The energy jump when $`\Lambda_i`$ depends on temperature

Under D002, $`\Lambda_i = \Lambda_i^0 + (R/C_{p,g})\bar T`$, and the energy equation of (X2e-5) reads

```math
\frac{\partial}{\partial\tau}\left[\left(\Gamma_s + \Gamma_a m\right)\bar T - \sum_i\Lambda_i^0 m_i\right] + \frac{\partial\left(G\bar T\right)}{\partial Z} = \frac{R}{C_{p,g}}\,\bar T\,\frac{\partial m}{\partial\tau}.
```

Write $`\mathcal U_3'`$ for the bracket. Across a shock both $`\bar T`$ and $`m`$ jump, and the box integral of Sec. 4.6 needs $`\int\bar T\,\mathrm dm`$ across the discontinuity, which the limit system does not determine. It is determined by a profile of the full model that the shock is the limit of. Through a profile that moves at $`s`$, $`\partial_\tau m = -s\,\mathrm dm/\mathrm d\zeta`$ with $`\zeta = Z - s\tau`$, so the right side contributes $`-s\,(R/C_{p,g})\int_L^R\bar T\,\mathrm dm`$ to the box balance. If $`m`$ is monotone through the profile and $`\bar T`$ is continuous (EA7), the mean value theorem for Stieltjes integrals gives $`\int_L^R\bar T\,\mathrm dm = \bar T_*\,\Delta m`$, with $`\bar T_*`$ between the least and the greatest $`\bar T`$ on the profile, and between $`\bar T_L`$ and $`\bar T_R`$ if $`\bar T`$ is monotone too. The energy jump is then

```math
s\left(\Delta\mathcal U_3' - \frac{R}{C_{p,g}}\,\bar T_*\,\Delta m\right) = \Delta\left(G\bar T\right), \qquad\text{(X2e-12)}
```

and (X2e-11) holds with $`\Delta\mathcal U_3`$ replaced by $`\Delta\mathcal U_3' - (R/C_{p,g})\bar T_*\Delta m`$. Which $`\bar T_*`$ applies is question 2; X2f's profile gives one value (Sec. 5.5). Each shock has its own profile and so its own $`\bar T_*`$: $`\bar T_{*,1}`$ for the slow shock and $`\bar T_{*,2}`$ for the fast one (Sec. 4.8), independent of each other. Fans are not affected: (X2e-7) uses $`\Lambda_i`$ at the local $`\bar T`$, so $`\bar T_*`$ is needed only for a wave that is a shock.

Hand estimate: with $`R/C_{p,g}`$ about 0.27 and $`\Lambda_{CO_2}`$ about 4.3 ($`\Lambda^0_{CO_2}`$ about 4.0 plus $`R/C_{p,g}`$), a temperature jump of about 0.2 across a front, the size of the plateau rise, changes the heat per mole of CO2 adsorbed by about 0.27 × 0.2 / 4.3, about 1.3 %. $`\bar T_*`$ can lie anywhere in the jump, so between the options of question 2 the D002 term of the jump can differ by up to that 1.3 % of the CO2 heat, and the plateau temperature by an amount of order 1e-3 in $`\bar T_M`$.

### 4.8 The Riemann problem of the breakthrough

The limit problem has the feed state F at the inlet and the initial state B ahead. A self-similar solution of a system with two families consists of two waves, the slow one (family 1) adjacent to the inlet and the fast one (family 2) adjacent to B, with one intermediate constant state M between them (EA4):

```math
\text{F} \;\xrightarrow{\ \text{slow wave}\ }\; \text{M} \;\xrightarrow{\ \text{fast wave}\ }\; \text{B}.
```

**Fast wave, M to B, as a shock.** (X2e-10) with L = M, R = B, and $`\mathcal U_{1,B} = \mathcal F_{1,B} = 0`$ ($`y_B = 0`$, $`m_{1,B} = 0`$):

```math
s_2 = \frac{y_M\,G_M}{\mathcal U_{1,M}}, \qquad
G_B = G_M + s_2\left(\mathcal U_{2,B} - \mathcal U_{2,M}\right), \qquad\text{(X2e-13a, b)}
```

and the second relation of (X2e-11), with $`\bar T_B = 1`$ and $`s_2/G_M = y_M/\mathcal U_{1,M}`$, both sides divided by $`y_M > 0`$:

```math
\frac{\mathcal U_{1,M}}{y_M}\left(1 - \bar T_M\right) = \left(\mathcal U_{3,B} - \mathcal U_{3,M}\right) - \left(\mathcal U_{2,B} - \mathcal U_{2,M}\right), \qquad
\frac{\mathcal U_{1,M}}{y_M} = \frac{\bar P_e}{\bar T_M} + \frac{m_{1,M}^*}{y_M}. \qquad\text{(X2e-13c)}
```

$`G`$ has cancelled. $`s_2 = G_M/(\mathcal U_{1,M}/y_M)`$ is the CO2 flux on the plateau divided by the CO2 the plateau holds, gas and adsorbed. The division by $`y_M`$ matters: before it, both sides vanish on the whole line $`y_M = 0`$, where $`m_1^* \equiv 0`$, so the undivided relation has a spurious root wherever the other relation of the pair crosses that line. After it, the quotient $`\mathcal U_{1,M}/y_M`$ has a finite limit as $`y_M \to 0`$: each CO2 term of Eq. (37) is proportional to $`c_{CO_2}`$, so $`m_1^*/y`$ is evaluated with $`y`$ cancelled, and tends to the Henry slope. Under D002, $`\mathcal U_{3,B} - \mathcal U_{3,M}`$ is replaced as in (X2e-12), by $`\mathcal U_{3,B}' - \mathcal U_{3,M}' - (R/C_{p,g})\,\bar T_{*,2}\,(m_B - m_M)`$, with $`\bar T_{*,2}`$ the mean temperature of this shock's own profile.

**Fast wave, M to B, as a fan.** M lies on the family-2 integral curve through B, and $`G_B/G_M`$ follows from integrating (X2e-9) along it. By Sec. 4.5 that curve is the line $`y = 0`$ wherever $`\mathcal C_{22} < \mathcal C_{11}`$ on it, so a fast fan has $`y_M = 0`$: it is the fan form of the thermal-leading structure below. A fast fan with $`y_M > 0`$, a spreading CO2 front, does not end at B. At the exit the fan passes from $`\tau = 1/\xi_2(\text{B})`$ to $`1/\xi_2(\text{M})`$ (Sec. 4.10).

**Thermal-leading structure, $`y_M = 0`$.** The line $`y = 0`$ is also the pure thermal branch through B of the jump conditions: with $`y_M = y_B = 0`$, the CO2 relation of (X2e-10) holds trivially, and a shock from M to B is a pure temperature jump, the bed ahead heated before any CO2 arrives. Its speed and the flux ahead follow from (X2e-10) for $`k = 2`$ and the energy relation of (X2e-11), with L = M, R = B, $`\bar T_B = 1`$:

```math
G_M\left(1 - \bar T_M\right) = s_2\left[\left(\mathcal U_{3,B} - \mathcal U_{3,M}\right) - \left(\mathcal U_{2,B} - \mathcal U_{2,M}\right)\right], \qquad
G_B = G_M + s_2\left(\mathcal U_{2,B} - \mathcal U_{2,M}\right), \qquad y_M = 0, \qquad\text{(X2e-13d, e)}
```

with the same replacement under D002, since $`m`$ changes across it through $`m_2^*`$. In this structure the slow wave carries all the CO2, from $`y_F`$ to $`y_M = 0`$, and the plateau holds none. It is a candidate like the others, admitted or rejected under Sec. 4.9; at the stated inputs it is expected to fail ordering, since a weak thermal wave moves near $`\xi_2(\text{B})`$, about $`G_B/1.9\text{e}3`$ (Sec. 4.5), while the slow CO2 shock of this structure moves at $`1/\Theta_P(P_H)`$ (below), about 1/1.1e3 (X2c test list, hand estimates); both are hand estimates, and the run decides.

**Slow wave, F to M, as a shock.** (X2e-11) with L = F, R = M, the two relations divided into each other:

```math
\left(y_M - y_F\right)\left(\Delta\mathcal U_3 - \bar T_M\,\Delta\mathcal U_2\right) = \left(\bar T_M - 1\right)\left(\Delta\mathcal U_1 - y_M\,\Delta\mathcal U_2\right), \qquad \Delta = (\cdot)_M - (\cdot)_F, \qquad\text{(X2e-14a)}
```

```math
s_1 = \frac{G_F\left(y_M - y_F\right)}{\Delta\mathcal U_1 - y_M\,\Delta\mathcal U_2}, \qquad
G_M = G_F + s_1\,\Delta\mathcal U_2 . \qquad\text{(X2e-14b, c)}
```

(If $`y_M = y_F`$, $`s_1`$ follows from the temperature relation of (X2e-11) instead.) Under D002, $`\Delta\mathcal U_3`$ in (X2e-14a) is replaced by $`\Delta\mathcal U_3' - (R/C_{p,g})\,\bar T_{*,1}\,\Delta m`$, with $`\Delta = (\cdot)_M - (\cdot)_F`$ and $`\bar T_{*,1}`$ the mean temperature of the slow shock's own profile, independent of $`\bar T_{*,2}`$. In the thermal-leading structure, $`y_M = 0`$ makes (X2e-14a) one equation in $`\bar T_M`$, and (X2e-14b) becomes $`s_1 = y_F G_F/\mathcal U_{1,F}`$, the stoichiometric speed $`1/\Theta_P(P_H)`$ of X2c at $`G_F = 1`$.

**Slow wave, F to M, as a fan.** M lies on the integral curve of family 1 through F (Sec. 4.5), and $`G_M`$ follows from integrating (X2e-9) along it from $`G_F`$. This replaces (X2e-14a, c). In the thermal-leading structure, M is the point where that curve reaches $`y = 0`$.

**The plateau.** For $`y_M > 0`$, $`(y_M, \bar T_M)`$ solves (X2e-13c) together with (X2e-14a), or together with the family-1 integral curve through F: two equations in two unknowns, neither of which contains $`G`$. For $`y_M = 0`$, $`\bar T_M`$ solves (X2e-14a) at $`y_M = 0`$, or is where the family-1 curve meets $`y = 0`$. Then $`s_1`$ (or the slow fan), $`G_M`$, $`s_2`$ (or the fast fan) and $`G_B`$ follow in that order, each proportional to $`G_F`$, as (X2e-6) requires. The fan form of the slow wave is computed in every case, not only when a shock candidate fails, since the conditions of Sec. 4.9 test the two forms independently.

**Trivial roots.** (X2e-14a) holds at M = F, where both factors on each side vanish. Undivided, (X2e-13c) would hold on the whole line $`y_M = 0`$, not only at B; the divided form does not, and the line is treated as the separate thermal-leading structure. The root search for $`y_M > 0`$ excludes M = F, and it may find more than one non-trivial root (question 4).

### 4.9 Admissibility: which structure applies

The balances admit, for given F and B, several candidate solutions: a shock or a fan for each wave, with $`y_M > 0`$ or $`y_M = 0`$ (Sec. 4.8), possibly several roots, and the assignment of the observed transitions to the families. Every candidate must satisfy:
- **positivity**: $`G_M`$, $`G_B`$, and the speeds of both waves ($`s_k`$, or every $`\xi_k`$ across a fan) are positive, so that every wave moves into the column (EA3);
- **ordering**: the slow wave lies wholly behind the fast one: its fastest speed ($`s_1`$, or $`\xi_1(\text{M})`$ for a fan) is at most the slowest speed of the fast wave ($`s_2`$, or $`\xi_2(\text{M})`$ for a fan);
- **a fan spreads**: across a fan of family $`k`$, $`\xi_k`$ increases monotonically from its upstream to its downstream end along the integral curve (Sec. 4.5): from F to M for the slow wave, from M to B for the fast one.

For a fan these three conditions are the whole test: a fan that satisfies them is admitted. They do not in general settle a shock, for which a further criterion is needed that the balances do not supply. The candidates apply to shocks only (question 4):
- **(a) characteristic inequalities:** a shock of family $`k`$ from L to R is admitted if $`\xi_k(R) < s < \xi_k(L)`$, the characteristics of its own family running into it from both sides, and if the other family's characteristics cross it ($`s_1 < \xi_2(\text{M})`$ for the slow shock, $`\xi_1(\text{M}) < s_2`$ for the fast one). These are quoted from the general theory of hyperbolic conservation laws (Sec. 2), not derived here and not a spec item.
- **(b) the constant-pattern criterion of the paper's own model:** a shock is admitted if the LDF model without dispersion has a profile that travels at $`s`$ and joins its end states (X2f, Sec. 5). This is derived from the spec's equations (Sec. 5.1). It depends on the ratio $`\alpha_1/\alpha_2`$ but not on a common factor of the $`\alpha_i`$ (Sec. 5.3). For an expansive jump, one across which its family's characteristic speed increases from L to R, no such profile is expected, but that is not derived here: the run tests it like any other shock. (b) says nothing about a fan, which spreads in proportion to $`\tau`$ and so is not a travelling profile.
- **(c)** as (b), with dispersion and conduction in the profile, a boundary-value problem.

If no candidate is admitted, or two are, the run reports that and chooses none. A composite wave, part shock and part fan within one family, is not constructed (EA4).

The fan is not a remote case. A check of these equations at the stated inputs, made during review with a separate script and not recorded as a run, found the shock root of (X2e-14a) with $`y_M > 0`$ expansive ($`\xi_1`$ increasing from F to M), so the slow wave would be a fan, and only the fast front a shock. The run decides; Secs. 4.10 and 4.11 and questions 2 and 4 are written for either case.

### 4.10 Exit history

At $`Z = 1`$, with $`\bar v = G\bar T/\bar P_e`$:

```math
\begin{array}{lll}
\tau < \tau_2: & y = 0,\ \bar T = 1, & \bar v = G_B/\bar P_e;\\
\tau_2' < \tau < \tau_1: & y = y_M,\ \bar T = \bar T_M, & \bar v = G_M\bar T_M/\bar P_e;\\
\tau > \tau_1': & y = y_F,\ \bar T = 1, & \bar v = 1,
\end{array} \qquad\text{(X2e-15)}
```

with $`\tau_2 = \tau_2' = 1/s_2`$ for a fast shock and $`\tau_1 = \tau_1' = 1/s_1`$ for a slow shock. For a fast fan, $`\tau_2 = 1/\xi_2(\text{B})`$ and $`\tau_2' = 1/\xi_2(\text{M})`$; for a slow fan, $`\tau_1 = 1/\xi_1(\text{M})`$ and $`\tau_1' = 1/\xi_1(\text{F})`$. Inside a fan of family $`k`$ the exit state is the point of its integral curve at which $`\xi_k = 1/\tau`$. In the thermal-leading structure $`y_M = 0`$, and CO2 first reaches the exit with the slow wave.

### 4.11 Consistency with X2b and X2c

- **The CO2 balance of X2c.** Integrating (X2e-5) for CO2 over the column and over time gives (X2c-4) with no transient excess: in the limit at $`\bar P_e = 1`$, the inflow factor $`r`$ of X2c is 1 at all times. With $`G_F = 1`$, the CO2 retained over the whole exit history, $`\int_0^{\tau_1'}\left(y_F - \mathcal F_1(1,\tau)\right)\mathrm d\tau / y_F`$, therefore equals $`\Theta_P(P_H) = \mathcal U_{1,F}/y_F`$ of (X2c-5). The computed exit history verifies this for every structure. Take one wave between an upstream state L and a downstream state R, whose passage at the exit spans $`[\tau_R, \tau_L]`$ ($`\tau_R = \tau_L = 1/s`$ for a shock; $`\tau_R = 1/\xi_k(\text{R})`$, $`\tau_L = 1/\xi_k(\text{L})`$ for a fan). Then

```math
\int_{\tau_R}^{\tau_L}\mathcal F_1(1,\tau)\,\mathrm d\tau = \mathcal F_{1,L}\,\tau_L - \mathcal F_{1,R}\,\tau_R - \left(\mathcal U_{1,L} - \mathcal U_{1,R}\right). \qquad\text{(X2e-18)}
```

  For a shock the left side is 0, and so is the right side, by (X2e-10) for $`k = 1`$. For a fan, integrate by parts, $`\int\mathcal F_1\,\mathrm d\tau = [\mathcal F_1\tau] - \int\tau\,\mathrm d\mathcal F_1`$; along the fan $`\mathrm d\mathcal F_1 = \xi_k\,\mathrm d\mathcal U_1`$ (Sec. 4.5), and at the exit $`\tau\,\xi_k = 1`$, so $`\int\tau\,\mathrm d\mathcal F_1 = \mathcal U_{1,L} - \mathcal U_{1,R}`$. Adding (X2e-18) for both waves to the constant states before, between and after them, with $`\mathcal F_{1,B} = \mathcal U_{1,B} = 0`$, gives $`\int_0^{\tau_1'}\mathcal F_1(1,\tau)\,\mathrm d\tau = y_F\,\tau_1' - \mathcal U_{1,F}`$, which is the statement above. The run does not use (X2e-18): it integrates the exit flux of (X2e-15) directly, by quadrature over each fan along the computed integral curve, with $`G`$ from the integrated (X2e-9). The residual against $`\mathcal U_{1,F}/y_F`$ then checks the computed root, or for a fan the integration of its curve and of (X2e-9), for every reading.
- **The final state of X2b.** In the limit the final state is F, with $`\bar v = 1`$ at the exit, which is (X2b-1) at $`\beta = 0`$.
- **The exit-velocity identity of X2b Sec. 6.** At $`\bar P = 1`$ it reads $`\bar v(1,\tau) = \bar T(1,\tau)\,[1 - \mathrm dJ/\mathrm d\tau]`$; in the limit, $`1 - \mathrm dJ/\mathrm d\tau = G(1,\tau)`$, which (X2e-15) satisfies.

### 4.12 The pressure drop

**Why the limit is isobaric.** With Eq. (6) kept, $`\partial\bar P/\partial Z = -\beta\bar v`$ couples the state to a length: the pressure at a point depends on the velocity over the column between it and the exit. The scaling argument of Sec. 4.4 then fails, the solution is not self-similar, and the states vary along the column. Without the limit (iv) of Sec. 4.1 the limit problem has to be solved numerically (question 1, option (c)).

**A flux-time correction.** Keep the inlet pressure but neglect $`\bar P - 1`$ in the holdups $`\mathcal U_1`$, $`\mathcal U_2`$ and in $`m_i^*`$. With $`\bar v(0) = 1`$ and $`\bar T(0) = 1`$ (Sec. 4.2), the inlet molar flux is $`G_F(\tau) = \bar P(0,\tau)`$, now a function of time. Let $`\tilde y`$, $`\tilde T`$, $`\tilde G`$ be the solution of Secs. 4.3–4.10 at $`\bar P_e = 1`$ and $`G_F = 1`$, and define the flux-time $`\vartheta(\tau) = \int_0^\tau G_F(\tau')\,\mathrm d\tau'`$. Then

```math
y(Z,\tau) = \tilde y(Z,\vartheta), \qquad \bar T(Z,\tau) = \tilde T(Z,\vartheta), \qquad G(Z,\tau) = G_F(\tau)\,\tilde G(Z,\vartheta) \qquad\text{(X2e-16)}
```

solves (X2e-5) with the inlet flux $`G_F(\tau)`$: each $`\partial_\tau`$ term becomes $`G_F\,\partial_\vartheta`$, each $`\partial_Z`$ term carries the factor $`G_F`$, and the factor cancels, including in the non-conservative energy term. The inlet pressure follows from Eq. (6) with $`\bar v = G\bar T/\bar P`$: $`\partial_Z(\bar P^2) = -2\beta\,G_F\,\tilde G\tilde T`$, and with $`\bar P(1) = 1`$ (Eq. 13) and $`G_F = \bar P(0)`$,

```math
\bar P(0,\tau) = \beta\,\mathcal K + \sqrt{1 + \beta^2\mathcal K^2}, \qquad \mathcal K(\vartheta) = \int_0^1\tilde G\,\tilde T\,\mathrm dZ, \qquad
\tau(\vartheta) = \int_0^\vartheta\frac{\mathrm d\vartheta'}{\beta\,\mathcal K(\vartheta') + \sqrt{1 + \beta^2\mathcal K(\vartheta')^2}}. \qquad\text{(X2e-17)}
```

Where the profile of (X2e-15) in $`Z`$ is piecewise constant, $`\mathcal K(\vartheta)`$ is a closed form. Over a fan it is not: there $`\int\tilde G\tilde T\,\mathrm dZ = \vartheta\int\tilde G\tilde T\,\mathrm d\xi`$ along the integral curve, with $`\tilde G`$ from (X2e-9), a quadrature. At the final state $`\tilde G\tilde T = 1`$, so $`\mathcal K = 1`$ and (X2e-17) reduces to (X2b-1). The waves reach the exit when $`\vartheta`$ equals the times $`\tau_2`$, $`\tau_2'`$, $`\tau_1`$, $`\tau_1'`$ of (X2e-15) for the tilde solution, and the exit velocity is $`\bar v(1,\tau) = \bar P(0,\tau)\,\tilde G(1,\vartheta)\,\tilde T(1,\vartheta)`$, since $`\bar P(1) = 1`$.

What the correction leaves out: the pressure dependence of the holdups (the gas term relative to $`\bar P - 1`$, the adsorbed term through the slope of Eq. 37 in $`P`$), and the initial compression of the bed from the uniform $`\bar P = 1`$ of U3 to the Darcy profile. Both are of order $`\beta`$, as is the part kept, so the correction is the part of the first-order effect carried by the inflow, not the whole of it. It brings $`\beta`$, and with it H3, into the times and the velocities. It leaves the plateau composition and temperature unchanged, by (X2e-6).

## 5. X2f: the constant-pattern LDF front

### 5.1 Travelling profiles of the LDF model without dispersion

Keep the LDF (X2e-3) with $`\alpha_i`$ of Eq. (40) evaluated as in U2 (a), and remove dispersion and conduction ($`Pe \to \infty`$, $`K_z \to 0`$; CP2), at uniform pressure $`\bar P_e`$ (CP3). Seek a profile that depends on $`\zeta = Z - s\tau`$ only, between an upstream state L ($`\zeta \to -\infty`$) and a downstream state R ($`\zeta \to +\infty`$), both constant states at equilibrium. With $`\partial_\tau = -s\,\mathrm d/\mathrm d\zeta`$ and $`\partial_Z = \mathrm d/\mathrm d\zeta`$, the conservation laws integrate from R:

```math
y\,G - y_R G_R = s\left(\frac{y\bar P_e}{\bar T} + m_1 - \mathcal U_{1,R}\right), \qquad\text{(X2f-1)}
```

```math
G - G_R = s\left(\frac{\bar P_e}{\bar T} + m - \mathcal U_{2,R}\right), \qquad\text{(X2f-2)}
```

```math
G\bar T - G_R\bar T_R = s\left(\left(\Gamma_s + \Gamma_a m\right)\bar T - \sum_i\Lambda_i m_i - \mathcal U_{3,R}\right), \qquad\text{(X2f-3)}
```

with $`m_i`$ the actual amounts, not at equilibrium inside the profile, and constant $`\Lambda_i`$ (D002 in Sec. 5.5). At $`\zeta \to -\infty`$ the same relations at L are (X2e-10). So a constant pattern can exist only between the states, and at the speed, of an X2e shock. The LDF itself, at fixed $`Z`$, is

```math
\frac{\mathrm dm_i}{\mathrm d\tau} = \alpha_i\left(m_i^*(y, \bar T) - m_i\right), \qquad\text{(X2f-4)}
```

along which the profile passes from R, seen first at a fixed $`Z`$, to L.

### 5.2 Closure

Given $`(m_1, m_2)`$, (X2f-1)–(X2f-3) determine $`(y, \bar T, G)`$ explicitly. Substituting $`G`$ from (X2f-2) into (X2f-3), the terms in $`\bar T`$ collect linearly:

```math
\bar T = \frac{G_R\bar T_R - s\left(\bar P_e + \sum_i\Lambda_i m_i + \mathcal U_{3,R}\right)}{G_R - s\left(\Gamma_s + (\Gamma_a - 1)\,m + \mathcal U_{2,R}\right)}, \qquad
y = \frac{y_R G_R + s\left(m_1 - \mathcal U_{1,R}\right)}{G - s\,\bar P_e/\bar T}, \qquad\text{(X2f-5)}
```

with $`G`$ from (X2f-2). At $`m_i = m_{i,R}`$ the closure returns $`\bar T_R`$ and $`y_R`$ (substitute $`\mathcal U_{3,R}`$ and $`\mathcal U_{2,R}`$ and multiply the denominator by $`\bar T_R`$). The run checks that both denominators stay away from zero along the profile.

The constant pattern is thus the autonomous system (X2f-4) in $`(m_1, m_2)`$, with $`y`$, $`\bar T`$ and $`G`$ from (X2f-5), $`c_i = c_0\,y_i\bar P_e/\bar T`$, and $`\alpha_i`$ and $`m_i^*`$ at that local state. L and R are rest points. The profile is the trajectory that leaves R and reaches L (CP4).

### 5.3 The width, and its scaling with the LDF coefficient

Let $`\tau(\ell)`$ be the time along a trajectory of (X2f-4) at which $`y`$ crosses the level $`\ell`$. The width between two levels is $`\delta\tau(\ell_a, \ell_b) = \tau(\ell_b) - \tau(\ell_a)`$. It does not depend on where the profile sits; (X2f-4) does not give the absolute time of a crossing, only differences.

**Scaling.** If every $`\alpha_i`$ is multiplied by one constant $`\nu > 0`$, then (X2f-4) in the variable $`\nu\tau`$ is unchanged, and (X2f-5) contains no $`\alpha_i`$. The trajectory in $`(m_1, m_2)`$ is the same, and

```math
\delta\tau \;\to\; \delta\tau/\nu \quad \text{exactly}. \qquad\text{(X2f-6)}
```

Each reading of H2 multiplies every $`\alpha_i`$ by one factor: the constant 15 of Eq. (40) replaced by 60 ($`\nu = 4`$); $`r_p`$ halved in Eq. (40) only ($`\nu = 4`$); $`D_p = D_m/\tau'`$ (Eq. 41) or $`\varepsilon_p`$ changed in Eq. (40) only. The factor $`c_i/q_i^*`$ of U2 (a) is not changed by any of them. $`\alpha_i`$ also contains $`L/v_0`$ (Eq. 40), so a change of $`v_{feed}`$ at fixed $`k_i`$ acts on the width in the same way (plan A6). (X2f-6) does not hold for a change that acts on one component only, or that moves the end states: the readings of H1 and H4 move L and R and so change the trajectory itself.

### 5.4 What X2f leaves out

- **Dispersion and conduction (CP2).** A dispersion-only profile, with $`\alpha_i \to \infty`$ and $`K_z \to 0`$ but $`Pe`$ finite, follows from (X2e-1) integrated from R in the same way:

```math
\frac{\bar P_e}{Pe\,\bar T}\,\frac{\mathrm dy}{\mathrm d\zeta} = y\,G - y_R G_R - s\left(\mathcal U_1 - \mathcal U_{1,R}\right), \qquad\text{(X2f-7)}
```

  with $`m_i = m_i^*(y, \bar T)`$, and $`\bar T`$ and $`G`$ from (X2f-2), (X2f-3) at equilibrium, which fixes $`\bar T`$ implicitly for each $`y`$. The exit-time width is $`\Delta\zeta/s`$, and it scales exactly as $`1/Pe`$. No verified item says how this width and the LDF width combine; question 6 proposes to report them side by side.
- **Development (CP1).** The profile forms near the inlet and is assumed to have reached its constant pattern before $`Z = 1`$. No verified item gives the distance this takes.
- **Numerical dispersion (CP5).** The V2 curves come from WENO with $`N`$ = 2000; their numerical widening is assumed small. For an upwind scheme D003 gives a numerical dispersion of about $`v\,\Delta z/2`$, that is a numerical Péclet number of about $`2N`$: hand estimate about 400 at the $`N`$ = 200 of V9, against $`Pe`$ of Eq. (42) of about 1e3 at the stated inputs. This is why V9 is not compared with X2f; H7 compares the V9 and V2 widths.
- **Pressure drop (CP3)**, as in Sec. 4.12.

### 5.5 The energy path under D002

Under D002, (X2f-3) becomes

```math
G\bar T - G_R\bar T_R = s\left(\left(\Gamma_s + \Gamma_a m\right)\bar T - \sum_i\Lambda_i^0 m_i - \frac{R}{C_{p,g}}\,w - \mathcal U_{3,R}'\right), \qquad w = \int_R \bar T\,\mathrm dm,
```

with the integral taken along the profile from R, and $`\mathcal U_{3,R}'`$ the bracket of Sec. 4.7 at R. Adding $`\mathrm dw/\mathrm d\tau = \bar T\,\mathrm dm/\mathrm d\tau`$ to (X2f-4) gives a system in $`(m_1, m_2, w)`$; the closure stays linear in $`\bar T`$, with $`\sum_i\Lambda_i^0 m_i + (R/C_{p,g})w`$ in place of $`\sum_i\Lambda_i m_i`$ in (X2f-5). The upstream end of the profile then fixes $`\bar T_*`$ of (X2e-12). Since $`w`$ runs from R, $`w_L = \int_R^L\bar T\,\mathrm dm = -\int_L^R\bar T\,\mathrm dm = -\bar T_*\,\Delta m`$, so with $`\Delta = (\cdot)_R - (\cdot)_L`$ as in Sec. 4.6

```math
\bar T_* = -\frac{w_L}{\Delta m} = \frac{w_L}{m_L - m_R}. \qquad\text{(X2f-8)}
```

The same follows from the relation above evaluated at L, $`\Delta(G\bar T) = s\left(\Delta\mathcal U_3' + (R/C_{p,g})\,w_L\right)`$, matched with (X2e-12). Under EA7, $`\bar T_*`$ lies between the least and the greatest $`\bar T`$ on the profile, which the run checks (D6). The $`\bar T_*`$ of (X2f-8) is the one the LDF model without dispersion selects, for each shock from its own profile: L = F, R = M gives $`\bar T_{*,1}`$, and L = M, R = B gives $`\bar T_{*,2}`$. It depends on $`\alpha_1/\alpha_2`$ and on $`s/G_R`$, but not on a common factor of the $`\alpha_i`$ (Sec. 5.3), and dispersion would change it.

For the fast front, R = B and $`G_B`$ is not known in advance. By (X2e-6) only $`s/G_B`$ enters, so under D002 the Riemann problem of Sec. 4.8 becomes a search over that one ratio: the profile from B must end at a state M that the slow wave joins to F.

## 6. Assumptions

The derivation of Secs. 3, 4.3–4.8 and 5.1–5.3 follows from verified items. The predictions and their comparison with V2 also need the following, which no verified item proves:
- **EA1, the limit.** $`\alpha_i \to \infty`$, $`Pe \to \infty`$, $`K_z \to 0`$ (Sec. 4.1, (i)–(iii)), and, if question 1 is answered so, uniform pressure (iv).
- **EA2, uniqueness.** The limit problem has one admissible solution, which is then self-similar (Sec. 4.4).
- **EA3, hyperbolicity.** $`\mathcal C`$ has two real, distinct, positive eigenvalues at every state the solution passes through, and every wave speed is positive. The run checks this and refuses a solution that fails it.
- **EA4, two waves.** The solution has one wave per family and one intermediate state; composite waves are not constructed (Sec. 4.9).
- **EA5, the paper's run near the limit.** (i) At $`\tau`$ = 1500 and 2500 the exit of the paper's run is on the plateau M: the fast wave has passed and the slow wave has not yet arrived, each with its spread. (ii) The rule of question 5 relates each wave of the limit to the dispersed curve. (iii) The effect of the pressure drop is as treated under question 1.
- **EA6, continuous and discrete.** The V2 curves (WENO, $`N`$ = 2000, Sec. 9.5) are close to the continuous model's, as X2b's SS2 and X2c's J5 assume.
- **EA7, under D002 only.** Through each shock's profile, $`m`$ is monotone and $`\bar T`$ continuous (Sec. 4.7); for the end-state bounds of $`\bar T_*`$, $`\bar T`$ is monotone too.
- **CP1, developed pattern.** The CO2 front has its constant pattern before it reaches $`Z = 1`$.
- **CP2, CP3.** No dispersion or conduction, and uniform pressure, in the profile.
- **CP4, existence.** A trajectory of (X2f-4) joins R to L. The run checks that it reaches L within a tolerance.
- **CP5, numerical width.** The numerical widening of the V2 front is small next to the widths compared (Sec. 5.4).

## 7. What the results can and cannot identify

**X2e.** By Secs. 3.1 and 4.3, the states and speeds depend on the inputs only through $`\Upsilon`$, $`\Gamma_s`$, $`\Gamma_a`$, the $`\Lambda_i`$, the functions $`\hat q_i^*`$ (Table 2, $`R`$, $`T_0`$, and $`c_0`$ through $`P_H`$ and $`T_{feed}`$), $`y_F`$ and $`\bar P_e`$, with $`G_F`$ only as a time scale (X2e-6). Consequences:
- $`\varepsilon`$ and $`\rho_s`$ enter $`\Upsilon`$ and $`\Gamma_s`$ only through $`(1-\varepsilon)\rho_s/\varepsilon`$, and cannot be told apart, as in X2c. How $`\chi`$ enters depends on how a rival basis acts on the energy balance, which no approved document fixes (question 8). If it acts on the capacity only, $`\chi`$ enters $`\Upsilon`$ only, $`\Gamma_s/\Upsilon = C_{p,s}/(\chi\,C_{p,g})`$, and X2e can see a contrast that X2c cannot. If, for `bulk_density`, $`\rho_s`$ read as the bed density also sets the solid heat capacity, $`\Gamma_s`$ scales by the same $`\chi`$, the ratio is unchanged, and that reading acts like a change of $`\rho_s`$, which X2e cannot tell from $`\varepsilon`$.
- A common factor on $`C_{p,s}`$, $`C_{p,a}`$, $`C_{p,g}`$ and every $`\Delta H_i`$ leaves every output unchanged, since only $`\Gamma_s`$, $`\Gamma_a`$ and $`\Lambda_i`$ enter. X2e tests $`\Delta H_i`$ relative to the heat capacities, as H4 is posed.
- In $`\tau`$, nothing depends on $`v_{feed}`$, $`L`$, $`r_p`$ or $`\mu`$, except through $`\beta`$ in the correction of Sec. 4.12; nothing depends on Eq. (40) (H2), $`Pe`$, $`K_z`$ or the wall.
- Whether the six outputs ($`y_M`$, $`\bar T_M`$, $`G_M`$, $`G_B`$, and the two speeds) separate $`\Upsilon`$, $`\Gamma_s`$ and the $`\Lambda_i`$ is not shown here. X2e evaluates named readings (questions 3 and Sec. 11, D1) and reports, for each, whether V2 excludes it. It identifies no value.

**X2f.** The width depends on the end states (hence on H1 and H4), on $`\alpha_1/\alpha_2`$, and on a common factor $`\nu`$ of the $`\alpha_i`$ only as $`1/\nu`$. It leaves out dispersion, development and numerical width. A width of the V2 front close to $`\delta\tau`$ at the stated coefficient, or close to $`\delta\tau/4`$, is reported as such and never converted into a value of H2.

**Tier-2 test.** The quantities that the model with LDF and dispersion must approach in the limit are the plateau state, $`G_B`$, and the speeds of the waves, or for a fan its exit history (through the rule of question 5). Under D002 the limit of the model is not unique without question 2 where a wave is a shock: it depends on the path, and so on how the limit is approached (Sec. 5.5). A fan has no such dependence.

## 8. Observables and reference ids

| Output | Reference ids | Comparison and caveat |
|---|---|---|
| $`y_M`$ | `v2-y-tau1500`, `v2-y-tau2500` | value ± atol; EA5 (i) |
| $`\bar T_M`$ | `v2-T-tau1500`, `v2-T-tau2500` | value ± atol; EA5 (i) |
| $`\bar v`$ on the plateau, $`G_M\bar T_M/\bar P_e`$, or by (X2e-16), (X2e-17) | `v2-v-tau1500`, `v2-v-tau2500` | joint with $`\beta`$ (H3) under question 1 (b); otherwise an error of order $`\beta`$ that is not corrected |
| $`\bar v`$ ahead of the CO2 front, $`G_B/\bar P_e`$ | `v2-v-tau250` | as above |
| arrival of the fast wave, $`1/s_2`$, or the fan from $`1/\xi_2(\text{B})`$ to $`1/\xi_2(\text{M})`$ (or the same in $`\vartheta`$) | `v2-tau-y0.020` to `v2-tau-y0.120`, `v2-y-tau495` to `v2-y-tau549`, `v2-tau-T1.100-first`, `v2-tau-v1.060-first`; `v3-tau-co2-front` (printed approximate, level not stated) | by the rule of question 5 |
| arrival of the slow wave, $`1/s_1`$, or the fan from $`1/\xi_1(\text{M})`$ to $`1/\xi_1(\text{F})`$ | `v2-tau-y0.130` to `v2-tau-y0.145`, `v2-y-tau3010` to `v2-y-tau4200`, `v2-tau-T1.100-second`, `v2-tau-v1.125-second`; `v4-tau-heat-front` (printed approximate, level not stated) | by the rule of question 5; for a fan, the spread itself is a prediction |
| final state F | `v2-y-tau6000`, `v2-T-tau6000` | equal to $`y_F`$ and 1 in the limit for every reading: a check of EA5, not of any input |
| final exit velocity | `v2-v-tau6000` | X2b's, not repeated |
| CO2 retained over the exit history | none | the identity of Sec. 4.11, a check of the root |
| X2f width $`\delta\tau`$ | differences of `v2-tau-y0.020` to `v2-tau-y0.120` | differences of crossing times, at the levels of question 6; V9 entries not used (Sec. 5.4) |

The table assigns the reference ids for a candidate with $`y_M > 0`$. For a candidate with $`y_M = 0`$ (Sec. 4.8), the run compares each id with that candidate's own exit history (X2e-15) at the id's $`\tau`$ or level.

## 9. What X2e and X2f report

For each reading of $`\Delta H_i`$ (question 3), each basis $`\chi`$ (Sec. 11, D1) and each end of the rounding of $`\varepsilon`$ (D2):
- the roots found for $`(y_M, \bar T_M)`$, for each candidate structure of each wave, including $`y_M = 0`$ (Sec. 4.8), and for each the verdicts of the conditions and criteria of Sec. 4.9;
- for each admitted solution: $`y_M`$, $`\bar T_M`$, $`G_M`$, $`G_B`$, $`s_1`$ or the slow fan's two end speeds, $`s_2`$ or the fast fan's two end speeds, the eigenvalues $`\kappa_k`$ at F, M and B, and the exit history (X2e-15); with the correction of Sec. 4.12 if chosen, the same in $`\tau`$ through (X2e-17);
- under D002, each of these at the values of $`\bar T_{*,1}`$ and $`\bar T_{*,2}`$ that question 2 selects, for each wave that is a shock;
- the residual of the identity of Sec. 4.11;
- the comparison with each reference id of Sec. 8: the predicted value or interval, the entry's value and atol, the distance in units of atol, and whether the reading is excluded;
- for X2f, for each admitted fast shock: $`\delta\tau`$ between the levels of question 6 at the stated coefficient and at $`\nu = 4`$ (the factor of H2's named readings, by (X2f-6)), beside the widths read from V2 with their intervals, and, if chosen, the dispersion-only width of (X2f-7). No factor is inferred from the data, so that nothing reads as a value of H2;
- the departures of the run, and the label "seen data: calibration fit, not confirmation".

## 10. Open questions

One decision per item, each with options and a recommendation, in the order in which they block the work.

1. **The pressure drop in the limit.** The plan defines X2e as the limit with no mass-transfer resistance and no dispersion. With Darcy's law kept, that limit is not self-similar and has no closed form (Sec. 4.12). Options:
   - (a) the isobaric limit, $`\bar P \equiv 1`$, alone. The plateau composition and temperature are exact in it; times and velocities carry an error of order $`\beta`$, stated but not corrected;
   - (b) (a), plus the flux-time correction of Sec. 4.12 for the times and the exit velocities, with $`\beta`$ at the stated inputs. Labelled approximate (it keeps the inflow part of the first-order effect only) and joint with H3;
   - (c) keep Eq. (6) and solve the limit problem numerically, by characteristics or front tracking: no closed form, and a numerical method that is not in the spec;
   - (d) (a), with a second evaluation at a uniform pressure equal to the final inlet pressure of (X2b-1), as a sensitivity.

   Recommendation: (b). The states, which carry most of the H4 and H1 signal, come from the exact limit; the correction is derived from Eq. (6) and reduces to (X2b-1) at the final state; and it treats the plateau and early exit velocities that X2b passed to X2e (X2b Sec. 6). If (a), (b) or (d) is chosen, the plan's X2e bullet would be amended to name the isobaric limit.

2. **The energy jump under D002.** The spec's $`\Delta H_i`$ (M1) depends on the local temperature, so the jump of the energy balance across a shock depends on the profile through $`\bar T_*`$ (Sec. 4.7). $`\bar T_*`$ is needed only for a wave that is a shock, so for each front separately: each option below fixes $`\bar T_{*,1}`$ of a slow shock (L = F, R = M) and $`\bar T_{*,2}`$ of a fast shock (L = M, R = B, or the thermal shock of (X2e-13d)), each from its own end states or profile, independently of the other. If the slow wave is a fan, as the review check of Sec. 4.9 suggests, only $`\bar T_{*,2}`$ is needed. Options:
   - (a) $`\bar T_* = \bar T_L`$;
   - (b) $`\bar T_* = \bar T_R`$;
   - (c) both (a) and (b), reported as a range, under EA7;
   - (d) $`\bar T_*`$ from the LDF constant pattern of Sec. 5.5, which depends on $`\alpha_1/\alpha_2`$;
   - (e) evaluate D002 only where the waves are smooth, and report shocks under D002 as unresolved.

   Recommendation: (c), with (d) reported as one labelled point within it. (c) needs only EA7 and shows how much the choice matters; (d) is what the paper's LDF model would select without dispersion, and it depends on a model feature. By the hand estimate of Sec. 4.7 the range is likely small next to the plateau tolerances, which the run will show.

3. **Which readings of $`\Delta H_i`$ X2e evaluates.** H4 names four. Options for the set:
   - (a) the spec's reading only: $`\Delta H_i = \Delta U_{b,i} - RT`$ at the local $`T`$ (M1, D002);
   - (b) (a) and, as labelled departures, $`\Delta H_i = \Delta U_{b,i}`$ (constant); $`\Delta U_{d,i} - RT`$ for CO2, with $`\Delta U_{b,N_2} - RT`$ for N2, since $`d_{0,N_2} = q_{sd,N_2} = 0`$ leave N2 without a second site (Table 2); and Mocca's built-in formula, $`[q_{sb,i}(\Delta U_{b,i} - RT_0) + q_{sd,i}(\Delta U_{d,i} - RT_0)]/(q_{sb,i} + q_{sd,i})`$ (conformance table, row 'Heat of adsorption'), evaluated as a formula without Mocca;
   - (c) (b) without Mocca's formula.

   Recommendation: (b). X2e is the plan's Mocca-independent check of H4, the extra readings cost nothing, and the two constant ones make the energy balance conservative, so their jumps are unique.

4. **Admissibility and the choice among roots.** Sec. 4.9. The options differ only for shock candidates: in each of them a fan candidate is admitted by positivity, ordering and the spreading condition alone, since a fan has no constant pattern and is not a jump. Options:
   - (a) the characteristic inequalities alone. They are quoted, not derived (Sec. 2), so choosing them as the deciding criterion would need a cited source with its own spec under `docs/specs/`, or a derivation of them from the spec's balances added here;
   - (b) the constant-pattern criterion of the paper's LDF model without dispersion (Sec. 5), with (a) reported beside it;
   - (c) (b) with dispersion and conduction in the profile;
   - (d) no criterion: report every candidate that passes positivity, ordering and the fan condition.

   In every option, if no candidate or more than one is admitted, the run reports that and chooses none, and composite waves are not constructed.

   Recommendation: (b). It is derived from the paper's own equations rather than from general theory, it uses the X2f machinery that is built anyway, and it does not depend on the H2 factor (X2f-6). Reporting (a) beside it, labelled as quoted and not deciding anything, shows whether the criteria agree. If the slow wave is a fan, (b) bears only on the fast shock.

5. **How a wave of the limit is compared with a dispersed exit curve.** A shock arrives at one time; the V2 curve crosses its levels over an interval. The balances do not fix which feature of the curve the shock time corresponds to: once the fast front is separated from the slow wave by the plateau, (X2e-1) integrated over $`[Z_w, 1]`$ with $`Z_w`$ on the plateau shows that the equal-area position of its CO2 profile moves at $`s_2`$, but the offset it starts with depends on how the two waves separate near the inlet, which the limit does not resolve. Options:
   - (a) the equal-area time of the exit CO2 flux over the transition, bounded from the V2 entries with the monotone envelopes of X2c Sec. 5.3, under the assumption that the offset is negligible (added to EA5 (ii));
   - (b) the crossing of the level halfway between the two states, which assumes a symmetric front;
   - (c) a containment check: the predicted time lies between the earliest and the latest crossing entry of the transition, each widened by its atol;
   - (d) (a), with (c) reported beside it.

   For a fan, the predicted spread is compared with the crossing entries directly.

   Recommendation: (d). (a) is the feature a conservation law moves at the wave speed, and its assumption is stated; (c) needs no assumption beyond monotonicity, and is coarse but robust.

6. **X2f: dispersion and levels.** Options:
   - (a) the LDF width at the absolute levels of the `v2-tau-y` entries;
   - (b) the LDF width at the same fractions of the jump: the levels divided by the plateau, $`y_M`$ for the model and the interval of `v2-y-tau1500` for the data, so that a misfit of the plateau (H1, H4) does not enter the width;
   - (c) (b), with the dispersion-only width of (X2f-7) reported beside it, no rule for combining them;
   - (d) the full profile with LDF, dispersion and conduction, a boundary-value problem.

   Recommendation: (c). Fractions keep the scaling check apart from the plateau; the dispersion-only width shows the size of what is left out; and no verified item supports a combination rule.

7. **The tier-2 test of this package's model.** X2e is to be approached by this package's model as dispersion and mass-transfer resistance vanish. That needs model runs with departures that scale $`\alpha_i`$ up and $`D_L`$, $`K_z`$ and the numerical dispersion (D003, through $`N`$) down, and $`\beta`$ down for (a) of question 1. Other logged deviations also stand between this package's model and the limit, and each has to be refined away or bounded:
   - D004 (backward Euler in time, with restarts): first order in the time step, so it vanishes under time-step refinement, which the test must then include; the differences the restarts make are measured, not bounded (D004).
   - D006 (state bounds): the initial bed holds $`y_{CO_2} = 10^{-12}`$ and $`q_{CO_2} = 10^{-10}`$ mol m⁻³ where B has exactly 0. The bounds are fixed, so this does not vanish under any refinement. It biases the initial state B, negligibly as amounts by D006, and the model never reaches the line $`y = 0`$ of Sec. 4.8 exactly.
   - D008 (a): the feed device imposes the face velocity $`v_{feed}(P_1/P_{0.5})(T_{0.5}/T_{feed})`$, not $`\bar v = 1`$ (Eq. 14). It changes $`G_F`$ and so, by (X2e-6), every time and flux. Its pressure factor is first order in $`\Delta z`$ and vanishes under grid refinement; its temperature factor need not vanish under refinement (D008). Whether it vanishes as $`K_z \to 0`$, where $`\bar T(0^+) \to 1`$ (Sec. 4.2), is not shown.
   - D008 (c): the inflow enters at $`y_{feed}`$ and $`T_{feed}`$. Its composition agrees with the limit's inlet condition $`y(0^+) = y_F`$ (Sec. 4.2); its concentration at $`T_{feed}`$ rather than at the face temperature biases $`G_F`$ as (a) does, with the same caveat.

   The X2b list (default D5) already places the model checks that need D008 (a) in X1, where that factor is measured. Options:
   - (a) specify it now, in the X2e test list, as a validation-tier test: refinement in each group, observed convergence of the plateau state and of the equal-area wave times to the limit, with a constant reading of $`\Delta H_i`$ (unique limit) and D002 compared with the range of question 2;
   - (b) defer it to the X1 test list, as X2c's checks of the model were (X2c list, default D6);
   - (c) leave it out.

   Recommendation: (a), deferred in its details to the X2e test list. Before that list is written, whether Mocca's public API can set the axial dispersion and the conduction independently of the other inputs has to be read from its installed source; if it cannot, the test needs a decision under the dependency rule. The test list states, for each of D004, D006 and D008 (a), (c), how the test refines it away or bounds it, and takes the D008 (a) factor from X1.

8. **How a rival capacity basis acts on the energy balance.** X2c defines `bulk_density` ($`\chi = 1/(1-\varepsilon)`$) as $`\rho_s`$ read as the bed density, and needed only the capacity. In X2e the same $`\rho_s`$ also sets the solid heat capacity in $`\Gamma_s`$, through $`\rho_s C_{p,s}`$ in Eq. (A.8) and SI Table 1. A consistent bed-density reading would scale $`\Gamma_s`$ by $`1/(1-\varepsilon)`$ too; keeping $`\Gamma_s`$ fixed is a choice that no approved document makes, and it decides whether X2e sees the contrast of Sec. 7. `double_voidage` repeats the $`(1-\varepsilon)`$ of Eq. (A.2), a mass balance, on the loadings; through $`m`$ it also scales the adsorbed-phase heat term $`\Gamma_a m`$ in every option. Options:
   - (a) capacity only: $`\chi`$ acts on $`q`$ (through $`\Upsilon`$ and $`m`$) for every rival, and $`\Gamma_s`$ is unchanged;
   - (b) for `bulk_density`, $`\rho_s`$ replaced in $`\Gamma_s`$ too, so $`\Gamma_s`$ scales by $`\chi`$; `double_voidage` as in (a);
   - (c) both (a) and (b) for `bulk_density`, reported side by side and labelled.

   Recommendation: (c). It costs one more evaluation, X2c's definition of the reading does not decide between them, and side by side they show whether the H1 verdict of X2e depends on the choice. Until this is answered, D1 and Sec. 7 make no claim that a rival basis leaves $`\Gamma_s`$ unchanged.

## 11. Proposed defaults

Each line states a default and its reason. They can be accepted as a block, or any one objected to.

- **D1. Capacity basis.** Evaluate `particle` ($`\chi = 1`$, E1 (a)), `double_voidage` ($`\chi = 1-\varepsilon`$) and `bulk_density` ($`\chi = 1/(1-\varepsilon)`$), the readings of X2c's default D1 that bracket E1 (a). How each acts on $`\Gamma_s`$ is question 8; under its recommendation `bulk_density` is evaluated both ways.
- **D2. Rounding.** Every input as printed except the column group of X2b's `rounding_corners` (X2b list, Sec. 2): under question 1 (b), its two corners `rounding_corners(p, h_r_p, h_eps, h_mu)`, since $`\beta`$, which contains $`r_p`$, $`\mu`$ and $`((1-\varepsilon)/\varepsilon)^2`$, enters (X2e-17) and the shared rule carries every input of a closed form that costs nothing to add; otherwise `rounding_corners(p, 0, h_eps, 0)`. The two choices give the same $`\varepsilon`$ at each corner, so the states are the same under both. Unlike X2a–X2c, no monotonicity of $`y_M`$, $`\bar T_M`$, $`G_M`$, $`G_B`$ or the wave speeds in $`\varepsilon`$ is shown, so the corners are reported as a sensitivity to the rounding, not as a bound. The run also evaluates the stated inputs and reports, for each output, whether its stated value lies between its corner values.
- **D3. Root search.** For $`y_M > 0`$: $`y_M`$ in $`(0, 1)`$ and $`\bar T_M`$ in $`[0.5, 2]`$, on the divided form (X2e-13c), bracketed on a grid and refined, with the grid size and the tolerance in the config; every root other than M = F reported. For $`y_M = 0`$: $`\bar T_M`$ in $`[0.5, 2]`$, from (X2e-14a) at $`y_M = 0`$ or from the family-1 curve through F, in the same way. Fans are followed by integrating the eigenvector field, with the step and tolerance in the config. The bounds contain any adiabatic plateau of this column by a wide margin (hand estimate: the temperature rise is a few tenths of $`T_0`$).
- **D4. Uncertainty.** Worst-case intervals from the atol of each entry, and for a width the sum of the two atol; no sampling, as X2c's default D4.
- **D5. $`\beta`$ for Sec. 4.12.** X2b's `darcy_group` at the stated inputs and at each corner of D2, and at the rival "$`r_p`$ halved everywhere" as a labelled departure applied to each, as in X2b; X2e attributes no misfit to $`\beta`$, which is X2b's.
- **D6. Internal checks as fast-tier tests.** The identity of Sec. 4.11 on every computed candidate, for a fan by quadrature along its curve; the closure (X2f-5) returning R at R; (X2e-6) by scaling $`G_F`$; (X2f-6) by scaling the $`\alpha_i`$; under D002, the energy relation of Sec. 5.5 matching (X2e-12) at both ends of a profile with $`\bar T_*`$ of (X2f-8), and $`\bar T_*`$ lying between the least and the greatest $`\bar T`$ on the profile (EA7). Each follows exactly from the derivation, so each is an independent test of the code.
- **D7. No Mocca.** X2e and X2f use no Mocca code; the tier-2 test lives in its own test list (question 7).
- **D8. Time axis.** All times in $`\tau`$, as V2 plots them (A3).
- **D9. Where the derivation lives.** This one file for both analyses, as the plan names it (A5).

## 12. Notation

Additions to the shared table of X2b Sec. 8. A symbol defined there keeps its meaning; $`G`$ is extended from the steady state to the local value.

| Symbol | Meaning | Unit | Defined in |
|---|---|---|---|
| $`G`$ | local dimensionless molar flux $`\bar P\bar v/\bar T`$; uniform, X2b's $`G`$, at steady state | 1 | Sec. 3.1 |
| $`m_i`$, $`m`$ | $`\psi x_i = \frac{1-\varepsilon}{\varepsilon}q_i/c_0`$, and $`\sum_i m_i`$; $`m_i^*`$ at equilibrium | 1 | Sec. 3.1 |
| $`\Upsilon`$ | capacity group $`\frac{1-\varepsilon}{\varepsilon}\chi\rho_s/c_0`$, so that $`m_i^* = \Upsilon\hat q_i^*`$ | kg mol⁻¹ | Sec. 3.1 |
| $`\Gamma_s`$, $`\Gamma_a`$ | $`\frac{1-\varepsilon}{\varepsilon}\rho_s C_{p,s}/(c_0 C_{p,g})`$ and $`C_{p,a}/C_{p,g}`$ | 1 | Sec. 3.1 |
| $`\Lambda_i`$, $`\Lambda_i^0`$ | $`-\Delta H_i/(C_{p,g}T_0)`$; under D002, $`\Lambda_i^0 = -\Delta U_{b,i}/(C_{p,g}T_0)`$ | 1 | Sec. 3.1 |
| $`e_i`$ | $`\Lambda_i - (\Gamma_a - 1)\bar T`$ | 1 | Sec. 4.5 |
| $`\mathcal D`$ | $`\rho_s C_{p,s} + q_{s,0} C_{p,a}\sum_i x_i`$, the common factor of the SI Table 1 denominators (not the defaults D1–D9 or the deviations D00n) | J m⁻³ K⁻¹ | Sec. 3.3 |
| $`\tilde\Omega_1`$, $`\tilde\Omega_4`$ | $`\Omega_1`$, $`\Omega_4`$ divided by $`\Omega_2`$ | 1 | Sec. 3.3 |
| $`\mathcal U_k`$, $`\mathcal F_k`$ | holdup and flux of conserved quantity $`k`$ (1 CO2, 2 total moles, 3 energy); $`\mathcal U_3'`$ the energy holdup without the $`RT`$ part of D002 | 1 | Secs. 4.3, 4.7 |
| $`\bar P_e`$ | the uniform pressure of the limit, 1 under Eq. (13) | 1 | Sec. 4.1 |
| F, M, B | the feed state, the intermediate (plateau) state, the initial bed; as subscripts | — | Sec. 4.2 |
| $`y_F`$ | the CO2 mole fraction of F, $`y_{CO_2,feed}`$ of the spec, written $`y_{feed}`$ in X2c | 1 | Sec. 4.2 |
| $`G_F`$, $`G_M`$, $`G_B`$ | $`G`$ in those states | 1 | Secs. 4.2, 4.8 |
| $`\xi`$ | $`Z/\tau`$; $`\xi_k = G/\kappa_k`$ the characteristic speed of family $`k`$ | 1 | Secs. 4.4, 4.5 |
| $`\mathcal C`$, $`\kappa_k`$ | the matrix of (X2e-7) and its eigenvalues ($`\kappa_1 > \kappa_2`$); the right eigenvectors have no symbol, to keep clear of X2c's inflow factor $`r`$ | 1 | Sec. 4.5 |
| $`s`$, $`s_1`$, $`s_2`$ | speed of a shock in $`Z`$ per unit $`\tau`$; of the slow and the fast wave (not X2a's panel shift $`s_p`$) | 1 | Secs. 4.6, 4.8 |
| $`\tau_2`$, $`\tau_2'`$, $`\tau_1`$, $`\tau_1'`$ | first and last exit time of the fast and of the slow wave (equal for a shock); $`\tau_R`$, $`\tau_L`$ the same for one wave in (X2e-18) | 1 | Secs. 4.10, 4.11 |
| $`\bar T_*`$; $`\bar T_{*,1}`$, $`\bar T_{*,2}`$ | the mean temperature of the D002 energy jump; of the slow and of the fast shock | 1 | Secs. 4.7, 4.8 |
| $`\vartheta`$, $`\mathcal K`$ | the flux-time $`\int_0^\tau G_F\,\mathrm d\tau'`$, and $`\int_0^1\tilde G\tilde T\,\mathrm dZ`$ (not the inventory $`I_i`$ of X2b Sec. 8); a tilde marks the solution at $`\bar P_e = 1`$, $`G_F = 1`$ | 1 | Sec. 4.12 |
| $`\zeta`$ | $`Z - s\tau`$, the coordinate moving with a front ($`\eta`$ is the spec's efficiency) | 1 | Secs. 4.7, 5.1 |
| $`\delta\tau`$, $`\ell`$ | width of a front at the exit between two levels $`\ell`$ of $`y`$ (not X2c's windows $`W_1`$, $`W_2`$) | 1 | Sec. 5.3 |
| $`\nu`$ | a common factor on every $`\alpha_i`$ ($`f`$ is the spec's state variable) | 1 | Sec. 5.3 |
| $`w`$ | $`\int\bar T\,\mathrm dm`$ along a profile, under D002 | 1 | Sec. 5.5 |

Assumption labels are separate from symbols: EA1–EA7 (X2e) and CP1–CP5 (X2f), in addition to those of X2a–X2d.
