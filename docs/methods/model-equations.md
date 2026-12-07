# Model equations as implemented: four-step VSA cycle on zeolite 13X

Status: draft. As implemented at origin/main e63e91d (updated 2026-12-07; first written 2026-12-05 against 198c5d1).

This is the statement of what the code solves, for the methods sections of the ESCAPE 37 and PSE 2027 papers and for the formal statement of the plant model due before the freeze on 11 Dec 2026. It describes the equations Mocca.jl solves at the pinned commit, not the equations Haghpanah et al. (2013) print. Where the two differ, the Mocca form is given, with the difference and its deviation ID, or the difference is listed as a gap.

The plant (N = 100) and the controller model (N = 30) are the same equations and boundary conditions. They differ in the grid (N = 100 against 30), in the time-step settings (`max_dt`) and, in the mismatch scenarios, in the plant's isotherm parameters (Sec. 6.3). Neither the controller model nor the plant interface exists as code at e63e91d (Sec. 10, O4, O5); the plant's grid and time step are being chosen by the error budget X1 (Sec. 6.5). The papers describe the N = 30 model as a coarse-grid mechanistic model, not a classical reduced-order model (setup-todo, "What goes where").

**Sources, in order of authority.** (1) The verified spec `docs/specs/haghpanah2013.md`, cited as [haghpanah2013, Eq. n / Table n / item]; only items with a signed Verified cell or line are used, and every item used here is signed. (2) The verified conformance record `docs/conformance/haghpanah2013-mocca.md`, cited by row name. (3) `docs/deviations.md`, cited as Dnnn. (4) This package's code at e63e91d, cited as path:line. (5) Mocca.jl at 27b7e6d, cited as Mocca/path:line relative to the package root (`~/.julia/packages/Mocca/9V8b5/`), and Jutul 0.5.2 as Jutul/path:line (`~/.julia/packages/Jutul/1svOo/`). (6) The reproduction plan `docs/plans/haghpanah2013-reproduction.md` (status: approved 2026-11-30 for its structure and the decisions it records; a plan, not a verified spec), cited as "plan decision n" or "plan Sec. n". (7) The X1 plan `docs/plans/haghpanah2013-reproduction-x1-error-budget.md` (status: approved 2026-12-04; decisions M22 and M23 of 2026-12-07; a plan, not a verified spec), cited as "X1 plan, question n", "default n" or "decision Mn". Statements taken from the project notes (`docs/setup-todo.md`, not in git) or from the scratch benchmarks (`docs/investigations/mpc-bench-2/report.md`, `mpc-bench-3/report.md`) are labelled as such: they are decisions or leads, not verified sources, and no number from the scratch benchmarks is used.

**Conventions.** SI units throughout; every symbol and its unit is in the symbol table, Sec. 9.1. Equations of this document are labelled (ME1), (ME2), ... in a bold line above each display; the paper's equations keep their own numbers, written "Eq. (n)". $`z = 0`$ is the feed end (Mocca's `:bottom`), $`z = L`$ the light-product end (`:top`). Component order is (CO2, N2) everywhere in the code (`src/haghpanah2013/builders.jl:29`). Display maths is written for pasting into LaTeX with amsmath; inline maths is delimited with backtick-quoted dollars and display maths fenced as `math` code blocks, so that GitHub renders them, and the LaTeX between the delimiters pastes unchanged. Inside a citation, "spec n.m" is a section of the spec file `docs/specs/haghpanah2013.md`, not of the paper, whose own sections are cited by page; a bare "Sec. n" is a section of this document.

## 1. Assumptions

Each assumption is traced to the spec or a deviation. "Code" says where it is realised.

| # | Assumption | Source | Code |
|---|---|---|---|
| 1 | The bulk gas flow is axially dispersed plug flow. | [haghpanah2013, Assumption 1] | Mocca component balance (ME2); conformance row 'Component mass balance' |
| 2 | The gas is ideal. Mocca's ideal-gas concentration uses its own gas constant, 8.3144598 J mol⁻¹ K⁻¹, not the paper's 8.314. | [haghpanah2013, Assumption 2; Eq. (54)]; D005 | Mocca/src/physics/thermodynamics/thermodynamics.jl:89; Mocca/src/framework/types.jl:3; conformance row 'Ideal gas, Eq. (54)': differs (D005) |
| 3 | Mass transfer into the solid follows the linear driving force (LDF) model, with a coefficient set by macropore molecular diffusion, evaluated at the local state of each cell. | [haghpanah2013, Assumptions 3, 10; Eqs. (40), (41), (A.4); U2 (a)] | `src/haghpanah2013/builders.jl:51-53`; Mocca/src/physics/mass_transfer/ldf.jl:34-48 |
| 4 | The frictional pressure drop follows Darcy's law in the form of Eq. (6) / (A.6): the viscous term of the Ergun equation only, with no inertial term (conformance row 'Pressure drop'). | [haghpanah2013, Assumption 4; Eqs. (6), (A.6)]; plan decision 6 (no Ergun term added) | Mocca/src/fixedbeds/correlations.jl:3-5 |
| 5 | Gas and solid are in instantaneous thermal equilibrium (one temperature $`T`$ per cell for both). | [haghpanah2013, Assumption 5] | Mocca column energy balance (ME11) |
| 6 | No radial gradients of concentration, temperature or pressure. | [haghpanah2013, Assumption 6] | one-dimensional mesh, Mocca/src/balances/sorbent_bed.jl:5-11 (conformance row 'Finite volume') |
| 7 | Heat passes from the bed to the column wall and from the wall to the surroundings at the constant ambient temperature $`T_a`$. | [haghpanah2013, Assumption 7; Eq. (A.9)] | Mocca `WithWall()` thermal model, `src/haghpanah2013/builders.jl:233` |
| 8 | Adsorbent properties and bed voidage are uniform along the column. | [haghpanah2013, Assumption 8] | scalar parameters, `src/haghpanah2013/builders.jl:82-111` |
| 9 | Viscosity, molecular diffusivity and axial dispersion are constant: $`\mu`$ and $`D_m`$ are the Table 3 values everywhere and at all times, and $`D_L`$ is evaluated once at the feed velocity. | $`\mu`$: [haghpanah2013, Assumption 9] (viscosity independent of temperature); $`D_m`$: the single Table 3 value (implied, not a listed assumption); $`D_L`$ at $`v_0`$: [haghpanah2013, Eq. (42) and the spec 6.7 note] | Mocca's default `ConstantTransport` (no `transport` model is passed, `src/haghpanah2013/builders.jl:64-70`); conformance Sec. 8, point 6 |
| 10 | The wall ends (flanges) are held at $`T_a`$. | [haghpanah2013, Assumption 11; Eqs. (12), (A.14), (A.15)] | Mocca `WallEndConduction`, Mocca/src/balances/wall.jl:87-109 |
| 11 | Gas and adsorbed phase have the same constant molar heat capacity, $`C_{p,g} = C_{p,a}`$, for both components. | [haghpanah2013, Table 3]; plan decision 4 | `src/haghpanah2013/builders.jl:64-70`, `:84-91` (refuses $`C_{p,a} \ne C_{p,g}`$) |
| 12 | Loadings are per unit volume of adsorbent particles: Table 2 capacities in mol kg⁻¹ times $`\rho_s`$. | [haghpanah2013, E1 (a)] | `src/haghpanah2013/isotherm.jl:73-76` |
| 13 | The heat of adsorption is $`\Delta H_i = \Delta U_{b,i} - RT`$ at the local temperature, site 1 only, with the paper's $`R`$. | [haghpanah2013, M1]; D002 | `src/haghpanah2013/isotherm.jl:123`, `:143-145` |
| 14 | One column, four steps in the order pressurisation, adsorption, blowdown, evacuation, with no idle time; the state at the end of a step is the initial state of the next. | [haghpanah2013, Assumption 14; spec 7.5; U9] | `src/haghpanah2013/builders.jl:225-247` |
| 15 | Steps in the reverse direction use the forward-flow conditions with the ends interchanged. | [haghpanah2013, Assumption 15; spec 7.4] | device placement, `src/haghpanah2013/builders.jl:232` |
| 16 | Gas crosses a bed end only through a flow device (feed controller or valve) at the composition and temperature of the device's upstream port; no dispersive or conductive flux crosses a bed end. | conformance rows 'Inlet composition', 'Inlet temperature', 'Outlet zero gradients'; D008, D009 | Mocca/src/balances/gas.jl:154-193 (interior faces only); Mocca/src/networks/ports.jl:142-153 |
| 17 | The first cycle starts from a bed of pure N2 at $`P_L`$, at $`T = T_w = T_{feed} = T_a`$, with the loading in equilibrium; Mocca's floors keep $`y_{CO_2} \ge 10^{-12}`$ and $`q_i \ge 10^{-10}`$ mol m⁻³, and $`P \ge 1000`$ Pa. | [haghpanah2013, Assumption 14; U5]; D006 | `src/haghpanah2013/builders.jl:148-154` |
| 18 | Feed: 15 mol % CO2 in N2 (dry flue gas) at $`T_{feed}`$ = 298.15 K in the base case; in the MPC study the feed CO2 fraction and flow are disturbances. | [haghpanah2013, Assumption 17; Table 4]; setup-todo (disturbances, not a verified source) | `src/haghpanah2013/builders.jl:129-131` |
| 19 | Compressors take gas from $`P_f`$ = 1 bar and vacuum pumps discharge at 1 bar; adiabatic compression with constant $`\gamma`$ = 1.4 and a constant efficiency $`\eta`$ = 0.72 for compressor and vacuum pump alike. | [haghpanah2013, Assumption 16; spec 8.3] | `src/haghpanah2013/parameters.jl:513-523`; `src/haghpanah2013/metrics.jl:125-192` |
| 20 | The boundary pressures of the ramped steps follow exponential ramps with time measured from the start of each step. | [haghpanah2013, Eqs. (57)–(59); U11 (a)] | Mocca/src/devices/device.jl:246-260 |
| 21 | Gas in the particle macropores is not counted in the accumulation term: the gas holdup per unit bed volume is that of the interparticle voids, $`\varepsilon c_i`$, only. | [haghpanah2013, Eq. (A.1)] (implied by the balance as printed; not a listed assumption) | Mocca component balance (ME2) |

## 2. Governing equations

### 2.1 Variables: paper and Mocca

The paper writes the model in dimensionless variables ($`y_i`$, $`\bar P = P/P_0`$, $`\bar T = T/T_0`$, $`\bar T_w`$, $`x_i = q_i/q_{s,0}`$, $`\tau = t v_0/L`$, $`Z = z/L`$; paper only, none of them solved here) with $`n_{comp} - 1`$ component balances in $`y_i`$ and one total balance in $`\bar P`$ [haghpanah2013, Eqs. (1)–(7), SI Table 1]. Mocca solves the dimensional equations, in conservative form, for every component:

| | Paper [haghpanah2013, spec 5] | Mocca at 27b7e6d | Status |
|---|---|---|---|
| Unknowns per cell | $`y_i`$ ($`n_{comp} - 1`$), $`\bar P`$, $`\bar T`$, $`\bar T_w`$, $`x_i`$ | $`P`$, $`y_i`$ (both components stored, one degree of freedom), $`q_i`$, $`T`$, $`T_w`$ (Mocca/src/fixedbeds/select.jl:1-13) | equivalent; conformance rows 'Component mass balance', 'Total mass balance' |
| Mass balances | $`n_{comp} - 1`$ balances in $`y_i`$ (Eq. 1) plus the total balance (Eq. 2) | $`n_{comp}`$ balances in $`c_i = y_i P/(RT)`$ (ME2); the total balance is their sum (ME3) | equivalent for the PDE; the discretisation differs: face reconstruction (D003); conservative $`c_i`$ form with a mean-concentration dispersion face value: gap, O17 |
| Velocity | interstitial $`v`$ | superficial $`u = \varepsilon v`$ | equivalent; Mocca's balances are the paper's multiplied by $`\varepsilon`$ |
| Scaling | nondimensionalised with $`P_0 = P_H`$, $`T_0 = T_{feed}`$, $`v_0 = v_{feed}`$, $`q_{s,0} = q_{sb,N_2}`$ | dimensional; no dimensionless group enters. Newton's method scales pressure by 1 bar (Mocca/src/framework/variables.jl:20) and measures convergence relative to each cell's holdup (Sec. 6.2) | equivalent; of the reference values only $`v_0`$ enters, through $`D_L`$ (ME5) |
| Loading basis | mol per m³ of particle (E1 (a)) | mol per m³ of adsorbent; $`(1-\varepsilon)`$ converts to bed volume | match (configure); conformance row 'Loading basis' |

Because Mocca is dimensional, $`P_0`$, $`T_0`$ and $`q_{s,0}`$ appear nowhere in the solved equations, and the reading of U6 (whether $`P_0`$ follows $`P_H`$ in the PVSA designs) cannot change a result.

### 2.2 Ideal gas

**(ME1)** Total and component gas concentrations [haghpanah2013, Assumption 2; Eq. (54)]:

```math
c = \frac{P}{R T}, \qquad c_i = y_i c, \qquad \sum_{i=1}^{n_{\mathrm{comp}}} y_i = 1
```

Mocca evaluates $`c`$ with its own $`R`$ = 8.3144598 J mol⁻¹ K⁻¹ (D005), which therefore also enters (ME2), (ME3), (ME11), the device laws (ME14), (ME15) and every amount this package derives from Mocca's streams.

### 2.3 Mass balances

**(ME2)** Component mass balance, for $`i`$ = CO2, N2 (Mocca/docs/src/model.md:269-282):

```math
\varepsilon \frac{\partial c_i}{\partial t} + \frac{\partial (u c_i)}{\partial z} - \frac{\partial}{\partial z}\left(\varepsilon D_L c \frac{\partial y_i}{\partial z}\right) + (1-\varepsilon) \frac{\partial q_i}{\partial t} = 0
```

This is $`\varepsilon`$ times [haghpanah2013, Eq. (A.1)] with the dispersion sign of E2 (a), and with $`c_i = y_i P/(RT)`$ and constant $`D_L`$ it is equivalent to Eq. (A.2) and its dimensionless form Eq. (1). The accumulation term has no particle-pore gas term ($`\varepsilon_p`$), as in the paper. Conformance row 'Component mass balance': match.

**(ME3)** Total mass balance, the sum of (ME2) over $`i`$ (the dispersion terms cancel because $`\sum_i \partial y_i/\partial z = 0`$):

```math
\varepsilon \frac{\partial c}{\partial t} + \frac{\partial (u c)}{\partial z} + (1-\varepsilon) \sum_{i=1}^{n_{\mathrm{comp}}} \frac{\partial q_i}{\partial t} = 0
```

Multiplied by $`RT/(\varepsilon P)`$ this is [haghpanah2013, Eq. (A.3)]. Mocca does not solve it as a separate equation. Conformance row 'Total mass balance': match.

### 2.4 Momentum

**(ME4)** Darcy's law [haghpanah2013, Eqs. (6), (7), (A.6), (A.7)]:

```math
v = \frac{u}{\varepsilon} = -\frac{K_D}{\mu} \frac{\partial P}{\partial z}, \qquad K_D = \frac{4}{150} \left(\frac{\varepsilon}{1-\varepsilon}\right)^2 r_p^2
```

Mocca writes $`u = -(k/\mu) \partial P/\partial z`$ with the permeability $`k = \varepsilon^3 d_p^2/(150 (1-\varepsilon)^2) = \varepsilon K_D`$ (Mocca/src/fixedbeds/correlations.jl:3-5; Mocca/docs/src/model.md:284-299); with $`d_p = 2 r_p`$ the two are identical. $`K_D`$ is this package's `darcy_coefficient` (`src/haghpanah2013/parameters.jl:697`). Only the viscous term of the Ergun equation is present; the methods text should call it Darcy's law, as the paper does, not the Ergun equation. Conformance row 'Pressure drop': match.

### 2.5 Axial dispersion

**(ME5)** [haghpanah2013, Eq. (42)]:

```math
D_L = 0.7 D_m + 0.5 v_0 d_p, \qquad v_0 = v_{\mathrm{feed}}, \qquad d_p = 2 r_p
```

Evaluated once when the process is built, at the interstitial feed velocity of the adsorption step, and constant along the bed and through the cycle (Mocca/src/fixedbeds/correlations.jl:7-9; Mocca/src/interface/builder.jl:88; `dispersion_velocity = :adsorption`, the default of `add_bed!`, `src/haghpanah2013/builders.jl:133`). Conformance row 'Axial dispersion': match (configure). This package also evaluates Eq. (42) itself, as `D_L` (`src/haghpanah2013/parameters.jl:637`; Ref: [haghpanah2013, Eq. (42)]), with the same $`v_0 = v_{feed}`$ and $`d_p`$; it is not passed to Mocca and enters only the Péclet numbers of the X1 report (ME42), (ME43). How a run-time change of the feed flow acts on $`D_L`$ is open (Sec. 10, O9).

### 2.6 Adsorption kinetics

**(ME6)** Linear driving force [haghpanah2013, Eq. (A.4)]:

```math
\frac{\partial q_i}{\partial t} = k_i \left(q_i^* - q_i\right)
```

**(ME7)** LDF coefficient [haghpanah2013, Eqs. (40), (41); U2 (a)]:

```math
k_i = \frac{c_i}{q_i^*} \frac{15 \varepsilon_p D_p}{r_p^2}, \qquad D_p = \frac{D_m}{\tau'}
```

with $`c_i/q_i^{\ast}`$ at the local state of each cell and time (U2 (a)). Mocca sets the ratio to zero where $`q_i^{\ast} > 0`$ does not hold (Mocca/src/physics/mass_transfer/ldf.jl:34-48); with the floor $`y_i \ge 10^{-12}`$ every bed cell has $`c_i > 0`$, so that branch is never reached and Mocca's LDF is used as it is (D006; conformance Sec. 8, point 8 (iii)). The model is passed as `Mocca.LinearDrivingForce(; D_m, τ = τ′, ϵ_p, d_p = 2 r_p)` (`src/haghpanah2013/builders.jl:51-53`). Conformance rows 'LDF coefficient' (differs only at $`c_i = 0`$, not reached) and 'Macropore diffusivity': match.

### 2.7 Isotherm

**(ME8)** Competitive dual-site Langmuir isotherm [haghpanah2013, Eq. (37)]:

```math
q_i^* = \frac{q_{sb,i} b_i c_i}{1 + \sum_{j=1}^{n_{\mathrm{comp}}} b_j c_j} + \frac{q_{sd,i} d_i c_i}{1 + \sum_{j=1}^{n_{\mathrm{comp}}} d_j c_j}
```

**(ME9)** Site affinities [haghpanah2013, Eqs. (38), (39)]:

```math
b_i = b_{0,i} \exp\left(-\frac{\Delta U_{b,i}}{R T}\right), \qquad d_i = d_{0,i} \exp\left(-\frac{\Delta U_{d,i}}{R T}\right)
```

Implemented by this package, not by Mocca's `DualSiteLangmuir`, so that the Arrhenius factors use the paper's $`R`$ = 8.314 (D005; `src/haghpanah2013/isotherm.jl:94`, `:105-114`), and returned to Mocca through the extension point `compute_equilibrium` (`src/haghpanah2013/isotherm.jl:132-134`). The saturation capacities are $`\rho_s`$ times Table 2, in mol m⁻³ of adsorbent (E1 (a); `src/haghpanah2013/isotherm.jl:73-76`). The concentrations $`c_i`$ passed in are Mocca's (ME1), with Mocca's $`R`$.

### 2.8 Heat of adsorption

**(ME10)** [haghpanah2013, M1]; D002:

```math
\Delta H_i = \Delta U_{b,i} - R T
```

at the cell temperature, with $`R`$ = 8.314 (plan decision 3), negative for exothermic adsorption, returned to Mocca's energy balance through `compute_enthalpy` (`src/haghpanah2013/isotherm.jl:123`, `:143-145`). Mocca's own value (both sites weighted by capacity, at a fixed 298.15 K) is not used. Conformance row 'Heat of adsorption': differs, decision (b).

### 2.9 Column energy balance

**(ME11)** Column energy balance (Mocca/docs/src/model.md:448-494), with this package's settings $`C_{p,a} = C_{p,g}`$ for both components and no separate adsorbed-phase heat capacity:

```math
\begin{aligned}
&(1-\varepsilon)\left(\rho_s C_{p,s} + C_{p,a} \sum_{i} q_i\right) \frac{\partial T}{\partial t} \\
&\quad + \varepsilon \frac{C_{p,g}}{R} \frac{\partial P}{\partial t} + \frac{C_{p,g}}{R} \frac{\partial (u P)}{\partial z} \\
&\quad - \frac{\partial}{\partial z}\left(K_z \frac{\partial T}{\partial z}\right) \\
&\quad + (1-\varepsilon) \sum_{i} \left(C_{p,a} T + \Delta H_i\right) \frac{\partial q_i}{\partial t} + \frac{2 h_{\mathrm{in}}}{r_{\mathrm{in}}} \left(T - T_w\right) = 0
\end{aligned}
```

This is $`\varepsilon`$ times [haghpanah2013, Eq. (A.8)] with $`u = \varepsilon v`$; the term $`(1-\varepsilon)\sum_i \Delta H_i \partial q_i/\partial t`$ with $`\Delta H_i < 0`$ is the paper's source $`(1-\varepsilon)\sum_i (-\Delta H_i) \partial q_i/\partial t`$ moved to the left. Mocca writes the adsorbed-phase term as $`(\tilde c_{pg} T + \Delta h_i + \Delta H_i)`$ with $`\Delta h_i = 0`$ when the adsorbed phase has the gas heat capacities, which this package arranges (`src/haghpanah2013/builders.jl:84-91`). The coefficient $`C_{p,g}/R`$ uses Mocca's $`R`$ (Mocca/src/balances/energy.jl:116), so $`C_{p,g} P/R = C_{p,g} c T`$ with Mocca's $`c`$. $`K_z`$ is constant. Conformance row 'Column energy balance': match.

### 2.10 Wall energy balance

**(ME12)** [haghpanah2013, Eq. (A.9)] (Mocca/docs/src/model.md:496-505):

```math
\rho_w C_{p,w} \frac{\partial T_w}{\partial t} = K_w \frac{\partial^2 T_w}{\partial z^2} + \frac{2 r_{\mathrm{in}} h_{\mathrm{in}}}{r_{\mathrm{out}}^2 - r_{\mathrm{in}}^2} \left(T - T_w\right) - \frac{2 r_{\mathrm{out}} h_{\mathrm{out}}}{r_{\mathrm{out}}^2 - r_{\mathrm{in}}^2} \left(T_w - T_a\right)
```

Conformance row 'Wall energy balance': match. End conditions in (ME17).

### 2.11 Parameters

Values as printed and in SI from the spec's verified tables, with the code line that holds each. Loadings: 1 mmol g⁻¹ = 1 mol kg⁻¹ (E1).

**Isotherm, [haghpanah2013, Table 2] (spec 8.1)**, `src/haghpanah2013/parameters.jl:475-482`:

| Symbol | CO2 | N2 | Unit as printed | SI unit |
|---|---|---|---|---|
| $`b_{0,i}`$ | 8.65 × 10⁻⁷ | 2.50 × 10⁻⁶ | m³ mol⁻¹ | m³ mol⁻¹ |
| $`d_{0,i}`$ | 2.63 × 10⁻⁸ | 0.00 | m³ mol⁻¹ | m³ mol⁻¹ |
| $`\Delta U_{b,i}`$ | −36 641.21 | −1.58 × 10⁴ | J mol⁻¹ | J mol⁻¹ |
| $`\Delta U_{d,i}`$ | −35 690.66 | 0.00 | J mol⁻¹ | J mol⁻¹ |
| $`q_{sb,i}`$ | 3.09 | 5.84 | mmol g⁻¹ | mol kg⁻¹; × $`\rho_s`$ for mol m⁻³ (E1 (a)) |
| $`q_{sd,i}`$ | 2.54 | 0.00 | mmol g⁻¹ | mol kg⁻¹; × $`\rho_s`$ for mol m⁻³ (E1 (a)) |

**Column, adsorbent and gas, [haghpanah2013, Table 3] (spec 8.2)**, `src/haghpanah2013/parameters.jl:484-512`:

| Symbol | Value as printed | SI value | Source |
|---|---|---|---|
| $`L`$ | 1 m | 1.0 m | Table 3 |
| $`r_{in}`$ | 0.1445 m | 0.1445 m | Table 3 |
| $`r_{out}`$ | 0.1620 m | 0.162 m | Table 3 |
| $`\varepsilon`$ | 0.37 | 0.37 | Table 3 |
| $`\varepsilon_p`$ | 0.35 | 0.35 | Table 3 |
| $`r_p`$ | 1.0 × 10⁻³ m | 1.0e-3 m | Table 3 |
| $`\tau'`$ | 3 | 3.0 | Table 3 |
| $`\rho_s`$ | 1130 kg m⁻³ | 1130.0 kg m⁻³ | Table 3 |
| $`\rho_w`$ | 7800 kg m⁻³ | 7800.0 kg m⁻³ | Table 3 |
| $`C_{p,g}`$ | 30.7 J mol⁻¹ K⁻¹ | 30.7 J mol⁻¹ K⁻¹ | Table 3 |
| $`C_{p,a}`$ | 30.7 J mol⁻¹ K⁻¹ | 30.7 J mol⁻¹ K⁻¹ | Table 3 |
| $`C_{p,s}`$ | 1070 J kg⁻¹ K⁻¹ | 1070.0 J kg⁻¹ K⁻¹ | Table 3 |
| $`C_{p,w}`$ | 502 J kg⁻¹ K⁻¹ | 502.0 J kg⁻¹ K⁻¹ | Table 3 |
| $`\mu`$ | 1.72 × 10⁻⁵ kg m⁻¹ s⁻¹ | 1.72e-5 Pa s | Table 3 |
| $`D_m`$ | 1.60 × 10⁻⁵ m² s⁻¹ | 1.6e-5 m² s⁻¹ | Table 3 |
| $`K_z`$ | 0.09 J m⁻¹ K⁻¹ s⁻¹ | 0.09 W m⁻¹ K⁻¹ | Table 3 |
| $`K_w`$ | 16 J m⁻¹ K⁻¹ s⁻¹ | 16.0 W m⁻¹ K⁻¹ | Table 3 |
| $`h_{in}`$ | 8.6 J m⁻² K⁻¹ s⁻¹ | 8.6 W m⁻² K⁻¹ | Table 3 |
| $`h_{out}`$ | 2.5 J m⁻² K⁻¹ s⁻¹ | 2.5 W m⁻² K⁻¹ | Table 3 |
| $`R`$ (this package: isotherm, $`\Delta H_i`$) | 8.314 m³ Pa mol⁻¹ K⁻¹ | 8.314 Pa m³ mol⁻¹ K⁻¹ | Table 3; plan decision 3 |
| $`R`$ (Mocca: $`c`$, devices, $`C_{p,g}/R`$) | — | 8.3144598 J mol⁻¹ K⁻¹ | Mocca/src/framework/types.jl:3; D005 |
| $`T_{feed}`$ | 298.15 K | 298.15 K | Table 3 |
| $`T_a`$ | 298.15 K | 298.15 K | Table 3 |

**Energy and plant constants, [haghpanah2013, spec 8.3; M4; M6]**, `src/haghpanah2013/parameters.jl:513-523`:

| Symbol | Value as printed | SI value | Source |
|---|---|---|---|
| $`P_f`$ | 1 bar | 1.0e5 Pa | Table 3; p. 4260 |
| $`\gamma`$ | 1.4 | 1.4 | Table 3; p. 4260 |
| $`\eta`$ | 0.72 | 0.72 | Table 3; p. 4260 |
| $`P_{atm}`$ | 1 bar | 1.0e5 Pa | p. 4260 |
| vacuum pump discharge pressure | 1 bar | 1.0e5 Pa | p. 4260 |
| $`M_{CO_2}`$ | 44.0095 g mol⁻¹ | 0.0440095 kg mol⁻¹ | M4 (NIST) |
| $`P_{plant}`$ | 500 MW | 5.0e8 W | M6 |
| $`\dot m_{CO_2}`$ (emitted) | 10 000 t per day | 10 000 × 10³ / 86 400 kg s⁻¹ (expression in code) | M6 |
| $`f_{cap}`$ (captured fraction) | 0.9 | 0.9 | M6 |

**Operating points.** Base case, [haghpanah2013, Table 4] (spec 8.5), `src/haghpanah2013/parameters.jl:534-547`; MPC nominal point, the Table 6 row at $`P_L`$ = 0.07 bar [haghpanah2013, Table 6] (spec 8.6), `src/haghpanah2013/parameters.jl:568` through `table6_operating` (`:559-589`):

| Symbol | Base case (Table 4) | Table 6, $`P_L`$ = 0.07 bar | Unit (SI) |
|---|---|---|---|
| $`P_H`$ | 1.0 bar = 1.0e5 | 5.73 bar = 5.73e5 | Pa |
| $`P_I`$ | 0.2 bar = 2.0e4 | 0.53 bar = 5.3e4 (manipulated in the MPC study) | Pa |
| $`P_L`$ | 0.1 bar = 1.0e4 | 0.07 bar = 7.0e3 | Pa |
| $`v_{feed}`$ | 1 | 0.15 | m s⁻¹ |
| $`y_{feed}`$ (CO2) | 0.15 | 0.15 (Table 4, carried over; spec 9.7) | 1 |
| $`\lambda`$ | 0.5 | 0.5 (Table 4, carried over; spec 9.7) | s⁻¹ |
| $`t_{press}`$ | 15 | 20 (A4) | s |
| $`t_{ads}`$ | 15 | 70.93 in Table 6; shortened for the MPC nominal point (setup-todo; value from a scratch scan, to be replaced by the official retune run, Sec. 10, O12) (manipulated) | s |
| $`t_{bd}`$ | 30 | 54.13 | s |
| $`t_{evac}`$ | 40 | 88.45 | s |

**Derived quantities** (computed in code, not copied here): $`d_p = 2 r_p`$ (`src/haghpanah2013/parameters.jl:627`); $`A = \pi r_{in}^2`$ (`:685`); $`K_D`$ (ME4, `:697`); $`y_{N_2,feed} = 1 - y_{feed}`$ (`:704`); $`t_{cycle}`$ (ME36, `:711`); $`D_L`$ (ME5, in Mocca; also `D_L`, `:637`, for the X1 report only); $`Pe`$ and $`Pe_h`$ (ME42, ME43, `:646`, `:674-678`, X1 report only); $`\Delta z = L/N`$ and $`\Delta V = A L/N`$ (Mocca mesh); the valve conductance $`C_v`$ (ME14, in Mocca); the wall cross-section $`A_w = \pi (r_{out}^2 - r_{in}^2)`$ (Mocca/src/balances/unit_parameters.jl:89-93).

**Mocca state bounds** (D006; Mocca/src/framework/variables.jl:13-58, Mocca/src/balances/sorbent.jl:8-13): $`P \ge`$ 1000 Pa; $`T, T_w \ge`$ 200 K; $`10^{-12} \le y_i \le 1 - 10^{-12}`$; $`q_i \ge 10^{-10}`$ mol m⁻³. None is settable through Mocca's public API. The nominal point's $`P_L`$ = 7000 Pa and any chosen $`P_I`$ lie above the pressure bound.

## 3. Boundary and initial conditions

### 3.1 Exchange at the bed ends

In Mocca a bed has no boundary conditions of its own. Each end cell exchanges gas and enthalpy only with the flow devices attached at that end; advective, dispersive and conductive fluxes are computed only on faces between two cells (conformance row 'Outlet zero gradients'; Jutul/src/core_types/core_types.jl:579-587). This package attaches three devices (`src/haghpanah2013/builders.jl:10-24`, `:232`): the feed device $`V_{feed}`$ at $`z = 0`$, the light-product device $`V_{product}`$ at $`z = L`$, and the extract (vacuum) device $`V_{extract}`$ at $`z = 0`$. In each step every device is closed, a valve, or a flow controller (Mocca/docs/src/model.md:517-552; Mocca/src/devices/device.jl:166-214). The molar flow $`F`$ of a device is signed, positive from its inlet port to its outlet port. The bed is attached to the outlet port of $`V_{feed}`$, so $`F > 0`$ is into the bed, and to the inlet port of $`V_{product}`$ and $`V_{extract}`$, so $`F > 0`$ is out of the bed; a backflow is $`F < 0`$. The end cell of a device is $`j_e`$: $`j_e = 1`$ at $`z = 0`$, $`j_e = N`$ at $`z = L`$.

**(ME13)** Closed device:

```math
F = 0
```

**(ME14)** Linear valve, between the end cell $`j_e`$ and a boundary at pressure $`P_b(t)`$, with the default conductance of the half cell at the bed end (Mocca/src/devices/device.jl:171-191; Mocca/src/interface/builder.jl:282-286; Mocca/src/balances/geometry.jl:84-90):

```math
F = C_v \left(P_{\mathrm{in}} - P_{\mathrm{out}}\right) \frac{P_{\mathrm{up}}}{R T_{\mathrm{up}}}, \qquad C_v = \frac{\varepsilon K_D A}{\mu \Delta z / 2}
```

$`P_{in}`$ and $`P_{out}`$ are the pressures of the device's inlet and outlet ports: $`(P_b, P_{j_e})`$ for $`V_{feed}`$ and $`(P_{j_e}, P_b)`$ for $`V_{product}`$ and $`V_{extract}`$. "up" is the port with the higher pressure, and $`P_{up}`$, $`T_{up}`$ are its pressure and temperature (Mocca/src/devices/device.jl:185-190): the boundary for an inflow, the end cell for an outflow. $`C_v (P_{in} - P_{out})`$ is the volumetric flow of Darcy's law (ME4) over the half cell between the end-cell centre and the column face, so the boundary pressure acts at the face, as $`\bar P_{0.5}`$ or $`\bar P_{N+0.5}`$ does in [haghpanah2013, Eqs. (34), (35), SI Table 2] with the half-cell approximation of Eq. (32). The molar flow takes the upstream concentration; for an outflow that is the end cell's, not the face's (D008 (b)).

**(ME15)** Volumetric feed controller in the adsorption step (Mocca/src/devices/device.jl:201-214; `src/haghpanah2013/builders.jl:237`):

```math
F = Q_{\mathrm{feed}} \frac{P_1}{R T_{\mathrm{feed}}}, \qquad Q_{\mathrm{feed}} = \varepsilon A v_{\mathrm{feed}}
```

with $`P_1`$ the pressure of the first cell (the outlet port is attached to it) and $`T_{feed}`$ that of the feed boundary. The paper instead fixes the face velocity, $`\bar v\vert_{Z=0} = 1`$ [haghpanah2013, Eq. (14)], and computes the inlet face pressure from it (Eq. 36); the face velocity Mocca imposes is $`v_{feed} (P_1/P_{0.5})(T_{0.5}/T_{feed})`$ (D008 (a)).

**(ME16)** Source terms of the end cell $`j_e`$ for a device with flow $`F`$ and upstream port "up" (Mocca/docs/src/model.md:517-534):

```math
\dot n_{i} = \pm F y_{\mathrm{up},i}, \qquad \dot H = \pm F C_{p,g} T_{\mathrm{up}}
```

with the plus sign when the bed is attached to the device's outlet port ($`V_{feed}`$) and the minus sign when it is attached to the inlet port ($`V_{product}`$, $`V_{extract}`$). The sign is fixed by the device's orientation, not by the direction of flow: $`F`$ carries the direction, and "up" picks the composition and temperature. A stream entering the bed ($`F > 0`$ through $`V_{feed}`$; $`F < 0`$ through $`V_{product}`$ or $`V_{extract}`$) carries the boundary's composition and temperature: the feed ($`y_{feed}`$, $`T_{feed}`$) for $`V_{feed}`$; for a backflow through $`V_{extract}`$ also the feed composition at $`T_{feed}`$, and through $`V_{product}`$ Mocca's light product (the feed with CO2 cut to a trace) at $`T_{feed}`$ (D009). A leaving stream carries the end cell's $`y_i`$ and $`T`$, which leaves the cell temperature unchanged. With constant, equal molar heat capacities the enthalpy bracket of Mocca's inflow term reduces to $`F C_{p,g} T_{up}`$ (conformance row 'Inlet temperature').

This is the conservative form of the paper's Danckwerts conditions, Eqs. (8), (10): the total inflow of component $`i`$ is $`F y_{feed,i}`$ and of enthalpy $`F C_{p,g} T_{feed}`$, with no dispersive or conductive flux across the end. The face values $`y_{i,0.5}`$ and $`\bar T_{0.5}`$ of SI Table 2 are not formed, and the paper's Péclet numbers $`Pe`$, $`Pe_h`$ do not appear in the solved model (this package computes them only as diagnostics of the X1 report, Sec. 6.5): U1 has no counterpart, and $`T_{feed}`$ enters directly, as A2 requires. At an outlet the stream leaves at the end cell's state, which is SI Table 2's $`y_{i,N+0.5} = y_{i,N}`$, $`\bar T_{N+0.5} = \bar T_N`$ and the zero-gradient conditions Eqs. (9), (11), (16), (17), while gas leaves; a backflow through an outlet valve brings in the valve's boundary gas instead of the end cell's (D009). The inflow concentration in pressurisation is taken at the boundary pressure and $`T_{feed}`$, not at $`\bar T_{0.5}`$ (D008 (c)).

**(ME17)** Wall ends: conduction from the first and last wall cell to $`T_a`$ through a half cell (Mocca/src/balances/wall.jl:87-109), the half-cell form of $`T_w = T_a`$ at $`z = 0`$ and $`z = L`$ [haghpanah2013, Eqs. (12), (A.14), (A.15)]:

```math
\dot Q_{w,j_e} = -\frac{K_w A_w}{\Delta z / 2} \left(T_{w,j_e} - T_a\right), \qquad A_w = \pi \left(r_{\mathrm{out}}^2 - r_{\mathrm{in}}^2\right)
```

with $`\dot Q_{w,j_e}`$ the heat source into the end wall cell, negative when $`T_{w,j_e} > T_a`$ (Mocca/src/balances/wall.jl:97).

### 3.2 Prescribed pressure ramps

**(ME18)** Boundary pressure of a ramped step, $`0 \le t \le t_{step}`$, with $`t`$ the time since the start of the step (Mocca/src/devices/device.jl:246-260):

```math
P_b(t) = P_{\mathrm{end}} + \left(P_{\mathrm{start}} - P_{\mathrm{end}}\right) \exp\left(-\lambda \left(t - t_0\right)\right)
```

Here $`t`$ and $`t_0`$ are measured from the start of the Mocca stage that holds the step: when it builds a stage's boundary conditions, Mocca adds the stage's start time to the ramp's $`t_0`$ (`shift_profile`, Mocca/src/operation/schedule.jl:102; Mocca/src/devices/device.jl:264). In normal operation $`t_0 = 0`$: time is measured from the start of each step [haghpanah2013, U11 (a)]. With $`\tau = t v_0/L`$ the paper's exponent $`-\lambda \tau L/v_0`$ equals $`-\lambda t`$, so $`\lambda`$ = 0.5 s⁻¹ is a dimensional rate passed unchanged as Mocca's `ramp_rate` (`src/haghpanah2013/builders.jl:243`; conformance row 'Pressure ramps'). $`P_{start}`$ is the nominal end pressure of the step before (Mocca/src/interface/steps.jl:6-7, 152-160, 225, 292, 346), not the pressure the bed actually reached. The restart rule with $`t_0 \ne 0`$ is in Sec. 7.3.

**(ME19)** Pressurisation, at $`z = 0`$ [haghpanah2013, Eq. (57)]:

```math
P_b^{\mathrm{press}}(t) = P_H - \left(P_H - P_L\right) e^{-\lambda t}
```

**(ME20)** Blowdown, at $`z = L`$ [haghpanah2013, Eq. (58)]:

```math
P_b^{\mathrm{bd}}(t) = P_I + \left(P_H - P_I\right) e^{-\lambda t}
```

**(ME21)** Evacuation, at $`z = 0`$ [haghpanah2013, Eq. (59)]:

```math
P_b^{\mathrm{evac}}(t) = P_L + \left(P_I - P_L\right) e^{-\lambda t}
```

### 3.3 The four steps

Built as Mocca steps in `src/haghpanah2013/builders.jl:234-241`. Mocca's mapping of the steps to devices is in Mocca/docs/src/model.md:581-586.

| Step (duration) | $`z = 0`$ | $`z = L`$ | Paper [haghpanah2013] | Differences |
|---|---|---|---|---|
| Pressurisation ($`t_{press}`$) | $`V_{feed}`$: linear valve (ME14) to the boundary $`P_b^{press}(t)`$ (ME19) at $`y_{feed}`$, $`T_{feed}`$; inflow per (ME16) | closed (ME13) | spec 7.6: open–closed; Eq. (57) at $`Z = 0`$; Danckwerts $`y_{i,0.5}`$, $`\bar T_{0.5}`$ (SI Table 2, A2); $`\bar P_{N+0.5} = \bar P_N`$ | D008 (c): inflow at $`y_{feed}`$ and at the concentration $`P_b/(R T_{feed})`$ |
| Adsorption ($`t_{ads}`$) | $`V_{feed}`$: volumetric feed (ME15), $`Q_{feed} = \varepsilon A v_{feed}`$, at $`y_{feed}`$, $`T_{feed}`$ | $`V_{product}`$: linear valve to the constant boundary $`P_H`$; outflow at the end cell's state (raffinate) | spec 7.7 / 7.1: open–open; $`\bar v\vert_{Z=0} = 1`$ (Eq. 14), $`\bar P\vert_{Z=1} = 1`$ (Eq. 13), inlet pressure by Eq. (36) | D008 (a), (b), (c); D009 for a backflow at $`z = L`$ |
| Blowdown ($`t_{bd}`$) | closed (ME13) | $`V_{product}`$: linear valve to $`P_b^{bd}(t)`$ (ME20); outflow at the end cell's state | spec 7.8: closed–open; Eq. (58) at $`Z = 1`$ | D008 (b); D009 (backflow brings light product at $`T_{feed}`$) |
| Evacuation ($`t_{evac}`$) | $`V_{extract}`$: linear valve to $`P_b^{evac}(t)`$ (ME21); outflow towards $`z = 0`$ at the end cell's state (extract) | closed (ME13) | spec 7.9: reverse, light-product end closed; Eq. (59) at $`Z = 0`$ | D008 (b); D009 (backflow brings feed gas at $`T_{feed}`$) |

In every step both wall ends follow (ME17), and the closed end has no flux of any kind, which gives $`\bar v = 0`$ and the zero-gradient conditions there (conformance row 'Closed end').

### 3.4 Initial condition and continuity

**(ME22)** Initial state of the first cycle, uniform in $`z`$ [haghpanah2013, Assumption 14; U5]; D006 (`src/haghpanah2013/builders.jl:148-154`; conformance row 'DCB initial state, U3; cycle initial state, U5'):

```math
P = P_L, \qquad T = T_w = T_{\mathrm{feed}} = T_a, \qquad y_{\mathrm{CO_2}} = 10^{-12}, \qquad y_{\mathrm{N_2}} = 1 - 10^{-12}, \qquad q_i = \max\left(q_i^*\left(c^0, T_{\mathrm{feed}}\right), 10^{-10}\right)
```

with $`c^0 = (0, P_L/(R T_{feed}))`$: the bed is passed to Mocca as pure N2, $`y = (0, 1)`$, its loading is computed from that composition, and Mocca then moves $`y_{CO_2}`$ and $`q_{CO_2}`$ to their floors (D006). Within a cycle, the state at the end of each step is the initial state of the next (Assumption 14); the four steps of a cycle are one Mocca simulation. Between cycles each run restarts from the last state (Sec. 7.2; D004).

## 4. Cyclic steady state

**(ME23)** The cycle map. With $`x`$ the state at the start of a cycle (Sec. 7.1) and the operating inputs held fixed, one cycle maps $`x`$ to the state at its end; a cyclic steady state is a fixed point:

```math
x_{n+1} = \Phi\left(x_n\right), \qquad x^\star = \Phi\left(x^\star\right)
```

### 4.1 MPC study: Newton's method on the cycle map

Decision (iii) of the setup-todo (a decision, not a verified source): the cyclic steady state of the MPC study is found with Mocca's `cyclic_steady_state(p; method = :newton)`, a cycle change of $`10^{-8}`$ is accepted, it is confirmed by a few plain cycles at a tight nonlinear tolerance, and this is recorded as a numerical choice. The X1 plan applies it to set TC (default 6 as amended by M23; Sec. 6.3). This package calls the route from `experiments/css_cycle.jl` (`newton_route`, `:267-341`; D010), which passes the entries of the config's `[css]` table that Mocca takes (`method`, `tol`, `handover`, `krylov`, `coarse_cells`, `max_cycles`, `warm_start`) and `nonlinear_tolerance` to `Mocca.cyclic_steady_state` (`:280-283`); the other `[css]` entries, `confirm_cycles`, `confirm_nonlinear_tolerance` and `fallback_max_cycles`, are the script's own (`:34-37`). One `nonlinear_tolerance` keyword reaches the plain hand-over cycles and Newton's cycle map (Mocca/src/interface/process.jl:425-496), so Mocca's own default for the map, $`10^{-8}`$ (Mocca/src/operation/gradients.jl:99), applies only where none is passed. Mocca runs `handover` = 3 plain cycles from the initial state, then iterates (Mocca/src/interface/process.jl:306-353; Mocca/src/operation/gradients.jl:375-454):

**(ME24)** Newton iteration on the cycle map:

```math
\left(I - \frac{\partial \Phi}{\partial x}\right) \delta = \Phi(x) - x, \qquad x \leftarrow x + \delta
```

with $`\partial\Phi/\partial x`$ from forward sensitivities over the simulated cycle (the full Jacobian below 800 bed variables, GMRES above; a bed of more than 40 cells is first solved on coarser grids, converged to $`10^{-6}`$ only, and interpolated as the start). Two defaults change this path. With Mocca's default `warm_start = true`, a repeated solve on the same `Process` starts from the steady state and Jacobian stored by its last solve, without the plain cycles and without the coarse grids. If Newton's method fails or does not converge, Anderson acceleration runs to a cycle change of $`10^{-1}`$, then $`10^{-3}`$, and Newton's method is retried from each (Mocca/src/interface/process.jl:301, 306-330, 356-369). In the MPC study the same process is solved many times, so the warm start is the normal case unless it is turned off (O3). Every X1 Newton config and `experiments/configs/css_cycle.toml` set `warm_start = false`, and each run builds a fresh `Process` (X1 plan, defaults 5 and 7), so these runs take the cold path: hand-over cycles, then coarse grids above `coarse_cells` = 40 cells. Newton's method stops when the cycle change falls below the tolerance:

**(ME25)** Cycle change (Mocca/src/operation/css.jl:31-75):

```math
\delta_{\mathrm{cyc}} = \max_{v} \max_{j} \frac{\lvert x_{v,j}^{\mathrm{end}} - x_{v,j}^{\mathrm{start}} \rvert}{\max\left(\max_{j} \lvert x_{v,j}^{\mathrm{start}} \rvert, s_v\right)}
```

over the bed's primary variables $`v`$ ($`P`$, $`y_i`$, $`q_i`$, $`T`$, $`T_w`$; per component for $`y_i`$ and $`q_i`$), with floors $`s_v`$ = $`10^{-6}`$ for mole fractions and machine epsilon otherwise. The loading floor would be $`10^{-3}`$ of the saturation capacity, but with this package's own isotherm Mocca's `saturation_capacity` returns `nothing` and the floor falls to machine epsilon, which matters only for a component whose loading is near zero everywhere (plan decision 2). Once $`\delta_{cyc} < 10^{-3}`$ Newton's method keeps the solver steps of its cycle, cuts included, so the steady cycle can lie on other than the scheduled steps (Mocca/src/operation/gradients.jl:457-487); which steps are kept depends on the path above (warm start, fallback). Mocca's default tolerance is $`10^{-9}`$ (Mocca/src/interface/process.jl:364).

**Confirmation and fallback** (`newton_route`, `experiments/css_cycle.jl:267-341`; D010; X1 plan Sec. 2.7). From the steady state Mocca returns, the script runs `confirm_cycles` plain cycles on Newton's own steps, each ministep with the forces of the scheduled report step that holds it (`report_step_index`, `ministep_forces`, `experiments/common/haghpanah2013.jl:183-235`), and as many on the scheduled steps, both at `confirm_nonlinear_tolerance`; each writes its performance (Sec. 5) and its cycle change (ME25) to `css.csv`. The steps are frozen when the steady cycle has more ministeps than the schedule has report steps (`frozen_steps`, `experiments/common/haghpanah2013.jl:215-218`); only then does it run plain cycles on the scheduled steps from the steady state until $`\delta_{cyc}`$ falls below `tol`, at most `fallback_max_cycles` = 500 of them (X1 plan, question 14 (b), M2). A Newton solve that does not converge below `tol` is written with `converged = false` and left out of every X1 sequence and comparison, unless the value is read at a fallback cycle that reached `tol` (D010). The MPC acceptance is judged on the confirmation on Newton's own steps (X1 plan Sec. 2.7); no threshold on the change over those cycles is set (O3).

**Settings in use at e63e91d.** X1's Newton runs take Mocca's defaults, `tol` = $`10^{-9}`$, `handover` = 3, `krylov = "auto"`, `coarse_cells` = 40, `max_cycles` = 500, with `warm_start = false` and `confirm_cycles` = 5 (X1 plan, default 5), at `nonlinear_tolerance` = `T*` = $`10^{-6}`$ (D004; M22) and confirmation at `T*`, except: each run of set FP runs and confirms at its own tolerance, $`10^{-6}`$, $`10^{-8}`$ or $`10^{-10}`$ (question 5 (c); M15); set TC, at the Table 6 row with $`P_L`$ = 0.07 bar on (100, ¼ s), runs Newton once to `tol` = $`10^{-8}`$ for the MPC acceptance (iii) and once to $`10^{-9}`$, and confirms at $`10^{-8}`$ (default 6 as amended by M23, since $`10^{-10}`$ cut steps at the finest FP settings, M22). `experiments/configs/css_cycle.toml` is an example at N = 30, not an X1 run (`tol` $`10^{-9}`$, `nonlinear_tolerance` and `confirm_nonlinear_tolerance` $`10^{-8}`$). See Sec. 10, O3, and Sec. 11.

### 4.2 Reproduction runs

- **V5, V6: 500 plain cycles** from the initial bed, with no convergence test, metrics read at cycle 500 [haghpanah2013, U7 (ii); spec 9.6]; conformance decision 2 (d). `plain_cycles` (`experiments/cycle.jl:39-75`) runs one `Mocca.simulate` call per cycle (`:52`), each after the first from `Mocca.restart_state` of the last state (`:56`; D004); `experiments/configs/cycle.toml:16` sets `cycles = 500`, as does every plain X1 config. After each cycle it also writes Mocca's cycle change (ME25) between the cycle's start and the restart of its end to `css.csv` (`:57`; X1 plan W3), so the plain route and the Newton route report the same measure.
- **V7, V8: the D001 criterion** [haghpanah2013, U7 (iii)]; D001. Per cycle $`n`$:

**(ME26)** CO2 mass balance error of cycle $`n`$, in percent ([estupinanperez2019, Eq. (1)] applied to CO2):

```math
e_n = \frac{\lvert n_{\mathrm{CO_2},\mathrm{in}} - n_{\mathrm{CO_2},\mathrm{out}} \rvert}{n_{\mathrm{CO_2},\mathrm{in}}} \times 100
```

with $`n_{CO_2,in}`$ the CO2 through $`V_{feed}`$ over the cycle (pressurisation and adsorption) and $`n_{CO_2,out}`$ the CO2 through $`V_{product}`$ and $`V_{extract}`$ over the cycle (adsorption, blowdown, evacuation), each by (ME27) (`src/haghpanah2013/metrics.jl:244-247`; `cycle_performance`, `experiments/common/haghpanah2013.jl:361-362`, `:380`). Cyclic steady state is the end of the first run of five consecutive cycles with $`e_n < 0.5`$ (strictly); no minimum cycle count, so the earliest is cycle 5 (`src/haghpanah2013/metrics.jl:26`, `:34`, `:258-266`). Mocca's own `:mass_balance` route has a minimum of 50 cycles, which U7 (iii) does not state, and is not used (conformance row 'CSS for V7, V8').

Status at e63e91d (D001, revised 2026-12-04 and 2026-12-05): `plain_cycles` applies `css_reached` (`src/haghpanah2013/metrics.jl:258-266`; tested in `test/haghpanah2013/metrics.jl:325-337`) to the $`e_n`$ of the cycles so far after each cycle and writes the D001 cycle, once reached, to `css.csv` as `d001_cycle` (`experiments/cycle.jl:58-60`), together with the step-end profiles of that cycle (`:62`; X1 plan, decision M3). No run stops on it: the run goes on to `cycles`, so one plain run gives the values at cycle 500 (V5, V6, V10) and at the D001 cycle (V7, V8, V11; X1 plan, default 16 and M16). `d001_performance` (`src/haghpanah2013/extractors.jl:460-468`) returns the D001 cycle and its row of `performance.csv`, which `experiments/x1_report.jl` reads. A value read at the D001 cycle is never extrapolated in X1; its offset from the Newton steady state at the same N, `max_dt` and `T*` is written beside the discretisation error (X1 plan Sec. 2.7).

## 5. Performance definitions

All metrics are computed by this package from Mocca's device streams, not by Mocca's `performance` (conformance Sec. 6), in `cycle_performance` (`experiments/common/haghpanah2013.jl:347-385`) from the functions of `src/haghpanah2013/metrics.jl`. `cycle_performance` was moved there from `experiments/cycle.jl` on 2026-12-04 (D007, D008, D009; X1 plan W2), so that `experiments/cycle.jl` and `experiments/css_cycle.jl` write the same rows: the plain cycles, and Newton's steady cycle with its confirmation and fallback cycles (Sec. 4.1). Integrals over time are right-endpoint sums over the solver's accepted steps $`k`$ of length $`\Delta t_k`$ (D007). Step windows are those of $`t_{press}`$, $`t_{ads}`$, $`t_{bd}`$, $`t_{evac}`$ in sequence with no idle time (`src/haghpanah2013/records.jl:172-180`); a solver step belongs to the window that holds its midpoint (`:154-162`).

### 5.1 Which streams count

| Stream | Device | End | Step | Role | Counts in |
|---|---|---|---|---|---|
| Feed | $`V_{feed}`$ | $`z = 0`$ | pressurisation | feed | denominator of recovery (ME29); $`n_{CO_2,in}`$ of (ME26); $`E_{press}`$ |
| Feed | $`V_{feed}`$ | $`z = 0`$ | adsorption | feed | denominator of recovery (ME29); $`n_{CO_2,in}`$ of (ME26); $`E_{ads}`$ |
| Raffinate (N2-rich light product) | $`V_{product}`$ | $`z = L`$ | adsorption | waste | $`n_{CO_2,out}`$ of (ME26) only |
| Blowdown gas | $`V_{product}`$ | $`z = L`$ | blowdown | waste | $`n_{CO_2,out}`$ of (ME26); $`E_{bd}`$ |
| Extract (CO2-rich product) | $`V_{extract}`$ | $`z = 0`$ | evacuation | product | purity (ME28), numerator of recovery (ME29), $`E_T`$ (ME34), productivity (ME35); $`n_{CO_2,out}`$ of (ME26); $`E_{evac}`$ |

The product is the evacuation extract only [haghpanah2013, Eqs. (60), (61), (70), (71); 10.3 note on "extract stream(s)"]. The raffinate and the blowdown gas are lost: they enter no product-side metric, only the cycle balance of D001. Each amount is net, with any backflow through the device subtracted at the composition of the device's outlet port (E4 (b); D009); in the evacuation, the backflow late in the step brings in feed gas at $`T_{feed}`$ (D009).

### 5.2 Amounts

**(ME27)** Moles of component $`i`$ through device $`d`$ in step window $`s`$ (E3: the factor $`L/v_0`$ restored, so these are amounts in mol; E4 (b): positive in the step's own flow direction; M3: the same for N2), `src/haghpanah2013/metrics.jl:50-58`:

```math
n_i^{s} = \sum_{k \in s} F_k y_{\mathrm{up},i,k} \Delta t_k
```

$`F_k`$ and $`y_{up,i,k}`$ are Mocca's device flow and upstream-port composition at the end of step $`k`$ (`src/haghpanah2013/records.jl:116-143`), not the face values of [haghpanah2013, Eqs. (62)–(64)] (D008).

### 5.3 Purity and recovery

**(ME28)** CO2 purity of the extract [haghpanah2013, Eq. (60); M3], as a fraction in the code (the spec writes percent), `src/haghpanah2013/metrics.jl:67-71`:

```math
\mathrm{Pu} = \frac{n_{\mathrm{CO_2}}^{\mathrm{evac}}}{n_{\mathrm{CO_2}}^{\mathrm{evac}} + n_{\mathrm{N_2}}^{\mathrm{evac}}}
```

**(ME29)** CO2 recovery [haghpanah2013, Eq. (61)], a fraction, `src/haghpanah2013/metrics.jl:81-85`:

```math
\mathrm{Re} = \frac{n_{\mathrm{CO_2}}^{\mathrm{evac}}}{n_{\mathrm{CO_2}}^{\mathrm{press}} + n_{\mathrm{CO_2}}^{\mathrm{ads}}}
```

Both are per cycle, without correction for a change of the bed's CO2 inventory over the cycle; at a cyclic steady state that change is zero. How the controller and the Gaussian processes score recovery within a transient is open (Sec. 10, O8).

### 5.4 Energy

The four step energies follow [haghpanah2013, Eqs. (66)–(69)] with $`\varepsilon \pi r_{in}^2 v_0 P_0 \bar v \bar P = Q P`$, $`Q`$ the volumetric flow at the face and $`P`$ the face pressure, as sums over solver steps (D007), `src/haghpanah2013/metrics.jl:125-192`, called at `experiments/common/haghpanah2013.jl:371-376`. In the valve steps $`Q_k = F_k / c_{up,k}`$ (`src/haghpanah2013/metrics.jl:96`), the volumetric flow at upstream conditions, and $`P_{b,k}`$ is the boundary ramp; D008 (b) does not affect the energies. One constant efficiency $`\eta`$ serves compressor and vacuum pump (Assumption 19). Each zero branch is applied at every solver step (U8 (a)).

**(ME30)** Pressurisation, compression from $`P_f`$ [haghpanah2013, Eq. (66); U8]:

```math
E_{\mathrm{press}} = \frac{1}{\eta} \frac{\gamma}{\gamma - 1} \sum_{k \in \mathrm{press}, P_{b,k} > P_f} Q_k P_{b,k} \left[\left(\frac{P_{b,k}}{P_f}\right)^{(\gamma-1)/\gamma} - 1\right] \Delta t_k
```

**(ME31)** Adsorption, compression from $`P_f`$ to the inlet face pressure, as printed with no zero branch [haghpanah2013, Eq. (67)], with $`Q = \varepsilon A v_{feed}`$ ($`\bar v = 1`$, Eq. 14) and $`P_{0.5,k}`$ from (ME32):

```math
E_{\mathrm{ads}} = \frac{1}{\eta} \frac{\gamma}{\gamma - 1} \sum_{k \in \mathrm{ads}} \varepsilon A v_{\mathrm{feed}} P_{0.5,k} \left[\left(\frac{P_{0.5,k}}{P_f}\right)^{(\gamma-1)/\gamma} - 1\right] \Delta t_k
```

**(ME32)** Inlet face pressure in adsorption, [haghpanah2013, Eq. (36)] in dimensional form with the half-cell approximation, Eq. (32), `src/haghpanah2013/metrics.jl:109-114`:

```math
P_{0.5} = P_1 + v_{\mathrm{feed}} \frac{\Delta z}{2} \frac{\mu}{K_D}
```

$`E_{ads}`$ thus describes the paper's feed ($`\bar v = 1`$), while the CO2 fed in adsorption is Mocca's flow (ME15), which differs from it by the factors of D008 (a).

**(ME33)** Blowdown and evacuation, vacuum pumps discharging at $`P_{atm}`$, with the zero branch while $`P_b \ge P_{atm}`$ (Eq. (68) as printed; for Eq. (69) E5 (a)), and $`Q`$ positive in the step's flow direction (E4 (b)); backflow steps ($`Q < 0`$) subtract [haghpanah2013, Eqs. (68), (69); E4; E5; U8]:

```math
\begin{aligned}
E_{\mathrm{bd}} &= \frac{1}{\eta} \frac{\gamma}{\gamma - 1} \sum_{k \in \mathrm{bd}, P_{b,k} < P_{\mathrm{atm}}} Q_k P_{b,k} \left[\left(\frac{P_{\mathrm{atm}}}{P_{b,k}}\right)^{(\gamma-1)/\gamma} - 1\right] \Delta t_k, \\
E_{\mathrm{evac}} &= \frac{1}{\eta} \frac{\gamma}{\gamma - 1} \sum_{k \in \mathrm{evac}, P_{b,k} < P_{\mathrm{atm}}} Q_k P_{b,k} \left[\left(\frac{P_{\mathrm{atm}}}{P_{b,k}}\right)^{(\gamma-1)/\gamma} - 1\right] \Delta t_k
\end{aligned}
```

The blowdown threshold uses $`P_{atm}`$ where Eq. (68) prints 1 bar; the two are equal (spec 8.3). At the MPC nominal point $`P_H > P_f`$, so $`E_{press}`$ and $`E_{ads}`$ are compression energies, and $`P_I < P_{atm}`$, so E5 is inactive; among the fixed design points E5 matters only at the Table 6 row with $`P_I`$ = 1.07 bar. In the closed loop $`P_I`$ is manipulated: whether the E5 (a) zero branch of $`E_{evac}`$, and the zero branch of Eq. (68) over the whole blowdown, become active depends on the upper bound on $`P_I`$ (O10). Both branches are applied per solver step (U8 (a)), so (ME33) holds for any $`P_I`$.

**(ME34)** Specific energy, per mass of CO2 in the extract [haghpanah2013, Eq. (70); E3; M4], J kg⁻¹ (kWh t⁻¹ only at output, × 10³/(3.6 × 10⁶)), `src/haghpanah2013/metrics.jl:202-212`:

```math
E_T = \frac{E_{\mathrm{press}} + E_{\mathrm{ads}} + E_{\mathrm{bd}} + E_{\mathrm{evac}}}{n_{\mathrm{CO_2}}^{\mathrm{evac}} M_{\mathrm{CO_2}}}
```

E3 matters here: with amounts in mol, $`E_T`$ divides an energy per cycle by a mass per cycle. The constant efficiency $`\eta`$ = 0.72 is the paper's; the MPC study reports energy, does not optimise it, and states this assumption with it (setup-todo).

### 5.5 Productivity and energy penalty

**(ME35)** Productivity [haghpanah2013, Eq. (71); M5 (a); U9], mol m⁻³ s⁻¹, `src/haghpanah2013/metrics.jl:222-225`:

```math
\mathrm{Pr} = \frac{n_{\mathrm{CO_2}}^{\mathrm{evac}}}{\pi r_{\mathrm{in}}^2 L t_{\mathrm{cycle}}}
```

per unit bed volume, reading M5 (a), as the code stands. **Pending decision 8** (plan Sec. 4; setup-todo decision (ii)): the evidence so far points to the solid-volume reading M5 (b), which divides by $`(1-\varepsilon)\pi r_{in}^2 L`$ instead and is larger by $`1/(1-\varepsilon)`$. Until decided, every reported productivity states its basis; no control decision depends on it.

**(ME36)** Cycle time [haghpanah2013, U9], `src/haghpanah2013/parameters.jl:711`:

```math
t_{\mathrm{cycle}} = t_{\mathrm{press}} + t_{\mathrm{ads}} + t_{\mathrm{bd}} + t_{\mathrm{evac}}
```

**(ME37)** Energy penalty [haghpanah2013, Eq. (72); M6], dimensionless, `src/haghpanah2013/metrics.jl:234` (not used in the MPC study):

```math
\mathrm{EP} = \frac{E_T f_{\mathrm{cap}} \dot m_{\mathrm{CO_2}}}{P_{\mathrm{plant}}}
```

with $`f_{cap}`$ = 0.9 the captured fraction (M6; `capture_fraction`).

## 6. Numerical method

### 6.1 Space

Finite volumes on $`N`$ equal cells of length $`\Delta z = L/N`$ and volume $`\Delta V = \pi r_{in}^2 L/N`$ (Mocca/src/balances/sorbent_bed.jl:5-11; conformance row 'Finite volume'), with two-point fluxes between neighbouring cells. The paper reconstructs face values with WENO (Eqs. 30–31); Mocca uses single-point upwinding, the paper's UDS (Eq. (25), cited, not transcribed in the spec), first order in space (D003; conformance row 'Face reconstruction'). The paper discretises the balances in $`(y_i, \bar P, \bar T)`$, $`n_{comp} - 1`$ component balances plus the total balance, with face values of $`\bar P/\bar T`$ in the dispersion term [haghpanah2013, Eqs. (20)–(24); spec 9.1]; Mocca discretises all $`n_{comp}`$ component balances conservatively in $`c_i`$, with the mean total concentration of the two cells at a face in the dispersion term (ME39). D003's text names only the face reconstruction, so this second difference is a gap in the log (O17).

The controller's $`N`$ = 30 is the paper's choice for optimisation, which used WENO [haghpanah2013, spec 9.6]; with UDS the paper reports purity and recovery below the reference values for $`N`$ < 100 [haghpanah2013, spec 9.8; Figure 9a, p. 4257]. The paper therefore does not justify $`N`$ = 30 with UDS: the controller model is a deliberately coarse-grid model, and its discretisation error is part of the plant–model mismatch. D003 estimates the numerical dispersion of first-order upwinding as about $`v \Delta z/2`$; at $`v = v_0`$ its ratio to $`D_L`$ (ME5) is $`Pe/(2N)`$, which `experiments/x1_report.jl` writes for every run (ME42; Sec. 6.5). Its value on the controller grid is read from the report, not stated here (O18). X1 measures the error at N = 30 directly, at `max_dt` = ⅛ s (set CV), in the step sequence C30 and at the corner (30, 1 s) (set CC), and compares it with the limit of N ∈ {50, 100, 200, 400}; N = 30 is not a refinement level (X1 plan, question 4 (b)).

**(ME38)** Semi-discrete component balance of cell $`j`$, with $`J_{i,j+1/2}`$ the molar flow through the face between cells $`j`$ and $`j+1`$ and $`S_{i,j}`$ the device source (ME16) at an end cell:

```math
\varepsilon \Delta V \frac{d c_{i,j}}{d t} + (1-\varepsilon) \Delta V \frac{d q_{i,j}}{d t} + J_{i,j+1/2} - J_{i,j-1/2} = S_{i,j}
```

**(ME39)** Face flux: Darcy advection with the concentration taken from the upwind cell, and dispersion with the mean total concentration of the two cells (Mocca/src/balances/gas.jl:154-193, `:100-110`; Jutul/src/discretization/finite-volume.jl:250-266, two-point transmissibilities, which on equal cells reduce to the forms below):

```math
J_{i,j+1/2} = c_{i,\mathrm{up}} \frac{\varepsilon K_D A}{\mu \Delta z} \left(P_j - P_{j+1}\right) - \frac{c_j + c_{j+1}}{2} D_L \frac{\varepsilon A}{\Delta z} \left(y_{i,j+1} - y_{i,j}\right)
```

with "up" (here $`c_{i,up}`$) the cell $`j`$ if $`P_j \ge P_{j+1}`$ and $`j+1`$ otherwise. In the energy balance the conduction flux is two-point in $`T`$ with $`K_z`$, and the pressure-work term $`(C_{p,g}/R) \partial(uP)/\partial z`$ takes the Darcy volumetric flow of the face times the upwind pressure (Mocca/src/balances/energy.jl:50-90, `:116`). The wall conduction is two-point in $`T_w`$, with half-cell connections to $`T_a`$ at the ends (ME17).

### 6.2 Time

Fully implicit backward Euler, each step solved by Newton's method with Jacobians from automatic differentiation; the paper integrated with MATLAB's stiff integrator `ode23s` (D004; conformance row 'Time integration'). Newton increments are limited per iteration to 20 % relative in $`P`$ and $`T`$ and to 0.2 absolute in $`y_i`$, and kept within the bounds of Sec. 2.11 (Mocca/src/framework/variables.jl:20, 35, 45; the bounds are D006).

**(ME40)** Newton convergence test of a time step (Mocca/src/balances/convergence.jl:1-60): for each cell $`j`$, with $`r_{i,j}`$ the residual of a mass balance (mol s⁻¹), $`\mathcal N_j`$ the cell's holdup in mol (gas, or gas and adsorbed for the loading equation), $`r^E_j`$ the residual of an energy balance (W) and $`\mathcal C_j`$ the cell's heat capacity (J K⁻¹):

```math
\max_{j} \frac{\lvert r_{i,j} \rvert \Delta t}{\mathcal N_j} < \theta_{\mathrm{nl}}, \qquad \max_{j} \frac{\lvert r^E_{j} \rvert \Delta t}{\mathcal C_j} < \theta_{\mathrm{nl}}
```

the second read as a temperature error in K. Device equations converge $`10^{3}`$ times tighter (Mocca/src/devices/device.jl:29). At $`\theta_{nl} = 10^{-10}`$ Jutul cut the steps of the finest X1 runs; the cause recorded in D004 is inferred, not measured: a round-off floor of the gas-mass criterion, near or above $`10^{-10}`$ at the finest steps and grids, below which Newton's iterations stall until the step is halved (X1 plan, decision M22). This is why $`10^{-10}`$ is not used.

Time steps: each step of the cycle (a Mocca stage) starts with a step of `first_dt` and doubles up to `max_dt` (Mocca/src/interface/steps.jl:651-675); Jutul's base selector starts a call with at most `initial_dt` = 1 s (Mocca/src/operation/simulator.jl:16, 27). A step that does not converge within 15 Newton iterations (Jutul/src/simulator/config.jl:22), or whose linear solve fails, is halved and retried, up to 10 times (Mocca/src/operation/simulator.jl:12). Linear systems are solved by Jutul's default direct sparse solver, which refuses more than 100 000 unknowns (conformance row 'Number of cells $`N`$'). No selector estimates the time-integration error; it is measured by refinement (D004, X1). D004 (revised 2026-12-07) lists the solver options left at the defaults of the pinned versions, `max_timestep_cuts` = 10, `failure_cuts_timestep` = true and `initial_dt` = 1 s from Mocca, and `max_nonlinear_iterations` = 15, `min_nonlinear_iterations` = 1, `timestep_max_increase` = 10, `timestep_max_decrease` = 0.1 and `tol_factor_final_iteration` = 1 from Jutul, and records that `initial_dt` and the two step limits leave the scheduled steps unchanged only because every X1 level has `max_dt` ≤ 1 s (X1 plan Sec. 2.7, default 3).

### 6.3 Settings

No controller model and no plant configuration exist at e63e91d. The middle column gives the values of the reproduction config `experiments/configs/cycle.toml` (V5, V6), which are those proposed for the controller model; they are provisional (O4). The plant column gives the values in use for the plant choice: the X1 runs it is chosen from (sets TN, TT and TC, at the Table 6 row with $`P_L`$ = 0.07 bar) and the rules of the X1 plan.

| Setting | Controller model: not defined at e63e91d; `cycle.toml` (V5) holds | Plant: chosen from X1, no config at e63e91d | Source |
|---|---|---|---|
| $`N`$ | 30 | 100 (provisional) | `cycle.toml:13`: the paper's grid for optimisation, chosen with WENO [haghpanah2013, spec 9.6], here with UDS (D003; Sec. 6.1, O18). Plant: setup-todo, provisional; chosen with `max_dt` at X1 step 4b (by 10 Dec) from TN, TT and TC against question 11's criterion, the purity and recovery difference against the margin of the chance constraint, with the interim rule (c), one third of each V7 lower-bound atol at 0.07 bar (M10), while that margin is not set; if TN and TT are not complete by the end of 9 Dec, frozen at (100, ¼ s) as provisional (X1 plan, default 22) |
| `max_dt` | 1.0 s (`cycle.toml:17`, provisional until X1) | 0.25 s (provisional) | config `[numerics]`; plant as for $`N`$ |
| `first_dt` | 0.05 s (`cycle.toml:20`; Mocca's default min(0.05 s, `max_dt`), equal to 0.05 × `max_dt` at 1 s) | 0.05 × `max_dt` | X1 plan, question 2 (a), which applies the rule to every X1 config and K7 probe and to the downstream configs (A4, X3, plant); D004 |
| `keep_step_pattern` | false (`cycle.toml:24`) | false | config; D004 |
| nonlinear tolerance $`\theta_{nl}`$ | 1e-6 (`cycle.toml:27`, Mocca's default) | `T*` = 1e-6 (every X1 run outside set FP, including TN, TT and TC) | X1 plan, question 5 (c) as amended by M22; `tools/x1_levels.toml:19`; D004 (revised 2026-12-07), which records the rule: `T*` = 1e-6 if, for every reference entry at every FP setting, the values at 1e-6 and 1e-8 differ by less than atol/30 (comparisons on differing step patterns discarded and reported) and Newton's method converges at 1e-6 without stalling (M13), otherwise 1e-8 |
| CSS (MPC study) | Newton, $`\delta_{cyc} < 10^{-8}`$, confirmed by plain cycles | Newton (`experiments/css_cycle.jl`) to `tol` = $`10^{-8}`$ at `T*`, `warm_start = false`, then 5 confirmation cycles on Newton's own steps and 5 on the scheduled steps at $`10^{-8}`$ (set TC at (100, ¼ s)) | setup-todo decision (iii); D010; X1 plan, default 6 as amended by M23; Sec. 4.1, O3 |
| Isotherm parameters | Table 2 | Table 2 with the mismatch factors of each scenario, through `apply_departures` (`src/haghpanah2013/parameters.jl:796`; plan decision 9) | setup-todo (mismatch levels open) |

Both are intended to be built by `cycle_process` (`src/haghpanah2013/builders.jl:225-247`); neither the controller model nor the plant interface exists at e63e91d (O4, O5).

### 6.4 Package versions

From `Manifest.toml` at e63e91d (unchanged since 198c5d1): Julia 1.13.4; Mocca 0.2.0 at commit 27b7e6df45fb3065d2167f729e676b55a1d7b6c3 (`https://github.com/sintefmath/Mocca.jl`, unreleased `main`); Jutul 0.5.2; ForwardDiff 1.5.0 (automatic differentiation, through Jutul). This package: CO2CaptureAdsorptionModels 0.1.0 at e63e91d.

### 6.5 Numerical error budget (X1)

X1 measures how far each observable is from its grid- and step-converged value, so that A4's validation tests run where the estimated numerical error is at most one third of each tolerance (plan decision 1, now also the acceptance wording of D003 and D004), and so that the plant's $`N`$ and `max_dt` are chosen before the freeze (X1 plan Sec. 1). It changes no equation, and no parameter outside the labelled pair TM: every X1 run has an empty `[departures]` table except the two TM runs at the MPC nominal point, whose one entry `operating.t_ads` scales the adsorption time of the Table 6 row to the nominal point's (X1 plan, question 7 (c); not validation runs). The runs are sequences in $`N`$ at `max_dt` = ⅛ s and in `max_dt` at fixed $`N`$, for the breakthrough and for the cycle on both routes (Sec. 4), at the base case and at the Table 6 row with $`P_L`$ = 0.07 bar, with `first_dt` = 0.05 × `max_dt` at every level and breakthroughs restarted every `chunk_duration` = 1000 s (X1 plan Sec. 2.3; D004). Their configs are generated by `tools/x1_configs.jl` from `tools/x1_levels.toml` into `experiments/configs/x1/`.

State at e63e91d: the solver-noise set FP has run (at commit 4c77359; run IDs in D004) and fixed `T*` = 1e-6 (Sec. 6.3). TC, then TN and TT, are next (8–9 Dec), and the plant choice follows at step 4b (by 10 Dec). The raw report `experiments/x1_report.jl` writes values, differences between levels (not error estimates), cuts, D001 offsets and Newton against plain (X1 plan W8a). The observed order and the Richardson estimate wait for a verified spec of the refinement method (X1 plan, question 1: Celik et al. 2008, with Eça et al. 2019 where Celik is silent); it is not verified yet, so no error estimate is cited in this document.

The report reads its observables with functions of this package that implement no model equation: `value_at` and `slope_at` (linear interpolation of an exit history or a profile, and the slope of the interpolating segment, decision M12), `level_crossing` (the first, second or only crossing of a level, X1 plan default 10), the dimensionless conversions `dimensionless_time` ($`\tau = t v_0/L`$), `dimensional_time`, `dimensionless_temperature` ($`\bar T = T/T_0`$) and `dimensionless_loading` ($`x_i = q_i/q_{s,0}`$ with $`q_{s,0}`$ in mol per m³ of particle, E1 (a)) [haghpanah2013, SI Table 1; Table 3], and `d001_performance` (Sec. 4.2) (`src/haghpanah2013/extractors.jl:145-468`). It also writes, per run, the Péclet numbers of the paper's model, which measure how far a level is from the asymptotic range of the first-order scheme (Sec. 6.1; X1 plan, default 25):

**(ME42)** Mass Péclet number [haghpanah2013, SI Table 1 (spec 6.9); Eq. (42)], `Pe` (`src/haghpanah2013/parameters.jl:646`), with $`D_L`$ from `D_L` (`:637`), (ME5):

```math
Pe = \frac{v_0 L}{D_L}, \qquad \frac{Pe}{2N} = \frac{v_0 \Delta z / 2}{D_L}
```

**(ME43)** Heat Péclet number [haghpanah2013, SI Table 1 (spec 6.9); Eq. (54) (spec 6.8); U1], `Pe_h` and `ρ_g` (`src/haghpanah2013/parameters.jl:657-661`, `:674-678`):

```math
Pe_h = \frac{\varepsilon v_0 L}{K_z / (\rho_g C_{p,g})}, \qquad \rho_g = \frac{P_0}{T_0} \frac{\bar P}{R \bar T}
```

with this package's $`R`$ = 8.314 (plan decision 3). U1 (b) takes $`\rho_g`$ at the inlet face, a state Mocca does not form (Sec. 3.1); the report evaluates it at the state of its config's `[peclet]` table, $`\bar P = \bar T = 1`$, and labels it (decision M9; `experiments/x1_report.jl:923`). Neither number enters the solved model.

## 7. The state

### 7.1 Variables per cell

The dynamic state of the bed is, in each cell $`j = 1, \ldots, N`$ (Mocca's primary variables, Mocca/src/fixedbeds/select.jl:1-13):

| Variable | Symbol | Unit | Stored values | Degrees of freedom |
|---|---|---|---|---|
| pressure | $`P_j`$ | Pa | 1 | 1 |
| gas mole fractions | $`y_{CO_2,j}`$, $`y_{N_2,j}`$ | 1 | 2 | 1 (they sum to 1) |
| loadings | $`q_{CO_2,j}`$, $`q_{N_2,j}`$ | mol m⁻³ of adsorbent | 2 | 2 |
| bed temperature | $`T_j`$ | K | 1 | 1 |
| wall temperature | $`T_{w,j}`$ | K | 1 | 1 |

A restart copies the $`7N`$ stored bed values (both mole fractions; 210 for N = 30, 700 for N = 100) plus the device primaries (Sec. 7.2). The independent bed state has $`6N`$ degrees of freedom: 180 for the controller model and 600 for the plant. Whether the filter estimates $`6N`$ transformed variables or $`7N`$ values with a sum constraint is open (O6). The three devices also carry primary variables (the pressure, temperature and composition of each port and the molar flow; Mocca/src/devices/device.jl:63-71), but they hold no inventory: they are solved from the bed state and the boundary in each step, and the cycle change (ME25) skips them.

### 7.2 Restarts

The state used by a restart is the set of primary variables of every unit, bed and devices: `Mocca.restart_state(process.model, state)` copies them and sets the state up again with Jutul's `setup_state` (Mocca/src/operation/css.jl:8-15; `experiments/cycle.jl:56`; the confirmation and fallback cycles from Newton's steady state, `experiments/css_cycle.jl:296`, `:307`, `:320`; D004). Two consequences: a value outside Mocca's bounds is moved to the bound without a message (D006), and each call restarts its time at 0 and its step selection at `first_dt`, so a restarted run is not bitwise identical to one long call (D004, which measures the difference rather than bounding it).

The filter's state is not yet defined. The setup-todo specifies an unscented Kalman filter on the N = 30 model, estimating in transformed variables where possible, with any clamp or projection to Mocca's bounds logged as a deviation; and a mapping of the plant state (N = 100) onto N = 30 for the full-state-knowledge bracket. Neither exists at e63e91d (Sec. 10, O6, O7).

### 7.3 Restarting inside a ramped step

**(ME41)** Rule for a decision point $`t_{el}`$ seconds into a ramped step (scratch benchmark mpc-bench-2, Item 2; setup-todo, order of work, item 3): keep the state, and simulate the rest of the step as a new stage of duration $`t_{step} - t_{el}`$ whose ramp keeps the original origin, $`t_0 = -t_{el}`$ in (ME18):

```math
P_b(t') = P_{\mathrm{end}} + \left(P_{\mathrm{start}} - P_{\mathrm{end}}\right) \exp\left(-\lambda \left(t' + t_{\mathrm{el}}\right)\right), \qquad 0 \le t' \le t_{\mathrm{step}} - t_{\mathrm{el}}
```

with $`t'`$ the time since the restart (measured from the start of the new stage, Sec. 3.2). The boundary pressure then continues the uninterrupted ramp of [haghpanah2013, Eqs. (57)–(59)] under U11 (a). Restarting with $`t_0 = 0`$ would restart the ramp from $`P_{start}`$, a different boundary condition, and Mocca gives no warning. Mocca's `ExponentialRamp` has the field $`t_0`$ (Mocca/src/devices/device.jl:246-264). Mocca applies the same rule itself when it splits a stage of a schedule at a break point: the later part gets its settings shifted by $`-t_{el}`$, with $`t_{el}`$ the time already spent in the stage (`elapsed = t0 - s[k]`, `_shift_setting(v, -elapsed)`, Mocca/src/operation/schedule.jl:150-155), which is (ME41). Adsorption has no ramp, so a restart there needs no re-anchoring. (ME41) is needed whenever the plant is stopped inside a ramped step: for a filter update or a measurement there, or when the plant is advanced in chunks; this is why the setup-todo's plant interface (order of work, item 3) includes it. The plant interface is not implemented or tested at e63e91d (Sec. 10, O5).

## 8. Run-time decisions

The manipulated variables of the MPC study are $`t_{ads}`$ and $`P_I`$, decided together at mid-adsorption from a predicted state; $`P_L`$, $`P_H`$, $`t_{press}`$, $`t_{bd}`$ and $`t_{evac}`$ stay fixed (setup-todo, "Manipulated variables"). $`P_I`$ must be fixed before the blowdown starts, because a decision takes longer than the ramp's time constant $`1/\lambda`$ = 2 s. None of this is implemented at e63e91d.

**A changed $`t_{ads}`$.** At the decision point the adsorption stage is cut and continued as a new stage of duration $`t_{ads}^{new} - t_{el}`$ with the same boundary conditions (volumetric feed at $`z = 0`$, valve to $`P_H`$ at $`z = L`$); these do not depend on time, so no re-anchoring is needed (Sec. 7.3). The later steps keep their durations and are shifted in time. For that cycle, the step windows of Sec. 5 and $`t_{cycle}`$ (ME36) must be those of the realised $`t_{ads}`$; `step_windows` (`src/haghpanah2013/records.jl:172-180`) takes them from the operating parameters, so a cycle with a run-time change needs its realised durations passed (Sec. 10, O11). The restart restarts the solver's step selection (D004).

**A changed $`P_I`$.** The blowdown, which has not started at the decision point, ramps from $`P_H`$ to the chosen $`P_I^{new}`$ by (ME20), and the following evacuation ramps from $`P_I^{new}`$ to $`P_L`$ by (ME21) with $`P_I = P_I^{new}`$. The paper writes the ramps with the cycle's fixed $`P_H`$, $`P_I`$, $`P_L`$, so that each ramp starts from the design end pressure of the step before (U11); starting the evacuation from the chosen pressure is decision (i) of the setup-todo, to be logged in `docs/deviations.md` with the code, from the draft entry of mpc-bench-3, Item 4 (not logged, no ID). The draft's reasons: the cited method has no run-time pressure decisions; starting from the chosen value keeps the boundary pressure continuous at the change of step, the property U11's resolution rests on; and it is what Mocca does on its own when a cycle is compiled with the changed $`P_I`$ (Mocca/src/interface/steps.jl:6-7, 152-160, 346). The ramp's form, $`\lambda`$ and its time origin are unchanged. The next cycle's pressurisation still starts from $`P_L`$, which is fixed. Mocca refuses a blowdown or an evacuation whose ramp raises the pressure, and a pressurisation whose ramp lowers it, with equal pressures accepted to a relative $`10^{-12}`$ (Mocca/src/interface/steps.jl:165-170), so the bounds on $`P_I`$ must keep $`P_L \le P_I \le P_H`$; whether to require strict inequality is part of O10 (bounds open, Sec. 10).

Because $`t_{bd}`$ is fixed, the case of a step ended before its ramp has settled (mpc-bench-2, Item 2, open point) does not arise.

**Disturbances** (setup-todo; no verified source yet): the feed CO2 fraction $`y_{feed}`$ (range 0.12–0.18) and the feed flow (±10 %) vary during a run. In the model they act through the feed boundary composition and $`Q_{feed}`$ of (ME15). Under D009 a backflow through $`V_{extract}`$ also brings in the extract device's default boundary gas, which has the feed composition fixed when the process is built (Mocca/src/interface/builder.jl:249-257). How a time-varying feed is passed to the plant, whether $`D_L`$ (ME5) follows a changed $`v_{feed}`$, and whether the extract boundary composition follows a run-time $`y_{feed}`$ are not decided (Sec. 10, O9).

## 9. Symbols and traceability

### 9.1 Symbol table

Names follow the spec's nomenclature [haghpanah2013, spec 3]; symbols that are not in the spec's nomenclature are marked "this document" or "Mocca", with Mocca's own name where it differs.

| Symbol | Meaning | SI unit | Code name |
|---|---|---|---|
| $`A`$ | cross-sectional area of the column, $`\pi r_{in}^2`$ | m² | `A` |
| $`A_w`$ | wall cross-section, $`\pi (r_{out}^2 - r_{in}^2)`$ (Mocca) | m² | Mocca `WallCrossSectionArea` |
| $`b_i`$, $`b_{0,i}`$ | site-1 affinity and its pre-exponential | m³ mol⁻¹ | `b`, `b_0` |
| $`c`$ | total gas concentration | mol m⁻³ | Mocca `TotalMolarConcentration` |
| $`c_i`$ | gas concentration of component $`i`$ | mol m⁻³ | Mocca `MolarConcentration` |
| $`c_{up}`$ | gas concentration at a device's upstream port | mol m⁻³ | `c_up` |
| $`C_{p,a}`$, $`C_{p,g}`$ | molar heat capacity of the adsorbed and gas phase | J mol⁻¹ K⁻¹ | `C_pa`, `C_pg` |
| $`C_{p,s}`$, $`C_{p,w}`$ | specific heat capacity of adsorbent and wall | J kg⁻¹ K⁻¹ | `C_ps`, `C_pw` |
| $`\mathcal C_j`$ | heat capacity of cell $`j`$ (this document) | J K⁻¹ | — |
| $`C_v`$ | valve conductance (Mocca) | m³ s⁻¹ Pa⁻¹ | Mocca `conductance` |
| $`d_i`$, $`d_{0,i}`$ | site-2 affinity and its pre-exponential | m³ mol⁻¹ | `d`, `d_0` |
| $`d_p`$ | particle diameter, $`2 r_p`$ | m | `d_p` |
| $`D_L`$ | axial dispersion | m² s⁻¹ | Mocca `AxialDispersion`; `D_L` (X1 report only) |
| $`D_m`$, $`D_p`$ | molecular and macropore diffusivity | m² s⁻¹ | `D_m`, — |
| $`e_n`$ | CO2 mass balance error of cycle $`n`$ (D001) | % | `css_error`; `css_error_percent` in `performance.csv` |
| $`E_{press}`$, $`E_{ads}`$, $`E_{bd}`$, $`E_{evac}`$ | step energies | J | `E_press`, `E_ads`, `E_bd`, `E_evac` |
| $`E_T`$ | specific energy | J kg⁻¹ (kWh t⁻¹ at output) | `E_T` |
| $`\mathrm{EP}`$ | energy penalty | 1 | `energy_penalty` |
| $`f_{cap}`$ | captured fraction of the plant's CO2 (M6) | 1 | `capture_fraction` |
| $`F`$ | molar flow through a device, signed, positive inlet to outlet | mol s⁻¹ | `F`, Mocca `MolarFlow` |
| $`h_{in}`$, $`h_{out}`$ | inside and outside heat transfer coefficients | W m⁻² K⁻¹ | `h_in`, `h_out` |
| $`\dot H`$ | enthalpy flow of a device stream (this document) | W | — |
| $`\Delta H_i`$ | heat of adsorption (negative when exothermic) | J mol⁻¹ | `heat_of_adsorption` |
| $`I`$ | identity matrix (ME24) | 1 | — |
| $`J_{i,j+1/2}`$ | molar flow of $`i`$ through the face between cells $`j`$ and $`j+1`$ (this document) | mol s⁻¹ | — |
| $`j`$, $`j_e`$ | cell index; end cell of a device, 1 at $`z = 0`$ and $`N`$ at $`z = L`$ (this document) | 1 | — |
| $`k`$ | index of an accepted solver step (this document) | 1 | — |
| $`k_i`$ | LDF mass transfer coefficient | s⁻¹ | — (Mocca `LinearDrivingForce`) |
| $`K_D`$ | Darcy coefficient, $`v = -(K_D/\mu) \partial P/\partial z`$ (code; Mocca's permeability is $`\varepsilon K_D`$) | m² | `darcy_coefficient` |
| $`K_w`$, $`K_z`$ | thermal conductivity of wall and bed | W m⁻¹ K⁻¹ | `K_w`, `K_z` |
| $`L`$ | column length | m | `L` |
| $`M_{CO_2}`$ | molar mass of CO2 | kg mol⁻¹ | `M_CO2` |
| $`\dot m_{CO_2}`$ | CO2 emitted by the plant (M6) | kg s⁻¹ | `m_dot_CO2_emitted` |
| $`n_i^{s}`$ | moles of $`i`$ through a device in step window $`s`$ | mol | `component_moles` |
| $`n_{CO_2,in}`$, $`n_{CO_2,out}`$ | CO2 into and out of the bed over a cycle (ME26) | mol | `n_CO2_in`, `n_CO2_out` |
| $`\dot n_i`$ | molar source of a device stream in the end cell (this document) | mol s⁻¹ | — |
| $`N`$ | number of cells | 1 | `ncells` |
| $`\mathcal N_j`$ | holdup of cell $`j`$ (this document) | mol | — |
| $`n_{comp}`$ | number of components (2) | 1 | — |
| $`P`$, $`P_j`$ | pressure | Pa | `P`, Mocca `Pressure` |
| $`P_b`$ | boundary pressure of a valve (this document) | Pa | Mocca `PortCondition` pressure |
| $`P_{in}`$, $`P_{out}`$ | pressures of a device's inlet and outlet ports (Mocca) | Pa | Mocca `InletPressure`, `OutletPressure` |
| $`P_{up}`$ | pressure of a device's upstream port (Mocca) | Pa | — |
| $`P_1`$, $`P_{j_e}`$ | pressure of the first cell; of the end cell of a device | Pa | — |
| $`P_{start}`$, $`P_{end}`$ | start and end pressure of a ramp (Mocca) | Pa | Mocca `ExponentialRamp` `start`, `stop` |
| $`P_{0.5}`$ | pressure at the inlet face | Pa | `inlet_face_pressure` |
| $`P_0`$, $`T_0`$, $`q_{s,0}`$ | the paper's reference pressure, temperature and loading (paper only, not in the solved equations) | Pa, K, mol m⁻³ | — |
| $`\bar P`$, $`\bar T`$, $`\bar T_w`$, $`\bar v`$, $`x_i`$, $`\tau`$, $`Z`$ | the paper's dimensionless variables (paper only, not solved) | 1 | — |
| $`Pe`$, $`Pe_h`$ | the paper's mass and heat Péclet numbers (not in Mocca's model; computed for the X1 report only, (ME42), (ME43)) | 1 | `Pe`, `Pe_h` |
| $`P_H`$, $`P_I`$, $`P_L`$ | high, intermediate, low pressure | Pa | `P_H`, `P_I`, `P_L` |
| $`P_f`$, $`P_{atm}`$ | flue gas and atmospheric pressure | Pa | `P_f`, `P_atm` |
| $`P_{plant}`$ | power plant output (M6) | W | `P_plant` |
| $`\mathrm{Pr}`$ | productivity | mol m⁻³ s⁻¹ | `productivity` |
| $`\mathrm{Pu}`$, $`\mathrm{Re}`$ | CO2 purity and recovery | 1 (fraction) | `purity`, `recovery` |
| $`q_i`$, $`q_i^{\ast}`$ | loading and equilibrium loading, per m³ of adsorbent (E1 (a)) | mol m⁻³ | `q`, `q_star`; Mocca `AdsorbedConcentration` |
| $`q_{sb,i}`$, $`q_{sd,i}`$ | site saturation capacities | mol m⁻³ (Table 2 in mol kg⁻¹ × $`\rho_s`$) | `q_sb`, `q_sd` |
| $`Q`$, $`Q_{feed}`$ | volumetric flow at a face; feed flow | m³ s⁻¹ | `face_flow`; Mocca `VolumetricFlow` rate |
| $`\dot Q_{w,j_e}`$ | heat source into an end wall cell through the wall end, negative when $`T_{w,j_e} > T_a`$ (this document) | W | — |
| $`r_{in}`$, $`r_{out}`$, $`r_p`$ | inner and outer column radius, particle radius | m | `r_in`, `r_out`, `r_p` |
| $`R`$ | gas constant: 8.314 in the isotherm and $`\Delta H_i`$, 8.3144598 in Mocca (D005) | J mol⁻¹ K⁻¹ (= Pa m³ mol⁻¹ K⁻¹) | `R`; Mocca `GAS_CONSTANT` |
| $`r_{i,j}`$, $`r^E_j`$ | Newton residuals of a mass and an energy balance (this document) | mol s⁻¹; W | — |
| $`s`$ | step window: press, ads, bd or evac (this document) | — | — |
| $`s_v`$ | floor of the cycle-change scale (Mocca) | unit of $`v`$ | — |
| $`S_{i,j}`$ | device source in cell $`j`$ (this document) | mol s⁻¹ | — |
| $`t`$, $`t'`$ | time in the step; time since a restart | s | — |
| $`t_0`$ | time origin of a ramp (Mocca) | s | Mocca `ExponentialRamp` `t0` |
| $`t_{el}`$ | time elapsed in a step at a decision point (this document) | s | — |
| $`t_{press}`$, $`t_{ads}`$, $`t_{bd}`$, $`t_{evac}`$, $`t_{step}`$ | step durations | s | `t_press`, `t_ads`, `t_bd`, `t_evac` |
| $`t_{cycle}`$ | cycle time | s | `t_cycle` |
| $`\Delta t`$, $`\Delta t_k`$ | solver time step | s | `Δt` |
| $`T`$, $`T_w`$, $`T_a`$, $`T_{feed}`$ | bed, wall, ambient, feed temperature | K | `T`, `T_w`, `T_a`, `T_feed` |
| $`T_{up}`$ | temperature of a device's upstream port | K | `T_up` |
| $`T_{0.5}`$ | temperature at the inlet face (D008 (a)) | K | — |
| $`u`$ | superficial velocity (Mocca), $`\varepsilon v`$ | m s⁻¹ | — |
| $`v`$, $`v_0`$, $`v_{feed}`$ | interstitial velocity; reference = feed velocity | m s⁻¹ | `v`, `v_0`, `v_feed` |
| $`\Delta U_{b,i}`$, $`\Delta U_{d,i}`$ | internal energies of adsorption of sites 1 and 2 | J mol⁻¹ | `ΔU_b`, `ΔU_d` |
| $`\Delta V`$ | cell volume | m³ | `ΔV` |
| $`V`$ | bed volume, or solid volume under M5 (b), in (C8) (pending decision 8) | m³ | — |
| $`x`$, $`x_{v,j}`$ | state of the bed at the start of a cycle; its variable $`v`$ in cell $`j`$ (this document; not the paper's $`x_i`$) | mixed (Sec. 7.1) | — |
| $`y_i`$, $`y_{feed}`$ | gas mole fraction; feed CO2 mole fraction | 1 | `y`, `y_feed` |
| $`y_{feed,i}`$ | feed mole fraction of component $`i`$ | 1 | `y_feed` |
| $`y_{up,i}`$ | mole fraction at a device's upstream port | 1 | `y_up` |
| $`c^0`$ | initial gas concentrations, with Mocca's $`R`$ (ME22) | mol m⁻³ | — |
| $`z`$, $`\Delta z`$ | axial coordinate; cell length $`L/N`$ | m | `z`, — |
| $`\gamma`$ | adiabatic constant | 1 | `γ` |
| $`\delta`$ | Newton step on the cycle map (this document) | mixed | — |
| $`\delta_{cyc}`$ | cycle change (Mocca `cycle_change`); its stopping value is `tol` | 1 | `cycle_change` column of `css.csv` |
| $`\varepsilon`$, $`\varepsilon_p`$ | bed and particle voidage | 1 | `ε`, `ε_p` |
| $`\theta_{nl}`$ | nonlinear tolerance (this document); `T*` is its value in the X1 runs | 1 (mass), K (energy) | `nonlinear_tolerance`, `confirm_nonlinear_tolerance` (confirmation cycles), `T_star` (`tools/x1_levels.toml`) |
| $`\eta`$ | compression and evacuation efficiency | 1 | `η` |
| $`\lambda`$ | rate of pressure change | s⁻¹ | `λ`, Mocca `ramp_rate` |
| $`\mu`$ | gas viscosity | Pa s | `μ` |
| $`\rho_g`$ | molar density of the gas, Eq. (54), with this package's $`R`$ (X1 report only, (ME43)) | mol m⁻³ | `ρ_g` |
| $`\rho_s`$, $`\rho_w`$ | adsorbent and wall density | kg m⁻³ | `ρ_s`, `ρ_w` |
| $`\tau'`$ | tortuosity | 1 | `τ_tort`, Mocca `τ` |
| $`\Phi`$ | cycle map (this document) | — | — |

### 9.2 Traceability

"Code" is this package at e63e91d; "Mocca" is 27b7e6d. A dash in the last column means no deviation.

| Eq. | Spec item | Code | Mocca | Deviation |
|---|---|---|---|---|
| ME1 | Assumption 2; Eq. (54); conformance row 'Ideal gas, Eq. (54)' (differs) | `src/haghpanah2013/records.jl:141` (`c_up`) | Mocca/src/physics/thermodynamics/thermodynamics.jl:89 | D005 |
| ME2 | Eqs. (1), (A.1) with E2 (a), (A.2) | `src/haghpanah2013/builders.jl:122-138` | Mocca/docs/src/model.md:269-282; Mocca/src/balances/gas.jl:154-193 | D003 (face reconstruction); conservative form: gap, O17 |
| ME3 | Eqs. (2), (A.3) | (sum of ME2) | (implied) | — |
| ME4 | Assumption 4; Eqs. (6), (7), (A.6), (A.7) | `src/haghpanah2013/parameters.jl:697` | Mocca/src/fixedbeds/correlations.jl:3-5 | — |
| ME5 | Eq. (42) | `src/haghpanah2013/builders.jl:133` (`add_bed!` default); `src/haghpanah2013/parameters.jl:637` (`D_L`, X1 report only) | Mocca/src/fixedbeds/correlations.jl:7-9; Mocca/src/interface/builder.jl:88 | — |
| ME6, ME7 | Eqs. (40), (41), (A.4); U2 (a) | `src/haghpanah2013/builders.jl:51-53` | Mocca/src/physics/mass_transfer/ldf.jl:34-48 | D006 (the $`c_i = 0`$ branch not reached) |
| ME8, ME9 | Eqs. (37)–(39); Table 2; E1 (a) | `src/haghpanah2013/isotherm.jl:73-76`, `:94`, `:105-114`, `:132-134` | extension point `compute_equilibrium` | D005 |
| ME10 | M1 | `src/haghpanah2013/isotherm.jl:123`, `:143-145` | extension point `compute_enthalpy` | D002 |
| ME11 | Eqs. (4), (A.8); Table 3 | `src/haghpanah2013/builders.jl:64-70`, `:82-94` | Mocca/docs/src/model.md:448-494; Mocca/src/balances/energy.jl:50-90, 116 | D003; D005 ($`C_{p,g}/R`$) |
| ME12 | Eqs. (5), (A.9) | `src/haghpanah2013/builders.jl:105-111` | Mocca/docs/src/model.md:496-505 | — |
| ME13–ME16 | Eqs. (8)–(18); SI Table 2; spec 7.1–7.9 | `src/haghpanah2013/builders.jl:225-247` | Mocca/src/devices/device.jl:166-214; Mocca/src/interface/builder.jl:282-286; Mocca/docs/src/model.md:517-534 | D008, D009 |
| ME17 | Eqs. (12), (A.14), (A.15); Assumption 11 | (Mocca default) | Mocca/src/balances/wall.jl:87-109 (source at :97) | — |
| ME18–ME21 | Eqs. (57)–(59); Table 4; U11 (a) | `src/haghpanah2013/builders.jl:236-243` | Mocca/src/devices/device.jl:246-264; Mocca/src/interface/steps.jl:152-160; Mocca/src/operation/schedule.jl:102 | — |
| ME22 | Assumption 14; U5 | `src/haghpanah2013/builders.jl:148-154` | Mocca/src/framework/variables.jl:13-58 | D006 |
| ME23–ME25 | U7 (CSS); spec 9.6 | `experiments/css_cycle.jl:267-341` (`newton_route`); `experiments/common/haghpanah2013.jl:183-235` (steps of a frozen pattern); `experiments/cycle.jl:57` (cycle change of a plain cycle) | Mocca/src/interface/process.jl:301-511; Mocca/src/operation/gradients.jl:99, 375-490; Mocca/src/operation/css.jl:31-75 | D010; decision (iii) applied to set TC by X1 plan default 6 and M23 (O3) |
| ME26 | U7 (iii) | `src/haghpanah2013/metrics.jl:244-266`; `experiments/common/haghpanah2013.jl:361-362`, `:380`; `experiments/cycle.jl:58-62` (`d001_cycle` in `css.csv`, its profiles; no run stops on it); `src/haghpanah2013/extractors.jl:460-468` (`d001_performance`) | — | D001 |
| ME27 | Eqs. (62)–(64); E3; E4; M3 | `src/haghpanah2013/metrics.jl:50-58`; `src/haghpanah2013/records.jl:116-162` | device `:MolarFlow`, port compositions | D007, D008, D009 |
| ME28, ME29 | Eqs. (60), (61); M3 | `src/haghpanah2013/metrics.jl:67-85` | — | via ME27 |
| ME30, ME31, ME33 | Eqs. (66)–(69); E4; E5; U8 | `src/haghpanah2013/metrics.jl:96`, `:125-192`; `experiments/common/haghpanah2013.jl:364-376` | — | D007, D008 (a) |
| ME32 | Eqs. (32), (36); SI Table 2 | `src/haghpanah2013/metrics.jl:109-114` | — | — |
| ME34 | Eq. (70); E3; M4 | `src/haghpanah2013/metrics.jl:202-212` | — | via ME27 (D008 (b)) |
| ME35 | Eq. (71); M5 (a); U9 | `src/haghpanah2013/metrics.jl:222-225` | — | pending decision 8 |
| ME36 | U9 | `src/haghpanah2013/parameters.jl:711` | — | — |
| ME37 | Eq. (72); M6 | `src/haghpanah2013/metrics.jl:234` | — | — |
| ME38, ME39 | Eqs. (19)–(24) (spec 9.1); Eq. (25) cited, not transcribed (spec 2); WENO, Eqs. (30)–(31) (spec 9.2) | — | Mocca/src/balances/gas.jl:100-110, 154-193; Jutul/src/discretization/finite-volume.jl:250-266 | D003 (face reconstruction); conservative form: gap, O17 |
| ME40 | spec 9.4 (ode23s) | `experiments/configs/cycle.toml:17-27`; X1 configs from `tools/x1_levels.toml` (`T*` at `:19`) | Mocca/src/balances/convergence.jl:1-60; Mocca/src/operation/simulator.jl:1-50; Mocca/src/framework/variables.jl:20, 35, 45 (increment limits) | D004; D006 (bounds) |
| ME41 | U11 (a) | none on origin/main | Mocca/src/devices/device.jl:246-264; Mocca/src/operation/schedule.jl:150-155 (Mocca's own split-stage rule) | none needed if it reproduces U11 (a); to be shown by a test (O5) |
| ME42, ME43 | SI Table 1 (spec 6.9); Eq. (42) (spec 6.7); Eq. (54) (spec 6.8); U1 | `src/haghpanah2013/parameters.jl:637`, `:646`, `:657-661`, `:674-678`; `experiments/x1_report.jl:923` | — (not in Mocca's model) | none; the report's state for $`\rho_g`$ is decision M9 of the X1 plan, labelled in the report |
| Sec. 8, $`P_I`$ ramp | Eqs. (58), (59), (57); U11 | none on origin/main | Mocca/src/interface/steps.jl:6-7, 152-160, 346 | draft entry, decision (i), not logged |

## 10. Open items

Unverified, ambiguous or missing items. None is filled in here.

- **O1. Productivity basis (decision 8).** The code implements M5 (a), bed volume. The evidence collected (X2d, U2, mpc-bench-3's row-by-row comparison) points to M5 (b), solid volume; the decision waits for X2d's simulated follow-up. Affects (ME35) and the conference paragraph.
- **O2. Run-time $`P_I`$ ramp (decision (i)).** The deviation entry is a draft (mpc-bench-3, Item 4) with no ID, not logged, and has no code or test. Affects Sec. 8 and (ME21) under a run-time change.
- **O3. Newton CSS for the MPC study (decision (iii)).** Accepting $`\delta_{cyc} < 10^{-8}`$ with confirming plain cycles is a setup-todo decision. *Amended at e63e91d:* origin/main now settles part of it, for X1. The Newton route is code, `experiments/css_cycle.jl`, logged as D010 (2026-12-04, revised 2026-12-05) for X1's screening sequences, X3 and the MPC plant. For set TC, at the MPC row and the provisional plant setting (100, ¼ s), the X1 plan fixes `tol` = $`10^{-8}`$, `nonlinear_tolerance` = `T*` = $`10^{-6}`$, five confirmation cycles on Newton's own steps and five on the scheduled steps at $`10^{-8}`$ (default 6 as amended by M23), and `warm_start = false`; the MPC acceptance is judged on the confirmation on Newton's own steps (X1 plan Sec. 2.7). The difference from the example config `css_cycle.toml` ($`10^{-9}`$, nonlinear tolerance $`10^{-8}`$) is reconciled: $`10^{-9}`$ is the X1 screening default (default 5) and the example is not an X1 run. Still open: what counts as confirmed (no threshold on the change over the confirmation cycles is set); whether the MPC study's repeated CSS solves, on one `Process`, use Mocca's default `warm_start = true` (start from the stored steady state and Jacobian, no plain cycles, no coarse grids) or a cold start, which changes the solver path and the step pattern Newton's method keeps (Sec. 4.1); and the plant's own config, which does not exist. D010 records the route and its `tol` from the config, not the value $`10^{-8}`$ for the MPC study, which is recorded only as the X1 plan's setting for TC.
- **O4. Plant and controller numerics.** Plant $`N`$ = 100 and `max_dt` = 0.25 s are a recommendation from a scratch benchmark, provisional, and in no config at e63e91d. *Amended at e63e91d:* how they are fixed is now settled. X1 chooses them at step 4b (by 10 Dec) from TN, TT and TC against question 11's criterion, with the interim rule of one third of each V7 lower-bound atol at 0.07 bar (M10) while the MPC margin is not set, or freezes them at (100, ¼ s) as provisional if TN and TT are not complete by the end of 9 Dec (default 22). The nonlinear tolerance is settled for the X1 runs, `T*` = $`10^{-6}`$ (M22; D004), and `first_dt` = 0.05 × `max_dt` (question 2 (a); D004). No controller model or controller config exists at e63e91d: its numerics (every controller entry of Sec. 6.3, including `max_dt`, for which cycle.toml holds 1 s) are not decided; X1 measures the error at (30, 1 s) as "K1 setting, provisional for X3" (default 20).
- **O5. Restart inside a ramped step (ME41).** The rule $`t_0 = -t_{el}`$ comes from a scratch benchmark (mpc-bench-2, Item 2) and agrees with Mocca's own re-anchoring of a split stage (Mocca/src/operation/schedule.jl:150-155), which is not covered by a verified conformance row; the plant interface is not implemented and has no test. No deviation is needed if it reproduces U11 (a), but that has to be shown by a test.
- **O6. Filter state.** The variables the UKF estimates ($`6N`$ transformed variables, or the $`7N`$ stored values with a sum constraint), how estimates outside Mocca's bounds are handled (any clamp or projection is a deviation, D006), and the noise model are not defined.
- **O7. Plant-to-controller state mapping.** The mapping of the plant's state ($`6 \times 100`$) onto the controller's ($`6 \times 30`$), needed for the full-state-knowledge bracket, is not defined ("mapped conservatively" in the setup-todo).
- **O8. Recovery accounting of the controller and the Gaussian processes.** (ME29) is per cycle and uncorrected for the bed's CO2 inventory; whether the controller scores recovery net of the inventory change or over two cycles is open (setup-todo, "To fix before the training-data runs").
- **O9. Time-varying feed.** How the feed CO2 fraction and flow disturbances are passed to the plant (stage boundary condition, rebuilt process) is not decided, and Eq. (42) defines $`D_L`$ at $`v_0 = v_{feed}`$ for a fixed design: whether $`D_L`$ follows a run-time $`v_{feed}`$ is outside the spec. Mocca evaluates $`D_L`$ once at build time. Under D009 an evacuation backflow brings in the extract device's default boundary gas, the feed composition fixed at build time (Mocca/src/interface/builder.jl:249-257); whether that composition follows a run-time $`y_{feed}`$ or stays at the build-time feed is also undecided. The sources for the disturbance ranges and ramp rates (Pai, Prasad and Rajendran 2021, Fig. 3, named in the setup-todo) have no spec in `docs/specs/`.
- **O10. Bounds and risk level.** Bounds on $`t_{ads}`$ and $`P_I`$ (Mocca requires $`P_L \le P_I \le P_H`$; whether to require strict inequality is to be decided; an upper bound at or above $`P_{atm}`$ would make the E5 (a) branch and the zero branch of Eq. (68) active in the closed loop, Sec. 5.4), the risk level of the chance constraint, the mismatch levels (which isotherm parameters, by what factors) and the held-out feed range are to be fixed by about 16 Dec.
- **O11. Metrics of a cycle with run-time changes.** `step_windows` and `t_cycle` take the durations from the operating parameters; a cycle whose $`t_{ads}`$ changes mid-step needs its realised durations. No code yet.
- **O12. Nominal point.** The shortened $`t_{ads}`$ of the nominal point is a scratch value (mpc-bench-3); the official retune run on the frozen model replaces it (setup-todo, order of work, item 2). It is deliberately not printed in Sec. 2.11.
- **O13. Base-case gap and the reproduction outcome.** Mocca's base case gives a purity well below V5's (conformance Sec. 8, point 1). Diagnostic runs outside the repository close the gap with three inferred inputs (feed velocity doubled, LDF coefficient times 4, $`\Delta H_i = \Delta U_{b,i}`$), none in the spec. If the reproduction study ends in a deviation for inferred inputs (plan Sec. 1, outcome 2), $`v_{feed}`$, $`k_i`$ (ME7) or $`\Delta H_i`$ (ME10) change. Not settled.
- **O14. D009 and energy.** A backflow step enters $`E_{bd}`$ and $`E_{evac}`$ with a negative flow, as a credit (Eqs. 68–69 as resolved); D009's effect column covers purity and recovery only (noted in mpc-bench-2, Item 1).
- **O15. Mocca behaviour cited from source outside a verified row.** The following were read from Mocca's installed source for this document and are not covered by a verified conformance row: the cycle change (ME25) and its floors; Newton's method on the cycle map, its warm start, its Anderson fallback and its step freezing (ME24; described from source by D010, now on origin/main, which is a deviation entry, not a verified conformance row); Mocca's default nonlinear tolerance of the cycle map (Mocca/src/operation/gradients.jl:99); the ramp origin $`t_0`$, its shift by the stage start time (Mocca/src/operation/schedule.jl:102) and Mocca's split-stage re-anchoring (schedule.jl:150-155) (ME18, ME41); the start pressure of a ramp as the nominal end pressure of the step before (steps.jl:6-7, 152-160); the face fluxes and transmissibilities (ME39); the bed's primary variables (Sec. 7.1); the Newton increment limits (Mocca/src/framework/variables.jl:20, 35, 45); the device tolerance factor; the energy coefficient's $`R`$ (F1).
- **O16. Base-case validity of the energy model.** The constant efficiency $`\eta`$ = 0.72 is the paper's; a pressure-dependent pump efficiency (Pai, Prasad and Rajendran 2021) is deferred. Not an error, but the methods text must state the assumption.
- **O17. D003 wording: conservative form.** The paper discretises the balances non-conservatively in $`(y_i, \bar P, \bar T)`$, with $`n_{comp} - 1`$ component balances plus the total balance and face values of $`\bar P/\bar T`$ in the dispersion term [haghpanah2013, Eqs. (20)–(24); spec 9.1]. Mocca discretises all $`n_{comp}`$ component balances conservatively in $`c_i`$, with the mean total concentration of the two cells at a face for dispersion (Mocca/src/balances/gas.jl:172-185). D003's What-differs column names only the face reconstruction (WENO against UDS); U4 mentions the $`c_i`$-conservative form only in passing. Extending D003 is an open decision; until then this document cites D003 for the face reconstruction only and lists the conservative form as a gap.
- **O18. Controller grid.** $`N`$ = 30 is the paper's grid for optimisation with WENO [haghpanah2013, spec 9.6]; with UDS the paper reports purity and recovery below the reference values for $`N`$ < 100 [haghpanah2013, spec 9.8]. No source justifies $`N`$ = 30 with UDS, so the controller is a deliberately coarse-grid model whose discretisation error is part of the plant–model mismatch, and the papers must say so. *Amended at e63e91d:* the numerical dispersion of about $`v \Delta z/2`$ (D003) against $`D_L`$ (ME5) is now computed in code: $`Pe/(2N)`$ (ME42), written per run by `experiments/x1_report.jl` to `peclet.csv`; and X1 measures the error at N = 30 directly (CV, C30, CC; Sec. 6.1). Still open: the values, from the X1 report runs, which are not cited here until those runs exist.

**Documentation fixes elsewhere** (not open model items; wording in other files):

- **F1. D005's code locations.** D005 names Mocca's concentration, device laws and `c_up`, but not the coefficient $`C_{p,g}/R`$ of the energy balance (Mocca/src/balances/energy.jl:116), which also uses Mocca's $`R`$. Physically it is $`C_{p,g} c T`$ with Mocca's $`c`$, so no new effect; a wording gap only.
- **F2. Spec U4 wording.** U4's resolution still reads "Open, deferred to the implementation plan"; it was decided by conformance Sec. 8, point 2 (a) and logged as D003. Documentation only.
- **F3. Conformance row 'Heat capacities'.** Says "Nothing in this package implements this yet"; `src/haghpanah2013/builders.jl:64-70` now does. Documentation only.

## 11. Changes pending before the freeze (11 Dec 2026)

| Item | State on 2026-12-07 | What it could change | Where in this document |
|---|---|---|---|
| Merge A (#19, 3304144), K7 (#20) and `T*` (#21), all on origin/main at e63e91d | merged 2026-12-06 and 2026-12-07; folded into this document: the Newton route and D010 (Sec. 4.1), `css.csv` and the D001 cycle (Sec. 4.2), `cycle_performance` moved to `experiments/common/haghpanah2013.jl` (Sec. 5), the D003 and D004 revisions, `T*` = 1e-6 (M22) and TC's confirmation at 1e-8 (M23) (Secs. 6.2, 6.3), the X1 extractors and Péclet numbers (Sec. 6.5). K7 adds benchmark probes only | nothing further in the model | — |
| X1 (refinement study; TC, then TN and TT 8–9 Dec, plant choice 10 Dec) | FP run and `T*` fixed; TC, TN, TT pending; the refinement method spec (question 1) not verified (a draft is on a local branch) | plant $`N`$ and `max_dt`; measured errors added to D001, D003, D004, D007, D008, D009 by run ID | Secs. 6.3, 6.5; parameter table; O4, O18 |
| X2a (`track-a/x2a-inventory-balance`, 3367aa7, local) | analysis of the paper's Figure 8 inventory (`src/haghpanah2013/inventory_balance.jl`); five items open before its PR | no model equation; evidence for the base-case gap (O13) | O13 |
| X2c | merged (#18, in 198c5d1); derivation follow-ups (J1, Sec. 5.1, D3 wording) are documentation | nothing in the model | — |
| Decision 8 (productivity basis) | waits for X2d's simulated follow-up | (ME35) and `src/haghpanah2013/metrics.jl:222-225`; spec M5; the reported productivity of every run | Sec. 5.5; Sec. 12; O1 |
| Decision (i) (run-time $`P_I`$ ramp) | draft entry only | a new deviation ID; Sec. 8 and the traceability table | Sec. 8; O2 |
| Decision (iii) (CSS acceptance) | implemented by `css_cycle.jl` (D010) and set for TC in the X1 plan (default 6, M23); confirmation threshold and the MPC study's warm start not recorded | a threshold on the confirmation cycles, the warm-start setting and the plant's config | Sec. 4.1; Sec. 6.3; O3 |
| Reproduction outcome (plan decision 13; conformance Sec. 8, point 1) | open | possibly $`v_{feed}`$, $`k_i`$ or $`\Delta H_i`$ under a new deviation; the nominal point would then move | Secs. 2.6, 2.8, 2.11; O13 |
| Plant interface and controller (setup-todo, order of work, items 3 and 4) | not on origin/main | Sec. 7 (state, restart, filter) and Sec. 8 become code with tests | Secs. 7, 8; O5–O11 |
| Nominal retune (official run on the frozen model) | planned 14–16 Dec, after the freeze | the nominal $`t_{ads}`$ | Sec. 2.11; O12 |

## 12. Conference-paper version

What a six-page paper would print: one continuous model passage, then one paragraph of departures. Equation labels (C1)–(C7) are for this section only. Bracketed text marks what the freeze, or a later decision, has to settle before the passage is final.

**Process model.** We consider a single column of zeolite 13X operated in the four-step cycle of Haghpanah et al. (2013) (feed pressurisation, adsorption, forward blowdown, reverse evacuation), with their column, adsorbent and isotherm parameters, and simulate it with Mocca.jl [software citation to be added] (commit 27b7e6d; Jutul 0.5.2). The nominal operating point is the minimum-energy point of Haghpanah et al. (2013, Table 6) at $`P_L`$ = 0.07 bar, with $`t_{press}`$ = 20 s and the adsorption time shortened to hold 90 % purity [retuned $`t_{ads}`$ from the official run on the frozen model, O12]. The column model is non-isothermal and non-isobaric: axially dispersed plug flow of an ideal gas, Darcy's law, linear driving force mass transfer, and energy balances for the bed and the column wall. For each component $`i`$ (CO2, N2), with $`c_i = y_i P/(RT)`$ and superficial velocity $`u`$,

**(C1)**

```math
\begin{aligned}
&\varepsilon \frac{\partial c_i}{\partial t} + \frac{\partial (u c_i)}{\partial z} - \frac{\partial}{\partial z}\left(\varepsilon D_L c \frac{\partial y_i}{\partial z}\right) + (1-\varepsilon) \frac{\partial q_i}{\partial t} = 0, \\
&u = -\frac{\varepsilon K_D}{\mu} \frac{\partial P}{\partial z}, \qquad K_D = \frac{4}{150} \left(\frac{\varepsilon}{1-\varepsilon}\right)^2 r_p^2
\end{aligned}
```

**(C2)**

```math
\begin{aligned}
&\frac{\partial q_i}{\partial t} = \frac{c_i}{q_i^*} \frac{15 \varepsilon_p D_m}{\tau' r_p^2} \left(q_i^* - q_i\right), \\
&q_i^* = \frac{q_{sb,i} b_i c_i}{1 + \sum_j b_j c_j} + \frac{q_{sd,i} d_i c_i}{1 + \sum_j d_j c_j}
\end{aligned}
```

The energy balances of the bed and the wall, the dispersion coefficient $`D_L`$, the affinities $`b_i`$, $`d_i`$ and all parameters are those of Haghpanah et al. (2013), with the heat of adsorption $`\Delta H_i = \Delta U_{b,i} - RT`$. In the pressurisation, blowdown and evacuation steps the pressure beyond the open valve follows

**(C3)**

```math
P_b(t) = P_{\mathrm{end}} + \left(P_{\mathrm{start}} - P_{\mathrm{end}}\right) e^{-\lambda t}
```

from the start of each step, from $`P_L`$ to $`P_H`$, $`P_H`$ to $`P_I`$ and $`P_I`$ to $`P_L`$ respectively, with $`\lambda`$ = 0.5 s⁻¹; in adsorption the feed enters at a fixed volumetric flow and the light-product end is held at $`P_H`$. Valves are linear in the pressure difference across the half cell at the bed end. Per cycle, with $`n_i^{s}`$ the moles of component $`i`$ through the bed end in step $`s`$, purity, recovery, specific energy and productivity are

**(C4)–(C7)**

```math
\begin{aligned}
\mathrm{Pu} &= \frac{n_{\mathrm{CO_2}}^{\mathrm{evac}}}{n_{\mathrm{CO_2}}^{\mathrm{evac}} + n_{\mathrm{N_2}}^{\mathrm{evac}}}, &
\mathrm{Re} &= \frac{n_{\mathrm{CO_2}}^{\mathrm{evac}}}{n_{\mathrm{CO_2}}^{\mathrm{press}} + n_{\mathrm{CO_2}}^{\mathrm{ads}}}, \\
E_T &= \frac{E_{\mathrm{press}} + E_{\mathrm{ads}} + E_{\mathrm{bd}} + E_{\mathrm{evac}}}{M_{\mathrm{CO_2}} n_{\mathrm{CO_2}}^{\mathrm{evac}}}, &
\mathrm{Pr} &= \frac{n_{\mathrm{CO_2}}^{\mathrm{evac}}}{V t_{\mathrm{cycle}}}
\end{aligned}
```

where only the evacuation extract counts as product (the adsorption raffinate and the blowdown gas are lost), the step energies are those of adiabatic compression and evacuation with a constant efficiency $`\eta`$ = 0.72 and $`\gamma`$ = 1.4 (Haghpanah et al., 2013, Eqs. 66–69), and $`V`$ is the bed volume [to be confirmed by decision 8; if the solid volume, $`V = (1-\varepsilon)\pi r_{in}^2 L`$]. [Recovery accounting in transients open, O8: per cycle as written, net of the change in the bed's CO2 inventory, or over two cycles; a cycle with a changed $`t_{ads}`$ uses its realised step windows, O11.] The equations are discretised by finite volumes with first-order upwinding on $`N`$ cells and integrated by backward Euler with Newton's method at a nonlinear tolerance of $`10^{-6}`$ per step, chosen against $`10^{-8}`$ by a solver-noise study [the X1 runs' `T*`; the plant's own config, O4]. The plant is simulated on $`N`$ = 100 cells [provisional; chosen from the X1 refinement study by 10 Dec, or frozen at $`N`$ = 100 and a maximum step of 0.25 s], with its isotherm parameters perturbed in the mismatch scenarios [levels to be fixed, O10]; the controller's prediction model is the same model on $`N`$ = 30 cells with the nominal parameters, a coarse-grid mechanistic model rather than a reduced-order model, whose discretisation error is part of the plant–model mismatch. Cyclic steady states are found by Newton's method on the cycle map to a relative cycle change below $`10^{-8}`$, and confirmed by five plain cycles on the solver steps of the steady cycle at a nonlinear tolerance of $`10^{-8}`$ [decision (iii); what counts as confirmed to be stated, O3]. Within a cycle, the controller sets the adsorption time and the blowdown pressure $`P_I`$ at mid-adsorption; the evacuation ramp then starts from the chosen $`P_I`$ [decision (i); deviation to be logged]. A step interrupted inside a ramp is continued with the ramp anchored at the step's original start.

**Departures from Haghpanah et al. (2013).** The model departs from the published method in the following ways, each logged with its expected effect: first-order upwinding in place of WENO and backward Euler in place of MATLAB's stiff integrator ode23s, with the plant's errors controlled by grid and time-step refinement (D003, D004) [the conservative finite-volume form to be named in D003, O17]; the heat of adsorption, which the paper does not give, taken as $`\Delta U_{b,i} - RT`$ following Ward et al. (2022) (D002); bed ends coupled through valves and a volumetric feed controller, so that flows take the upstream port's concentration, inflows enter at the feed composition and temperature, and a backflow brings in boundary gas (D008, D009); a gas constant of 8.3144598 J mol⁻¹ K⁻¹ in the ideal-gas law (D005); lower bounds of $`10^{-12}`$ on mole fractions, $`10^{-10}`$ mol m⁻³ on loadings and 1000 Pa on pressure (D006); step amounts and energies summed over solver steps (D007); and cyclic steady state defined in the validation runs by a CO2 balance error (Estupiñan Perez et al., 2019, Eq. 1) below 0.5 % for five consecutive cycles, as in Pai et al. (2020) (D001), and by Newton's method on the cycle map elsewhere (D010) [the run-time $`P_I`$ entry pending].
