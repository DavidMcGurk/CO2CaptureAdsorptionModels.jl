# Plant interface: bed inventory, its change over a cycle, and the balance residual

Status: verified, 2026-12-10. Part 1 of the derivation asked for by question 1 of `docs/plans/mpc-interface-and-training-data.md`. Part 2 (the energy conserved by the plant-to-controller mapping, and the measurement definitions) follows separately.

This document defines four quantities that the plant interface computes and that no verified spec item defines: the bed inventory as a sum over the cells of the Mocca model (INV-1), its change over a cycle (INV-3, INV-4), the per-cycle balance residual (INV-5) and the bound that residual is tested against (INV-6). Each is built from verified items of `docs/specs/haghpanah2013.md`, from the verified X2a derivation, from logged deviations, and from statements about Mocca at 27b7e6d and Jutul 0.5.2 read from their installed source. The statements read from source are not spec items; they are listed as assumptions PA1–PA7 in Sec. 5, each with the file it was read from and the test that checks it. No numerical result is given here.

M = `~/.julia/packages/Mocca/9V8b5/src`, J = `~/.julia/packages/Jutul/1svOo/src`.

## 1. Items used

| Item | Use |
|---|---|
| X2a derivation (`docs/derivations/haghpanah2013-x2a-inventory-balance.md`, verified 2026-12-03), Sec. 4.1: $`\mathrm dI_i/\mathrm dt = N_i(0) - N_i(L)`$ with $`I_i = A L \int_0^1 [\varepsilon\, y_i P/(RT) + (1-\varepsilon)\, q_i]\,\mathrm dZ`$, from [haghpanah2013, Eq. (A.2)], Assumptions 2, 6, 8 and Eq. (42) | The continuous quantity that INV-1 discretises |
| E1 (a): $`q_i`$ per unit particle volume | The factor $`(1-\varepsilon)`$ on the adsorbed term |
| Table 3: $`\varepsilon`$, $`L`$, $`r_{in}`$ | Cell volumes |
| [haghpanah2013, Eqs. (62)–(64); E3, E4 (b), M3] | Amounts through the open bed ends. The model-equations document, a draft on another branch, labels the same sum (ME27); the label is a cross-reference only |
| [haghpanah2013, Eq. (61)] | The amount fed, $`n_{fed}`$ (denominator of the recovery) |
| D004 | Backward Euler in time; restarts between calls |
| D005 | Mocca's gas constant $`R_M`$ in its gas concentration |
| D007 | Right-endpoint sum for the amounts |
| D008, D009 | The amounts are those of Mocca's device flows, with backflow counted at the composition Mocca gives it |

## 2. Bed inventory

The model has $`N`$ cells of equal volume $`\Delta V = A L / N`$, with $`A = \pi r_{in}^2`$ (PA1; Mocca's own cell volume equals this to rounding, and the code reads the volumes from the model's parameters, not from this formula). Cell $`j`$ holds the stored values $`P_j`$, $`T_j`$, $`y_{i,j}`$ and $`q_{i,j}`$ (mol per m³ of particle, E1 (a)). The bed inventory of component $`i`$ is

```math
N_i = N_i^{g} + N_i^{s},
\qquad
N_i^{g} = \sum_{j=1}^{N} \varepsilon\,\Delta V\,\frac{y_{i,j}\,P_j}{R_M\,T_j},
\qquad
N_i^{s} = \sum_{j=1}^{N} (1-\varepsilon)\,\Delta V\; q_{i,j}. \qquad\text{(INV-1)}
```

in mol, reported as the two parts separately.

- (INV-1) is $`I_i`$ of the X2a derivation with the integrand taken as constant over each cell, which is how a finite-volume model holds it. No quadrature error is claimed or needed: (INV-1) is the quantity the discrete model conserves (Sec. 3), not an approximation to be refined.
- The gas constant is Mocca's, $`R_M`$ (D005), not the 8.314 of Table 3. The reason is closure: Mocca's balance is written with $`c = P/(R_M T)`$, so only the inventory with $`R_M`$ closes against Mocca's flows. With the Table 3 value $`N_i^{g}`$ would differ by the relative difference of the two constants that D005 gives; $`N_i^{s}`$ does not contain $`R`$.
- $`y_{2,j}`$ is the stored N2 fraction, not $`1 - y_{1,j}`$: Mocca's balance of N2 is written with the stored value (PA5).
- $`\varepsilon\,\Delta V`$ and $`(1-\varepsilon)\,\Delta V`$ are Mocca's `FluidVolume` and `SolidVolume` of the bed (PA1). `Mocca.component_inventory` forms the same sum and serves as an independent check (test PI17; PI16 checks only this package's function against the closed form).

## 3. Balance over one accepted solver step

Let step $`m`$ of length $`\Delta t_m`$ take the stored state from $`m-1`$ to $`m`$. Summing Mocca's gas balance of component $`i`$ (PA2) over the cells, the fluxes through interior faces cancel in pairs and the flows through the three devices remain:

```math
N_{i}^{(m)} - N_{i}^{(m-1)} = \Delta t_m \sum_{d} \sigma_d\, F_d^{(m)}\, y_{up,i,d}^{(m)} \;+\; \Delta t_m \sum_{j=1}^{N} R_{i,j}^{(m)} . \qquad\text{(INV-2)}
```

- $`F_d^{(m)}`$ is the molar flow of device $`d`$ at the end of the step and $`y_{up,i,d}^{(m)}`$ the composition of its upstream port, as `device_record` reads them (D008, D009). $`\sigma_d = +1`$ for the feed device and $`-1`$ for the product and extract devices, whose flow is positive out of the bed (PA2, from the port each device is attached by).
- $`R_{i,j}^{(m)}`$ is the residual of the gas balance of component $`i`$ in cell $`j`$ at the accepted state, in mol s⁻¹.
- The adsorbed term needs no residual of its own. The uptake that Mocca subtracts from the gas balance is the difference of the stored loadings, $`(1-\varepsilon)\Delta V\,(q_{i,j}^{(m)} - q_{i,j}^{(m-1)})/\Delta t_m`$, so the gas and adsorbed terms of (INV-1) appear together on the left of (INV-2) whatever the residual of the loading equation (PA2).
- The flow terms are the summands of the amounts of [haghpanah2013, Eqs. (62)–(64)] under D007, whose stated reason is that the right-endpoint rule matches the backward-Euler balances so that amounts and inventories close. (INV-2) shows how: the closure is to the solver tolerance, step by step. That any other rule would leave a time-discretisation difference is this document's inference, not a statement of D007.
- $`\Delta t_m`$ is the solver's step length. Mocca's balances divide by the step length times a `TimeScale` parameter, which is 1 here (PA6).

## 4. Over a cycle

**Cycle and windows.** Cycle $`k`$ runs from the start of its pressurisation to the end of its evacuation, with the step durations actually simulated ("realised windows"): the adsorption time and the intermediate pressure may be chosen during the cycle. Let $`\mathcal M_k`$ be the accepted solver steps of cycle $`k`$ over all of its segments, and $`\mathcal M_k(s)`$ those of step $`s`$. The records must hold every accepted solver step, not one entry per requested report step, and every call must have completed (PA7).

**Amounts.** For device $`d`$, step $`s`$ and component $`i`$,

```math
n_{i}(d, s) = \sum_{m \in \mathcal M_k(s)} F_d^{(m)}\, y_{up,i,d}^{(m)}\, \Delta t_m , \qquad\text{(INV-3)}
```

the summand of [haghpanah2013, Eqs. (62)–(64)] under D007. The membership rule differs from the existing code: `cycle_performance` assigns solver steps to a step by a time window computed from the nominal durations (`step_windows`, `restrict`), while (INV-3) assigns them by the segment they were simulated in, which is what a run-time adsorption time requires. At nominal decisions the two agree (test PI20). A backflow ($`F_d < 0`$) enters with its sign (D009).

**Inventory change.** With $`N_i^{start}`$ and $`N_i^{end}`$ the inventories (INV-1) of the states at the start and the end of cycle $`k`$,

```math
\Delta N_{bed,i} = N_i^{end} - N_i^{start},
\qquad
\frac{\Delta N_{bed,CO_2}}{n_{fed}},
\quad
n_{fed} = n_{CO_2}(\text{feed}, \text{press}) + n_{CO_2}(\text{feed}, \text{ads}). \qquad\text{(INV-4)}
```

$`n_{fed}`$ is the denominator of the recovery of [haghpanah2013, Eq. (61)]. The gas and adsorbed parts of $`\Delta N_{bed,i}`$ are kept separately, for CO2 and N2.

**Residual.** Per cycle and component,

```math
r_i = \sum_{s} n_i(\text{feed}, s) \;-\; \sum_{s} n_i(\text{product}, s) \;-\; \sum_{s} n_i(\text{extract}, s) \;-\; \Delta N_{bed,i} , \qquad\text{(INV-5)}
```

with every sum over all four steps. In the plan's words this is fed − raffinate − blowdown gas − product − $`\Delta N_{bed}`$, where raffinate and blowdown gas are the product device's amounts in adsorption and blowdown and "product" is the extract device's amount in evacuation. (INV-5) also includes the device–step pairs that are zero when a device is closed, so that the bound below holds without assuming they are zero.

**Bound.** Summing (INV-2) over $`\mathcal M_k`$ gives $`r_i = -\sum_{m}\Delta t_m \sum_j R_{i,j}^{(m)}`$: the inventories at the segment boundaries cancel, because the balance of the first step after a restart is written against the stored state the segment before returned (PA5). Mocca accepts a step only when, for every cell and component, $`|R_{i,j}^{(m)}|\,\Delta t_m < \tau\, n_j^{g,(m)}`$, with $`\tau`$ the run's nonlinear tolerance and $`n_j^{g} = \varepsilon\,\Delta V\,P_j/(R_M T_j)`$ the gas moles of the cell at the accepted state (PA3, PA4). Hence

```math
|r_i| \;\le\; B_k + B_{fp},
\qquad
B_k = \tau \sum_{m \in \mathcal M_k} \sum_{j=1}^{N} \varepsilon\,\Delta V\,\frac{P_j^{(m)}}{R_M\,T_j^{(m)}} . \qquad\text{(INV-6)}
```

- $`B_k`$ is the sum the existing tests C1, C2 and PF7 (b) use (`fixture_balance_bound`), here formed from the segment records of one cycle. That helper multiplies by the literal 1e-6; $`B_k`$ multiplies by the run's $`\tau`$, and the two agree only for runs at 1e-6. The helper's error is $`\Delta N_{bed} - (\text{in} - \text{out}) = -r_i`$: the sign is opposite, the bound on the absolute value the same. It grows with the number of solver steps: it bounds the worst case in which every residual has the same sign, and says nothing about the typical size.
- $`B_{fp}`$ covers rounding in the sums of (INV-1) and (INV-3). Restarts add nothing to it (PA5). The existing tests use 1e-12 mol (A2 test list, decision Q5) for one cycle at N = 10; whether that value holds at the plant grid, where the sums are longer, is open (Sec. 6, question 2).
- $`\tau`$ is read from the run's `[numerics]`, the value the simulator was set up with.

## 5. Assumptions read from source

| | Statement | Read from | Checked by |
|---|---|---|---|
| PA1 | For a model built through `Mocca.Process`, the bed's `FluidVolume` is cell volume × porosity and its `SolidVolume` is cell volume × (1 − porosity). (The `SolidVolume` parameter's own default is the whole cell volume; the values above are set explicitly by Mocca's unit set-up, which is the path this package takes.) The mesh is uniform, so cells have equal volume, $`A L/N`$ to rounding | M/balances/sorbent_bed.jl:122-127; the mesh from `column_mesh` in M | PI17 |
| PA2 | The gas balance of a cell is (accumulation of $`y_i c V_f`$) + (divergence of face fluxes) − (sources). The only mass source is the uptake, $`-V_s\,(q_i - q_i^{0})/\Delta t`$, taken from a variable that is an exact copy of the stored loadings at both time levels. A face flux depends on the face only, so interior fluxes cancel in the sum over cells. A device's flow enters the balance of its port cell as $`F\,y_{up}`$ with the flow held in the device state and the composition of the upstream device port, positive into the bed for the feed device and out of it for the product and extract devices | M/balances/gas.jl:205-221; M/balances/sorbent.jl:26-34, 171-176; M/networks/ports.jl (`StreamCT`, from line 154); M/interface/builder.jl:213-219 | PI18; existing C1, C2 |
| PA3 | A step is accepted only when $`\lvert R_{i,j}\rvert\,\Delta t / n_j^{g} < \tau`$ for every cell and component, with the residual and $`n_j^{g}`$ (total gas moles of the cell, with $`R_M`$) of the state that is then stored | M/balances/convergence.jl:14-31 | PI18 |
| PA4 | No accepted step passes a looser test. This holds with Jutul's defaults, which Mocca's simulator set-up leaves alone: `check_before_solve` true; `tol_factor_final_iteration` 1; no `post_iteration_hook` or `post_ministep_hook` that changes the outcome of the convergence test; no per-equation tolerance for the bed's mass balance. A step that cannot converge is cut or the call ends incomplete; it is never accepted | J/simulator/config.jl:20-56; J/simulator/simulator.jl:448-478, 619-621; J/models.jl:873-892 | no test yet (Sec. 6, question 4) |
| PA5 | The first step of a segment is balanced against the stored state the segment before returned: $`P`$, $`T`$, $`q`$ and both mole fractions as stored, provided every value is inside Mocca's bounds (an out-of-bounds value would be moved to its bound silently; `set_state` refuses such a state). A fresh simulator replaces the N2 fraction by one minus the CO2 fraction only in its starting iterate, not in the previous-level state the accumulation term is taken from, so the inventory does not change at a restart | J/models.jl:440-451, 396-402; J/variables/utils.jl:262-271, 384-399; J/simulator/simulator.jl:683-688; M/balances/gas.jl:208-217 | PI1, PI7, PI18 |
| PA6 | The bed's `TimeScale` parameter is 1: no `time_scale` force (used only by Mocca's gradient code) and no parameter override | M/balances/unit_parameters.jl:14-31 | no test yet (Sec. 6, question 4) |
| PA7 | The records hold every accepted solver step with its state and length (`output_substates = true` in the simulator set-up), and each call completed | plan Sec. 2.1, items 5 and 10 (ii); plan Sec. 2.3 (`IncompleteSegment`) | PI6, PI14 (e) |

## 6. Open questions

1. **Which ratio is saved as the inventory target.** The request for the plan names $`\Delta N_{bed}/n_{fed}`$ among the Gaussian-process targets without fixing the component or the denominator. (a) CO2, with $`n_{fed}`$ the CO2 fed in pressurisation and adsorption of the same cycle, as (INV-4); (b) another ratio. The N2 change and both phase splits are saved as well, so any other ratio can be formed after the runs. Recommendation: (a). *Answered 2026-12-10: (a).*
2. **$`B_{fp}`$ at the plant grid.** (a) Keep 1e-12 mol and report it if PI18 or the pilot exceeds it; (b) derive a term that scales with the inventory and the number of restarts. Recommendation: (a) for the fast tier; the pilot reports the residual against $`B_k`$ alone, so that a need for (b) is visible. *Answered 2026-12-10: (a).*
3. **Reported gas inventory.** Only with $`R_M`$ (closure), or also with the Table 3 value for comparison with the paper's quantities? Recommendation: $`R_M`$ only; the other follows from the saved states. *Answered 2026-12-10: $`R_M`$ only.*
4. **Guarding PA4 and PA6.** The bound rests on solver options and on `TimeScale`, which no test in the plan's list checks. (a) Add one fast-tier assertion that the simulator set-up of a `CycleModel` holds the options of PA4 and that the bed's `TimeScale` is 1; it reads Jutul's config through the object Mocca returns. (b) Rely on PI18, which would fail if the bound were broken by a large margin but not by a small one. Recommendation: (a), as an addition to test PI14. *Answered 2026-12-10: (a); written as PI14 (f) in stage 1, with `:TimeScale` permitted for tests (plan Sec. 11, 2026-12-09).*
