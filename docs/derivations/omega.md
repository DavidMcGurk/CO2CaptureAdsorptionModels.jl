# Derivation of ω: the later-cycle capture share of extra bed CO2

Status: verified, 2026-12-17.

This document derives the estimators of item 6 of `docs/plans/mpc-official-runs.md` (Sec. 3.6). They give the weight $`\omega`$ in $`Re_\omega = Re + \omega\beta`$, which by the decision of 2026-12-08 is derived, not tuned. Sec. 4 states what $`\omega`$ is meant to be, and Sec. 6 shows in what sense the one-cycle objective then accounts for the capture of the whole run. The rest derives the formulas of plan Sec. 3.6: the estimators, the noise floors, the admitted cases (C1), the uncertainties, the superposition bound (C2), the linearity comparison (C3), the balance check (C4), the per-node estimate, rule 6b and check 6c.

Results are labelled OD-1 to OD-36, so that tests OM1–OM4 can cite "[omega derivation, OD-n]". The assumptions are listed as OA1–OA11 in Sec. 15, each with its source or reason and what checks it. No numerical result from any run is given here.

M = `~/.julia/packages/Mocca/9V8b5/src` (Mocca 27b7e6d).

## 1. Items used

| Item | Use |
|---|---|
| Plant-interface derivation (`docs/derivations/plant-interface.md`, verified 2026-12-10): INV-1 (bed inventory), INV-3 (amounts per device and step), INV-4 (inventory change over a cycle, $`n_{fed}`$), INV-5 (balance residual), INV-6 (its bound $`B_k + B_{fp}`$) | Stream totals; the inventory form of the bed change as a check; the bound on the difference of the two forms |
| [haghpanah2013, Eqs. (60), (61)] (spec rows verified 25/11/26 and 26/11/26) | The formulas of purity and recovery, which the paper states at CSS |
| `docs/plans/mpc-closed-loop-harness.md` Sec. 2.3: Pu and Re of one cycle (through `cycle_outcome`), β, $`Re_\omega`$ | The per-cycle use of Eqs. (60), (61) and the objective |
| Decision of 2026-12-08 (same plan, Sec. 2.3) | "ω is derived, not tuned: the fraction of extra bed CO2 that later cycles capture, to be measured on the final model at several feeds" |
| Decision of 2026-12-13 (`docs/plans/mpc-interface-and-training-data.md`, question 27; tests beta1–beta4) | β from the stream totals; the inventory form kept as a check, differing by $`r_{CO_2}/n_{fed}`$ |
| `docs/plans/mpc-official-runs.md` Sec. 3.6 (runs, estimators, criteria C1–C4, 6b, 6c, tests OM1–OM7) and Sec. 7 question 3 (decided 2026-12-16, (a)) | The runs, the estimators derived here, the cap $`K`$ and the resolution rule $`k \le K/2`$ |
| D016 (`docs/deviations.md`) | The construction of a solver noise floor: T* against $`10^{-8}`$ at the observable's own setting |
| `src/plant/ledger.jl`, `cycle_outcome`; `src/haghpanah2013/metrics.jl`, `recovery` | How Re and β are implemented (Sec. 3) |
| `src/plant/stages.jl`, `build_segment_stage`; M/devices/device.jl, `LinearValve`, `VolumetricFlow`, `Closed`, `flow_scale` | Statements read from source (OA10, OA11) |

## 2. Symbols and code names

Code names are proposed for `experiments/omega_report.jl` and its tests; the names of existing code (`n_fed`, `n_evac`, `n_raff`, `n_bd`, `Re`, `beta`) are unchanged.

| Symbol | Meaning | Code name | Unit |
|---|---|---|---|
| $`r_k`$ | netted extra capture of cycle $`k`$ (OD-6) | `r` | mol |
| $`\rho_{CO_2,k}`$ | the INV-5 balance residual $`r_i`$ of CO2 in cycle $`k`$, renamed here to keep it apart from $`r_k`$ | (existing) | mol |
| $`O_k`$ | signed CO2 of the device–step pairs that the stream totals leave out (OD-4) | `O` | mol |
| $`\Delta N_1`$ | extra bed CO2 left by cycle 1, stream form (OD-7) | `delta_N1` | mol |
| $`\varphi_r`$, $`\varphi_N`$ | solver floors of $`r_k`$ and $`\Delta N_1`$ (OD-16) | `phi_r`, `phi_N` | mol |
| $`k_{stop}`$, $`k_h`$ | stopping and settling indices (OD-18, OD-23) | `k_stop`, `k_h` | 1 |
| $`\hat q`$, $`G`$ | tail ratio and tail (OD-19, OD-20) | `q_hat`, `G` | 1, mol |
| $`r_\infty`$ | exact limit of the held response (OD-22) | none (not computable) | mol |
| $`\bar r_\infty`$ | its estimate, the mean over $`(k_h, K]`$ (OD-24) | `r_inf` | mol |
| $`\omega^{*}`$ | later-cycle capture per mole of $`\Delta N_1`$ of one case (OD-13) | none (not computable) | 1 |
| $`w_{pulse}`$, $`w_{sus}`$ | pulse and sustained estimates (OD-21, OD-25) | `w_pulse`, `w_sus` | 1 |
| $`u_c`$, $`u_n`$ | bound on the solver error of $`w_{sus}`$ per case (OD-27), and its maximum over a node's admitted cases, reported only (OD-29) | `u_c`, `u_n` | 1 |
| $`B_{\Delta N}`$ | bound on the difference of the stream and inventory forms of $`\Delta N_1`$, the margin of usability (OD-10, OD-17) | `B_dN` | mol |
| $`A_n`$ | admitted cases of node $`n`$ (OD-28) | `admitted` | – |
| $`D_c`$, $`U_c`$ | C2 difference and bound (OD-30) | `D_c`, `U_c` | mol |
| $`\omega_n`$, $`u_{\omega,n}`$ | per-node estimate and its first-order error bound (OD-31, OD-32) | `omega_n`, `u_omega_n` | 1 |
| $`u_{\omega,check}`$ | (OD-32) for the estimate $`\omega_{check}`$ of check 6c (Sec. 14) | `u_omega_check` | 1 |
| $`E_{LOO}^{const}`$, $`E_{LOO}^{lin}`$ | leave-one-out errors of rule 6b (OD-34) | `E_loo_const`, `E_loo_lin` | 1 |

## 3. Per-cycle stream totals, Re and β

Cycle $`k`$ runs from the start of its pressurisation to the end of its evacuation (plant-interface, Sec. 4). With $`n_i(d, s)`$ the amount of component $`i`$ through device $`d`$ in step $`s`$ (INV-3), the CO2 stream totals of cycle $`k`$ are

```math
\begin{aligned}
n_{fed,k} &= n_{CO_2}(\text{feed}, \text{press}) + n_{CO_2}(\text{feed}, \text{ads}), &
n_{evac,k} &= n_{CO_2}(\text{extract}, \text{evac}),\cr
n_{raff,k} &= n_{CO_2}(\text{product}, \text{ads}), &
n_{bd,k} &= n_{CO_2}(\text{product}, \text{bd}),
\end{aligned}
\qquad\text{(OD-1)}
```

all in mol. These are the fields `n_fed`, `n_evac[1]`, `n_raff[1]`, `n_bd[1]` of `cycle_outcome`.

**Recovery.** [haghpanah2013, Eq. (61)] gives recovery at CSS, in percent, as $`\text{mole}_{out,CO_2}\vert_{evac}`$ over the CO2 fed in pressurisation and adsorption. The harness plan (Sec. 2.3) applies it to each cycle through `cycle_outcome`, and the package carries it as a fraction (`recovery` returns `n_CO2_evac / (n_CO2_press + n_CO2_ads)`; the factor 100 is an output conversion), so

```math
Re_k = \frac{n_{evac,k}}{n_{fed,k}} . \qquad\text{(OD-2)}
```

This is what `cycle_outcome` computes; the sources agree, and no choice is made here.

**β.** By the decision of 2026-12-13,

```math
\beta_k = \frac{n_{fed,k} - n_{evac,k} - n_{raff,k} - n_{bd,k}}{n_{fed,k}},
\qquad
N_k = \beta_k\thinspace n_{fed,k} = n_{fed,k} - n_{evac,k} - n_{raff,k} - n_{bd,k} , \qquad\text{(OD-3)}
```

with $`N_k`$ (mol) the stream form of the bed's CO2 change over cycle $`k`$.

**Relation to the inventory form.** INV-5 sums every device–step pair. Split off the pairs that (OD-1) leaves out (feed in blowdown and evacuation; product in pressurisation and evacuation; extract in pressurisation, adsorption and blowdown), with $`O_k`$ their signed CO2 sum (feed pairs positive, product and extract pairs negative), and write $`\rho_{CO_2,k}`$ for INV-5's $`r_{CO_2}`$ of cycle $`k`$. INV-5 for CO2 gives

```math
N_k = \Delta N_{bed,CO_2,k} + \rho_{CO_2,k} - O_k,
\qquad
\Bigl|\beta_k - \frac{\Delta N_{bed,CO_2,k}}{n_{fed,k}}\Bigr| \le \frac{B_k + B_{fp} + |O_k|}{n_{fed,k}} , \qquad\text{(OD-4)}
```

the bound from INV-6 and the triangle inequality ($`n_{fed,k} > 0`$).

**The left-out pairs.** Mocca's `Closed()` law sets a device's target flow to zero (M/devices/device.jl:168, `device_flow(::Closed, state, time) = false`). The flow that enters INV-3 is the device's `MolarFlow`, a primary variable solved from $`(F - F_{law})/F_{scale} = 0`$ (device.jl:219) to the nonlinear tolerance, with $`F_{scale}`$ at least the current flow (device.jl:149–161, `flow_scale`, which lets "a device that has just been closed measure what is left of its flow against itself"). So a closed device's recorded flow is zero only to solver tolerance, and $`O_k`$ is not shown to be zero (OA11). INV-5 keeps these pairs for that reason (plant-interface, Sec. 4), and $`|O_k|`$ is kept in every bound below. `cycle_outcome`'s docstring and the harness plan's "differ by $`r_{CO_2}/n_{fed}`$" hold when $`O_k = 0`$.

**C4, balance.** The plan tests, every cycle,

```math
|\beta_{stream} - \beta_{inventory}| \le \frac{B_k + B_{fp} + |O_k|}{n_{fed}} , \qquad\text{(OD-5)}
```

with $`O_k`$ measured from the saved per-device amounts, else the run is invalid; test beta2 uses the same margin. This is the bound (OD-4) guarantees, so a correct run cannot fail it by rounding as far as $`B_{fp}`$ covers the rounding (plant-interface, question 2 (a)) (decision of Open questions, 5 (a); the plan's earlier margin $`B_k/n_{fed}`$ was stricter than INV-6 by $`B_{fp}`$ and assumed $`O_k = 0`$).

## 4. What ω is meant to be

The decision of 2026-12-08, as the harness plan records it: $`\omega`$ is "the fraction of extra bed CO2 that later cycles capture". Plan Sec. 3.6 reads it as the fraction "of the extra bed CO2 left by a one-cycle change". A change of the decisions in one cycle changes that cycle's recovery and leaves a different amount of CO2 in the bed. The recovery of that cycle sees only the first. Later cycles release the extra bed CO2 with the extract, the raffinate and the blowdown gas. $`\omega`$ is to credit the change of the bed with the capture it brings later, so that $`Re + \omega\beta`$ accounts for both.

Sec. 5 and 6 make "extra", "captured" and "later" precise. The quantity that results, $`\omega^{*}`$ (OD-13), is the later cycles' netted extra capture per mole of $`\Delta N_1`$. It is a captured share of the extra bed CO2, in the sense of a split, only when the later cycles feed the same CO2 as the reference: if $`\Delta n_{fed,k} = 0`$ for $`k \ge 2`$ and the changed run returns to the reference's state, summing (OD-4) over the run gives $`\Delta N_1 = \sum_{k \ge 2}(\Delta n_{evac,k} + \Delta n_{raff,k} + \Delta n_{bd,k})`$ up to the residuals $`\Delta\rho_{CO_2,k} - \Delta O_k`$, and $`\omega^{*}`$ is the extract's part of it. Even then it lies in $`[0, 1]`$ if each part has the sign of $`\Delta N_1`$, and need not otherwise. In general $`\Delta n_{fed,k} \ne 0`$ (Sec. 6.1), and $`\omega^{*}`$ is not bounded by $`[0, 1]`$.

## 5. Reference and changed runs

Both runs start from the same state at the same node and feed (plan Sec. 3.6: the Newton start, then the warm-up cycles). Cycles after the warm-up are numbered $`k = 1, \dots, K`$, with the change in cycle 1. This is plan Sec. 3.6's "cycles 1 to the cap $`K`$"; question 3 (a) speaks of a cap of cycles "after the pulse", which this document reads as the same numbering, with the pulse cycle counted.
- **Reference:** nominal decisions in every cycle.
- **Changed:** a run whose decisions differ from nominal in cycle 1 (pulse) or in every cycle (held, Sec. 9).

For any per-cycle quantity $`x`$, $`\Delta x_k = x_k^{chg} - x_k^{ref}`$ at the same $`k`$. Define, as the plan does,

```math
r_k = \Delta n_{evac,k} - Re_k^{ref}\thinspace\Delta n_{fed,k} \quad\text{(mol)}, \qquad\text{(OD-6)}
```

```math
\Delta N_1 = \Delta\bigl(n_{fed,1} - n_{evac,1} - n_{raff,1} - n_{bd,1}\bigr) = N_1^{chg} - N_1^{ref} \quad\text{(mol)}. \qquad\text{(OD-7)}
```

**Meaning of $`r_k`$.** If the changed run fed $`\Delta n_{fed,k}`$ more CO2 in cycle $`k`$ and captured it at the reference's recovery, it would capture $`Re_k^{ref}\Delta n_{fed,k}`$ more. $`r_k`$ is the extra capture beyond that. The netting is needed because a change of $`t_{ads}`$ changes the moles fed: a longer adsorption feeds more CO2 and captures more without any change of the bed's performance, and without the netting that would be counted as a gain.

**Meaning of $`\Delta N_1`$.** The extra CO2 left in the bed by cycle 1, in the stream form. The stream form is the defined quantity, by plan Sec. 3.6 and the decision of 2026-12-13; the inventory form is its check (OD-10).

**Identity for Re.** By (OD-2), $`n_{evac,k}^{ref} = Re_k^{ref}\thinspace n_{fed,k}^{ref}`$. Then

```math
\begin{aligned}
n_{fed,k}^{chg}\bigl(Re_k^{chg} - Re_k^{ref}\bigr)
&= n_{evac,k}^{chg} - Re_k^{ref}\thinspace n_{fed,k}^{chg}\cr
&= \bigl(n_{evac,k}^{ref} + \Delta n_{evac,k}\bigr) - Re_k^{ref}\bigl(n_{fed,k}^{ref} + \Delta n_{fed,k}\bigr)\cr
&= \Delta n_{evac,k} - Re_k^{ref}\thinspace\Delta n_{fed,k} = r_k .
\end{aligned}
\qquad\text{(OD-8)}
```

**Identity for β.** By (OD-3), $`N_1^{ref} = \beta_1^{ref}\thinspace n_{fed,1}^{ref}`$. In the same way,

```math
\begin{aligned}
n_{fed,1}^{chg}\thinspace\Delta\beta_1
&= N_1^{chg} - \beta_1^{ref}\thinspace n_{fed,1}^{chg}\cr
&= \bigl(N_1^{ref} + \Delta N_1\bigr) - \beta_1^{ref}\bigl(n_{fed,1}^{ref} + \Delta n_{fed,1}\bigr)\cr
&= \Delta N_1 - \beta_1^{ref}\thinspace\Delta n_{fed,1} .
\end{aligned}
\qquad\text{(OD-9)}
```

Both identities are exact in real arithmetic. In floating point $`Re_k^{ref}`$ and $`\beta_1^{ref}`$ are rounded quotients, so they hold to rounding. A test of them on synthetic values is exact when the amounts are dyadic and every $`n_{fed}`$, of the reference and of the changed run, is a power of two (the left-hand sides use the changed run's quotients), with mantissas short enough that every product and difference is exact in binary, as in beta1 ($`n_{fed} = 1`$).

**Inventory check of $`\Delta N_1`$.** By (OD-4) for cycle 1 of both runs, $`\Delta N_1 - \Delta(\Delta N_{bed,CO_2,1}) = \Delta\rho_{CO_2,1} - \Delta O_1`$, so by INV-6

```math
\bigl|\Delta N_1 - \Delta(\Delta N_{bed,CO_2,1})\bigr| \le B_1^{chg} + B_1^{ref} + 2B_{fp} + |O_1^{chg}| + |O_1^{ref}| . \qquad\text{(OD-10)}
```

C4 (OD-5) on cycle 1 of both runs gives each run's $`B_1 + B_{fp} + |O_1|`$, and the two margins add up to the right side of (OD-10). Write

```math
B_{\Delta N} = B_1^{chg} + B_1^{ref} + 2B_{fp} + |O_1^{chg}| + |O_1^{ref}| \quad\text{(mol)}
```

for that right side, with the $`O_1`$ measured from the saved per-device amounts. It is not INV-6's one-run $`B_1`$.

## 6. Why $`Re_\omega`$ with this ω accounts for the whole run

### 6.1 The feed of later cycles

In a pulse run, cycles $`k \ge 2`$ have nominal decisions and the same constant `FeedInput` as the reference, so their step durations and boundary laws are the reference's. Their moles fed are not fixed, though (OA10):
- pressurisation feeds through a `LinearValve` whose molar flow is `law.opening * law.conductance * ΔP * c_up` (M/devices/device.jl:190), with $`\Delta P = P_{in} - P_{out}`$ and $`P_{out}`$ the bed-side pressure;
- adsorption feeds through a `VolumetricFlow` whose molar flow is `law.rate * port_pressure(state, 2) / (GAS_CONSTANT * port_temperature(state, 1))` (device.jl:213): the rate at the outlet (bed-side) pressure and the inlet temperature. `build_segment_stage` only scales the compiled rate by `feed.v_feed / o.v_feed` (src/plant/stages.jl:506).

Both depend on the bed state, which differs after cycle 1. So $`\Delta n_{fed,k}`$ for $`k \ge 2`$ is in general not zero, and the general $`r_k`$ of (OD-6), with its netting, is kept in every cycle.

### 6.2 Extra capture over the run

Take as the measure of the run the capture beyond the reference's recovery applied to any extra feed, summed over cycles:

```math
R_{run} = \sum_{k \ge 1} r_k ,
\qquad
R_K = \sum_{k=1}^{K} r_k , \qquad\text{(OD-11)}
```

where $`R_{run}`$ exists when the pulse response is summable (OA5) and $`R_K`$ is what a run to $`K`$ observes.

If the reference is at cyclic steady state, $`Re_k^{ref} = Re^{ref}`$ for every $`k`$ (OA3). Then $`R_K`$ is the change of the cumulative recovery over cycles $`1, \dots, K`$, times the changed run's total feed: by the same steps as (OD-8), with sums over $`k \le K`$ in place of single cycles,

```math
\Bigl(\sum_k n_{fed,k}^{chg}\Bigr)\Bigl(\frac{\sum_k n_{evac,k}^{chg}}{\sum_k n_{fed,k}^{chg}} - Re^{ref}\Bigr) = \sum_k \Delta n_{evac,k} - Re^{ref}\sum_k \Delta n_{fed,k} = R_K .
```

If $`Re_k^{ref}`$ varies with $`k`$, the two differ by $`\sum_k (Re_k^{ref} - Re_{run}^{ref})\Delta n_{fed,k}`$, with $`Re_{run}^{ref}`$ the reference's cumulative recovery over the same cycles.

### 6.3 The one-cycle objective

From (OD-8) and (OD-9), the change of the objective in cycle 1 with a weight $`\omega`$, weighted by the changed run's feed, is

```math
n_{fed,1}^{chg}\thinspace\Delta Re_{\omega,1} = n_{fed,1}^{chg}\bigl(\Delta Re_1 + \omega\thinspace\Delta\beta_1\bigr) = r_1 + \omega\bigl(\Delta N_1 - \beta_1^{ref}\thinspace\Delta n_{fed,1}\bigr) . \qquad\text{(OD-12)}
```

Define, for one case,

```math
\omega^{*} = \frac{\sum_{k \ge 2} r_k}{\Delta N_1} , \qquad\text{(OD-13)}
```

the later cycles' netted capture per mole of extra bed CO2 left by cycle 1, with $`r_k`$ the pulse run's. It is defined when $`\Delta N_1 \ne 0`$ and the pulse response is summable (OA5); for the estimates, the usability rule (OD-17) ensures the first. With $`\omega = \omega^{*}`$, (OD-12) becomes

```math
n_{fed,1}^{chg}\thinspace\Delta Re_{\omega^{*},1} = R_{run} - e_\beta,
\qquad
e_\beta = \omega^{*}\thinspace\beta_1^{ref}\thinspace\Delta n_{fed,1} . \qquad\text{(OD-14)}
```

**What (OD-14) says.** It is exact for the feed-weighted quantity $`n_{fed,1}^{chg}\Delta Re_{\omega,1}`$ and for the case's own $`\omega^{*}`$: when $`\beta_1^{ref} = 0`$ it equals the run's extra capture $`R_{run}`$ (OD-11). This is the sense in which $`\omega^{*}`$ is "the fraction of the extra bed CO2 that later cycles capture". Two limits apply when the controller ranks candidates by $`Re_\omega`$:
- Candidates differ in $`n_{fed,1}^{chg}`$ ($`t_{ads}`$ changes the feed). Two candidates with equal $`R_{run}`$ get $`\Delta Re_{\omega,1} = (R_{run} - e_\beta)/n_{fed,1}^{chg}`$, which differ by a term of order $`R_{run}\thinspace\Delta n_{fed,1}/(n_{fed,1}^{ref})^2`$, and also through $`e_\beta`$, which depends on $`\Delta n_{fed,1}`$. The rankings agree at zeroth order in $`\Delta n_{fed,1}/n_{fed,1}^{ref}`$, and can differ at first order.
- The objective uses one $`\omega`$ for all candidates. For a candidate with $`\omega^{*} \ne \omega`$, (OD-12) differs from (OD-14) by $`(\omega - \omega^{*})(\Delta N_1 - \beta_1^{ref}\Delta n_{fed,1})`$. That one $`\omega`$ stands for $`\omega^{*}`$ across candidates is the linearity assumption (OA4) that C3 examines (Sec. 12.3).

**Size of $`e_\beta`$.** $`\beta^{ref}`$ is not exactly zero. By (OD-4) applied to the reference's cycle 1,

```math
|\beta_1^{ref}| \le \frac{\delta_{css} + B_1^{ref} + B_{fp} + |O_1^{ref}|}{n_{fed,1}^{ref}},
\qquad
\delta_{css} = |\Delta N_{bed,CO_2,1}^{ref}| ,
\qquad
|e_\beta| \le |\omega^{*}|\thinspace|\Delta n_{fed,1}|\thinspace\frac{\delta_{css} + B_1^{ref} + B_{fp} + |O_1^{ref}|}{n_{fed,1}^{ref}} . \qquad\text{(OD-15)}
```

$`\delta_{css}`$ is the reference's own inventory change over cycle 1, which is zero at an exact cyclic steady state; $`B_1^{ref} + B_{fp} + |O_1^{ref}|`$ bounds the difference of the stream and inventory forms. Relative to the term it accompanies, $`e_\beta/(\omega^{*}\Delta N_1) = \beta_1^{ref}\thinspace\Delta n_{fed,1}/\Delta N_1`$. It is small when $`|\beta_1^{ref}|\thinspace|\Delta n_{fed,1}/\Delta N_1|`$ is small, and vanishes for a change that does not alter the CO2 fed in cycle 1. Closeness of the reference to CSS alone is not enough: for the $`t_{ads}`$ lever, $`|\Delta n_{fed,1}|`$ can be large against $`|\Delta N_1|`$. How $`\delta_{css}`$ relates to the `[css]` tolerance of the Newton start is not given by any listed source; by the decision of Open questions, 2 (a), each reference run's $`\delta_{css}`$ is measured from its saved inventories, and the bound (OD-15) and the ratio $`|\beta_1^{ref}\Delta n_{fed,1}/\Delta N_1|`$ are reported per case beside $`r_1`$, with no criterion.

## 7. Noise floors and usability

### 7.1 Floors

Per node and lever, the plan repeats the reference and the larger + pulse at nonlinear tolerance $`10^{-8}`$, from the same T* Newton start and warm-up, switching tolerance from cycle 1. With $`r_k(\tau)`$ and $`\Delta N_1(\tau)`$ the estimators formed from a reference and a pulse both at tolerance $`\tau`$,

```math
\varphi_r = \max_{1 \le k \le K}\bigl|r_k(T^*) - r_k(10^{-8})\bigr|,
\qquad
\varphi_N = \bigl|\Delta N_1(T^*) - \Delta N_1(10^{-8})\bigr| . \qquad\text{(OD-16)}
```

This is the D016 construction: the solver part of the noise floor is the difference between T* and $`10^{-8}`$ at the observable's own setting. Repeats are not used, as they are bitwise identical. That the floor bounds the error against the exact solution of the discrete equations is this document's assumption (OA1), not a statement of D016, which uses the floor only to decide borderline classifications. A case's floors are those of its lever (OA2).

### 7.2 Usability

A case is usable if

```math
|\Delta N_1| > \varphi_N + B_{\Delta N} . \qquad\text{(OD-17)}
```

$`\varphi_N`$ covers the solver error of $`\Delta N_1`$ (OA1). Since the stream form is the defined quantity (Sec. 5), the error of $`\Delta N_1`$ in Sec. 10 is $`\varphi_N`$ alone, and $`B_{\Delta N}`$ (Sec. 5, the right side of (OD-10)) is not part of that error budget: it is a margin that the rule carries for the difference between the stream and inventory forms. With it, the rule ensures that $`\Delta N_1`$ is outside its floor, so that its sign is known and the quotients below are finite (Sec. 10). $`B_{\Delta N}`$ is the two-run bound by the decision of Open questions, 1 (a).

## 8. Pulse form (check)

### 8.1 Stopping index

```math
k_{stop} = \min\bigl\{k \in \{1, \dots, K\} : |r_j| \le \varphi_r \text{ for every } j \text{ with } k < j \le K\bigr\},
\qquad
\text{resolved} \iff k_{stop} \le K/2 . \qquad\text{(OD-18)}
```

The set always contains $`K`$. After $`k_{stop}`$, the pulse response is at the noise floor; when $`k_{stop} > 1`$, $`|r_{k_{stop}}| > \varphi_r`$ by the minimality of $`k_{stop}`$. A case that is not resolved is "not at floor" (plan Sec. 3.6); the cap $`K`$ and the rule $`k_{stop} \le K/2`$ are question 3 (a). Runs always go to $`K`$.

### 8.2 Geometric tail

Under OA6 (from cycle 2 on, $`r_{k+1} = q\thinspace r_k`$ with one ratio $`0 < q < 1`$), for $`k_{stop} \ge 2`$,

```math
G = \sum_{k > k_{stop}} r_k = r_{k_{stop}}\sum_{j \ge 1} q^{\thinspace j} = r_{k_{stop}}\thinspace\frac{q}{1 - q} , \qquad\text{(OD-19)}
```

since the partial sums $`\sum_{j=1}^{J} q^{\thinspace j} = q(1 - q^{\thinspace J})/(1 - q)`$ converge to $`q/(1 - q)`$ for $`|q| < 1`$.

### 8.3 Least-squares ratio

By OA6, $`r_{k+1} = q\thinspace r_k`$ is a line through the origin of $`r_{k+1}`$ on $`r_k`$. Minimising $`S(q) = \sum_{k \in P}(r_{k+1} - q\thinspace r_k)^2`$ over the set $`P`$ of pairs, $`S'(q) = -2\sum_{k \in P} r_k(r_{k+1} - q\thinspace r_k) = 0`$ gives

```math
\hat q = \frac{\sum_{k \in P} r_k\thinspace r_{k+1}}{\sum_{k \in P} r_k^2},
\qquad
G = \begin{cases} r_{k_{stop}}\thinspace\hat q/(1 - \hat q) & \text{if } 0 < \hat q < 1,\cr 0 & \text{otherwise,}\end{cases} \qquad\text{(OD-20)}
```

a minimum since $`S''(q) = 2\sum_{k \in P} r_k^2 > 0`$ when any $`r_k \ne 0`$. The plan takes the ratio "over $`2 \le k \le k_{stop}`$". By the decision of Open questions, 3 (a), both members of each pair are in that range, $`P = \{2, \dots, k_{stop} - 1\}`$, which uses no value at the floor. When $`P`$ is empty ($`k_{stop} \le 2`$), or $`r_k = 0`$ for every $`k \in P`$, $`\hat q`$ is undefined and $`G = 0`$, labelled "no tail estimate".

### 8.4 Pulse estimate

```math
w_{pulse} = \frac{\sum_{k=2}^{k_{stop}} r_k + G}{\Delta N_1} , \qquad\text{(OD-21)}
```

the estimate of $`\omega^{*}`$ (OD-13) from the pulse run, the sum being empty when $`k_{stop} = 1`$.

## 9. Sustained (held) form, the official one

### 9.1 Superposition

In the held run the same change $`\delta`$ of the decisions is applied in every cycle. Under linearity (OA4) and time invariance (OA3), with $`r_j^{pulse}`$ the pulse run's response, the held run's change is the sum of pulses started in cycles $`1, \dots, k`$, so

```math
r_k^{held} = \sum_{m=1}^{k} r_{k-m+1}^{pulse} = \sum_{j=1}^{k} r_j^{pulse},
\qquad
r_\infty = \lim_{k\to\infty} r_k^{held} = \sum_{m \ge 1} r_m^{pulse} , \qquad\text{(OD-22)}
```

where the limit exists when the pulse response is summable (OA5). $`r_k`$ is linear in the stream totals, since $`Re_k^{ref}`$ is fixed by the reference, and a pulse shifted in time has the same $`r`$ because $`Re_k^{ref}`$ does not depend on $`k`$ (OA3).

### 9.2 Cycle 1

Up to the end of cycle 1, the held and pulse runs have the same start state, the same feed, the same decisions and the same plant, numerical and recording settings, the code is deterministic, and a cycle's computation does not depend on the decisions of later cycles. Their cycle 1 is therefore the same computation, so $`r_1`$ and $`\Delta N_1`$ of the held run equal the pulse run's bitwise (OA9; test OM6).

### 9.3 Settling and the estimate of $`r_\infty`$

```math
k_h = \min\bigl\{k \in \{1, \dots, K\} : |r_j^{held} - r_{j-1}^{held}| \le 2\varphi_r \text{ for every } j \text{ with } k < j \le K\bigr\},
\qquad
\text{resolved} \iff k_h \le K/2 . \qquad\text{(OD-23)}
```

The set always contains $`K`$, and $`j \ge 2`$ in the test. The factor 2 is the worst-case sum of the floors of the two values, with no free factor. For a resolved case ($`k_h < K`$), with $`M = K - k_h`$,

```math
\bar r_\infty = \frac{1}{M}\sum_{k = k_h + 1}^{K} r_k^{held} . \qquad\text{(OD-24)}
```

**Truncation.** $`\bar r_\infty`$ is not $`r_\infty`$. Without solver error, by (OD-22), $`r_\infty - r_k^{held} = \sum_{j > k} r_j^{pulse}`$, so

```math
r_\infty - \bar r_\infty = T, \qquad T = \frac{1}{M}\sum_{k = k_h + 1}^{K}\thinspace\sum_{j > k} r_j^{pulse} ,
```

the mean of the pulse tails beyond each $`k`$: the same kind of tail that the pulse form estimates with $`G`$. The settling test bounds successive differences, which by (OD-22) are the $`r_j^{pulse}`$, $`j > k_h`$, not the distance to the limit. Under OA6 the tail beyond $`k`$ is $`r_k^{pulse}\thinspace q/(1 - q)`$, which for $`q`$ near 1 is many times $`2\varphi_r`$. No result here bounds $`T`$; it is neglected by assumption (OA8).

### 9.4 Sustained estimate

```math
w_{sus} = \frac{\bar r_\infty - r_1}{\Delta N_1} . \qquad\text{(OD-25)}
```

For the exact limit, by (OD-22) and (OD-13), $`(r_\infty - r_1)/\Delta N_1 = \sum_{m \ge 2} r_m^{pulse}/\Delta N_1 = \omega^{*}`$. So $`w_{sus}`$ estimates $`\omega^{*}`$, with a truncation bias $`-T/\Delta N_1`$ that OA8 neglects, besides its solver error (Sec. 10). Plan Sec. 3.6 makes it the official form, giving as the reason that "the user's decision names the held steady state"; the decision as the harness plan records it (Sec. 4) names neither form, so the official status of $`w_{sus}`$ rests on the plan. C2 compares the two forms.

## 10. Uncertainty of $`w_{sus}`$

Write $`w = (a - b)/c`$ with $`a = \bar r_\infty`$, $`b = r_1`$, $`c = \Delta N_1`$, and solver errors $`\delta a`$, $`\delta b`$, $`\delta c`$.

**Floors.** $`|\delta b| \le \varphi_r`$ and $`|\delta c| \le \varphi_N`$ by OA1 and OA2. $`\bar r_\infty`$ is a mean of $`M`$ values, each within $`\varphi_r`$ of its exact value; by the triangle inequality $`|\delta a| = |M^{-1}\sum \delta r_k^{held}| \le M^{-1}\sum|\delta r_k^{held}| \le \varphi_r`$. This bounds the solver error of $`\bar r_\infty`$ only; its truncation $`T`$ against $`r_\infty`$ is neglected by OA8 (decision of Open questions, 6 (a)).

**First order.** $`\delta w = (\delta a - \delta b)/c - w\thinspace\delta c/c`$, so, to first order in the floors,

```math
|\delta w| \le \frac{2\varphi_r + |w_{sus,c}|\thinspace\varphi_N}{|\Delta N_{1,c}|} + O(\varphi^2) . \qquad\text{(OD-26)}
```

**Exact worst case.** With $`w`$ the measured value and $`\tilde w = (a - b - \delta a + \delta b)/(c - \delta c)`$ the value without solver error,

```math
\tilde w - w = \frac{-(\delta a - \delta b) + w\thinspace\delta c}{c - \delta c},
\qquad
|\tilde w - w| \le u_c = \frac{2\varphi_r + |w_{sus,c}|\thinspace\varphi_N}{|\Delta N_{1,c}| - \varphi_N} , \qquad\text{(OD-27)}
```

using $`|c - \delta c| \ge |c| - \varphi_N`$, with $`w = w_{sus,c}`$. The usability rule (OD-17) gives $`|c| > \varphi_N`$, so the bound is finite. It is attained, at $`\delta c = \operatorname{sign}(c)\thinspace\varphi_N`$ and $`\delta a = -\delta b = -\operatorname{sign}(w\thinspace\delta c)\thinspace\varphi_r`$, which OA1 and OA2 allow, so no smaller bound holds under them. (OD-26) is its first-order form, smaller by the factor $`(|c| - \varphi_N)/|c|`$, which can fail when $`|\delta c|`$ is close to $`\varphi_N`$. By the decision of Open questions, 7 (b), $`u_c`$ is (OD-27).

### 10.1 Admitted cases (C1)

C1 reports and excludes, never refits, cases that are unresolved, not at floor or unusable. The admitted cases of node $`n`$ are

```math
A_n = \bigl\{c : |\Delta N_{1,c}| > \varphi_N + B_{\Delta N} \text{ (OD-17)},\ k_{h,c} \le K/2 \text{ (OD-23)},\ k_{stop,c} \le K/2 \text{ (OD-18)}\bigr\} . \qquad\text{(OD-28)}
```

The plan's C1 excludes a case whose pulse is not at floor, although $`k_{stop}`$ enters only the check $`w_{pulse}`$; this document follows the plan's text. $`u_n`$, $`\omega_n`$, C3 and rule 6b use $`A_n`$.

### 10.2 Per node

```math
u_n = \max_{c \in A_n} u_c . \qquad\text{(OD-29)}
```

$`u_n`$ is a per-case summary, reported only (decision of Open questions, 8 (b)). It is not a bound on the error of $`\omega_n`$, even to first order (Sec. 12.2), and is not the margin of 6b or 6c. The C2 bound (Sec. 11) is not used for $`u_n`$: it carries the pulse tail and $`(k_{stop} - 1)\varphi_r`$, which do not enter $`w_{sus}`$.

## 11. C2 superposition bound

C2 tests superposition (OA4 with OA3). Under that hypothesis, $`\sum_{k \ge 2} r_k^{pulse} = r_\infty - r_1`$ for the exact values. The measured difference

```math
D_c = \sum_{k=2}^{k_{stop}} r_k + G - (\bar r_\infty - r_1)
```

then consists of the solver errors of the $`k_{stop} - 1`$ terms of the sum (each at most $`\varphi_r`$, by OA1 and OA2), the error of the tail $`G`$ against the exact tail, the solver errors of $`\bar r_\infty`$ and $`r_1`$ (each at most $`\varphi_r`$, Sec. 10) and the truncation $`T`$ (Sec. 9.3), which OA8 neglects. Allowing the whole tail as error,

```math
|D_c| \le U_c = (k_{stop} - 1)\thinspace\varphi_r + |G| + 2\varphi_r . \qquad\text{(OD-30)}
```

These terms are the allowance under the hypothesis; a nonlinear remainder beyond them is what C2 detects. $`U_c`$ is a worst case only under OA7 (the exact tail beyond $`k_{stop}`$ lies between 0 and $`2G`$, so that $`|G - G_{exact}| \le |G|`$) and OA8. With $`G = 0`$, OA7 takes the exact tail to be zero, although (OD-18) allows each exact $`r_j`$, $`k_{stop} < j \le K`$, up to $`2\varphi_r`$; the measured $`r_j`$ there are not used (decision of Open questions, 10 (a)). C2 agrees if $`|D_c| \le U_c`$; a disagreement is reported and the official form stays $`w_{sus}`$.

## 12. Per-node ω

### 12.1 Estimate

Over $`A_n`$, both levers pooled, with $`x_c = \Delta N_{1,c}`$ and $`y_c = \bar r_{\infty,c} - r_{1,c}`$, least squares through the origin minimises $`\sum_c (y_c - \omega x_c)^2`$; setting the derivative to zero,

```math
\omega_n = \frac{\sum_c x_c\thinspace y_c}{\sum_c x_c^2} = \frac{\sum_c x_c^2\thinspace w_{sus,c}}{\sum_c x_c^2} , \qquad\text{(OD-31)}
```

since $`y_c = w_{sus,c}\thinspace x_c`$. $`\omega_n`$ is the mean of the cases' $`w_{sus,c}`$ weighted by $`x_c^2`$. Among cases of the same lever, which share $`\varphi_r`$ and $`\varphi_N`$, those that leave more extra CO2 in the bed count more, and their relative floor, the $`1/|\Delta N_1|`$ of (OD-26), is smaller. Across levers the floors differ, and the weighting is not an inverse-variance weighting. $`\sum_c x_c^2 > 0`$ whenever $`A_n`$ is not empty, by (OD-17).

### 12.2 Error of $`\omega_n`$

The weights $`x_c^2`$ are measured with error too. With $`S_x = \sum_c x_c^2`$, $`\partial\omega_n/\partial y_c = x_c/S_x`$ and $`\partial\omega_n/\partial x_c = (y_c - 2x_c\omega_n)/S_x = x_c(w_{sus,c} - 2\omega_n)/S_x`$. So, to first order, with each case's own lever floors,

```math
|\delta\omega_n| \le u_{\omega,n} = \frac{\sum_{c \in A_n} |x_c|\bigl(2\varphi_{r,c} + |w_{sus,c} - 2\omega_n|\thinspace\varphi_{N,c}\bigr)}{\sum_{c \in A_n} x_c^2} . \qquad\text{(OD-32)}
```

The bound holds to first order in the floors, that is up to $`O(\varphi^2)`$, as (OD-26) does. The $`\varphi_r`$ part is at most $`\max_c 2\varphi_{r,c}/|x_c|`$, since $`|x_c| \le x_c^2\max_{c'}(1/|x_{c'}|)`$, and so within $`u_n`$. The $`\varphi_N`$ part is not bounded by $`u_n`$ when the $`w_{sus,c}`$ differ: $`|w_{sus,c} - 2\omega_n|`$ can exceed $`|w_{sus,c}|`$. By the decision of Open questions, 8 (b), $`u_{\omega,n}`$ is the margin of $`\omega_n`$ in 6b (Sec. 13) and 6c (Sec. 14).

### 12.3 C3, linearity

The plan compares "the spread of $`w_{sus}`$ over sizes, signs and levers within a node against the spread of $`\omega_n`$ across nodes", reported; if the former is larger, a decision-independent $`\omega`$ is a stated limitation. Within a node the set is $`A_n`$; across nodes, the usable nodes $`S`$ of Sec. 13. By the decision of Open questions, 9 (a), the spread is the range, maximum minus minimum. C3 is the check of OA4 across sizes and signs, and of one $`\omega`$ standing for $`\omega^{*}`$ across candidates (Sec. 6.3).

## 13. Rule 6b: constant against $`\omega(\hat d)`$

Let $`S`$ be the set of usable nodes, $`|S| = M_S`$. For each $`n \in S`$, fit on $`S \setminus \{n\}`$ and predict $`\omega_n`$ by

```math
\hat\omega_{-n}^{const} = \frac{1}{M_S - 1}\sum_{m \in S\setminus\{n\}} \omega_m,
\qquad
\hat\omega_{-n}^{lin} = a_0^{(-n)} + a_1^{(-n)}\thinspace y_{feed,n} + a_2^{(-n)}\thinspace f_n , \qquad\text{(OD-33)}
```

with the coefficients fitted to $`\{(y_{feed,m}, f_m, \omega_m)\}_{m \in S\setminus\{n\}}`$. No held-out node enters its own prediction. The leave-one-out root-mean-square errors are

```math
E_{LOO}^{const} = \Bigl(\frac{1}{M_S}\sum_{n \in S}\bigl(\hat\omega_{-n}^{const} - \omega_n\bigr)^2\Bigr)^{1/2},
\qquad
E_{LOO}^{lin} = \Bigl(\frac{1}{M_S}\sum_{n \in S}\bigl(\hat\omega_{-n}^{lin} - \omega_n\bigr)^2\Bigr)^{1/2} . \qquad\text{(OD-34)}
```

The choice, with $`\omega(\hat d)`$ the linear fit on all of $`S`$ evaluated at $`\hat d`$ clamped to the node box (the bounding rectangle in $`(y_{feed}, f)`$ of the item 6 nodes), is

```math
\omega = \begin{cases} \omega(\hat d) & \text{if } M_S \ge 5 \text{ and } E_{LOO}^{lin} < E_{LOO}^{const} - \operatorname{median}_{n \in S} u_{\omega,n},\cr \dfrac{1}{M_S}\sum_{n \in S}\omega_n \text{ (the constant, labelled)} & \text{otherwise.}\end{cases} \qquad\text{(OD-35)}
```

The plan says "a fit linear in $`(y_{feed}, f)`$", "the linear fit on all nodes" and "the median $`u_n`$". By the decision of Open questions, 4 (a): a node is usable if $`A_n`$ is not empty; the fit is unweighted ordinary least squares, affine in $`(y_{feed}, f)`$, with the intercept $`a_0`$; "all nodes" is $`S`$; a fold whose remaining nodes do not determine the affine fit (collinear in $`(y_{feed}, f)`$) gives no linear prediction, and the constant is then chosen, labelled. The margin is the median over $`S`$ of $`u_{\omega,n}`$ (Open questions, 8 (b) and 11). (OD-33) and (OD-34) are formed only when $`M_S \ge 5`$; with $`M_S = 0`$ there is no $`\omega`$ from the node set, which is reported.

## 14. Check 6c

The same estimators are applied (i) at N = 30 at every item 6 node and (ii) on `mild1` and `severe1` at the nominal node. Each compared (node, model) has its own 20-run set, its own floors (OD-16) and its own admitted cases (OD-28), from which $`\omega_{check}`$ follows by (OD-31). The plan's test is

```math
|\omega_{check} - \omega_n| \le u_{\omega,n} + u_{\omega,check} \quad\text{at every compared node,} \qquad\text{(OD-36)}
```

with $`u_{\omega,check}`$ (OD-32) for the check's own admitted cases, $`x_c`$, $`w_{sus,c}`$, $`\omega_{check}`$ in place of $`\omega_n`$, and its own floors (decision of Open questions, 8 (b)). The margin covers the first-order errors of both estimates. A compared node is one at which both $`A_n`$ and the check's admitted set are not empty; where either is empty, $`\omega_n`$ or $`\omega_{check}`$ does not exist, and the node is reported as "not compared", naming the empty set, and does not count as inconsistent. The number of compared nodes out of those planned is reported. Otherwise the inconsistency is reported; the official $`\omega`$ is not changed.

## 15. Assumptions

| | Statement | Source or reason | Checked by |
|---|---|---|---|
| OA1 | $`\lvert x(T^*) - x_{exact}\rvert \le \varphi_x`$ for $`x = r_k, \Delta N_1`$, with $`x_{exact}`$ the exact solution of the discrete equations | This document's; the construction of $`\varphi_x`$ is D016's | none; used in (OD-17), (OD-27), (OD-30), (OD-32) |
| OA2 | The floors of the larger + pulse of a lever bound the solver error of every case of that lever at that node: the smaller size, the − sign and the held runs, which have no floor runs of their own | Plan Sec. 3.6 (floor runs per node and lever) | none |
| OA3 | The reference is at cyclic steady state on the interface: $`Re_k^{ref}`$ is constant, and the response to a change in cycle $`m`$ is the pulse response shifted by $`m - 1`$ cycles | Plan Sec. 3.6 (Newton start and warm-up) | the measured $`\delta_{css}`$ per reference cycle (Open questions, 2 (a)) |
| OA4 | Linearity: around the reference trajectory the stream totals of each cycle respond linearly to the sequence of decision changes, so responses to changes in different cycles add | Plan Sec. 3.6 ("by superposition") | C2 (pulse against held); C3 (sizes, signs, levers) |
| OA5 | The pulse response is summable (the linearised cycle map is stable at the reference) | Needed for $`R_{run}`$ and $`r_\infty`$ | in part, the resolution rules (OD-18), (OD-23) |
| OA6 | From cycle 2 on, $`r_{k+1} = q\thinspace r_k`$ with one ratio $`0 < q < 1`$: one real, positive, slowest mode of the linearised cycle map dominates from cycle 2 | Needed for $`\hat q`$ over $`2 \le k \le k_{stop}`$ and for $`G`$ | none; $`\hat q`$ outside $`(0, 1)`$ gives $`G = 0`$ |
| OA7 | The exact tail beyond $`k_{stop}`$ lies between 0 and $`2G`$; with $`G = 0`$, it is zero | Plan C2 ("the whole tail") | C2, jointly with OA4 and OA8 |
| OA8 | The truncation $`T`$ of $`\bar r_\infty`$ (Sec. 9.3) is negligible: after $`k_h`$ the exact held values equal their limit | Plan Sec. 3.6 ($`r_\infty`$ as the mean over $`(k_h, K]`$) | C2, jointly with OA4 and OA7 |
| OA9 | The code is deterministic, and a cycle's computation depends only on the start state, the feed, the decisions up to that cycle and the run's fixed plant, numerical (nonlinear tolerance, time-step settings), timing and recording settings: runs that agree in all of these up to cycle $`k`$ give bitwise-identical cycles $`1, \dots, k`$. The floor runs differ from their T* runs in the nonlinear tolerance, which this allows cycles to depend on | Plan Sec. 3.6 | OM6 |
| OA10 | The feed of pressurisation (`LinearValve`) and adsorption (`VolumetricFlow`) depends on the bed-side pressure; `build_segment_stage` scales the compiled rate by `feed.v_feed / o.v_feed` | M/devices/device.jl:179–190, 208–214; src/plant/stages.jl:506 | none; used only to keep the netting in every cycle |
| OA11 | `Closed()` sets the target flow to zero; the recorded flow is a primary variable converged to the nonlinear tolerance against a scale at least the current flow, so it is zero only to solver tolerance | M/devices/device.jl:149–161, 166–169, 217–220 | none; $`O_k`$ is kept in the bounds |

## 16. Open questions

1. **$`B_1`$ in the usability rule (OD-17).** $`\Delta N_1`$ is a difference of two runs' stream forms, so by (OD-10) it differs from the difference of their inventory forms by at most $`B_1^{chg} + B_1^{ref} + 2B_{fp} + |O_1^{chg}| + |O_1^{ref}|`$, not by one run's $`B_1`$. Since the stream form is the defined quantity, $`B_1`$ is a margin, not part of the error of $`\Delta N_1`$. (a) $`B_1 = B_1^{chg} + B_1^{ref} + 2B_{fp} + |O_1^{chg}| + |O_1^{ref}|`$, the bound (OD-10) gives, with the $`O_1`$ measured from the saved per-device amounts; (b) $`B_1^{chg} + B_1^{ref}`$, consistent with C4, beta2 and plant-interface question 2 (a), but tighter than INV-6 guarantees; (c) $`B_1^{chg}`$ only, one run's bound as the plan's text reads. Recommendation: (a), the derived bound. **Decided 2026-12-16: (a).** The bound is written $`B_{\Delta N}`$ in Sec. 5, to keep it apart from INV-6's one-run $`B_1`$.
2. **Bound on the reference's departure from CSS.** (OD-15) needs $`\delta_{css} = |\Delta N_{bed,CO_2,1}^{ref}|`$. The `[css]` tolerance of the launch design applies to the Newton start on Mocca's step layout and to Mocca's own CSS measure; the reference cycles run on the interface layout after the warm-up (plan Sec. 2.3), and no listed source relates that tolerance to the interface's per-cycle inventory change. (a) Use the measured $`\delta_{css}`$ of each reference run (its inventories are saved), and report $`e_\beta`$'s bound (OD-15) and the ratio $`|\beta_1^{ref}\Delta n_{fed,1}/\Delta N_1|`$ per case beside $`r_1`$, with no criterion; (b) derive a bound from the `[css]` tolerance, which needs Mocca's CSS measure and a bound on the layout difference. Recommendation: (a). The same measured $`\delta_{css}`$ over cycles $`1, \dots, K`$ is also the check of OA3. **Decided 2026-12-16: (a).**
3. **Pairs in $`\hat q`$ (OD-20), and $`\hat q`$ without pairs.** "Over $`2 \le k \le k_{stop}`$" can mean pairs $`(r_k, r_{k+1})`$ with both inside, $`k = 2, \dots, k_{stop} - 1`$, or with $`k = 2, \dots, k_{stop}`$, which uses $`r_{k_{stop}+1}`$, a value at the floor. With $`k_{stop} \le 2`$ the first reading has no pair and $`\hat q`$ is undefined. (a) Both inside; no pair gives $`G = 0`$, labelled "no tail estimate"; (b) the second reading. Recommendation: (a): it uses no value at the floor. **Decided 2026-12-16: (a).**
4. **Usable node and the linear fit in 6b, (OD-33) to (OD-35).** The plan does not define a usable node, the fitting method of (ii), whether the fit has an intercept, the set the median $`u_n`$ is taken over, or what happens in a fold whose remaining nodes are collinear in $`(y_{feed}, f)`$. (a) A node is usable if $`A_n`$ is not empty; the fit is unweighted ordinary least squares, affine in $`(y_{feed}, f)`$; the median is over $`S`$; a fold whose remaining nodes do not determine the affine fit gives no linear prediction, and the constant is then chosen, labelled; (b) as (a), with the fit weighted by $`1/u_n^2`$. Recommendation: (a): $`u_n`$ is not a standard error, and it already enters the rule as its margin. **Decided 2026-12-16: (a).** The margin is now the median of $`u_{\omega,n}`$ (items 8 (b), 11).
5. **Margin of C4 and beta2 (OD-5).** C4 tests $`|\beta_{stream} - \beta_{inventory}| \le B_k/n_{fed}`$ and invalidates a run that fails, while (OD-4) guarantees only $`(B_k + B_{fp} + |O_k|)/n_{fed}`$. (a) Test against $`(B_k + B_{fp} + |O_k|)/n_{fed}`$, with $`O_k`$ measured from the saved per-device amounts (this changes beta2 in `docs/plans/mpc-interface-and-training-data.md` as well); (b) keep $`B_k`$ alone as a deliberately strict check, stating that it assumes $`O_k = 0`$ and can fail by rounding. Recommendation: (a): a run should not be invalidated by a difference the derivation allows. **Decided 2026-12-16: (a).**
6. **Truncation of $`\bar r_\infty`$ in $`u_c`$ and $`U_c`$.** $`u_c`$ (then OD-26; (OD-27) by decision 7 (b)) and $`U_c`$ (OD-30) carry the solver error of $`\bar r_\infty`$ only; the truncation $`T`$ (Sec. 9.3) is neglected by OA8. (a) As the plan: keep both formulas, with OA8 stated and checked jointly by C2; (b) assume the exact held values after $`k_h`$ within $`\varphi_r`$ of the limit, and carry $`2\varphi_r`$ for $`\bar r_\infty`$: $`3\varphi_r`$ in place of $`2\varphi_r`$ in both $`u_c`$ and $`U_c`$. Recommendation: (a): no result here bounds $`T`$ by $`\varphi_r`$, so (b) would add a term that looks like a bound and is not one. **Decided 2026-12-16: (a).**
7. **$`u_c`$: first order or exact.** The plan's $`u_c`$ is the first-order form (OD-26); the exact worst case under OA1 and OA2 is (OD-27). (a) Keep (OD-26), labelled first order; (b) use (OD-27) as $`u_c`$. Recommendation: (b): it is a bound, needs no further data, and differs only by the factor $`|\Delta N_1|/(|\Delta N_1| - \varphi_N)`$. **Decided 2026-12-16: (b).**
8. **Margin of $`\omega_n`$ in 6b and 6c.** $`u_n = \max_c u_c`$ (OD-29) is not a bound on the error of $`\omega_n`$ (Sec. 12.2), and the margin of 6c does not include the error of $`\omega_{check}`$. (a) Keep $`u_n`$ as the plan states, labelled a per-case summary; (b) use $`u_{\omega,n}`$ (OD-32) as the margin of $`\omega_n`$ in 6b, and $`u_{\omega,n} + u_{\omega,check}`$ in 6c. Recommendation: (b). **Decided 2026-12-16: (b).**
9. **"Spread" in C3.** The plan does not define it. (a) The range, maximum minus minimum, of $`w_{sus,c}`$ over $`A_n`$ against the range of $`\omega_n`$ over $`S`$; (b) the sample standard deviation of each. Recommendation: (a): the sets are small, and the range makes no distributional assumption. **Decided 2026-12-16: (a).**
10. **Tail term of $`U_c`$ with $`G = 0`$.** With $`G = 0`$, OA7 takes the exact tail beyond $`k_{stop}`$ to be zero, although each exact $`r_j`$ there may be up to $`2\varphi_r`$. (a) Keep $`U_c`$ as the plan states, with OA7 stated; (b) add $`\sum_{k_{stop} < j \le K} |r_j|`$ to $`U_c`$. Recommendation: (a): those values are at the floor by the definition of $`k_{stop}`$, and (b) would make $`U_c`$ grow with $`K`$. **Decided 2026-12-16: (a).**
11. **The margin of rule 6b under 8 (b).** Rule 6b compares two scalars, $`E_{LOO}^{lin}`$ and $`E_{LOO}^{const}`$, while $`u_{\omega,n}`$ is per node. (a) The median of $`u_{\omega,n}`$ over $`S`$, as Open questions 4 (a) took the median of $`u_n`$; (b) the maximum over $`S`$. The margin is a rule, not a derived bound on the change of $`E_{LOO}^{const} - E_{LOO}^{lin}`$. Recommendation: (a). **Decided 2026-12-17: (a).**
