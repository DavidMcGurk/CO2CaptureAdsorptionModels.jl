# Calibration of the chance-constraint margin ψ

Status: draft, 2027-01-02, for the user's decision (Sec. 6). No code or runs before approval. Parent plan: `docs/plans/pse-gaussian-processes.md` (questions 6, 8 and 16; Secs. 6 and 11.13). Schedule and state: `docs/plans/local/pse-gaussian-processes-state.md` (untracked).

## 1. What was seen

The single decisions impose Pu_mean − ψ·σ_Pu ≥ Pu_min with ψ = Φ⁻¹(1 − α) (`src/gp/metrics.jl:30`, applied at `src/gp/inputs.jl:235` and `experiments/gp_single_decisions.jl:792`). σ_Pu is the predictive standard deviation of the observed output, noise included (`src/gp/sparse.jl:235`, `src/gp/models.jl:560`).

The numbers below are scratch readings, not kept results. Before any use they are replaced by the kept report of Sec. 3. They come from part 1 of the kept single decisions: 1000 states from the 34 test runs; the 99 finished member runs of array 845953 at 4bf9eef, plus the retry of member 081, `results/gp_single_decisions_20270102T013920.986Z_327282b`. The scripts are `/private/tmp/claude-501/s/604113370345/scratchpad/ard/dec.py` and `.../ard/boot2.py`. A decision violates when Pu_realised < Pu_min = 0.9. Infeasible-mode decisions (6 to 9 per model at α = 0.05) count by their realised Pu, as `experiments/gp_single_decisions_report.jl:241-260` does. The intervals are 95% run-level bootstrap intervals (34 runs, 4000 resamples) of the pooled rate.

| α | M1 | M2 | M3 |
|---|---|---|---|
| 0.01 | 4.0% (1.2–7.4) | 2.8% (1.2–4.8) | 3.6% (1.3–6.5) |
| 0.05 | 6.7% (3.3–10.8) | 5.6% (3.0–9.0) | 6.9% (3.6–10.8) |
| 0.10 | 11.5% (7.6–15.9) | 6.9% (4.0–10.6) | 10.7% (6.8–15.0) |

- **At α = 0.05 and 0.10**, every interval contains α. The rates are consistent with the target.
- **At α = 0.01**, every interval lies above 1%. The margin is too small in the far tail.
- **By state stratum at α = 0.05:**
  - **Held-out feed band:** M1 9.8% (4.6–16.1) and M3 11.0% (5.7–17.6) are too high. M2 is 5.2%.
  - **Training range:** M3 is 2.8% (1.2–4.8), too cautious if anything. M1 is 3.6% and M2 6.0%.

So no single ψ per model can fix both: M1 and M3 are too loose in the band and, for M3, cautious inside the range.

## 2. Three reasons, and what each needs

1. **Heavy tails of the predictive errors.** On random test samples the fits are close to calibrated at the 0.90 level: the per-run median coverage of the central 0.90 interval is 0.900 (M1), 0.911 (M2) and 0.907 (M3), from each Pu fit's `scores.csv`. But 0.50 coverage is too high (0.58–0.63) and 0.99 coverage too low (0.96–0.97). That is a heavier-tailed error than the Gaussian predictive assumes. It explains the α = 0.01 shortfall. A single variance scale cannot match 0.50, 0.90 and 0.99 coverage at once; a ψ per α could.
2. **Selection at the decision.** At the chosen decisions inside the training range, the standardised error z = (Pu_realised − mu_Pu)/sd_Pu has mean about −0.4 and spread about 1.2. On random test samples the mean bias of M1 inside the range is about z = −0.15. This is a rough figure from `results/gp_evaluate_20261224T163620.186Z_2869842/bins.csv`. It suggests the optimiser picks decisions where the model is optimistic, which both shifts and widens the errors there. This is plausible but not yet shown: it needs a like-for-like baseline (Sec. 3).
3. **Bias in the held-out feed band.** In the band, M1's random-sample bias (about z = −0.9) is larger than at the decisions (−0.53). So this is general model bias under extrapolation, not selection. No training or validation run has band samples, so no calibration without test data can correct it per stratum.

## 3. Recommendation for PSE: diagnose and report, no change of method

Extend the part-1 report (`experiments/gp_single_decisions_report.jl`) so that the paper's numbers come from a kept run. Per model, α and state stratum, it writes:
- the violation rate with its run-level bootstrap interval;
- z at the chosen decisions: mean, spread, and the share below −ψ;
- as the baseline for the selection effect, z at each state's own recorded decision in the test run, paired by state. This needs the model's prediction at that recorded decision, which means a per-sample prediction output that does not exist yet;
- the same for decisions with the constraint active, with the tolerance stated (for example |Pu_predicted − Pu_min| < 0.1·σ_Pu);
- the count of infeasible-mode decisions.

The paper then states the result plainly:
- the margin meets its target at α = 0.05 and 0.10;
- it falls short in the far tail (α = 0.01), because the errors are heavy-tailed;
- it falls short in the held-out band for M1 and M3, because of extrapolation bias;
- M2 is the most robust of the three;
- the selection effect at the decision is a further reason to calibrate at the decision level in future work.

This costs about a day of code and tests (the per-sample baseline is the larger part), and minutes to run. It uses no test data for tuning and needs no spec or deviation. It can be done before cut/keep on Tue 5 Jan.

Kept unchanged: the gate rule fixed on 30 Dec and amended before any result, with ψ = Φ⁻¹(0.95); and the margins of ESCAPE's closed-loop GP controllers, ψ_α = Φ⁻¹(1 − α), as their plan states (`docs/plans/mpc-january-monte-carlo.md:98-100`; ESCAPE "claims no calibration", :144).

## 4. Calibration itself, after January

Neither approach below can be ready before cut/keep. Each needs a source or a project definition, and the rule, source, models and test comparison fixed in writing before its refits finish. Any calibrated result is labelled post hoc, because test results prompted it, and is reported beside the pre-registered results, never in place of them.

- **Calibrating ψ on validation samples.** Refit Pu on the 78 fitting runs (`fit_runs = "fitting"`, `score_runs = "validation"` already work, `experiments/gp_fit.jl:49-50`). Take ψ per α from the standardised errors on the 26 validation runs. Limits:
  - it addresses the heavy tails only;
  - it is expected to change little at α = 0.05, where the fits are already close to calibrated;
  - samples within a run are correlated, so with 26 runs as the independent units it can estimate α = 0.05 at most, not 0.01;
  - the inputs and inducing count were chosen by validation NLPD, so the validation set is not fully clean;
  - the 78-run refits may stop at other maxima than the kept fits. Each refit would follow its kept fit's start protocol (from scratch, or nested as the kept M3 may be).

  Source: split conformal prediction, for example Lei et al. (2018, JASA) or Angelopoulos and Bates (2023), transcribed into a short-form spec the user verifies. Cost: about 1 day of code, about a day of Myriad time (17 h for M1 Pu up to about 31 h for M2 Pu at the headline settings, from the fits' `fit_seconds` scaled to 78 runs; less with parallel starts), and the 7 h decisions array.
- **Calibrating ψ on validation decisions.** Draw decision states from the validation runs and make single decisions there with the 78-run fits over a grid of ψ. Choose ψ per α by a rule that allows for the roughly ±3-point noise of a rate measured on 26 runs: for example, the smallest ψ whose rate's upper bootstrap bound is at most α, or a monotone fit across the grid. It addresses the selection effect directly. It is a project definition; split conformal does not cover it. It changes `decision_states`, which takes test runs only (`src/gp/data.jl:287-288`), and the refusals that test list 6 checks. An array of 260 states × models × grid values costs several days in all.
- **A cheaper check first.** The nominal fit of each M1 learning-curve run trained on the 40 nominal training runs only. The 64 mismatched-plant training runs are data it never saw, and they are not test data. This gives a held-out coverage check under plant mismatch with no refit (M1 only; it needs a restore path from the run's `nominal.toml`).

If the user wants calibrated results in the extension or post-review additions (PSE 15 Jan, ESCAPE 17 Jan), the last date to start the validation-sample calibration is about Sun 10 Jan. The Myriad queue is shared with part 2 and the M4 fits.

## 5. Records

- A ψ other than Φ⁻¹(1 − α) departs from the parent plan's question 6, a project assumption. The parent plan is amended, and `docs/deviations.md` gets an entry when a calibrated ψ is first used.
- All runs are kept runs from origin/main, each naming its inputs by run ID.

## 6. Decision for the user

Approve the diagnosis and report of Sec. 3 for PSE, with the gate and ESCAPE's margins unchanged, and calibration itself moved to after January (Sec. 4). Recommended: yes. The data show the margin meets its target at α = 0.05 and 0.10, and the two shortfalls (the far tail, the held-out band) are reportable findings. A calibration before cut/keep could not fix either.
