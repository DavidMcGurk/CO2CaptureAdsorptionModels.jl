"""
    CO2CaptureAdsorptionModels

Models of fixed-bed adsorption CO2 capture processes and the experiments run on them,
built on Mocca.jl where it fits. Equations, parameters and metric definitions come from
the specs in `docs/specs/`; departures from a cited method are logged in
`docs/deviations.md`. All quantities are in SI units.
"""
module CO2CaptureAdsorptionModels

using Dates: Dates, DateTime, UTC, now
using ForwardDiff: ForwardDiff
using LinearAlgebra: BLAS, I, PosDefException, Symmetric, cholesky, diag, dot, eigen, issuccess, tr
import Optim
using SpecialFunctions: erf, erfinv
import Mocca
using NOMAD_jll: NOMAD_jll
using SHA: sha256
using StableRNGs: StableRNG
using TOML: TOML

# parameters.jl defines Departure, which start_run in runs.jl records.
include("haghpanah2013/parameters.jl")
include("runs.jl")
include("reference.jl")
include("haghpanah2013/isotherm.jl")
include("haghpanah2013/builders.jl")
include("haghpanah2013/records.jl")
include("haghpanah2013/metrics.jl")
# pai2021 after metrics.jl: its step energies take the EnergyParameters of haghpanah2013.
include("pai2021/efficiency.jl")
include("pai2021/energy.jl")
include("haghpanah2013/faces.jl")
include("haghpanah2013/extractors.jl")
include("haghpanah2013/productivity_basis.jl")
include("haghpanah2013/exit_velocity.jl")
include("haghpanah2013/front_time.jl")
include("refinement.jl")
include("plant/state.jl")
include("plant/stages.jl")
include("plant/node_feed.jl")
include("plant/model.jl")
# ledger.jl after model.jl: segment_ledger has a method on CycleModel; model.jl uses
# SegmentRecord only inside function bodies.
include("plant/ledger.jl")
include("plant/inventory.jl")
include("plant/mapping.jl")
# transforms.jl after model.jl: move_into_bounds has a method on CycleModel.
include("plant/transforms.jl")
include("plant/timing.jl")
include("plant/measurement.jl")
include("plant/feed.jl")
include("plant/uss_map.jl")
include("plant/excitation.jl")
include("plant/driver.jl")
include("plant/predict.jl")
# ukf.jl before estimator.jl: the filter of W32 is built on its core; ukf_estimator.jl after
# controller.jl, whose WorkerPool the filter holds.
include("plant/ukf.jl")
include("plant/estimator.jl")
include("plant/nomad.jl")
include("plant/controller.jl")
include("plant/ukf_estimator.jl")
include("plant/baseline.jl")
include("plant/state_io.jl")
include("gp/data.jl")
include("gp/sparse.jl")
include("gp/models.jl")
include("gp/metrics.jl")
include("gp/inputs.jl")
include("gp/evaluate.jl")

export Run, results_root, start_run, finish_run, write_output, create_output, append_output, read_output, run_rng
export ReferenceEntry, ReferenceCheck, ReferenceStatus, REFERENCE_PASS, REFERENCE_FAIL, REFERENCE_EXCLUDED
export load_reference, reference_check

# haghpanah2013 case. purity, recovery and productivity are not exported: Mocca exports
# the same names.
export IsothermParameters, ColumnParameters, LDFParameters, OperatingParameters, EnergyParameters
export Haghpanah2013Parameters, haghpanah2013_parameters, table6_operating, Departure, apply_departures
export Haghpanah2013Isotherm, haghpanah2013_isotherm, heat_of_adsorption
export ldf_model, haghpanah2013_gas, haghpanah2013_adsorbent, breakthrough_process, cycle_process
export BED, FEED_DEVICE, PRODUCT_DEVICE, EXTRACT_DEVICE
export SimulatedSteps, SimulationSteps, DeviceRecord, device_record, restrict, step_windows
export component_moles, face_flow, inlet_face_pressure, E_press, E_ads, E_bd, E_evac, E_T, kWh_per_t
export energy_penalty, css_error, css_reached
# Item 4 comparator: the efficiency and step energies of pai2021.
export Pai2021Efficiency, pai2021_efficiency, pai2021_eta, eta_pressure_max
export pai2021_E_press, pai2021_E_ads, pai2021_E_blo, pai2021_E_evac
export crossing_times, plateau, exit_velocity_ratio, profile_at, cell_centres
# Experiment X1, the observables of the error budget.
export value_at, slope_at, dimensionless_time, dimensional_time, dimensionless_temperature, dimensionless_loading
export level_crossing, breakthrough_observables, cycle_observables, d001_performance
# Experiment X1, the paper's bed-end face values and amounts (D008, D009).
export face_velocity_valve, face_velocity_feed, danckwerts_face_y, danckwerts_face_T, inlet_face_temperature
export face_concentration, paper_step_amounts, backflow_moles, outlet_moles
# Analysis X2d, the productivity basis (M5).
export adsorbent_volume, implied_CO2_per_cycle, implied_CO2_per_cycle_E3_printed, bound_pressure
export adsorption_CO2_bound, N2_solid_bound, N2_inventory_bound, recovered_CO2_bound
export break_even_temperature, break_even_summary
# Analysis X2b, the steady-state exit velocity and the Darcy group (H3).
export darcy_group, steady_pressure_profile, steady_exit_velocity, darcy_group_from_exit_velocity
export exit_velocity_summary, excluded_by_reading, rounding_corners
# Analysis X2c, the stoichiometric time of the breakthrough and the capacity basis (E1).
export capacity_basis_factor, stoichiometric_time, final_inventory_bounds, flow_ratio_bounds, interval_hull
export exit_y_envelopes, exit_flow_ratio_bands, retained_time_bounds, retained_time_interval, excess_inflow_bounds
# Plant interface (MPC study, stage 1).
export BedState, DeviceState, PlantState, check_state, get_state, set_state, initial_plant_state
export MOCCA_BOUNDS, MOLE_FRACTION_SUM_TOLERANCE, STATE_UNITS, CYCLE_STEPS, PLANT_DEVICES, step_index, device_index
export CyclePosition, CycleDecision, FeedInput, DecisionBounds, nominal_decision, nominal_feed, check_decision
export step_duration, step_grid, segment_steps, segment_stage
export CycleNumerics, CycleModel, cycle_model, advance, advance_to, IncompleteSegment
export SegmentRecord, Ledger, ledger_moles, segment_ledger, combine, cycle_outcome
export bed_inventory, mean_temperatures, balance_residual, balance_bound
export restriction_weights, bed_energy, wall_energy, restrict_state, pressure_gap
export DecisionTiming, single_decision_timing, no_decision_timing, check_timing, earliest_stop, next_decision_time
export check_closed_loop_timing, check_causal
export DelayModel, DelayCounts, delay_rounds, delay_grid_step, raw_delay, round_delay, modelled_delay, check_delay_model
export drawn_delay, measured_delay, delay_rng
export effect_time, early_effect, worst_case_counts, plan_delay
export PredictedCycle, CyclePrediction, predict_cycle
# W18: the independent state, the filter's transforms and the move into Mocca's bounds.
export independent_state, from_independent, to_unconstrained, from_unconstrained
export BoundCounts, merge_counts, move_into_bounds
export UnscentedWeights, sigma_points, unscented_predict, unscented_update
export FilterNoise, UnscentedFilter, UnscentedState, SigmaPointFailed
export NomadSettings, NomadEvaluation, NomadOutcome, nomad_search
export ControllerSettings, admissible_set, CandidateRow, merit, WorkerPool, SearchResult, BlockTiming, search_decision, CandidateRefused
export predicted_outcome, ClosedLoopPolicy, initial_closed_loop_state, end_cycle, decision_seed
export Estimator, NoCorrection, FullState, EstimatorInput, ControllerState, estimator_input, cycle_end_input, input_span, initial_estimator_state, estimate, propagate
export PlanRecord, admit_plan, latest_accepted, plan_in_force, merge_boundaries, resolve_stop
export MeasurementSet, Measurement, MeasurementSeries, signal_names, measure, measurement_series
export FeedTrajectory, constant_feed, table_feed, feed_at, hold_times, segment_feed, FeedDesign
export ar1_coefficient, ar1_noise, correlated_innovations, feed_innovations, load_schedule, load_at, load_relation
export feed_trajectory, accepted_feed_trajectory
export ExcitationPolicy, ExcitationBlock, ExcitationSchedule, EXCITATION_CLASSES, baseline_decision, class_counts
export space_filling_count, excitation_schedule, excited_decision
export CyclePolicy, NominalPolicy, PrecommittedPolicy, SingleDecision, BreakthroughRule, initial_plan, plan
export Observation, InputPiece, RecordedPoint, CycleRecord, run_cycle
export write_states, read_state
# Item 7a of the official runs: the u_ss(d) map (docs/plans/mpc-official-runs.md, Secs. 3.7, 10).
export UssMap, read_uss_map, map_lookup
export BaselinePolicy, read_uss_snapshot, uss_snapshot_text, initial_baseline_state, map_cell, level_span

# Refinement analysis of X1 (W7).
export refinement_ratios, refinement_differences, apparent_order, extrapolated_value, approximate_relative_error
export extrapolated_relative_error, gci_fine, discretisation_error, classify_sequence, near_noise_floor
export step_measure, step_measure_bounds, two_variable_error, pair_error, measured_pair_error, numerical_error_bar
export iteration_error, iteration_error_small, one_third_check
# PSE Gaussian processes: the data layer (docs/plans/pse-gaussian-processes.md, Sec. 11.1).
export GPRunEntry, GPRunInfo, GPSample, read_run_list, gp_run_info, gp_samples, thin_samples, sample_keys_csv
export validation_split, in_band, decision_states, run_orders, learning_curve_cycles
# PSE Gaussian processes: the sparse GP, the four models, metrics, selection and evaluators (Sec. 11.2).
export SEKernel, NARGPKernel, kernel_value, kernel_matrix, exact_log_marginal, exact_predict, collapsed_bound
export sparse_predict, collapsed_bound_gradient, gp_objective_gradient, GPFit, GPParameters, fit_gp, predict_gp, gp_objective, gp_unpack, gp_parameter_count
export rho_determination, normal_cdf, normal_quantile, margin, coverage, nlpd, empirical_quantile, run_resamples, run_bootstrap
export GPStandardisation, restore_gp_fit, feed_bin_edges, feed_bin, prediction_error, binned_errors, plant_group, evaluation_region, run_spread, calibration_by_run
export gp_input_matrix, gp_output, read_physics, physics_vector, forward_selection, choose_inducing_count, gp_fixed, gp_input_row
export read_state_summaries, replace_state_summaries
export gp_candidate_predictions, gp_evaluator

end
