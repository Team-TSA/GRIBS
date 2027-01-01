# Changelog

All notable changes to GRIBS are documented in this file.

## [Unreleased]

### Changed

- Records after the v0.9.0-alpha release: add `docs/G0/G0_APPROVAL_e3d0d1e_2027-01-01.txt` (G0 approved for `e3d0d1e` by the AI judge of the automated development loop); the G0 statements in `README.md` and the introduction of `RELEASE_CHECKLIST.md` now describe v0.9.0-alpha as published and as the comparison base of the next release. No code, test, golden value or version changes (documentation only; AUTO-20270101-39, ROADMAP 12).
- Energy mode tests: the expression that the melting-plateau dwell-time tests (f403, f404 in `tests/test_energy_plateau_integration.py`) compare the run against now includes the pressure work of the receding burn surface, `-mdot_burn * p / rho_s`. Only the comparison expression of the tests changes; the product code, computed results and the tolerance (0.02) do not change (AUTO-20270101-42, ROADMAP 10).
- `MODEL_LIMITATIONS.md` item 8 (H-09): states the decided tolerances of the isochoric-limit and melting-plateau dwell-time acceptance tests, the latent-heat shift at which the dwell-time difference reaches its tolerance and the conditions of the measurements; the closure residual threshold stays provisional (documentation only; AUTO-20270101-44, ROADMAP 11, 10).

## [v0.9.0-alpha] - 2027-01-01

Pre-release. The program file is `GRIBS_v0.9.0-alpha.py`, the package version in `pyproject.toml` is `0.9.0a0`, and the configuration schema is unchanged: `SCHEMA_VERSION` stays `0.5.0-alpha`. Status: alpha research software (physical validity not established; G4a not passed; G4b and G5 not complete; no case of the energy mode has been qualified with a real propellant).

### Changed

- Program version raised from 0.8.0-alpha to 0.9.0-alpha (`pyproject.toml` 0.9.0a0, `CITATION.cff` 0.9.0-alpha, date-released 2027-01-01). The program file is renamed from `GRIBS_v0.8.0-alpha.py` to `GRIBS_v0.9.0-alpha.py`; the old file name is not kept, so scripts that call it must be updated. The configuration schema is unchanged (AUTO-20270101-34, ROADMAP 12).

### Fixed

- Numerical nozzle flow with `energy_model.numerical_path_separation: true`: when `p_sep` lies just below the throat pressure and the computed `A_sep/A_t` is from 1 − 1e-6 to 1, it is now taken as 1 (`A_sep = A_t`) and the separation expressions are used instead of the attached values. Computed values change only with the option `true` and a ratio in this range; a smaller ratio, and `p_sep` at or above the throat pressure, keep the attached values and the warning. The tests use synthetic providers; the effect on a run is not evaluated (AUTO-20270101-30, ROADMAP 3, 11).
- Closed-form nozzle flow: when the separation point lies very close to the throat, the computed `A_sep/A_t` could round to 1 or less and the result fell back to the attached-flow values (regime `choked`, with a jump in thrust). It is now taken as 1 and the separation expressions are used. Values change only in this state; report 1101 measured it within a relative distance of about 4e-8 in `p_a/p0` from the boundary `sep_ratio*p_a = p*` (AUTO-20270101-23, ROADMAP 3, 9).

### Added

- `RELEASE_CHECKLIST.md`: the notes written during the v0.8.0-alpha preparation and G0 reruns are worded as the record of that release; the introduction states that the comparison base of the next release is the tag of the release before it (now `v0.8.0-alpha`) and that `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv` belongs to v0.8.0-alpha only. No checklist step or judgement condition changes (documentation only; AUTO-20270101-33, ROADMAP 12).
- Energy mode: the run warning `W_SEPARATION_POINT_SUBSONIC` of the entry below is also added (once) when rows evaluated by the closed-form nozzle flow meet its criterion (`p*` from the chamber pressure and `gamma_s` of the row). Rows evaluated by the numerical nozzle flow are not counted. Computed values, history columns, run verdict and exit code do not change; see `MODEL_LIMITATIONS.md` item 7 for the thrust differences of report 1101 (assumed inputs) and what has not been evaluated (AUTO-20270101-19, ROADMAP 3, 9, 11).
- `MODEL_LIMITATIONS.md` item 7 (H-27): add the report 1101 differences between the closed-form thrust and two comparison expressions for `sep_ratio*p_a >= p*`, and the impulse fraction of that interval in adiabatic blowdowns, with the input conditions; `README.md` Known limitations refers to it (documentation only; AUTO-20270101-24, ROADMAP 11, 9).
- Run warning `W_SEPARATION_POINT_SUBSONIC`: added once when the history has rows where the closed-form separation criterion holds and `sep_ratio*p_a >= p*` (the separation point would be subsonic, outside the range of the derivation of the separated thrust; contract 164 §11 H-27). No computed value, run verdict or exit code changes. For energy-mode runs, see the entry above (AUTO-20270101-13, ROADMAP 9, 3).
- Configuration: optional key `output.equilibrium_pressure_diagnostic` (`"off"` or `"sampled"`, default `"off"`; H-13, contract 164 §11). The `Config` field already existed; when the key is omitted, calculations and outputs are unchanged, and energy mode still rejects values other than `off` (AUTO-20261231-44, ROADMAP 4, 11).
- `MODEL_LIMITATIONS.md` items 5, 6, 8 and 15 (H-25, H-06, H-10): state the decisions on the numerical nozzle flow on a phase-transition plateau and the range passed through the CEA provider, on the source of the burn-surface inflow properties and the linear `h_s` form, and on the conditions of a target case (0 cases listed), together with the points still open (documentation only; AUTO-20261231-35, ROADMAP 11, 1, 10).
- Energy mode: the module description of `src/gribs/energy/state.py` now cites the decided upper bound M_port ≤ 0.151 for the reduction to `U_cv` (contract 164 §11 H-05) instead of calling H-05 not decided; no code changes (AUTO-20261231-35).
- `MODEL_LIMITATIONS.md` items 2 (H-05, H-11) and 3 (H-08): state the decided upper bound M_port ≤ 0.151 for the reduction to `U_cv`, the range in which the zero condensed volume approximation has measured differences, and the upstream wall erosion terms as left out of the chamber balance by a declared range of the model, together with the points still open (documentation only; AUTO-20261231-24, ROADMAP 11, 10).
- `MODEL_LIMITATIONS.md` items 2 (H-07, H-14) and 8 (H-09): state the decided steady-state agreement tolerance and the states it applies to, the two intervals outside the declared range for the missing solid storage term, and the adiabatic nozzle as a chosen model premise not confirmed for a real motor (documentation only; AUTO-20261231-19, ROADMAP 11, 10).
- `MODEL_LIMITATIONS.md` items 4, 13 (a) and 18 (b) and two test comments: references to `elements.py` by line number replaced by file and function names (documentation only; AUTO-20261231-19, ROADMAP 11).
- `MODEL_LIMITATIONS.md` items 12 (d), 13 and 18 (b) (held items H-24, H-22, H-17): state the decided policy for the undeclared transition stop, how to choose `latent_heat_check_tolerance_rel` and which atomic-mass table is used, with what remains unevaluated (documentation only; AUTO-20261231-15, ROADMAP 11, 5, 7, 8).
- Energy mode: the description strings of the atomic-mass table in the run output (and the matching README sentence and comments) now say that H, C, N, O, Al and Cl were compared with the cea 3.3.4 API values and not with the masses inside the CEA equilibrium calculation; comments on `element_tolerance` cite contract 164 §11 H-04. No key, numerical value, check or exception changes (AUTO-20261231-15).
- Energy mode: when `isothermal_compressibility_1_Pa` or `volumetric_expansion_1_K` is given, the summary's `energy_model.burn_surface_interpretation` describes the inflow `mdot_burn*u_s(T, p)`. When both are omitted the text is unchanged; no numerical value changes (AUTO-20261231-02, ROADMAP 6).
- `MODEL_LIMITATIONS.md` item 2 (H-14): the report 1035 values for the gas accumulation in the convergent section and for the heat storage in its wall (assumed inputs, computed outside the product); item 17 (b): line-number references replaced by function references (documentation only; AUTO-20261230-60, ROADMAP 11, 10).
- Tests: the stop at an undeclared phase transition met in the initial evaluation at t = 0 has the evaluation time `t = 0 s` once, with the species names and the pressure (synthetic provider, no CEA; no product code change); MODEL_LIMITATIONS item 12 (d) updated (AUTO-20261230-59, ROADMAP 5, 11).
- Energy mode: the message of the `NoRootOutsidePlateauError` stop at an undeclared phase transition now also has, for both sides of the jump, the condensed species names and the pressure in Pa (`not available` for a side that cannot be evaluated), and, when raised from the right-hand side, an event, the initial evaluation at t = 0 or the building of the output rows, the evaluation time `t` in s (from the right-hand side or an event, not necessarily an accepted step; the "no sign change of the energy residual" stop gets the time too). Exception type, exit code 4 and stop conditions are unchanged (AUTO-20261230-49, ROADMAP 5, 11).
- Energy mode: diagnostic of a supersonic exit beyond the fold at the low-pressure end `p_low` of the phase-transition plateau (report 984). For a `choked_supersonic` numerical evaluation with `p_e < p_low < p_t`, `G(p_low)` is compared with `G(p_low × exp(−kink_dlnp))`; when the latter is larger the evaluation is counted in `exit_beyond_fold_evaluations` of `energy_model.provenance` and the warning `W_ENERGY_EXIT_BEYOND_FOLD` is recorded once with the count and the first time. A test whose states cannot be recovered is counted in `exit_fold_undetermined_evaluations`. Both keys are absent when the count is 0. `p_e`, `F`, `mdot`, the regime and the conditions of `E_ENERGY_EXIT_OUT_OF_RANGE` are unchanged (AUTO-20261229-50, ROADMAP 1, 4).
- Energy mode: optional `energy_model.numerical_path_separation` (boolean; H-27). When `true`, an evaluation of the numerical nozzle flow that meets the separation condition (choked, `use_separation`, `eps > 1`, `p_e < sep_ratio × p_a`, `p_e < p_sep < p_t`, `A_sep/A_t = G*/G(p_sep)` finite, at least 1 − 1e-6 and below `eps`) has regime `separated`, `p_e = p_sep`, `v_e = u(p_sep)`, `A_eff = A_sep = G* A_t / G(p_sep)` (`A_sep = A_t` when the computed ratio is from 1 − 1e-6 to 1) and `F = eta_F mdot_total v_sep + (p_sep − p_a) A_sep`; the mass flow is unchanged and the evaluation is not counted in `W_ENERGY_SEPARATION_NOT_MODELLED`. Premises: the closure `p_sep = sep_ratio × p_a` (an empirical rule) and the wall pressure `p_w = p_a` downstream of the separation point. When omitted, the calculation, warnings and outputs are unchanged (AUTO-20261228-25, ROADMAP 3, 9).
- Energy mode: with `energy_model.numerical_path_separation` `true`, the summary's `energy_model.provenance` has `separated_evaluations`, the number of nozzle evaluations that returned the separated flow (0 when none did), counted like the `evaluations` of `W_ENERGY_SEPARATION_NOT_MODELLED` (a repeated call answered from the cache is counted). When the option is omitted or `false` the key is absent; calculations and warnings are unchanged (AUTO-20261229-09, ROADMAP 3, 9).
- Energy mode: optional `energy_model.burn_surface.solid_enthalpy.reference_pressure_Pa` (> 0). When given without `isothermal_compressibility_1_Pa` and `volumetric_expansion_1_K` (next entry), the burn-surface inflow uses the incompressible solid `h_s(p) = h_s(p_ref) + (p − p_ref)/ρ_p` (report 928 section 5), so that `mdot h_s(p) − p A_b r = mdot u_s` does not depend on the chamber pressure; the inflow differs from the previous one by `mdot (p − p_ref)/ρ_p`. When omitted, the calculation and the outputs are unchanged (AUTO-20261228-16, ROADMAP 6).
- Energy mode: optional `energy_model.burn_surface.solid_enthalpy.isothermal_compressibility_1_Pa` (κ_T ≥ 0) and `volumetric_expansion_1_K` (α_V), constants (one given alone: the other is 0; either needs `reference_pressure_Pa`). With them the burn-surface inflow is `mdot u_s(T,p)` with `T = T_grain_inf`, `u_s = h_s(T,p_ref) + (1 − α_V T) A/ρ_p − (p/ρ_p) exp(−κ_T Δp)`, `A = (1 − exp(−κ_T Δp))/κ_T` (`Δp` for κ_T = 0), `Δp = p − p_ref` (report 928 section 5); `mdot`, the volume change and the burn law are unchanged, and the work of compressing the solid and the heat leaving the solid are not included. When both are omitted, the calculation and the outputs are unchanged. `tests/test_energy_solid_compressibility.py` (new, no CEA) (AUTO-20261230-64, ROADMAP 6).
- `gribs.energy.isentrope_flow.separated_exit` (H-27): the report 932 section 5 / 936 section 5 separation expressions (`p_sep = sep_ratio × p_a`, an empirical closure; `A_sep = G* A_t / G(p_sep)`, `v_sep = u(p_sep)`, `F_sep = eta_F Cd mdot_i v_sep + (p_sep - p_a) A_sep`) on the numerical isentrope, returned when the exit is `choked_supersonic`, `eps > 1`, `p_e < p_sep < p_t` and `A_sep/A_t` is finite, at least 1 − 1e-6 and below `eps` (a computed ratio from 1 − 1e-6 to 1 is taken as 1, `A_sep = A_t`); the run calls it only when `energy_model.numerical_path_separation` is `true` (entry above); `tests/test_energy_separated_exit.py` (new, synthetic providers, no CEA) compares it with the constant-gamma formulae and with the wall pressure integral (AUTO-20261228-13, ROADMAP 3, 9).
- `gribs.energy.balance.h_s_at_pressure(h_s_ref, p, p_ref, rho_s)`: `h_s_ref + (p − p_ref)/rho_s`, used by the run when `reference_pressure_Pa` is given without κ_T and α_V; raises `ValueError` for a non-finite argument or for `p_ref` or `rho_s` not above 0 (AUTO-20261228-16, ROADMAP 6).
- `gribs.energy.balance.u_s_compressible(h_s_ref, T, p, p_ref, rho_ref, kappa_T, alpha_V)`: the `u_s(T, p)` of the κ_T / α_V entry above; raises `ValueError` for a non-finite argument, for `T`, `p_ref` or `rho_ref` not above 0, or for `kappa_T` below 0 (AUTO-20261230-64, ROADMAP 6).
- `gribs.energy.isentrope_flow.exit_beyond_fold(exp, p_t=..., p_e=..., kink_dlnp=...)` and its result class `FoldCheck` (`classification` `"beyond_fold"`, `"none"` or `"undetermined"`): the test behind the `W_ENERGY_EXIT_BEYOND_FOLD` entry above (AUTO-20261229-50, ROADMAP 1, 4).

### Tests

- `tests/test_energy_separated_exit_throat_limit.py` (new, synthetic providers, no CEA): `separated_exit` with `p_sep` next to, at and above the throat pressure `p_t` (a value is returned below `p_t` only; the thrust changes by a step at `p_t`), below a corner throat for three `d_relative` values (no value where `G*/G(p_sep)` is below 1 − 1e-6), and with `G*` of a copied throat changed (taken as 1 within the slack; no value below it, for a non-finite ratio or for a ratio of `eps` or more); the effect on a run is not evaluated (AUTO-20270101-27, -30, ROADMAP 3, 11).
- `tests/test_separation_point_condition.py`: adds checks that energy mode counts only closed-form rows for `W_SEPARATION_POINT_SUBSONIC` and that the warning leaves the run verdict and exit code unchanged, and that the closed-form nozzle flow stays `separated` when the separation point is next to the throat, including states where the computed `eps_sep` is 1 or below (assumed inputs; AUTO-20270101-19, -23, ROADMAP 3, 9).
- `tests/test_energy_numerical_separation.py` (no CEA): `energy_model.numerical_path_separation` written in a JSON file and read by `load_json_configuration` appears as given in the summary's `energy_model.settings` (absent when omitted; 2 ms `reference_constant` run); with `unchoked_policy = "stop"`, records that a separated initial state raises `ValueError` ("Initial state is not choked", also with the option omitted) and that a run starting choked ends the blowdown with `choking-loss` (assumed inputs); behaviour unchanged (AUTO-20261229-17, ROADMAP 3, 9).
- `tests/test_energy_solid_reference_pressure.py` (no CEA): a 2 ms `run_model_energy` run from a loaded configuration with `reference_pressure_Pa` below (1e4 Pa) and above (5e7 Pa) the chamber pressure, against the run without the key: the sign of the chamber energy and temperature differences is that of `p − p_ref`, and at every solution node the accumulated burn-surface inflow is `(h_s(p_ref) − p_ref/ρ_p)` times the generated mass (rel 1e-12) (AUTO-20261228-20, ROADMAP 6).
- `MODEL_LIMITATIONS.md` item 18 (a): one sentence stating that the `h(T_ref)` of the `reference_constant` provider stays the pressure-independent `h_s(T_grain_inf)` when `reference_pressure_Pa` is given (AUTO-20261228-20, ROADMAP 11, 6).
- `tests/test_separation_momentum_balance.py` (new, no CEA): the closed form's thrust with `use_separation` true minus false equals the integral of (p_a - p) dA from A_sep to A_e, computed in the test from the isentropic relations (p_0 = 5 MPa, p_a = 2 MPa, eps = 1.7, gamma 1.4, sep_ratio 0.4), at eta_F = Cd = 1, and with the additional term (1 - eta_F Cd) mdot_i (v_e - v_sep) at eta_F 0.95, Cd 0.98 (rel 1e-9); premises: quasi-one-dimensional flow, wall pressure p_a downstream of separation; the value of sep_ratio is not checked (reports 383 and 932); behaviour unchanged (AUTO-20261228-08, ROADMAP 9, 3).
- `tests/test_energy_h23_inflow_hs_pressure.py`: records with real CEA (skipped without the `cea` package) the report 924 (run r1042; contract 164 §11 H-23) reactant mixture h of the `energy_g5` composition at 293.0 and 298.15 K, equal at pressure arguments of 1e5, 1e6, 5e6 and 1e7 Pa (entropy differs with the argument); which pressure's value h_s should be is not decided; behaviour unchanged (AUTO-20261227-02, ROADMAP 6).
- `tests/test_h25_cea_plateau_start.py`: adds the report 882 (run r1007) kink row w_Al 0.076 with real CEA (skipped without the `cea` package) to the chamber-above-plateau table, same setup as the 0.068/0.072 rows (k = 1.5, p_c = 1 MPa, eps = 4, `hp_on_plateau=False`): throat_class `kink_at_plateau_entry` (throat_position edge_kink), exit_class `choked_supersonic`, p_t 564894.975061 Pa (rel 1e-6, and equal to p_high at rel 1e-6); behaviour unchanged.
- `tests/test_h25_cea_plateau_start.py`: adds the two report 882 (run r1007) single-phase throat rows with real CEA (skipped without the `cea` package), same setup as the 0.068/0.072 rows (k = 1.5, p_c = 1 MPa, eps = 4, `hp_on_plateau=False`): w_Al 0.060 gives throat_class `single_phase_low`, p_t 552121.631853 Pa; w_Al 0.080 gives throat_class `single_phase_high`, p_t 560095.604531 Pa; both exit_class `choked_supersonic` (p_t rel 1e-6); behaviour unchanged.
- `tests/test_h25_cea_plateau_start.py`: adds two report 882 (run r1007) rows with real CEA (skipped without the `cea` package) where the HP chamber state is above the plateau (T > T_m, `recover_state` on_plateau false) and the plateau is entered during the expansion; g5-derived composition, k = 1.5, p_c = 1 MPa, eps = 4, helper argument `hp_on_plateau=False`: w_Al 0.068 gives throat_class `inside_plateau` (throat_position `on_plateau`, p_low < p_t < p_high), p_t 619407.491358 Pa; w_Al 0.072 gives throat_class `kink_at_plateau_entry` (throat_position `edge_kink`, p_t = p_high), p_t 594615.452603 Pa; both exit_class `choked_supersonic` (p_t rel 1e-6); behaviour unchanged.
- `tests/test_h25_cea_plateau_start.py`: records with real CEA (skipped without the `cea` package) two HP states on the AL2O3 T_m plateau (p_c = 1 MPa, w_Al 0.200 / k 1.7228249892 and w_Al 0.080 / k 1.78417198294, phi_recover 0.95) passed through the product numerical path at eps = 4: throat_class `single_phase_low`, exit_class `choked_supersonic`, p_t < p_low (throat_position `outside_plateau`), p_t 574879.6402 and 556195.8109 Pa, T_t 2214.292786 and 2152.177174 K (rel 1e-5), ln(p_c/p_low) 0.1695 and 0.1510; and the CEA rocket throat row at the first state (P 574887.0727 Pa, T 2214.295884 K, Mach 0.9999868499; product p_t / rocket P - 1 = -1.293e-5) (report 877, run r1003, contract 164 section 11 H-25); behaviour unchanged.
- `tests/test_h25_cea_plateau_start.py`: adds three more report 877 section 5 (Q2) rows with real CEA (skipped without the `cea` package), same product numerical path, `p_c` and `eps` now arguments of the helper: w_Al 0.200 phi 0.95 at eps = 10 (p_t 574879.6414 Pa, T_t 2214.292786 K, p_e 16405.73101 Pa; |p_t / CEA rocket P - 1| <= 1.463e-5), w_Al 0.080 phi 0.95 at p_c = 3 MPa, eps = 4 (p_t 1665199.717 Pa, T_t 2144.875348 K, p_e 114073.5369 Pa) and w_Al 0.200 phi 0.95 at p_c = 7 MPa, eps = 4 (p_t 4086031.773 Pa, T_t 2256.507906 K, p_e 371637.1591 Pa); all three: throat_class `single_phase_low`, throat_position `outside_plateau`, exit_class `choked_supersonic` (p_t rel 1e-6, T_t - T_m abs 2e-3 K); behaviour unchanged.
- `tests/test_energy_h25_exit_out_of_range_w064.py`: records with real CEA (skipped without the `cea` package) that the numerical path raises `ExitOutOfRangeError` (`E_ENERGY_EXIT_OUT_OF_RANGE`, G stops decreasing at p = 569099.2907921495 Pa, rel 1e-6) for the g5-derived composition with w_Al 0.064, p_c = 1 MPa, k = 1.5, eps = 4, A_t = 1e-3 m^2, and that w_Al 0.068 goes through with throat_class `inside_plateau` (report 369, run r617, contract 164 section 11 H-25); behaviour unchanged.
- `tests/test_energy_h03_golden_g5_no_transitions.py`: records by reading the JSON only (no CEA, no skip) that `cases/golden/g5_high_condensed_ap_al.json` has no transitions key, and that its reactants are NH4CLO4(I)/AL(cr)/C4H6,butadiene at 68.0/18.0/14.0 wt% (report 816 section Q2, run r959); behaviour unchanged.
- `tests/test_energy_h03_tm_not_passed_to_provider.py`: records with `ast` (no CEA needed, no skip) that the `CEATPProvider(...)` call in `wiring.py` has the 10 keywords `products_from_reactants` ... `cache` and none of `T_m`/`transition`/`latent`, and that `CEATPProvider.__init__` has no such argument (report 816 section 5 Q1, run r959); behaviour unchanged.

### Documentation

- `README.md` Known limitations: add an entry for the warning `W_SEPARATION_POINT_SUBSONIC` (when it is added, that no computed value, run verdict or exit code changes, that the effect on the thrust has not been evaluated, and how energy-mode runs are treated), with a reference to `MODEL_LIMITATIONS.md` item 7 (documentation only; AUTO-20270101-17, ROADMAP 11, 9).
- `MODEL_LIMITATIONS.md` item 7 (H-27): describe the warning `W_SEPARATION_POINT_SUBSONIC` for rows outside `r × p_a < p*`, and add the report 1092 values (assumed inputs) on what the conservation laws give for the closure `pressure_ratio` (documentation only; AUTO-20270101-14, ROADMAP 11, 9).
- `MODEL_LIMITATIONS.md` items 7 and 11: state the premises of the closed-form separated thrust (the closure `p_s = r × p_a`, a wall pressure of p_a downstream of the separation point, no check of `r × p_a < p*`) and the change of thrust when the premises are varied, with assumed-input values of report 1089 (documentation only; AUTO-20270101-06, ROADMAP 11, 9).
- `MODEL_LIMITATIONS.md` legacy equilibrium-pressure diagnostic entry (H-13): state that the setting is recorded in `resolved_configuration` (and in `original_configuration` when the input writes the key) with no field for it in `results`, and that the p_eq values are in the time history and the figure drawn from it, not in `summary.json` or the CSV (documentation only; AUTO-20270101-03, ROADMAP 11).
- `MODEL_LIMITATIONS.md` items 3, 9, 12 and 15 and the legacy equilibrium-pressure diagnostic entry (H-03, H-13, H-25): states the decided range of the numerical nozzle flow and the case that raises no exception, the key `output.equilibrium_pressure_diagnostic`, and that no check was found that compares the declared T_m with the CEA phase-switch temperature, with what has not been evaluated (documentation only; AUTO-20261231-45, ROADMAP 11, 4, 10).
- `MODEL_LIMITATIONS.md` items 1, 5 and 16 (d)(iv) (H-20, H-19): states the decision that the energy mode provider path (a new `EqSolution` per state) is the reference and that the legacy pressure-grid table follows the H-21 decision, with the CEA-internal mechanism not identified; and that the CEA-path runs through T_m are records of returned values, not an independent comparison, with the open items (documentation only; AUTO-20261231-39, ROADMAP 11, 8, 10).
- `MODEL_LIMITATIONS.md` item 3 (H-03): states that in the measured range the CEA TP equilibrium at exactly T = T_m returns only AL2O3(a), that the declared T_m is not passed to CEA and is to be declared with the value of the thermo.lib interval end, and that the effect of a run with a different value has not been evaluated (documentation only; AUTO-20261231-39, ROADMAP 11, 10).
- `MODEL_LIMITATIONS.md` items 12 (f) and 18 (a) (H-23): states the decision on the pressure of `h_s` in the burn surface inflow (behaviour without `reference_pressure_Pa` unchanged; p_ref given when the reference pressure of `h_s` is known; kappa_T and alpha_V optional; the contract sets no value), the values under assumed inputs, the review condition and what is not evaluated (documentation only; AUTO-20261231-31, ROADMAP 11, 6).
- `MODEL_LIMITATIONS.md` item 16 (c) (H-21): states the decision to keep the reuse of one `EqSolution` in the legacy pressure-grid table and the golden values unchanged, with the review conditions, and aligns the description of which golden cases have a condensed phase with report 198 §4 (documentation only; AUTO-20261231-31, ROADMAP 11, 8).
- `MODEL_LIMITATIONS.md` item 14 (H-26): states the decision on the difference between the closed form and the numerical path (at the measured single-phase states it goes with representing the change of γ_s by one γ; the difference at the states crossing T_m is not split by cause; the closed form is unchanged); item 19 refers to it (documentation only; AUTO-20261231-27, ROADMAP 11, 2).
- `MODEL_LIMITATIONS.md` item 11 (H-27): states the decision on `energy_model.numerical_path_separation` (omitted or `false` behaviour and default unchanged, `true` optional), the total-impulse differences with their run conditions and the unevaluated `sep_ratio × p_a` closure; items 12 (e) and 17 refer to it (documentation only; AUTO-20261231-27, ROADMAP 11, 3).
- `MODEL_LIMITATIONS.md` item 2: states that the burn-surface form `mdot_burn·h_s − p·A_b·r` applies when `isothermal_compressibility_1_Pa` and `volumetric_expansion_1_K` are both omitted and that the inflow is `mdot_burn·u_s(T, p)` when either is given; item 18 (a): states that the report 1043 runs at 3.09 and 6.27 MPa change both the throat radius and the initial pressure (documentation only; AUTO-20261231-05, ROADMAP 11, 6).
- `MODEL_LIMITATIONS.md` item 18 (a) (H-23): describes the optional `isothermal_compressibility_1_Pa` and `volumetric_expansion_1_K` (report 1042), the `mdot u_s(T,p)` inflow, the measured effect on a run with assumed inputs (report 1043) and what is not evaluated; items 6 and 12 (f) state the pressure term and the use of `rho_p` with these fields; `balance.py` line numbers in items 12 (f) and 18 (a) are replaced with function names (documentation only; AUTO-20261231-03, ROADMAP 11, 6).
- Energy mode: when the undeclared phase transition stop (`NoRootOutsidePlateauError`) is met at the initial state (t = 0) or while the output rows are built (`closure_history`, the history table of the post-processing), the message now ends with `; evaluation time t = <t> s`, as it already did for the right-hand side and the events; exception type, stop condition, exit code, computed values and output files are unchanged. `MODEL_LIMITATIONS.md` items 12, 13, 15, 17 and 18: states this and replaces drifted line-number references to `recovery.py` and `energy_integrator.py` with function names (AUTO-20261230-53, ROADMAP item 5, 11).
- `MODEL_LIMITATIONS.md` item 3: adds, after the statement that the effect of frozen flow on the golden g5, g6 and g8 row temperatures has not been evaluated, a reference to the report 1027 frozen and equilibrium nozzle flow differences in the H-14 part of item 2, which were computed for another set of states; the effect on the row values remains not evaluated; text only, product code and numerical results unchanged (AUTO-20261230-50, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 2: adds, to the H-14 part, the differences between frozen-composition and equilibrium nozzle flow of report 1027 (run r1111), computed with CEA values outside the product for assumed inputs, with the definition of the differences and what has not been evaluated; text only, product code and numerical results unchanged (AUTO-20261230-46, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` items 2 and 3: adds the particle velocity and temperature lag values of report 1023 (run r1109), computed outside the product for assumed inputs, with which of them an independent solver compared; turns the other particle-lag statements into references to that part, and separates the definition of p_w from the H-11 input values by a semicolon; text only, product code and numerical results unchanged (AUTO-20261230-41, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 2 (H-11, H-14): adds the report 1014 (run r1102) facts on wall erosion upstream of the throat put into the balance of a 0-D chamber, and the report 1017 (run r1104) facts on a 1-D nozzle flow with wall heat loss and friction, both computed outside the product for assumed inputs; limits the earlier "not evaluated" statement accordingly and keeps H-11 and H-14 open; text only, product code and numerical results unchanged (AUTO-20261230-36, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 2 (H-11): defines the symbols of the wall recession expression v_w = v_ref (p/p_w)^m, including the reference pressure p_w = 5.0e6 Pa, an assumed value fixed before the run r1102 calculation; text only, product code and numerical results unchanged (AUTO-20261230-38, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 2 (H-07): adds the report 1010 (run r1100) facts on 1-D heat conduction in the solid coupled to a 0-D chamber, computed outside the product (assumed α and c·ΔT/h; storage-term and finite-web differences; premises), limits the earlier "not evaluated" statements accordingly, keeps H-07 open, and states that the 0.5 times in the H-05 text refers to the value at the start of the blowdown; text only, product code and numerical results unchanged (AUTO-20261230-25, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 2 (H-05): adds the report 1007 (run r1098) facts on an unsteady 1-D port flow compared, outside the product, with a 0-D chamber of the same volume (ignition and blowdown differences, premises, what is not decided), and states that the sentence on the unsolved unsteady equations refers to the report 1001 calculation; values are conditional on the golden test inputs; text only, product code and numerical results unchanged (AUTO-20261230-22, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 3 (H-08): replaces the two statements that the effect of neglecting the condensed volume is not evaluated with the report 1004 (run r1096) comparison, made outside the product, of the V0 convention with a version that counts the condensed volume (three compositions, 1 to 20 MPa, assumed `rho_c`; chamber, nozzle and quasi-steady differences) and what remains not evaluated; text only, product code and numerical results unchanged (AUTO-20261230-19, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 2 (H-05): adds the report 1001 (run r1094) facts on a quasi-steady 1-D port flow solved outside the product for golden g1 to g8 and `energy_g5_t010` (premises, aft-end M and head-to-aft pressure ratio, differences from the 0-D quasi-steady solution, an estimate of the unsteady term); values are conditional on the golden test inputs; text only, product code and numerical results unchanged (AUTO-20261230-16, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 8 (H-09): adds the report 997 (run r1092) facts on wall heat (Q <= 0) applied to an energy-mode chamber on the plateau and its differences from an independent root that uses no γ, with the shared assumptions and the unmeasured cases, and states the report 994 conditions separately for the plateau-chamber states (w_Al 0.080) and the wall-heat and erosive-burning states (golden g5, w_Al 0.18); values are conditional on assumed inputs; text only, behaviour unchanged (AUTO-20261230-12, ROADMAP item 11, 10, 1).
- `MODEL_LIMITATIONS.md` item 8 (H-09): replaces the statement that the steady-state agreement with the chamber on the plateau, with wall heat or with erosive burning has not been measured with the report 994 (run r1090) facts (energy-mode chamber on the plateau in two states; wall heat and erosive burning at states off the plateau) and states what remains unmeasured; values are conditional on assumed inputs; text only, behaviour unchanged (AUTO-20261230-09, ROADMAP item 11, 10).
- `MODEL_LIMITATIONS.md` item 16: adds the report 991 (run r1088) facts on the candidates for a discontinuous steady flow near p_low (four w_Al 0.068 states, expansion ratio 4; not a single solution), the exit-value differences from the continuation of the product (p_e and F), the run warning counts, and the physics not treated; values are conditional on assumed inputs, the effect on run results has not been evaluated; text only, behaviour unchanged (AUTO-20261230-06, ROADMAP item 11, 1, 4).
- `MODEL_LIMITATIONS.md` items 8 and 16: adds the report 984 (run r1083) facts on the states that return a value or raise `ExitOutOfRangeError` depending on the evaluation history (the G = ρu minimum at p_low for w_Al 0.068, none for 0.072, and the dependence on `n_grid`), replaces the statement in item 8 that the cause was not investigated, records the report 987 warning and provenance keys in item 16, and removes a duplicated "(report 978)" citation in item 8; values are conditional on assumed inputs (compositions changed from the golden g5 one), the effect on run results has not been evaluated; text only, behaviour unchanged (AUTO-20261230-01, ROADMAP item 11, 1, 4, 10).
- `MODEL_LIMITATIONS.md` items 3 and 4 (held items H-01, H-02, H-04): state the values set for `phase_fraction_tolerance`, `plateau_edge_tolerance` and `element_tolerance` (1e-6 each, config inputs with no default) with their conditions, replacing the statements that they were not decided; text only, behaviour unchanged (AUTO-20261231-11, ROADMAP 11, 10).
- `MODEL_LIMITATIONS.md` item 8 (held item H-09): adds the report 981 facts at eight fixed-burn-depth states (w_Al 0.068 and 0.072, expansion ratio 4) with the throat on the plateau and the chamber off it, including the difference between returning a value and raising `ExitOutOfRangeError` with the evaluation history (cause not investigated), and narrows the statement of what was not measured; the tolerances remain undecided; text only, behaviour unchanged (AUTO-20261229-46, ROADMAP 11, 10).
- `MODEL_LIMITATIONS.md` item 8 (held item H-09): replaces the statement that steady-state agreement with a condensed phase or using CEA was not measured with the report 978 facts at three fixed-burn-depth points of an `energy_g5` input (pressure and temperature differences between the energy mode and the legacy quasi-steady solution, the two solid enthalpies they correspond to, and what was not measured); the tolerances remain undecided; text only, behaviour unchanged (Report 978, AUTO-20261229-43, ROADMAP 11, 10).
- `MODEL_LIMITATIONS.md` item 8 (held item H-09): adds the report 975 facts on the steady-state pressure difference at fixed burn depth (`reference_constant`) and on the melt fraction φ difference in one synthetic condensed-phase setup, with their conditions and what was not measured; the tolerances remain undecided; text only, behaviour unchanged (AUTO-20261229-40, ROADMAP 11, 10).
- `MODEL_LIMITATIONS.md` items 15 (H-25 remainder (1)) and 11 (H-27): adds the report 969 (run r1075) facts on the thin-web `energy_g5` run at expansion ratio 4 with p_a and `pressure_range.minimum_Pa` at 5000 Pa: the T_m plateau was passed during blowdown down to ambient pressure, and the differences in impulse and in the plateau rows with `energy_model.numerical_path_separation` omitted or `true` (assumed inputs, tool driver, not `run_simulation`, no independent reference, effect not evaluated); text only, behaviour unchanged (AUTO-20261229-36, ROADMAP item 11, 1, 3, 10).
- `MODEL_LIMITATIONS.md` items 15 (H-25 remainder (1)) and 11 (H-27): adds the report 965 (run r1073) facts on the thin-web `energy_g5` runs at expansion ratios 4 and 10 to burnout and the end of blowdown, and the expansion ratio 4 difference in impulse and negative-thrust rows with `energy_model.numerical_path_separation` omitted or `true` (assumed inputs, tool driver, not `run_simulation`, no independent reference); replaces the statement that only expansion ratio 1.0 was run to the end, states the web of the report 961 runs (5.0e-5 m) and limits the report 953 not-evaluated wording to that report; text only, behaviour unchanged (AUTO-20261229-31, ROADMAP item 11, 1, 3, 10).
- `MODEL_LIMITATIONS.md` item 15 (H-25 remainder (1)): adds the report 960 (run r1070) and report 961 (run r1071) facts on the thin-web `energy_g5` runs to burnout and the end of blowdown (assumed inputs, expansion ratio 1.0, tool driver, not `run_simulation`): with p_a = 101325 Pa the runs ended above T_m with the closed form in every row; with p_a and `pressure_range.minimum_Pa` at 5000 Pa or 10000 Pa the T_m plateau was entered and left on the numerical path; states that the report 919 run with the 9e-3 m web was not taken to burnout; text only, behaviour unchanged (AUTO-20261229-23, ROADMAP item 11, 1, 10).
- `MODEL_LIMITATIONS.md` item 15: replaces the `isentrope_flow.py` line number citations with references by function name and condition: the `_polish_maximum` description (the function, its range condition, its `d(a) d(b) < 0` return, its take-or-fall-back return, its `except` clause, and `_root_ratio`), and, in the same paragraph, the `_supersonic_pressure` `not_found` raise, the `find_throat` kink return and grid loop, the `exit_state` mass flow returns, the `exit_state` → `_subsonic_pressure` → `_root_ratio` path and `Expansion._G`; line numbers of other files are unchanged; text only, measured values and behaviour unchanged (AUTO-20261229-18, ROADMAP item 11).
- `MODEL_LIMITATIONS.md` item 11 (H-27): replaces the statement that a CEA run with `energy_model.numerical_path_separation` is not measured with the report 953 (run r1063) values (assumed inputs; p_a 258268 Pa and 283504 Pa, `sep_ratio` 0.4, end time 0.00103 s): ratios of the change of F at the numerical-to-closed switch +0.00405 and +0.0335 (option omitted), −0.00422 and −0.00427 (`true`), the larger absolute change with the option at 258268 Pa (0.1210 N against 0.1151 N), the range not evaluated, and the `energy_model.provenance.separated_evaluations` key; text only, behaviour unchanged (AUTO-20261229-11, ROADMAP item 11, 3, 9).
- `MODEL_LIMITATIONS.md` item 11 (H-27): describes the optional `energy_model.numerical_path_separation` (omitted or `false`: the numerical flow computes no separation and records `W_ENERGY_SEPARATION_NOT_MODELLED`; `true`: `p_sep = sep_ratio × p_a`, `A_sep = G*·A_t / G(p_sep)`, `v_sep = u(p_sep)`, wall pressure p_a downstream of separation), states that the closed-form minus numerical difference remains (report 936 ratios, assumed inputs) and that a CEA run with the option is not measured; limits the no-separation wording in items 11, 12 (e) and 17 (a) to the option omitted or to the time of the measurement; item 18 (a) punctuation fix; text only, behaviour unchanged (AUTO-20261228-27, ROADMAP item 11, 3, 9).
- `MODEL_LIMITATIONS.md` item 18 (a) (H-23): adds the report 944 facts (run r1055; contract 164 §11 H-23; assumed inputs): `energy_g5` runs with `reference_pressure_Pa` = 1e5 Pa reproduce the report 924 differences (relative difference at most 1.50e-8), and Δp_c and ΔT_c at 1.0e-2 s for chamber pressures of about 0.95, 3.08 and 6.27 MPa (throat radius and initial pressure both changed for the latter two); removes "higher pressures" from the not-evaluated list; text only, behaviour unchanged (AUTO-20261228-22, ROADMAP item 11, 6).
- `MODEL_LIMITATIONS.md` item 18 (a) (H-23): describes the optional `reference_pressure_Pa` (formula `h_s(p) = h_s(p_ref) + (p − p_ref)/rho_p`, behaviour when omitted, p_ref given by the user, compression and thermal expansion not included); item 6 updates the sentence on the uses of `rho_p`, items 6 and 12 (f) limit the no-pressure wording to the omitted case, and the `energy_integrator.py` call line is updated to 129; text only, behaviour unchanged (AUTO-20261228-17, ROADMAP item 11, 6).
- `MODEL_LIMITATIONS.md` item 11 (H-27): adds the report 936 facts (run r1050; contract 164 §11 H-27; assumed inputs, `sep_ratio` 0.4, eta_F = Cd = 1): the split of the closed-form minus numerical thrust jump into a separation term and the remaining difference at two states, with the run still computing no separation, and states the jump as the sum of the two; item 17 (H-24) updates the `recover` line numbers of `energy_integrator.py` to 87, 90 and 87-93; text only, behaviour unchanged (AUTO-20261228-14, ROADMAP item 11, 3).
- `MODEL_LIMITATIONS.md` item 11 (H-27): adds the report 932 facts (run r1047; contract 164 §11 H-27; ideal-gas inputs, `sep_ratio` 0.4 only): the closed form agrees with a quasi-one-dimensional momentum balance with wall pressure p_a downstream of separation, `p_sep = sep_ratio × p_a` is an empirical closure (its basis and the wall pressure premise not checked), and thrust is continuous at the switching point while dF/dp_a differs between the sides; item 12 (f) and the docstring of `tests/test_energy_h23_inflow_hs_pressure.py` update the `energy_integrator.py` line numbers to 115 and 127; text only, behaviour unchanged (AUTO-20261228-10, ROADMAP item 11, 9, 3).
- `MODEL_LIMITATIONS.md` item 18 (a) (H-23): adds the report 928 facts (run r1045; contract 164 §11 H-23): the total energy balance residual of the two inflow expressions for an incompressible solid, D = −493.9 to 14.14 J/kg on an assumed compression / thermal expansion grid, and the inputs of `u_s` with no settings field (p_ref; with compression and expansion p_ref, kappa_T, alpha_V); assumed inputs, not through the product integrator or CEA, effect on a run not evaluated, which pressure to take not decided; limits the report 924 "not evaluated" wording on compression and expansion to the run output; corrects the `burn_surface_term` call line to `energy_integrator.py:127` and separates the no-CEA tests from the CEA test in the same file; text only, behaviour unchanged (AUTO-20261228-06, ROADMAP item 11, 6).
- `MODEL_LIMITATIONS.md` item 18 (a) (H-23): adds the report 924 facts (run r1042; contract 164 §11 H-23): the CEA 3.3.4 reactant h is unchanged over the pressure arguments 1e5 to 1e7 Pa (taken as bar); with `h_s` taken as the 1e5 Pa value and the inflow `mdot × u_s`, `energy_g5` (assumed properties) at 2.0e-2 s changes by p_c +37.945 Pa, T_c +0.09755 K and thrust +0.0013086 N; p_c about 0.94 to 1.40 MPa only, which pressure to take is not decided; the earlier "Not checked" sentence is limited to the older test; text only, behaviour unchanged (AUTO-20261228-02, ROADMAP item 11, 6).
- `MODEL_LIMITATIONS.md` item 15 (H-25 remainder (1)): adds the report 919 facts (run r1037; contract 164 §11 H-25; tests in `tests/test_h25_cea_run_entry.py`, report 920): `energy_g5` (golden g5 composition, ε 1.0) through `run_simulation` with the CEA provider to 2e-2 s gives 92 rows, all closed form, `throat_class` null, 0 plateau rows, not run to burnout; on the ε grid (1.0, 10, 20, 40, 70, 100) the smallest ε with the numerical path is 10, ε 10 to 70 give throat `single_phase_high` (`outside_plateau`); ε 100 raises `StateRecoveryError` (`not_found`, grid ends at p_floor 2000 Pa, area ratio reached 77.28); text only, behaviour unchanged (AUTO-20261221-16, ROADMAP item 11, 1, 10).
- `MODEL_LIMITATIONS.md` item 15 (ROADMAP item 4): merges the report 847 sentence and the report 913 sentence, which stated the same numbers (262 / 606, 393 / 948, +131 steps, +342 rhs calls) twice, into one place; sources, conditions (synthetic provider, case b, LSODA; baseline column read from the report 556 record, not a new run of 1b36fda) and numbers unchanged; the window difference (k = 3) is not added; text only, behaviour unchanged (AUTO-20261221-12, ROADMAP item 11, 4).
- `MODEL_LIMITATIONS.md` item 15 (ROADMAP item 4): adds the report 913 facts (run r1033; contract 164 §11 H-25; synthetic provider, case b, LSODA): the 262 steps / 606 rhs calls recorded for commit 1b36fda are the same integers as the current tree with the closed form at all times; the default run gives 393 / 948; the increases +131 and +342 all lie in the difference between using and not using the numerical path within the same tree; the baseline column is a reading of the report 556 record; rejected steps not obtained; text only, behaviour unchanged (AUTO-20261221-10, ROADMAP item 11, 4).
- `MODEL_LIMITATIONS.md` item 15 (H-25 remainder (1)): adds the report 909 facts (contract 164 §11 H-25): the w_Al 0.076 run through the CEA provider at the run entry to 5e-3 s has 108 rows, all `kink_at_plateau_entry` (`edge_kink`), no `on_plateau` row, times after 5e-3 s not measured; the `energy_g5` test input (assumed properties) run to 1e-2 s takes the closed-form path in every row and `throat_class` is null; text only, behaviour unchanged (AUTO-20261221-06, ROADMAP item 1, 10).
- `MODEL_LIMITATIONS.md` item 15 (H-25 remainder (1)): adds the report 900 facts (contract 164 section 11 H-25; `run_simulation` with the CEA provider run to 2e-3 s and 5e-3 s; assumed inputs): w_Al 0.068 stays `on_plateau`, w_Al 0.076 stays `edge_kink` to 2e-3 s, and w_Al 0.072 changes from `edge_kink` to `on_plateau` at t ≈ 4.89e-4 s (row 17) and stays `on_plateau` to 5e-3 s; the numerical path is called 4.80 to 5.17 times per row at 0.42 to 0.55 s per call; times after 5e-3 s not measured; text only, behaviour unchanged (AUTO-20261220-45, ROADMAP 11, 1, 4).
- `MODEL_LIMITATIONS.md` item 15: adds the report 895 facts (contract 164 §11 H-25): in the 0.002 s runs of `energy_g5` and `energy_g5_tr` the numerical path was called 0 times (all nozzle evaluations closed form), so no difference between its exit temperature and the 500 K lower end of the T_lo ladder was obtained; the eps 100 states (p_c 0.5, 5, 20 MPa, p_a 101325 Pa) passed through `run_simulation` raise the numerical path `not_found` as `StateRecoveryError`, with no switch to the closed form; no code change (AUTO-20261220-39, ROADMAP 11, 4).
- `MODEL_LIMITATIONS.md` item 15 (H-25 remainder (1)): adds the report 890 facts (run r1013; contract 164 section 11 H-25; p_a = 101325 Pa, end time 2e-4 s, CEA provider through `run_simulation`; assumed inputs): the t = 0 row has throat_position `on_plateau` at w_Al 0.068 and `edge_kink` (`W_ENERGY_THROAT_AT_PLATEAU_ENTRY`) at 0.072 and 0.076 (w_Al 0.076: 11 rows, provenance 55/55, p_t 564894.975062 Pa), p_t equal to the report 882 direct call to |ln ratio| 2e-09 or below; the r1003 slot6 and slot7 states stay `outside_plateau`; text only, behaviour unchanged (AUTO-20261220-34, ROADMAP 11, 1).
- `MODEL_LIMITATIONS.md` item 15 (H-25 remainder (1)): adds the report 882 CEA provider facts for five compositions with the chamber above the plateau (T > T_m; g5-derived, k = 1.5, p_c = 1 MPa; w_Al 0.060 to 0.080; ε 4 and 10; 10 rows all `through`): the throat is `on_plateau` (`inside_plateau`) at w_Al 0.068 with p_t equal to the report 872 crossing to ln ratio 3.6e-07, `kink_at_plateau_entry` at 0.072 and 0.076 with p_t 0.42 % and 1.06 % below the CEA rocket throat row, and `outside_plateau` at 0.060 and 0.080; text only, behaviour unchanged (AUTO-20261220-23, ROADMAP 11, 1).
- `MODEL_LIMITATIONS.md` item 15 (H-25 remainder (1)): adds the report 877 facts (run r1003; contract 164 section 11 H-25; `tests/test_h25_cea_plateau_start.py`): 11 plateau-start states through the CEA provider numerical path (p_c 1, 3, 7 MPa; eps 4, 10; 22 rows) all gave status `through`, throat_position `outside_plateau`, exit_class `choked_supersonic`, ln(p_c/p_low) 0.033 to 0.170, relative difference from the CEA rocket row 1.5e-5 or below; no throat above the plateau occurred in the range measured and that case was not tested; text only, behaviour unchanged (AUTO-20261220-18, ROADMAP 11, 1).
- `MODEL_LIMITATIONS.md` item 16 (e): adds the report 872 facts (run r999; contract 164 section 11 H-25): with the plateau (gamma_s <= 1) points included on the s0 isentrope, the sound-speed jump lies at p_coex (about 2.3e-5 in ln p below p_entry; Δa/a −0.0986565 to −0.0958548 for w_Al 0.060–0.080), a continuous u = a crossing inside the plateau at 0.068 coincides with the G maximum (ln p difference −1.274e-6), and at 0.072 and 0.076 the Mach number jumps from subsonic to supersonic at p_coex; whether CEA's two-phase gamma_s is the physical sound speed is not evaluated; text only, behaviour unchanged (AUTO-20261220-13, ROADMAP 11, 1).
- `MODEL_LIMITATIONS.md` item 16 (e): adds the report 867 facts (run r995; contract 164 section 11 H-25) for the CEA rocket throat row at w_Al 0.072 and 0.076: the row carries s0 (relative difference about 2.5e-10), a TP equilibrium at the row's (p, T) gives s larger by 14.46 and 34.05 J/(kg K), the SP(s0) temperature at the same p is 15.38 and 36.08 K lower, and the row Mach (0.904, 0.900) differs from the SP(s0) Mach at the same p (0.939, 0.982) and from the u = a point of the solid-excluded extension; the location of u = a and of the G maximum inside the plateau was not determined; text only, behaviour unchanged (AUTO-20261220-05, ROADMAP 11, 1).
- `MODEL_LIMITATIONS.md` item 19 (b): the last sentence no longer lists `p_floor_ratio` 1e-3, 1e-4, 1e-2 together; the path (2) results (500 K step skipped, T_lo 800 K / none) are stated at 1e-3, and at 1e-4 and 1e-2 only the path (1) boundary T_c* (p_c 1.5 MPa: 1083.0113410949707, 962.8174781799314, 836.0484123229978 K) and the Δ sign on the T_c grid are stated, as measured in report 854 section 5; text only, numbers unchanged (AUTO-20261219-66, ROADMAP 11, 4).
- `MODEL_LIMITATIONS.md` item 12 (a): adds the report 862 facts (run r991; contract 164 section 11 H-25) for g5 at p_c 5, 10, 20 MPa and 500 K: CEA `sol.gamma_s` 0.8639, 0.8667, 0.9286 equals the `CEATPProvider` γ_s; the 50 K grid intervals where γ_s goes from below 1 to 1 or above are [500, 550] K, [550, 600] K, [600, 650] K, with H2O(L) only at the lower point; the H2O(L) cause and the CEA internal term are not separated; text only, behaviour unchanged (AUTO-20261219-64, ROADMAP 11, 4).
- `MODEL_LIMITATIONS.md` items 12 (a), 15 (a) and 19 (b): the "not measured / not checked" wording for the CEA provider at the T_lo ladder lower end (500 K) now points to the report 854 measurement (g5, `p_floor_ratio` 1e-3; two paths with no lower end; T_lo 800 K at T_c ≥ 2000 K and none at 1500 K for p_c ≥ 5 MPa); text only, behaviour unchanged (AUTO-20261219-61, contract 164 section 11 H-25).
- `MODEL_LIMITATIONS.md` item 12 (a): path (2) of the report 854 T_lo ladder lower end now states what remains after the 500 K step is skipped at p_c ≥ 5 MPa: the 800 K step is the lower end at T_c ≥ 2000 K, and no lower end remains at T_c 1500 K (`StateRecoveryError`); cites `tests/test_energy_numerical_path_tlo_provider_fail.py` (report 858); text only, behaviour unchanged (AUTO-20261219-60, contract 164 section 11 H-25).
- `MODEL_LIMITATIONS.md` item 12 (a) (H-25, ROADMAP 11, 4; AUTO-20261219-57): adds the report 854 facts (run r985; contract 164 §11 H-25) on the lower end of `T_ladder_K` for golden g5, the CEA provider and `p_floor_ratio = 1e-3`: `StateRecoveryError` when `s_0 < s(500 K, p_floor)` (p_c 1.5 MPa, T_c 300 K; T_c* about 963 K, 1083 K at 1e-4, 836 K at 1e-2) and for p_c ≥ 5 MPa where the provider raises at the 500 K step (CEA γ_s < 1) and the step is skipped; exit state `not_found` at ε 100 for 0.5 to 20 MPa; lowest closed-form exit temperature of g1 to g8 at least 892 K above 500 K; document only.
- `MODEL_LIMITATIONS.md` item 15 (H-25, ROADMAP 11, 4; AUTO-20261219-53; reports 850 and 851 section 5): replaces the sentence "not compared with the 262 → 393 of the reference tree (not reproducible in this clone, report 461)" with the record that it was not reproducible at report 461 and was measured separately in report 847 (run r980: commit 1b36fda gives case b 262 / 606, 393 / 948 only with the default settings), and removes "the comparison with the 262 → 393 of the reference tree" from the Not evaluated list; document only.
- `MODEL_LIMITATIONS.md` items 15 and 16 (e) (H-25, ROADMAP 11, 4, 1; AUTO-20261219-50): adds the report 847 facts (run r980; contract 164 §11 H-25): the tree before the numerical path was connected (commit 1b36fda) gives case b 262 accepted steps / 606 rhs calls, equal to the closed-form-at-all-times run, and 393 / 948 appears only with the default settings; at p_c 1 MPa, ε 4, w_Al 0.064 `n_grid` 200 reaches the root (p_e 38630.54 Pa) while 300 and 400 stop with `out_of_range` at the G minimum at p_low 571688 Pa, with fold_p 566012 Pa and 569099 Pa; document only.
- `MODEL_LIMITATIONS.md` item 1 Scope (ROADMAP 11, 4; report 845 section 5, AUTO-20261219-48): adds a sentence naming the CEA-provider runs of the numerical nozzle flow recorded in item 15 (report 840) and item 16 (e) (reports 667, 835) as sources; the claims of item 1 are unchanged; document only.
- `MODEL_LIMITATIONS.md` item 15 (H-25, ROADMAP 4): adds the CEA-provider step counts of report 840 (run r975, AUTO-20261219-40; E25T-S shortened run, LSODA, one back pressure, end time 0.00103 s): accepted steps / rhs calls 34 / 77 (closed form at all times), 29 / 61 (numerical path at all times), 45 / 108 (default); the 7 path switches lie at 0.0009999 to 0.0010230 s and, with a k = 3 window, 8 of the 11 extra steps are inside it and 3 outside; cause not decided; no elapsed times; document only.
- `MODEL_LIMITATIONS.md` item 16 (e) (H-25): adds the per-state split of the report 835 `find_throat` cost (run r971, AUTO-20261219-35; modified g5, p_c 1 MPa, k 1.5, eps 4, `n_grid` 400, CEA backend): `tp` calls cold / near are 343 / 92 (w_Al 0.064, `inside_plateau`), 358 / 146 (0.068, `inside_plateau`), 324 / 34 (0.072, `kink_at_plateau_entry`), 346 / 34 (0.076, `kink_at_plateau_entry`) and 870 / 540 for the single-phase control 0.080; no elapsed times; document only.
- `MODEL_LIMITATIONS.md` item 16 (e) (H-25): adds the report 835 facts (run r971, AUTO-20261219-35; contract 164 §11 H-25, report 837), conditioned on modified g5, p_c 1 MPa, k 1.5, eps 4, CEA backend: at `n_grid` 400 the CEA `tp` calls total 657 to 2356 (1.0 to 3.8 s) for the four states with the throat inside the kink or plateau and 3178 (5.1 s) for the single-phase control w_Al 0.080; `find_throat` calls increase for `n_grid` 200, 400, 800 while throat_class, p_t and G* do not change in the displayed digits; document only.
- `MODEL_LIMITATIONS.md` item 16 (e): names `tests/test_energy_h25_exit_range_ngrid.py` (report 834, AUTO-20261219-36) as the place where the n_grid dependence of `ExitOutOfRangeError` is fixed (w_Al 0.064: n_grid 200 completes, 400 stops at p 569099.29 Pa; w_Al 0.060: n_grid 800 stops at p 609588.47 Pa); document only.
- `MODEL_LIMITATIONS.md` item 16 (H-25 remainder (2)): adds the report 830 facts (run r967, AUTO-20261219-33): the w_Al range of `ExitOutOfRangeError` is the `n_grid` 400 value; at p_c 1 MPa, k 1.5, eps 4 the w_Al raising it are none of 0.060 to 0.066 at `n_grid` 200, 0.061, 0.064, 0.065 at 400, and 0.060, 0.061, 0.064, 0.065 at 800; the displayed digits of p_e1 / p_c and of the mdot maximum do not change for `n_grid` 200 to 800; document only.
- `MODEL_LIMITATIONS.md` item 16 (H-25 remainder (2)): adds the report 825 facts (run r963, AUTO-20261219-28): at p_c 1 MPa, k 1.5, eps 4, `ExitOutOfRangeError` is raised for w_Al 0.061 to 0.065 (0.060 and 0.066 complete; step 0.001), and for eps 1.05 to 2 mdot depends on the back pressure only for p_a >= p_e1 (p_e1 / p_c about 0.70 to 0.94); document only.
- `MODEL_LIMITATIONS.md` item 3 (H-03, H-24): adds the report 816 facts (run r959, AUTO-20261219-17): declared T_m of 2320.0, 2327.0 and 2335.0 K does not change the phase set and amounts of the provider TP equilibrium (`CEATPProvider` is not given T_m), the switch lies between 2327.0 and 2327.01 K for all three, and T_sw of the golden backend path is 2327.000030517578 K at 1.0e5, 2.0e6 and 5.0e7 Pa; replaces the "not measured" clause of the report 656 sentence; the limits (scan of 2300 to 2360 K only, no `run_simulation`, thermo.lib bound not moved) are kept; document only.
- `MODEL_LIMITATIONS.md` item 3 (H-03): adds the report 656 Q1 fact (AUTO-20261219-12) that in the bundled thermo.lib the last interval of AL2O3(a) ends at 2327.0 K and the interval of AL2O3(L) starts at 2327.0 K, the same value as the declared T_m, so the switch temperature of report 781 is not separated from either; whether the CEA switch moves with the declared T_m is not measured; document only.
- `MODEL_LIMITATIONS.md` item 16 (d)(iv) (H-20): adds the facts of report 809 (AUTO-20261219-04): the reused-`EqSolution` solution with γ_s 0.99760 and T 2327.0 K holds AL2O3(a) only, its γ_s agrees with the plateau γ_{s,T} to a relative 2.2e-9, the provider path shows no reuse difference at the 92 points measured, and the CEA-internal mechanism is not identified; document only.
- `docs/G0/G0_APPROVAL_5a61b16_2026-12-19.txt`: records the G0 approval of the v0.8.0-alpha release commit `5a61b16` from report 805 (AUTO-20261219-01); the file is written from the report and is not a copy of the original G0 output; document only.

## [v0.8.0-alpha] - 2026-12-17

The program file is renamed from `GRIBS_v0.7.0-alpha.py` to `GRIBS_v0.8.0-alpha.py`; the old file name is not kept. Scripts that call the old file name must be updated.

### Added
- `MODEL_LIMITATIONS.md` item 13(b) (H-22): the 0.0033 / 0.2292 J/kg values at 1/10 and 10 times d now cite `test_report_731_q3_l_calc_minus_l_cea_of_p11_at_scaled_d` as their source (AUTO-20261214-06); document only.
- `tests/test_energy_h22_lcalc_p11.py` (H-22): records the report 731 Q3 (run r877) d dependence of L_calc − L_CEA at p11 (0.0033 J/kg at 1/10 d, 0.2292 J/kg at 10 d, abs 5e-5); test only, skipped without `cea`.
- `MODEL_LIMITATIONS.md` item 13(b) (H-22): records the report 731 (run r877) Q2/Q3 split of L_calc − L_input at p11 (92571.676 J/kg = input part 92571.652 + approximation part 0.0238 J/kg; 0.0033 / 0.0238 / 0.2292 J/kg at 1/10, 1, 10 times d; contributions inside the approximation part not separated); document only.
- `MODEL_LIMITATIONS.md` item 13(b) (H-22): records the report 731 (run r877) p11 values (L_calc 1092571.68 J/kg, relative difference 0.0847, L_calc − L_CEA 0.024 J/kg at d and 0.0033 / 0.23 J/kg at 1/10 and 10 times d, L_input − L_CEA −92571.65 J/kg; pinned in `tests/test_energy_h22_lcalc_p11.py`, report 732); document only.
- `tests/test_energy_h22_lcalc_p11.py` (H-22): records the report 731 values for the p11 t = 0 condition (L_calc 1092571.6763053525 J/kg, L_calc − L_CEA 0.023805948672816157 J/kg, latent_heat_check relative_difference 0.08472824100510593); test only, skipped without `cea`.
- `MODEL_LIMITATIONS.md` item 4 (H-17): records the report 727 species check (219 species with y > 0: formula-field atom counts agree 219, disagree 0; molar mass from parser atom counts and cea 3.3.4 atomic masses vs cea 3.3.4 species molar mass, max |rel diff| 1.8e-16; AL species molar mass rel diff 1.41e-6; B_e and M_tot not recomputed); document only.
- `MODEL_LIMITATIONS.md` item 16 (d)(iv) (H-20): records the report 634 test fact (through the provider, solving (3000 K, 2e6 Pa) first leaves T, M_CEA, γ_s and the condensed mass fractions at (2317 K, 1e5 Pa) exactly equal to a new provider) and separates it from the reused-`EqSolution` values γ_s 0.99760 and T 2327 K of report 631 §5; document only.
- `MODEL_LIMITATIONS.md` item 4 (H-17): records the report 715 relative M_tot difference between the cea 3.3.4 API atomic masses and the table for golden g2–g8 chamber TP equilibria (0, 9.86e-9, 1.69e-7, 2.54e-7), defines the API side of the Al difference, and separates the test_h17d "Al has no CEA value" record from it; document only.
- `MODEL_LIMITATIONS.md` item 14 (H-26): records the report 703 values (exponent changed on the T_m plateau only: frac1 0.9962/0.9930 of the rel_p_e difference at G-X1/G-X2; plateau γ_s 1.16 to 1.18, n_loc and γ_{s,T} 0.996 to 0.999; remaining +3.66e-04/+5.75e-04, origin not separated); document only.
- `MODEL_LIMITATIONS.md` item 14 (H-26): records the report 699 values (formula with γ_s changing along the path: rel_p_e −3.63e-07/−2.74e-07/−5.53e-07/+2.75e-08 at S0/S−/S+/G-L1, +0.0957/+0.0820 at G-X1/G-X2, +2.49e-04/+1.89e-04 with n_loc; numerical-path n_grid 129 to 513 change in p_e 4.98e-14 to 2.35e-12); document only.
- `MODEL_LIMITATIONS.md` item 12 (c) (H-25): records the report 696 values for the g2 input with `T_ladder_K` lower end 300 K and `p_floor_ratio = 1e-5` (C(gr) first appears between 39.946 Pa and 38.926 Pa on both sides; T_path/T_CEA 0.99999999928 to 0.99999999996 in 32 rows; `provider.tp` calls 4783 at eps = 1000 and 5165 at eps = 2000; `exit_state` median elapsed 2.22 s and 2.45 s); document only.
- `MODEL_LIMITATIONS.md` item 11 (H-27): the paragraph is split into one bullet per report (661, 678, 684, 687); the numbers are unchanged. Report 687 §5 check: numerical-path rows with r < 1 are 6 (pa1) and 19 (pa2), closed-form rows with r < 1 are 8 and 6, and `W_ENERGY_SEPARATION_NOT_MODELLED` is 1 entry each (integration stage and `Result.summary`), as in the text; document only.
- `MODEL_LIMITATIONS.md` item 16 (e) (H-25): records the report 667 values (CEA SP scan G maximum vs numerical-path throat at w_Al 0.068/0.072/0.076: rel p −1.64e-6/−3.17e-6/+1.90e-6, rel G −3.63e-7/−2.98e-7/−3.83e-7; CEA rocket throat row Mach 0.904156 and 0.900426 at the two kink states); document only.
- MODEL_LIMITATIONS.md item 1: the heading "Scope: synthetic fixtures only." now reads "Scope: synthetic fixtures and recorded CEA values." and the overlapping report 434 sentences are merged into one (numbers and test names unchanged); document only.
- MODEL_LIMITATIONS.md item 1: replaces "a run with the CEA provider through the melting plateau has not been tested" and "the numerical nozzle flow has not been run with the CEA provider" with the recorded-value tests `tests/test_energy_h25_plateau_run_cea.py` (reports 434, 639) and `tests/test_energy_h25_plateau_start_kink.py` (report 455); document only.
- MODEL_LIMITATIONS.md item 16 (d): records the report 631 values for reuse of one `EqSolution` (γ_s 1.1697 vs 0.99760, solution T 2317 K vs 2327 K; 65-state sequence: 24 failures, 41 successes all with γ_s < 1; `EqSolver`-only sharing: difference 0; provider path builds a new `EqSolution` per state, `cea_tp.py:215`); document only.
- MODEL_LIMITATIONS.md H-13 item: replaces "option B is not implemented" with the `W_EQUILIBRIUM_PRESSURE_DIAGNOSTIC_INCOMPLETE` condition, and adds the gg2 grid-point result (N = 70 to 1120: 1 sign change, root difference from N = 140 of -2.64e-8 to 2.09e-8; report 621); document only.
- `append_equilibrium_pressure_diagnostic_warning(summary, res)`: adds one `W_EQUILIBRIUM_PRESSURE_DIAGNOSTIC_INCOMPLETE` warning when `equilibrium_pressure_diagnostic = "sampled"` has scan points without a value (`n_missing > 0`) or fewer than 2 finite points (`interp_skipped`); p_eq, the run verdict and golden summaries are unchanged (H-13, report 610: 0 missing points on golden g1-g8).
- `run_model_energy(..., numerical_path_settings=None)`: keyword-only hook for tools and tests to pass `NumericalPathSettings` (None keeps `DEFAULT_SETTINGS`; not in config or JSON); `tests/test_energy_step_growth_split.py` records accepted steps, rhs calls and `NumericalPath` counters for gate_band default, 1e-6, 1e3 on the synthetic plateau provider (ROADMAP 4).

### Changed
- Three tests and `convergence_sweep.py` resolve the program file as the single `GRIBS_v*.py` instead of a hardcoded name, so the rename of the program file needs only `git mv` and documents (AUTO-20261218-03, commit 9cd0aab); test and tool only.
- `RELEASE_CHECKLIST.md` records that the rename (AUTO-20261218-01) stopped because `git mv` is not permitted for the loop implementer, the steps that remain for the rename, and that G0 is run after it (AUTO-20261218-04); document only.
- `tests/test_convergence_sweep.py` checks that `DEFAULT_GRIBS_PATH` in `tools/convergence_sweep.py` points to the single `GRIBS_v*.py` in the repository root, and that `load_gribs` raises `FileNotFoundError` for the default `REPOSITORY_ROOT / "GRIBS_v*.py"` when the entry file is not a single file (AUTO-20261218-05, commit edeba4c); test only.
- `MODEL_LIMITATIONS.md` item 3 records the measurement of report 781 (run r929): the CEA TP switch from AL2O3(a) to AL2O3(L) lies within 1e-4 K of 2327 K at 10 pressures from 1e5 to 5e7 Pa (declared T_m versus a thermo.lib bound not separated), and 0 of the CEA SP points of the 8 rows of golden g5, g6 and g8 cross T_m, under the equilibrium-flow assumption (AUTO-20261218-13); document only.

### Tests
- Test files added since v0.7.0-alpha that no entry above names. The tests that record values (H-01, H-22, H-24, H-26, H-27; ROADMAP items 2, 3, 5, 8, 10, 11) pin the present behaviour as recorded values and do not change the behaviour of the product; the others check the new energy-mode modules or the documents. Recorded values and behaviour: `tests/test_energy_h01_phi_tolerance.py` (H-01, report 740 Q3; no `cea` skip in the file), `tests/test_energy_h22_lcalc_energy_g5.py` (H-22, L_calc of the `energy_g5` input and the latent-heat check), `tests/test_energy_latent_heat_input_formula.py` (report 539 section 5, no H number in its docstring; `L_input` when the two phases differ in c_p and `reference_temperature_K`) and the helper `tests/_latent_heat_helpers.py` (imported by `test_energy_latent_heat_check.py` and `test_energy_h22_latent_tolerance.py`, not by the formula test), `tests/test_energy_h24_undeclared_transition.py` and `tests/test_energy_h24_validate_stage.py` (H-24, ROADMAP 5; message and stage of the stop at an undeclared phase transition), `tests/test_energy_h25_multi_gmax.py` (H-25 (2); numerical path with two G maxima), `tests/test_energy_h26_closed_vs_numerical.py` (H-26, ROADMAP 2; closed form against numerical path at a g2 state), `tests/test_energy_h27_separation_switch.py` and `tests/test_h27_golden_separation_rows.py` (H-27, ROADMAP 3; regime when the two paths are switched, flow-separation judgement in golden g2, g6, g8, report 661). Warning: `tests/test_energy_h13_eqp_diag_warning.py` and `tests/test_energy_h13_eqp_diag_warning_integration.py` (H-13, `W_EQUILIBRIUM_PRESSURE_DIAGNOSTIC_INCOMPLETE`). Energy-mode modules: `tests/test_energy_entropy.py`, `tests/test_energy_isentrope.py`, `tests/test_energy_isentrope_flow.py`, `tests/test_energy_numerical_path.py` (H-25, A-6 stage 2) and `tests/test_energy_v0_convention.py` (N1d, condensed volume 0), on synthetic providers except where `cea` is used. Documents: `tests/test_markdown_table_columns.py`, `tests/test_markdown_heading_spacing.py`, `tests/test_readme_links.py`. Files that skip when `cea` is not installed (`pytest.importorskip("cea")` at module level): `test_energy_entropy.py`, `test_energy_h13_eqp_diag_warning_integration.py`, `test_energy_h22_lcalc_energy_g5.py`, `test_energy_h26_closed_vs_numerical.py`, `test_h27_golden_separation_rows.py`; the other files listed here have no `cea` skip at module level. Test only: no product code, number or output changes.
- `tests/test_release_version_consistency.py` (ROADMAP 12, report 758): pins `PROGRAM_VERSION`, the `pyproject.toml` `[project]` version (PEP 440 form) and the `CITATION.cff` version to the same release, recorded as 0.7.0-alpha / 0.7.0a0 / 0.7.0-alpha; test only (72467c2).
- `tests/test_release_golden_version_lines.py` (ROADMAP 12, reports 759, 762): pins the version lines of the tracked reference outputs `results_golden_g1`–`g6` to the recorded value 0.5.0-alpha (`summary.txt` line 3, `summary.json` `program.version` and `environment.program_version`); that recorded value differs from `PROGRAM_VERSION` (the test checks this too); test only, no product code or output changes.
- `CITATION.cff` and `tests/test_release_version_consistency.py` (ROADMAP 12): `CITATION.cff` carries `version: "0.8.0-alpha"` and `date-released: "2026-12-17"`, the same version and date as this section (set in commit cc94103, AUTO-20261217-05); the test reads the `CITATION.cff` version and compares it with `PROGRAM_VERSION` and `pyproject.toml`, and its comment on line 11 now records 0.8.0-alpha / 0.8.0a0 / 0.8.0-alpha (commit bc7a9ed, AUTO-20261218-20); test and document only.
- `tests/test_entry_file_references.py` (ROADMAP 12, RELEASE_CHECKLIST section 2; commit 8c405b3, AUTO-20261218-23): records the set of tracked text files that spell the old entry file name (the 0.7.0-alpha name, assembled in the test so that the test does not contain it) and splits it into the files updated in the rename (the entry file itself, `README.md`, `RELEASE_CHECKLIST.md`) and the files kept as past records (`CHANGELOG.md`, `docs/G0/G0_REPRODUCTION_bc310dc_2026-11-20.txt`); a second test checks that the two sets do not overlap. When git metadata is missing the scan covers every file under the root except tool directories. Test only: no product code, number or output changes.

### Documentation
- `MODEL_LIMITATIONS.md`: measured facts (contract 164 section 11, with the report numbers cited in the text) added for held items that had no entry in this section; the values are in `MODEL_LIMITATIONS.md` and are not repeated here. Document only: no code, test or number changes. By H number and item: H-01 (item 3, reports 597, 606, 740); H-02 (item 3, reports 590, 594); H-03 (item 3, report 543); H-04 (item 4, reports 544, 547, 550, 727); H-05 (item 2, reports 552, 554); H-06 (item 6, reports 562, 577, 581, 585); H-07 (item 2, reports 556, 558, 560); H-08 (item 3, reports 530, 534); H-10 (item 8, report 539); H-11 (item 2, report 539); H-14 (item 2, report 647); H-16 (item 2, report 646); H-19 (item 1, reports 370, 434); H-21 (item 16, report 627).
- `MODEL_LIMITATIONS.md` H-27 text (item 11 area): records the report 678 values (E25T-S, 3 overlap points each at the numerical-path states S1, S3, S5, thrust difference 0.00405 to 0.0706, band width P*_c − P*_n 0.0287 to 0.0298 of P*_c; runs with a changed p_a did not return in 540 s); item 15: the 2-step difference (15 rhs calls) between the 85 steps outside the window and the interval sum 71 + 16 (report 675 section 6); document only.
- `MODEL_LIMITATIONS.md` item 17 (H-24) (d): records the report 657 facts (real-CEA run with an undeclared 2327 K step stops with `NoRootOutsidePlateauError` whose message holds T only; solid+liquid without `transitions` loads but gives `ConfigurationError` `E_ENERGY_UNDECLARED_PHASE_TRANSITION` at the start of `run_simulation`); document only.
- `MODEL_LIMITATIONS.md` Interpretation limits: the report 610 values for the legacy `equilibrium_pressure_diagnostic = sampled` scan on golden g1-g8 (224000 points, 0 without a value, p_eq in the history only, 96 of 140 grid points outside [1e5, 8e6] Pa, other inputs not measured; ROADMAP 11).
- `MODEL_LIMITATIONS.md` Interpretation limits: the report 616 and 618 values for the first-root shift from clamping properties at p_fit_max (-3.4e-3 to -8.2e-4 table only, -4.3e-3 to -8.2e-4 with re-integrated trajectory, node spacing of the order of 1e-8, 1 sign change; ROADMAP 11).
- `MODEL_LIMITATIONS.md` energy mode item 15 (e): the step counts for `continuation=False`, `bracket_width` 0.02 and 0.1, `p_floor_ratio` 1e-4 and `T_ladder_K` without 500 K on the synthetic plateau provider (`test_energy_step_growth_split.py`), and the bracket ends, signs of d(a), d(b) and branch of `_polish_maximum` for three synthetic states and CEA g2 (`test_energy_polish_maximum_bracket.py`; ROADMAP 4, 11).
- `MODEL_LIMITATIONS.md` energy mode item 15 (e): real `Expansion._G` = 0.0 at p_0 and exp(ln p_0) (so `_root_ratio` first end is +inf, no `ValueError`) and the step-count record for gate_band default, 1e-6, 1e3 on the synthetic plateau provider (ROADMAP 4, 11; `test_energy_expansion_g_near_p0.py`, `test_energy_step_growth_split.py`).
- `MODEL_LIMITATIONS.md` energy mode item 16 (b) and item 17 (b): the provider result after a hot (4500 K, 1.0e7 Pa) or cold (1800 K, 1.0e4 Pa) predecessor against a new provider, difference 0 within abs 1e-12 for a condensed-phase and a single-phase target (H-20 (b), `test_energy_h20b_cea_history.py`), and the absence of species name, p and time in the H-24 stop message (`test_h24_b2`); H-27 has no new record (no AUTO-20261202-14 commit).
- `MODEL_LIMITATIONS.md` energy mode item 15 (e): bare `ValueError` ("f(a) and f(b) must have different signs") from `brentq` in `_subsonic_pressure` for a synthetic G with G(p_0^-) > 0 and eps >= G*/G(p_0^-) (exp(ln 1e6) = 999999.9999999995 < p_0; threshold exp(6.25) = 518.0 for one bump; synthetic G only, CEA not checked; ROADMAP 4, `test_energy_numpath_subsonic_brentq.py`).
- `MODEL_LIMITATIONS.md` energy mode item 15 (c-4), (d): synthetic-G results of the numerical path for two maxima (first maximum is the throat; mdot 0.9000 and 1.3500 kg/s), an exit beyond a G minimum (`ExitOutOfRangeError` at p = 16911.88 and 86400.14 Pa) and back pressure (mdot 0.9 kg/s at p_a = 1e4 and 1e5 Pa, 0.11882 kg/s at 6e5 Pa; H-25, `test_energy_h25_multi_max_x2.py`), and the latent-heat check tolerance boundary (relative difference 1/6, 1 ± 1e-6; H-22, `test_energy_h22_latent_tolerance.py`).
- `MODEL_LIMITATIONS.md` energy mode item 15 (c-3): G*, c*, v_e and mdot of the numerical path for a chamber on the Al2O3 plateau, a throat at the kink and single-phase references, with the number of CEA `tp` calls and cached states (cold 1859–2692; continuation 480 and 770 against cold 2382 and 2696; H-25, `test_energy_h25_plateau_start_kink.py`).
- `MODEL_LIMITATIONS.md` energy mode item 19: v_e, G* and c* of the closed form and the numerical path at the item 14 state (relative differences −0.008507, 0.0017449, −0.0017419; denominators stated; H-26, `test_h26_g2_...`) and the lower end of the numerical path (`T_ladder_K` 500 K, p_floor 5000 Pa at p_0 = 5e6 Pa; ladder error, not_found at p_floor, declared T_m = 450 K; `test_tlo08`–`test_tlo13`).
- `MODEL_LIMITATIONS.md` energy mode item 18: `h_s` of the burn surface inflow takes no pressure and the form "a" inflow at 1e6, 5e6 and 1e7 Pa (H-23, `test_energy_h23_inflow_hs_pressure.py`), and the atomic mass table against CEA molar masses (relative differences H2O −1.2824e-07, HCL −4.4408e-07, CL2 −1.9443e-04; mean atom mass of AP/Al/C4H6 −7.0115e-08; H-17, `test_energy_h17_atomic_weights.py`).
- `MODEL_LIMITATIONS.md` energy mode item 17: the closed form and the numerical path at p_a = 2.0e6 and 1.0e5 Pa (regime, p_e, thrust, warning; H-27, `test_h27_regime_pe_and_thrust_of_the_two_paths`) and the line numbers of the H-24 stop in `recovery.py` and `energy_integrator.py`; the AUTO-20261201-21 test extension was reverted, so no new H-24 value is added.
- `MODEL_LIMITATIONS.md` energy mode item 16 (b): the CEA results across the Al2O3 solid-liquid switch with a new and a reused `EqSolution` (reused path: `RuntimeError` in S, L, S and γ_s 0.99938 to 0.99946 after a switch against 1.1795 to 1.1869; provider path: differences 0), `tests/test_energy_h20b_al2o3_phase_switch.py` (H-20 (b)).
- `MODEL_LIMITATIONS.md` energy mode item 16: results of the numerical path for isentropes with two G maxima, the exit at a G minimum and mdot against the back pressure (H-25 (2), `test_m01`–`test_m09`), and the history dependence of CEA results (H-20 (b), `test_energy_h20b_cea_history.py`); item 15 (c) labels (a)(b) are now (c-1)(c-2).
- `MODEL_LIMITATIONS.md` energy mode item 14: the closed form and the numerical path at one single-phase g2 state (p_c = 1.5 MPa, eps = 10, p_a = 1 kPa), with the relative differences of p_e (−0.1771) and T_e (−0.1671), γ_s at the chamber, throat and exit (1.158, 1.169, 1.237) and the conditions of the switch in `numerical_path.py` (H-26, `test_h26_g2_closed_form_vs_numerical_path_single_phase`).
- `MODEL_LIMITATIONS.md` energy mode item 13: the atomic mass table and its paths with the recorded difference to the CEA species molar mass (H-17, `test_h17_a/b/c`), and the latent heat check tolerance as a configuration value with the behaviour at and beyond it (H-22, `test_l03c`, `test_l05`).
- `MODEL_LIMITATIONS.md` item 12: (d) now reads "within 1e-6 relative of `T_m`" as `recovery.py` tests it; added (e) the regime and thrust of the closed form and the numerical path at a separated state (H-27, `test_n14`, `test_n14b`) and (f) the pressure in the burn surface inflow (H-23, `test_hf_h23_...`).
- `MODEL_LIMITATIONS.md` item 12: range of the numerical nozzle flow fixed by tests (`T_ladder_K` lower end against `p_floor_ratio`, the `undeclared_condensed` diagnostic, g2 agreement with the CEA SP problem).
- `MODEL_LIMITATIONS.md` item 12 (a): the `StateRecoveryError` for a `T_ladder_K` lower end above the isentrope temperature at `p_floor` is stated as raised at the first call of the flow (as in `test_n05e`), not at its setup.
- `MODEL_LIMITATIONS.md` item 12 (d): what the user is shown when the state recovery stops at an undeclared phase transition (exception type, `T` in the message, exit code 4), as `test_h24_a`–`test_h24_c` pin it.
- `RELEASE_CHECKLIST.md` section 2: `PROGRAM_VERSION` is written into the golden outputs `summary.json`, `summary.txt` and `ballistics.png`, so a version change alters them in every golden case g1 to g8; the golden comparison normalizes the version string on both sides first (v0.8.0-alpha trial run r900: 24 `ballistics.png` files also differed in bytes); document only (72e2513, report 757).
- `RELEASE_CHECKLIST.md` section 2: records report 759 (run r903): a version-string change alone alters line 3 of `summary.txt`, lines 4 and 9 of `summary.json` and the bytes of `ballistics.png` in all 8 cases g1 to g8; the unit golden comparison normalizer replaces only 0.6.0-alpha, 0.6.1-alpha and 0.6.2-alpha, so a bump from 0.7.0-alpha onward shows those lines and the png as differences, and a version-bump commit is judged by the G0 rule in `gribs-a6-validation.md` section 3.2; document only (3c4538c, report 760).
- `RELEASE_CHECKLIST.md` section 2: (a) the tracked golden reference outputs are only `results_golden_g1` to `results_golden_g6` (`cases/golden` g7 and g8 have no reference output directory), and in those six the version lines (`summary.txt` line 3, `program.version` and `environment.program_version` of `summary.json`) record 0.5.0-alpha, which differs from `PROGRAM_VERSION` (report 759; report 766, commit a39e229); (b) the version-bump units AUTO-20261216-17 and AUTO-20261216-20 both stopped at the unit golden comparison, which judged the differences of g1 to g8 as "intended differences: none" because the version lines named in the pre-registration were not passed to it, and the G0 rule requires `ballistics.png` to be byte-identical (the version string is drawn in the figure, report 759 Q3); a version bump needs a comparison that accepts a named list of intended differences and a decision on the png first; document only (AUTO-20261216-23, commit 1b99090).
- `RELEASE_CHECKLIST.md` section 2 and `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv`: the version-line differences of golden g1 to g8 and the `ballistics.png` difference that a bump to 0.8.0-alpha produces are listed by name in that TSV file, in a form a comparison tool can take; the `summary.json` lines carry no leading whitespace, and the g7 and g8 lines are inferred from g1 to g6; document only (AUTO-20261216-25, commit 8053dc7).
- `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv` and `tests/test_release_intended_diffs_tsv.py`: the `summary.json` rows of the list now hold the complete line of the reference output, including its leading whitespace (this replaces the "no leading whitespace" form of the entry above), and the new test checks the line position and the line text of every g1 to g6 row against the tracked `results_golden_g1` to `results_golden_g6`; the g7 and g8 rows stay inferred because those reference outputs are not tracked (AUTO-20261217-01, commit 0a8c9d0).
- `RELEASE_CHECKLIST.md` section 2: `tools/g0_intended_diffs_check.py` (`--tsv --base --new [--cases]`) compares the golden outputs of base and new against `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv` and returns exit code 1 for a difference not in the list or a listed difference that did not occur, 0 when all match; when `--cases` is not given, a case with no `results_golden_gN` in base or new is printed as SKIP and not counted; the golden comparison of a version-bump unit has to use this tool or a tool that makes the same judgement; document only (AUTO-20261217-04, tool added in commit cd72443).
- Golden g1–g8 outputs compared with v0.7.0-alpha (7854d6d) differ only in the version string (`summary.txt` line 3, `summary.json` lines 4 and 9) (report 797, run r942). After normalizing the version string and the run directory, the summary differences number 0; `time_history.csv` and the thermo cache are byte-identical; `ballistics.png` differs in bytes because of the version note, and is byte-identical when only the figure version is set back to 0.7.0-alpha. These lines are listed in `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv`; document only (AUTO-20261218-30).
- `RELEASE_CHECKLIST.md` section 2: the G0 rerun notes now state that the harness compares byte by byte, including `ballistics.png`, the golden outputs of the new tree with only the new version string set back to the previous version against the base (v0.7.0-alpha, 7854d6d) (version_bump), instead of checking against `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv` (the TSV stays as a record), and that the golden rows of the G0 table carry the violations=N of the comparison tool; keeping the base golden outputs as run evidence is not implemented and remains open; document only (AUTO-20261218-34, commit 68a826d).

### Changed (energy mode)

- `tests/test_energy_numerical_path_cea.py` (test only, skipped without CEA): g2 `NumericalPath` (T_ladder from 300 K, p_floor_ratio 1e-5) against the CEA SP problem at the eps = 2000 exit and p_floor (T within 1e-8, C(gr) mass fraction within 1e-6; report 407 values 3.7e-10 and 1.1e-8) and no C(gr) on both sides at the eps = 1000 exit.

- Energy mode, numerical path: `NumericalPath.last.undeclared_condensed` is the state with the highest pressure inside the exit (`p_e <= p <= p_t`, area ratio <= the exit area ratio) at which a condensed species that is not declared has a mass fraction > 0, or `None` when there is none inside the exit; the state is chosen among the already computed ones (not the boundary where the species appears); states downstream of the exit are not considered, so it does not depend on them even if an earlier call with a larger area ratio cached them; when the cached points inside the exit differ with the call history, T and p can differ by about the solver tolerance (relative difference about 1e-10, report 404). `p_e`, `T_e`, `v_e`, the mass flow and the thrust are unchanged.

- Energy mode takes the volume of the condensed phases as 0, the convention of CEA (RP-1311 p.4), in the pressure recovery, the initial state, the plateau pressure, the closure residual `R_V` and the latent-heat check, so that it agrees with the convention of the nozzle closed form, `R_eff` and `gamma_s` (before, the recovery counted the condensed volume with the constant densities while those used 0; held item H-19 (b)). **The numbers of an energy run with a condensed phase change** (pressure, temperature, flow, thrust, `L_calc`, the initial mass); the size of the change has not been evaluated. A run without a condensed phase is unchanged. New: the column `condensed_volume_fraction` of `energy_time_history.csv` and `energy_model.condensed_volume_diagnostic` of `summary.json` (a diagnostic; the densities are used only for it). `energy_model.condensed.volume` accepts `neglected` and rejects `external_density`. The legacy model is unchanged. The golden g1–g8 outputs differ from v0.7.0-alpha only in the version strings (`summary.txt` line 3, `summary.json` lines 4 and 9) and the version note of `ballistics.png`, with 0 summary differences after normalization (report 797, run r942; see the golden entry under "Documentation" in this section). Energy mode remains experimental and verified on synthetic fixtures only.

- Energy mode: the nozzle flow of an energy run uses the numerical isentrope (the throat as the first maximum of the mass flux, the exit state and the thrust; no constant `gamma_s`) instead of the closed form in the evaluations that cross a phase-transition plateau of a declared transition or start on one (`gribs.energy.numerical_path`, H-25). Every other evaluation, and every run without a declared transition, uses the closed form unchanged. The values of such a run change from the closed form (the flow at the point where the rule switches has a jump that is recorded, not smoothed). The numerical flow needs the provider's entropy (`TPState.entropy_J_per_kgK`) where the rule selects it, and stops with `StateRecoveryError` if there is none. An area ratio beyond the fold of the supersonic branch stops the run with `ExitOutOfRangeError` (`E_ENERGY_EXIT_OUT_OF_RANGE`, exit code 4). Flow separation is not computed by the numerical flow (the thrust is the one at the exit area, the regime stays `choked`). Two warnings can appear in `results.warnings`: `W_ENERGY_SEPARATION_NOT_MODELLED` and `W_ENERGY_THROAT_AT_PLATEAU_ENTRY` (the throat at the plateau entry rests on an inequality that is derived only and has no independent confirmation). The provenance of an energy run has four new counters (`numerical_path_evaluations`, `closed_form_evaluations`, `numerical_path_switches`, `throat_kink_evaluations`); `gamma_s_min` and `gamma_s_max` now cover the states off a plateau only (a value that no state set is `null`), and `gamma_s_plateau_interpolated_min` and `_max` give the range of the phase-fraction interpolation of the recovery on a plateau, which the numerical flow does not use.

- Energy mode, numerical path: the text of two existing failures is longer (message only; the exception type `StateRecoveryError`, the exit code and the values of runs that do not stop are unchanged). (1) When the supersonic scan does not reach the requested area ratio (`not_found`), `ExitState.message`, and so the `StateRecoveryError` "the numerical nozzle flow failed (...)", now names `p_floor`, the requested area ratio and the last grid point (p, T, area ratio) (commits `f4c4ee0`, `2a0507d`). (2) When no `T_ladder_K` point gives s(T, p_floor) < s_0 with a converged equilibrium at both pressures, the `StateRecoveryError` of `NumericalPath._T_lo` now also names `p_floor`, `p_floor_ratio` as set, and for each ladder point either s(T, p_floor) and s - s_0 or the reason (raised, or no convergence at p_0 or p_floor) (commits `4ecb9d0`, `eacc278`). Legacy model: not affected.

### Fixed (energy mode)

- Energy mode: a chamber gas mass fraction `Yg` that exceeds 1 by round-off (e.g. 1.0000000000000002) no longer stops the nozzle flow with `ThermochemistryError`; `NumericalPath.nozzle` sets `Yg = 1.0` at its entry, before `nozzle_state_from_chamber`, when 1 < `Yg` <= 1 + 1e-12 (`YG_ROUNDOFF_TOL`). Other values are unchanged.

### Added (energy mode)

- Energy mode: the TP state of the provider (`TPState`) has an optional `entropy_J_per_kgK` (CEA `EqSolution.entropy`, J/(kg K), taken per kg of total products; the basis is an assumption that has not been confirmed numerically). The TP cache schema is now `gribs-energy-tp-cache-4`: cache files of the earlier schema are not read and the states are solved again once (CEA solves per run are unchanged). No value of an energy-mode run changes.
- New module `gribs.energy.isentrope` (building blocks of a numerical isentrope through a phase-transition plateau: the plateau state by the entropy of the two ends at T_m, single-phase states and the plateau pressures by roots in s, and gamma_{s,T} from the change of the gas amount with pressure). The energy run calls it through `gribs.energy.numerical_path` (see the entry under "Changed (energy mode)"; H-25 is not closed).
- New module `gribs.energy.isentrope_flow` (the flow along that isentrope without a constant `gamma_s`: the throat as the first maximum of the mass flux `G = u / v`, including a kink at the entry of a phase-transition plateau; the exit state, the numerical choke test and the thrust of a nozzle of a given area ratio; detection of the fold of the supersonic branch, where no continuous isentropic solution exists; all numerical settings are required arguments). Flow separation is not computed by it; the energy run calls it through `gribs.energy.numerical_path` (see the entry under "Changed (energy mode)"; H-25 is not closed).

### Documentation (energy mode)

- `MODEL_LIMITATIONS.md` item 15: the behaviour of the numerical nozzle flow pinned by `tests/test_energy_numerical_path_tlo_floor.py`, `tests/test_energy_numerical_path_pfloor.py` and `tests/test_energy_h25_plateau_cea.py` (`StateRecoveryError` without a closed form fallback below the 500 K lower end of `T_ladder_K` and beyond `p_floor`; recorded CEA values for a chamber on the Al2O3 melting plateau and a throat at the plateau-entry kink). Documentation only.
- `docs/G0/G0_APPROVAL_bc310dc_2026-11-20.txt`, `docs/G0/G0_APPROVAL_7854d6d_2026-11-20.txt` and `docs/G0/G0_REPRODUCTION_bc310dc_2026-11-20.txt`: the G0 approval records of revision `bc310dc` (the parent of the v0.7.0-alpha release commit) and of `7854d6d` (the v0.7.0-alpha release commit), and the G0 reproduction record of `bc310dc`, each with an English summary. The `7854d6d` approval rests on the `bc310dc` reproduction and on an inspection of the two-line difference (the release date); the measurement was not repeated at `7854d6d`. README "Validation status" and "G0 records" are updated to match, the statement that `2bd5ec5` is the only revision approved for G0 is corrected, and `3c0c98c` (v0.6.2-alpha), which was missing from the list of approved revisions at the top of the G0 entry, is added. Documentation only: no code or test file is changed, and this change is not itself covered by G0.
- Held item H-18 (the kinetic energy at the nozzle inlet plane in `H0_out` of energy mode) is closed, and the wording published in v0.7.0-alpha is corrected. For contents at rest, `H0_out = h_cv = u + p*V_free/M` is the stagnation enthalpy at the nozzle inlet plane (for a steady adiabatic flow without shaft work, `h_inlet + v_inlet^2/2 = h_cv`), so the kinetic energy at the inlet plane is included in it, and `v_inlet = 0` is not a departure from the model definition (contract 164 section 2b-4.4 (i)). v0.7.0-alpha (`README.md`, `MODEL_LIMITATIONS.md` and the `energy_model` section of `summary.json`) described it as a departure (held item H-18); that description was not correct. What is not modelled is the kinetic energy of the contents, the non-uniformity of the state and the unsteadiness of the flow to the inlet plane (held item H-05). No number changes: the time history and the numeric values of an energy run are unchanged. Two texts of `summary.json` change: `energy_model.H0_out_definition` and `energy_model.held_items_adopted` (H-05 replaces H-18). `summary.txt` and the keys of `summary.json` are unchanged. The published tag, the release notes and `docs/G0/` of v0.7.0-alpha are not changed.

## [v0.7.0-alpha] - 2026-11-20

A-6 stage 1 (package split and Python interface), the P5 and A-9 changes and A-6 stage 2 (an opt-in energy mode, experimental). Status: alpha research software (physical validity not established; G4a not passed; G4b and G5 not complete; no case of the energy mode has been qualified with a real propellant). The G0 decision for the v0.7.0-alpha release commit is stated in the release notes. The earlier G0 approval for revision `2bd5ec5` (A-6 stage 2; version string `0.6.2-alpha`, 2026-11-19) was limited to that revision, the recorded environment (cea 3.3.4; pass/fail is limited to an environment with CEA) and the recorded objects; it does not cover physical validity, G4a, G4b, G5, real-propellant acceptance or reverse-direction scenarios.

### Release identity

- `PROGRAM_VERSION` is `0.7.0-alpha`; `--version` reports `GRIBS 0.7.0-alpha`.
- The program file is renamed from `GRIBS_v0.6.2-alpha.py` to `GRIBS_v0.7.0-alpha.py`; the old file name is not kept. Scripts that call the old file name must be updated.
- The configuration schema is unchanged: `SCHEMA_VERSION` stays `0.5.0-alpha`. `pyproject.toml` has the version `0.7.0a0` (the PEP 440 form); it is not used in any output.
- Energy mode is experimental. This means: it is opt-in (only a configuration with an `energy_model` section uses it); its keys, outputs and behaviour may change in a later release without notice; it is verified on synthetic fixtures only; the number of cases qualified with a real propellant is 0; its effect on results for a real propellant has not been evaluated.
- Environment note: the legacy test suite run without the official CEA package has 25 failures and 1 collection error (measured at revision `2bd5ec5`); the G0 pass/fail is limited to an environment with CEA. The held items H-05, H-09 and H-17 to H-22 are known limitations that this release does not resolve.

### Breaking

Details of each item are under "Changed".

- P5-1: the `cea_python` cache key no longer contains absolute paths (`cea_module_path` removed; it contains the database digests), so all `cea_python` cache keys change once. `thermo.lib` / `trans.lib` in the working directory or in `CEA_DATA_DIR` are ignored and only the database of the official CEA package is used. A run that used to pick up a different database from the working directory can give different numerical results; with the package database the results are unchanged.
- P5-2: `thermochemistry.cea_python.ions = true` is rejected before any CEA call (`E_IONS_NOT_SUPPORTED`, exit code 2), also by `--validate-config`. Before, the configuration was accepted as valid and a run could end with SIGSEGV.
- P5-6: `cstar_burn_interval_m_s` is now burning-phase p0·At integral / mass discharged up to burnout (before, a copy of `cstar_eff_m_s`). Runs with a blowdown get a larger value (golden g3–g8: about +0.31 % to +0.40 %). `cstar_eff_m_s` and `Isp_s` are unchanged. New key `Isp_discharged_mass_s`.
- A9: `temperature_efficiency` (`eta_T0`) must now lie in (0, 1]. Values above 1 (accepted up to 1.5 before) are rejected with a configuration error (exit code 2). All configurations of the repository use 1.0.
- The program file is renamed to `GRIBS_v0.7.0-alpha.py` (see "Release identity"). The old name `GRIBS_v0.6.2-alpha.py` no longer exists; scripts that call it must be updated.

### Changed

- At the end of stage 1, the program code was moved from the single file `GRIBS_v0.6.2-alpha.py` into the package `gribs` under `src/gribs/` (22 modules at that time; stage 2, below, adds the package `gribs.energy` and two modules under `gribs.simulation`). The program file (named `GRIBS_v0.6.2-alpha.py` until this release, now `GRIBS_v0.7.0-alpha.py`) remains the command line: it adds `src/` to the import path and imports the moved names back, so existing callers of its names keep working. At the end of stage 1, command-line options, exit codes, outputs and numerical results were unchanged by the split: after each step of the split, the golden cases g1–g8 gave byte-identical time histories, CEA caches and figures, and identical normalized summaries, compared with the v0.6.2-alpha G0 reproduction. The items of P5, A-9 and stage 2 below change outputs where they say so.
- The program file now needs `src/gribs/` next to it; copying the program file alone no longer works.
- New `pyproject.toml` (package `gribs`, version `0.7.0a0` (the PEP 440 form of the release version), not used in any output); `pytest.ini` adds `src` to the import path.
- `tools/a5_1_g4a_cea_comparison.py` records the identity of the executed code as the entry file hash combined with a digest of the package files (`body_composite_v1`), instead of the hash of the program file alone.
- P5-1 (F-18, F-26): the `cea_python` backend always uses the database of the official CEA package. `cea` is imported without its automatic database loading (`CEA_SKIP_INIT`, set only for that import), and the package `thermo.lib` is loaded explicitly (`trans.lib` only with `transport`). `thermo.lib` / `trans.lib` in the working directory or in `CEA_DATA_DIR` are no longer read; they are listed in the new warning `W_EXTERNAL_CEA_DATABASE_IGNORED`. Before, such a file was read by `import cea` while the cache key and the provenance named the package database, and a damaged `trans.lib` there ended the process even with transport off. A process whose `cea` was already loaded with another database stops with `E_CEA_DATABASE_ALREADY_INITIALIZED` (`CEADatabaseError`, exit code 3). `thermochemistry.database_identity` records the full SHA-256 (was a 16-digit prefix) and the ignored files. The cache key contains the database digests and no paths (`cea_module_path` removed), so all `cea_python` cache keys change once; with the package database the results are unchanged (golden g2 `p_max_Pa` bit-identical).
- P5-2 (F-19): `thermochemistry.cea_python.ions = true` is rejected as a configuration error `E_IONS_NOT_SUPPORTED` (`ConfigurationError`, exit code 2), also by `--validate-config` and by `gribs.run_simulation`, before any CEA call. Before, the configuration was reported valid and the run ended with SIGSEGV in `cea.EqSolution` (the reactant mixture is built without ions, so CEA found different element lists). The option is still read and still part of the cache key; `ions = false` results, cache keys and provenance are unchanged. Other backends do not read the option and do not reject it.
- P5-3 (F-06): a run whose eroding throat area exceeds the fixed exit area (At > Ae) records the first time of it in the new event `event_times.throat_exceeds_exit_s` (an empty list when it does not occur, like the other events) and adds the warning `W_THROAT_EXCEEDS_EXIT_AREA`. Before, such a run gave no signal although the model is outside its domain there (the nozzle is then computed with the exit as the smallest section). The comparison is made on the radius, Rt > Rt0·√ε, without a tolerance, so a nozzle with ε = 1 and no erosion is never reported (an area comparison would be one ulp off for golden g1). The time is located on the dense solution after the integration. Nothing else changes: the run continues, the warning does not change the run verdict or the exit code, and all computed values are unchanged (golden g1–g8: time histories bit-identical, summaries identical apart from the new empty event). The thrust and mass-flow jump by At/Ae at an unchoking with At > Ae (F-25) is not changed.
- P5-4 (F-02): the erosive-burning burn rate is solved with Newton's method from an upper bound of the root, to a relative step of 1e-13 followed by one more step. Before, a damped fixed-point iteration stopped after 60 steps and returned its last value without notice; for an erosive fraction (r − r0)/r above about 0.3 that value had not converged (relative error about 1e-10 at 0.48, 1e-6 at 0.75 and 0.8 % at 0.999). If the root is not found (at most 100 steps), `burn_rate` raises the new `ErosiveRootNotConvergedError` (`E_EROSIVE_ROOT_NOT_CONVERGED`, a `GribsError`) and returns no value; the command line reports it as a simulation failure with exit code 4. The erosive-burning equation, its coefficients and the 0.8 exponent are unchanged. Runs without erosive burning are unchanged (golden g1–g8 bit-identical); with erosive burning the burn rate changes by the former iteration error.
- P5-5 (F-16): the summary (`results` in `summary.json`, `Result.summary`) has six run-state keys at its top level: `solver_completed`, `mass_consistency_passed` (post-run mass consistency and mass ledger), `nominal_termination_reached` (burnout, then ambient pressure or no blowdown), `model_domain_passed` (no At > Ae and no `E_OUT_OF_VALIDATED_RANGE`), `warnings_present` and `results_usable` (the first four together). A run that stops with an error has no summary and gets no keys. New warnings: `W_NON_NOMINAL_TERMINATION` (any end other than the nominal one, e.g. a burning time limit or a burn ended at ambient pressure or by choking loss), `W_SUBSONIC_BURNING` (the nozzle was subsonic during part of the burning phase) and `W_PROPERTY_TABLE_EXTRAPOLATED` (the chamber pressure left the property-table range; clamped or extrapolated). Leaving the table range and subsonic burning are warnings only: they do not make `model_domain_passed` or `results_usable` false. Before, these states were visible only in `burn_stop_reason`, `blowdown_stop_reason`, `regimes_visited` and `property_extrapolation`, and `run_passed` was true for all of them. `run_passed`, the exit codes and all computed values are unchanged; the warnings and keys do not change the run verdict (golden g1–g8: time histories bit-identical, the old summary values identical; g1 and g2 now also report `W_PROPERTY_TABLE_EXTRAPOLATED` and are `results_usable = true`).
- P5-6 (F-11, F-12): `cstar_burn_interval_m_s` is now what its name says: the burning-phase integral of p0·At divided by the mass discharged up to burnout. Before, it was a copy of `cstar_eff_m_s`, whose denominator is the mass discharged over the whole run including the blowdown. Runs with a blowdown get a larger value (golden g3–g8: +0.31 % to +0.40 %); runs without a blowdown are unchanged. `cstar_eff_m_s` and `legacy_mixed_interval_cstar_m_s` keep the mixed definition, and `Isp_s` keeps the initial-propellant-mass basis (their values are unchanged). New key `Isp_discharged_mass_s`: total impulse per discharged product mass. The definitions are in README, "Effective c* and Isp definitions". Time histories, `run_passed` and the exit codes are unchanged; the tracked reference outputs `results_golden_g*/summary.json` were not regenerated.
- The post-run mass-consistency tolerance is now `max(1e-6, 100 * relative_tolerance)` instead of the fixed 1e-6 (the propellant ledger already used `max(1e-9, 100 * rtol)`). The default `relative_tolerance = 1e-10` gives the same tolerance as before; only a looser `relative_tolerance` widens it (measured: with rtol = 1e-6 golden g2-g6 exceeded the fixed 1e-6). `summary.json` `post_run_consistency` gains `tolerance_formula` and `rtol`.
- `temperature_efficiency` (`eta_T0`) must now lie in (0, 1] (listed under Breaking). Values above 1 (accepted up to 1.5 before) put T0 above the CEA adiabatic (HP equilibrium) temperature and are rejected with a configuration error (exit code 2); use `eta_T0 <= 1`, 1.0 being the standard model. All configurations in this repository use 1.0, so the golden cases are unaffected. `W_THERMAL_EFFICIENCY_PARTIAL` is unchanged for `eta_T0 < 1`.

### Added

- Python interface: `gribs.run_simulation`, `gribs.Result`, `gribs.__version__` (README, "Python API", with its limits).
- Tests: guard tests for the package split (patch targets, re-exports, module ownership, thermochemistry backend state, output version) and acceptance tests of the Python interface.
- A run that crosses `p_fit_min` / `p_fit_max` (`thermochemistry.outside_range_policy = "clamp"`) now also reports the warning `W_PROPERTY_TABLE_RANGE_CROSSED` in `summary.json` (`warnings`, with the restart records in `context`); previously only the stderr line existed. The summary schema and CSV format are unchanged.
- `W_PROPERTY_TABLE_EXTRAPOLATED` (P5-5) is the single producer of this warning; the A-9 version of it is not kept. Two items of A-9 are added to it: the `context` gains `points_total` (number of sampled points) and `basis` (`sampled_history_all_phases`: the decision covers the whole sampled history, burning and blowdown), and the message names the configuration keys that widen the table (`thermochemistry.pressure_range.minimum_Pa` / `maximum_Pa`). Measured: golden g2 spends 84 % of the burn above the 8 MPa table limit; g3-g6 stay inside. No number changes. A-9 is not released, so no external consumer of its other context key names exists.
  Context keys after the integration: `policy`, `points`, `fraction`, `property_range_min_Pa`, `property_range_max_Pa`, `pressure_min_Pa`, `pressure_max_Pa` (P5-5) and `points_total`, `basis` (A-9). The other A-9 key names (`property_policy`, `points_outside`, `fraction_outside`, `table_min_Pa`, `table_max_Pa`, `history_min_Pa`, `history_max_Pa`) are equivalent to the P5-5 keys and are not used.
- `append_migration_model_change_warning(summary, migration_notes)`: the logic that adds `W_MIGRATION_MODEL_CHANGE` is now a function in `gribs.simulation.postprocess`; `gribs.cli.main` and `gribs.run_simulation` both call it (their `summary.json` is unchanged) and a caller that runs `summarize()` itself on a migrated configuration can pass `LoadedConfiguration.migration_notes` to get the same warning.
- New tests: `tests/test_v043_anchor.py` (the current program reproduces the published v0.4.3-alpha, taken from the git tag, for a condensed AP/Al/C7H8 case: all total quantities equal to 1e-9; measured difference 0) and `tests/test_wide_table_cases.py` with the non-frozen wide-table variants in `cases/wide_table/` (golden g2 / g5 with a larger `maximum_Pa`, runs entirely inside the table).
- A-6 stage 2: an opt-in energy mode. A configuration with an `energy_model` section is run with a chamber energy balance (state: total energy and element inventories; pressure and temperature recovered from them) instead of the pressure law of the chamber-property table. Without that section nothing changes: legacy runs give the same files and values, the same exit codes, and no new summary key. The program version is `0.7.0-alpha` and the schema version is unchanged; the section is optional, energy mode is experimental (see "Release identity"), and an energy run adds keys (below) that a legacy run does not have.
- Scope: energy mode is verified on synthetic fixtures only; the number of cases qualified with a real propellant is 0. Results are not compared with measured data, nor (for a condensed volume) with the legacy model. See "Energy mode" in `MODEL_LIMITATIONS.md`.
- New configuration keys, all under `energy_model`: `initial_fill` (`temperature_K`, `composition`, `element_tolerance`), `wall` (`adiabatic`, `heat_rate_W`), `burn_surface` (`form`, `grain_far_temperature_K`, `solid_enthalpy`), `condensed` (`volume`, `phases`, `transitions`), `recovery` (`phase_fraction_tolerance`, `root_tolerance`, `plateau_edge_tolerance`, `temperature_search_K`, `start_temperatures_K`) and `propellant_formulas` (explicit formulas of the reactants; required to run). There is no key for the density of the solid: `Config.rho_p` is used.
- The CEA TP provider of the energy mode solves each state on a new `EqSolution`: a reused one failed at a solid-to-liquid change of Al2O3 and, after a failure, returned a `gamma_s` below 1 with the other values unchanged (report 198). The TP cache schema is now 3; earlier TP cache files are not read.
- Known limits of energy mode (held items H-19 to H-22 in contract 164 section 11): the `gamma_s` of states with condensed Al2O3 has not been checked against an independent value and a run through the melting plateau with the CEA provider has not been tested (H-19); the remaining history dependence of the CEA solve (H-20); the tolerance of the t = 0 latent-heat check and the status of `L_calc` as an approximation (H-22). H-21 records, for a separate U-ID, that the legacy chamber-property table solves its pressure grid on one reused `EqSolution`; it is outside A-6. `E_cv` is treated as the internal energy (held item H-05).
- `gamma_s` of the nozzle flow is the equilibrium value of the CEA TP solution (and the configured `reference_gamma` for `reference_constant`); a value that is not finite or not above 1 stops the run.
- New outputs of an energy run: `energy_time_history.csv` (columns with units, and the closure residuals), and in `summary.json` the top-level keys `model_mode = "energy"` and `energy_model` (scope, interpretation, definition of `H0_out`, held items adopted, `gamma_s` range, provenance, settings, closure threshold and `legacy_outputs_not_produced`). The legacy figure and diagnostics are not produced, and the command line and the summary say so. `gribs.run_simulation` runs an energy configuration and returns a `Result` whose `summary` also holds `model_mode` and `energy_model`.
- Rejected in energy mode (the main items; the full list is item 9 of "Energy mode" in `MODEL_LIMITATIONS.md`): an igniter (`E_ENERGY_MODE_IGNITER_REJECTED`), `equilibrium_pressure_diagnostic` other than `off`, `temperature_efficiency` other than 1, an initial fill that is not the products of the main propellant (an air fill), and `--selftest`, `--dump-thermo`, `--no-cache` or `--allow-verification-failure` with an `energy_model` section.
- The energy-mode closure threshold (normalised residuals within `1e-6`) is provisional (held item H-09); it is a pass/fail threshold, not a claim of accuracy.
- `reference_constant` in energy mode uses the test convention `h(T_ref) = h_s(T_grain,inf)`; it is for tests only.
- Exit codes of energy mode for failures outside the model: a failure to write the TP cache stops the run with code 3 (`E_THERMO_CACHE_WRITE_FAILED`; the cache directory is created first, as for the legacy cache); an unexpected exception ends with code 4 (`E_ENERGY_UNEXPECTED_ERROR`, traceback on stderr; the Python API raises the exception unchanged); a failure to write the output files ends with code 4 (`E_ENERGY_OUTPUT_WRITE_FAILED`), not code 1, which stays the closure failure; and the run is limited to 300 s of wall time over the whole run, as the legacy model (`E_INTEGRATION_BUDGET_EXCEEDED`, code 4).

### Documentation

- README: package layout, quick start, Python API; G0 approval of the v0.6.2-alpha release commit `3c0c98c`; G0 records in Release assets and in `docs/G0/`; the small margin of the total-mass-consistency check, the CI environment and the cache-key path (GitHub Issue #10, items 1–3; the issue stays open). The v0.6.2-alpha section no longer says "The README states that ...".
- MODEL_LIMITATIONS.md: G4b has not been done because no usable public data was found.
- MODEL_LIMITATIONS.md item 9 and README, "Known limitations": the At > Ae event `event_times.throat_exceeds_exit_s` and the warning `W_THROAT_EXCEEDS_EXIT_AREA` (P5-3).
- README, "Run-state keys": the six run-state keys of P5-5. `summary.txt` prints them in a new `[ run state ]` section and lists every warning code of the run in a new `[ warning codes ]` section (display only; `summary.json` and all computed values are unchanged).
- MODEL_LIMITATIONS.md item 5 describes the erosive-burning model as implemented (F-01, documentation only): one aft-end total mass flux, applied to the whole burning surface; not a port-average model; the unit of alpha.
- `docs/G0/G0_APPROVAL_3c0c98c_2026-11-07.txt`: the G0 approval record of v0.6.2-alpha with an English summary.
- `docs/G0/G0_APPROVAL_2bd5ec5_2026-11-19.txt`: the G0 approval record of revision `2bd5ec5` (A-6 stage 2) with an English summary. The opening paragraph of this `[Unreleased]` section, README "Validation status" and `CONTRIBUTING.md` (version-independent commands) are updated to match; no code or test file is changed.
- README, CONTRIBUTING and RELEASE_CHECKLIST: the version, the program file name and the experimental status of energy mode; CONTRIBUTING lists `pytest -q` among the required checks.

### Notes

- Warning-code vocabulary: `W_MIGRATION_MODEL_CHANGE` is the implemented code for a configuration migration that changes the physical model (the command line and `gribs.run_simulation` add it; a caller that runs `summarize()` itself uses `append_migration_model_change_warning`). `W_MASS_BASIS_CONFIG_MIGRATED` (improvement plan candidate) is not implemented and is covered by `W_MIGRATION_MODEL_CHANGE`; `W_DEPRECATED_MOLECULAR_WEIGHT_KEY` (review proposal) was not adopted: `gas_phase_M` is a frozen compatibility token accepted without a warning.


## [v0.6.2-alpha] - 2026-11-07

Patch release of v0.6.0-alpha "Keystone". Numerical results are unchanged; a model-applicability warning is added and the README G0 text is corrected. Status: unchanged from v0.6.1-alpha (physical validity not established; G4a not passed; G4b and G5 not complete). The G0 decision for the v0.6.2-alpha release commit is stated in the release notes.

### Release identity

- `PROGRAM_VERSION` is `0.6.2-alpha`; `--version` reports `GRIBS 0.6.2-alpha`.
- The program file is renamed from `GRIBS_v0.6.1-alpha.py` to `GRIBS_v0.6.2-alpha.py`. Scripts that call the old file name must be updated.
- The configuration schema is unchanged: `SCHEMA_VERSION` stays `0.5.0-alpha`.

### Added

- Warning `W_HIGH_CONDENSATE_G4B_UNVALIDATED` (severity `warning`): reported when `validation.model_status` is `approximate_with_limitations` and the thermochemistry table reaches `Yg_min <= 0.80` (the high-condensate band). It states that reproduction of reported or experimental data (G4b) has not been done for this band. It is reported together with `W_HIGH_CONDENSATE_MODEL_LIMITATION`, which continues to describe the unmodelled two-phase physics. `model_status`, its thresholds (0.99 / 0.65), the run verdict, the exit codes, the numerical results, the configuration schema and the thermochemistry cache are unchanged. Out-of-scope tables (`Yg_min <= 0.65`) keep stopping with `E_OUT_OF_VALIDATED_RANGE` and do not get the new warning. Golden cases g4 and g5 now report it; their values are unchanged.

### Tests

- The two model-applicability warning tests expect the new warning in their exact warning list. New boundary test at `Yg_min` = 0.65 / 0.80 / 0.8001: the warning is present at 0.80, absent at 0.8001, absent for `out_of_scope` at 0.65, and never duplicated.

### Documentation

- README "Validation status": G0 is described as approved for the v0.6.1-alpha release commit `cf91f97` (as well as `4e7896a`); the earlier text said that this approval was still to be decided.
- README "Known limitations" and MODEL_LIMITATIONS.md describe the condensed-phase scope bands and the two high-condensate warnings.

## [v0.6.1-alpha] - 2026-11-06

Patch release of v0.6.0-alpha "Keystone". The simulation code is unchanged
apart from the version identifiers and one source comment; the default
configuration, the golden set and the documentation change. Status:
unchanged from v0.6.0-alpha (physical validity not established; G4a not
passed; G4b and G5 not complete). G0 for the v0.6.1-alpha release commit is
decided by the maintainer separately; see the README section
"Validation status".

### Release identity

- `PROGRAM_VERSION` is `0.6.1-alpha`; `--version` reports `GRIBS 0.6.1-alpha`.
- The program file is renamed from `GRIBS_v0.6.0-alpha.py` to
  `GRIBS_v0.6.1-alpha.py`. Scripts that call the old file name must be
  updated.
- The configuration schema is unchanged: `SCHEMA_VERSION` stays
  `0.5.0-alpha`.
- A source comment no longer refers to `VALIDATION_REPORT.md`, which does not
  exist; it refers to the README section "Validation status".

### Changed

- The default configuration `gribs_config.json` uses graphite `C(gr)` instead of `C`. In the NASA CEA database `C` is gaseous atomic carbon (about +59.67 MJ/kg), which made the reactant enthalpy strongly positive and the default results non-physical (CEA HP at 30 bar: chamber temperature 3678 K and `c*` 1901 m/s with `C`; 2138 K and 1330 m/s with `C(gr)`). Results of the default configuration change accordingly. With `C(gr)` the minimum gas mass fraction of the default configuration is about 0.987, below the in-scope threshold 0.99, so its `validation.model_status` is `approximate_with_limitations` (previously `in_scope_not_validated`) and the run reports the warning `W_HIGH_CONDENSATE_MODEL_LIMITATION` in addition to `W_TWO_PHASE_NOZZLE_APPROXIMATION`. `examples/example_config.json` already used `C(gr)`.
- The notes of `gribs_config.json` are updated: they no longer describe the file as a v0.4.3-alpha configuration, no longer say that the backend is left empty, and no longer refer to `VALIDATION_REPORT.md`, which does not exist.

### Documentation

- README, MODEL_LIMITATIONS.md: the outside-range setting is named by its JSON key `thermochemistry.outside_range_policy` (previously the internal name `property_policy` was used, which is not accepted in a configuration file); the README "Configuration" section describes it and lists the `two_phase_model` section.
- README, MODEL_LIMITATIONS.md: GRIBS does not check whether a composition is plausible. The shape of the pressure and thrust histories is set mainly by the grain geometry and the burn law; with these fixed, normalized pressure histories of different compositions nearly overlap. The README explains the CEA species names `C` / `C(gr)` and `AL` / `AL(cr)`.
- README: golden cases g3 and g6 use gaseous `C`; they are kept unchanged as numerical regression references.
- README "Validation status": G0 is described for the v0.6.0-alpha release commit `4e7896a` (797 tests), for which it was approved after the v0.6.0-alpha entry below was written; the v0.6.1-alpha changes are stated as not covered by that approval.

### Tests

- New golden cases g7 and g8 (`cases/golden/g7_low_condensed_graphite.json`, `g8_cd_nozzle_blowdown_graphite.json`): g3 and g6 with graphite `C(gr)` instead of gaseous `C`, otherwise identical (carbon density 2200 kg/m³ as in g3 and g6). Their values are frozen in `golden_values.json`; the entries of g1-g6 are unchanged. They have no recorded output directory.
- The golden regression test also compares `two_phase_mode` and `two_phase_active` with the frozen values (previously recorded but not checked).
- `test_cd_nozzle_transition_classification` reads a dedicated fixture, `tests/fixtures/cd_nozzle_transition_eps4.json` (the v0.6.0-alpha default configuration with Ae/At = 4), instead of the default `gribs_config.json`. Its frozen jump values are unchanged, and it no longer depends on the default configuration.

## [v0.6.0-alpha] "Keystone" - 2026-11-05

**Consistent Thermochemistry Foundation.** First public release after
v0.4.3-alpha. v0.5.0-alpha (below) was an internal Phase A baseline and was
not published; this release contains it, the A-5.1-5 to A-7 changes listed in
`CHANGELOG_v0.5.0-alpha_A5.1-5_to_A7.md`, the A-8 golden regression cases, and
the changes in this section.

Status: alpha research software. Physical validity has not been established.
Gate G4a (comparison with the CEA reference `c*`) has not passed and is
documented as a known limitation with its definition and tolerance unchanged;
G4b and G5 are not complete. G0 (reproducibility) was approved for the code
basis `6ec2e6b` only, and G1 (CEA semantics) within a limited scope. See the
README sections "Validation status" and "Known limitations". Stopping at the
property-table range (M3), the safe output mode, and the Phase B work (B1,
B2-C, B2-D) are not included.

### Release identity

- `PROGRAM_VERSION` is `0.6.0-alpha`; `--version` reports `GRIBS 0.6.0-alpha`,
  and `summary.json`, `summary.txt` and the figure note show the new program
  version.
- The program file is renamed from `GRIBS_v0.5.0-alpha.py` to
  `GRIBS_v0.6.0-alpha.py`. Scripts that call the old file name must be
  updated.
- The configuration schema is unchanged: `SCHEMA_VERSION` stays
  `0.5.0-alpha`, so existing v0.5.0-alpha configurations, the golden and
  reference cases, and the chamber-property cache keys are unaffected.

### Fixed (late Phase A)

- The ODE integration no longer stalls at the property-table limits. With `property_policy = "clamp"` (table backends) dp/dt jumps at `p_fit_min` / `p_fit_max`; LSODA could shrink its step to ~1e-10 s there and, depending on its history, never finish (observed for g2 with a 1e-13 perturbation of the gamma_s table). The integration now ends a segment at each crossing of a table limit and continues with a fresh solver from the crossing state. Runs that never cross a limit, and the reference_constant backend, are integrated exactly as before. A run that restarts writes one diagnostic line `INTEGRATION_TABLE_RESTARTS {...}` to stderr; the summary and CSV formats are unchanged.
- Safety limits for one run: 2,000,000 right-hand-side evaluations, 300 s of wall time and 10,000 restarts at the table limits. Exceeding one stops the run with `E_INTEGRATION_BUDGET_EXCEEDED` (exit code 4) instead of running without end.
- Run outputs are kept when the comparison-only CEA theoretical diagnostics
  fail or are incomplete. Previously a failed diagnostic raised `KeyError`
  after the simulation and before any output file was written. The status is
  reported as `cea_theoretical_status` (`not_requested` / `ok` / `failed` /
  `incomplete` / `invalid`); no CEA value is substituted, and the simulation
  results and the run verdict are not affected.
- A gas-mass-fraction value whose `__float__` raises is reported as a
  structured phase-fraction error instead of an unhandled exception.
- Non-finite numbers are rejected before any calculation:
  - configuration files: the non-standard JSON constants `NaN`, `Infinity`
    and `-Infinity` are rejected (exit code 2);
  - any non-finite number in a configuration document, including values such
    as `1e999` that overflow to infinity and values in disabled sections, is
    rejected with its path;
  - `validate()` rejects non-finite values in `Config` fields, including
    NumPy scalars, 0-d arrays and `Decimal` values; finite values are never
    converted.
- The chamber-property cache is written atomically: a temporary file in the
  cache directory, attributes of an existing cache copied first, content
  synced, a new cache published without replacing an existing name, and the
  directory synced. A write failure stops the run with exit code 3 and the
  structured error `E_THERMO_CACHE_WRITE_FAILED`; there is no fallback to an
  in-place write. If syncing the directory is not supported, the run
  continues with `W_THERMO_CACHE_DURABILITY_NOT_GUARANTEED`. Operating
  assumptions, compatibility notes and untested conditions are in the README.

### Changed (tests)

- The golden regression test checks the three residual metrics (propellant mass balance, total mass consistency, maximum condensed mass fraction) against absolute bounds equal to the program's verification thresholds (mass-ledger propellant gate max(1e-9, 100 x rtol); post-run mass tolerance 1e-6; phase-fraction rounding tolerance 1e-12 around the golden value) instead of a relative 1e-9 comparison with the frozen values. These residuals are round-off level: a last-digit difference of the CEA table (for example on another CPU) changed them by tens of percent and failed CI on Python 3.13 while every physical metric stayed within its tolerance. Physical and timing metrics and the golden values are unchanged.

### Changed

- `validation.model_status` no longer reports `validated_in_scope`, because no
  external or experimental validation is linked yet (A-5.1 G4a/G4b open).
  The rules are checked in order; the first match wins:
  `single_phase_legacy` -> `regression_comparison_only`;
  two-phase not active -> `in_scope_not_validated`;
  `Yg_min <= 0.65` -> `out_of_scope`; `Yg_min <= 0.99` ->
  `approximate_with_limitations`; otherwise `in_scope_not_validated`.
  The thresholds and the `out_of_scope` / `approximate_with_limitations`
  results are unchanged.
- `validation.semantic_status` no longer reports `pass` from the cache schema
  number alone. A schema-4 CEA table without a linked semantic probe now
  reports `schema_ok_semantic_probe_not_linked`. Older schemas still report
  `fail`. `semantic_status_basis` and `model_status_basis` state what each
  status is based on.
- Corrected the wording of the `M` description, the `cea_py_molecular_weight`
  parameter text, and the `total_MW` rejection message. They now say M_CEA
  (`EqSolution.M`, kg-total per kmol-gas), not a gas-phase mean molecular
  weight. The token `gas_phase_M`, the rejection of `total_MW`
  (`ConfigurationError`), and the cache key are unchanged.
- `diagnostics.density_note` now describes `EqSolution.density` as total
  mixture mass per gas-phase volume (condensed volume neglected).
- `validation.semantic_status` now depends on the backend kind (cleanup P3).
  The thresholds are unchanged.
  - Backends that do not use CEA report `not_applicable_no_cea_table`. Before,
    `reference_constant` reported `fail` and the synthetic self-test backend
    reported `schema_ok_semantic_probe_not_linked`.
  - CEA table backends keep `schema_ok_semantic_probe_not_linked` for schema
    >= 4 and `fail` for schema < 4.
  - A missing or non-numeric `cache_schema` now reports `fail` with an
    "unknown cache schema" basis, instead of raising.
  - `status_previous_tokens.semantic_status` still reports what the former
    rule gave (`fail` for an unknown schema).
- `semantic_status_basis` and `model_status_basis` now describe the branch
  actually taken, instead of one fixed sentence.
- `diagnostics.sonic_velocity_status` is now classified from the stored
  column with `UNAVAILABLE` / `AVAILABLE` / `INVALID`; `PARTIAL` is replaced
  by `INVALID`. A value that cannot be converted to a float (for example an
  integer beyond the float range) is reported as `INVALID`. The
  classification never raises.
- In the text summary, the table pressure and Yg ranges are labelled
  "[not validated]".
- Thermochemistry cache files are never written or rewritten by these
  changes. The cache key, schema 4 and stored contents are unchanged.
  A reused cache keeps the diagnostic text its writer stored.
- The self-tests now build every comparison backend with an explicit
  two-phase mode, independent of the mode of the configuration they were
  started with (cleanup P4).
  - The legacy side of the homogeneous/legacy comparison uses a backend built
    in `single_phase_legacy` mode, so its legacy branch is exercised. That
    branch's recursion (fixed by P2) previously went undetected.
  - Simulation results and output fields are unchanged.

### Added

- Added machine-readable `W_HIGH_CONDENSATE_MODEL_LIMITATION` and
  `W_TWO_PHASE_NOZZLE_APPROXIMATION` diagnostics for active two-phase runs.
- Included the warnings and their numerical context in the text and JSON
  summaries. The warning-only cases do not change the physical model or run
  verdict.
- Added `W_THERMAL_EFFICIENCY_PARTIAL` when a CEA backend applies `eta_T0 != 1`:
  it explains that CEA HP properties are not re-solved after temperature scaling,
  so direct density, sonic-velocity, and CEA-performance comparisons are not
  like-for-like. This is diagnostic only; it does not change the run verdict.
- Added `E_OUT_OF_VALIDATED_RANGE` as a pre-integration gate when an active
  homogeneous-equilibrium property table has `Yg_min <= 0.65`. The error code
  and context are emitted to stderr; self-test and thermo-dump diagnostic modes
  remain available.
- Added `E_PHASE_FRACTION_VALIDATION_INVALID`, distinct from
  `E_OUT_OF_VALIDATED_RANGE`. It is raised when an active two-phase backend
  reports a gas mass fraction range that is missing, non-numeric, non-finite,
  or outside `0 < Yg_min <= Yg_max <= 1`. The pre-integration gate and direct
  `summarize()` calls both raise it; no default range is assumed. Legacy mode
  and backends without two-phase support do not use the range. The
  `reference_constant` backend now states its analytic range explicitly
  (`Yg = 1`, `Yc = 0`, matching `phase_fractions()`).
- Added `E_OLD_THERMO_CACHE` when the exact matching schema-3 cache is found
  under its legacy key, preventing a silent rebuild after the schema-4 key
  change. The error includes structured path/schema context; unrelated old
  cache entries do not block a run, and explicit rebuild/cache-disabled paths
  remain available.
- Added `E_THERMO_MASS_BASIS_INVARIANT_FAILED` checks for pressure-grid shape,
  finiteness, positivity and ordering; `R_eff*M_CEA = Ru`,
  `M_CEA*n_gas_per_kg_total = 1`, `psi = R_eff*T_used`, and phase-fraction
  sum and physical ranges. CEA tables now persist the semantics tag
  and independent `n` column; compatible pre-tag schema-4 caches remain readable
  after the numerical invariants pass.
- Added structured `E_GAMMA_S_BELOW_UNITY` when generated, cached, or interpolated
  `gamma_s <= 1`; it reports invalid pressure interval(s), gamma range, and cause
  instead of clipping or returning a generic property error.
- Added the Q18 mass-ledger CLI contract: one `W_MASS_LEDGER_FAILED` warning,
  exit code 5 for a ledger-only failure, and `--allow-verification-failure`
  limited to that case. Other verification failures remain exit code 1, and
  normal-run diagnostics are written before the exit.
- `validation.status_previous_tokens` (plus `MODEL_STATUS_PREVIOUS_TOKENS` and
  `SEMANTIC_STATUS_PREVIOUS_TOKENS`) maps each new status token to the token
  that earlier versions reported, so existing readers can compare.
- Correctly named `property_validation` keys
  `equilibrium_molecular_weight_min_kg_kmol` / `_max_kg_kmol`. The former
  `gas_phase_molecular_weight_*` keys keep the same values and are listed in
  `deprecated_keys`.
- `diagnostics.sonic_velocity_status` (`AVAILABLE` / `UNAVAILABLE` /
  `PARTIAL`) and `sonic_velocity_note`; the stored sonic column is unchanged.
- `n_gas_per_kg_total_definition` (kmol-gas per kg of total products,
  `M_CEA = 1/n`) and a unit statement in `molecular_weight_definition`.
  Nothing is renamed.
- `semantic_definitions` in the CEA backend metadata, `summary.json` and the
  thermo dump. It gives the running code's definitions of density, `n` and
  the sonic-velocity status, and observable facts about the table in use:
  `table_source`, `table_fields_missing`, and
  `table_density_note_matches_current`. A cache's creation date is not
  inferred.
- `validation.table_pressure_range_Pa`, `validation.table_Yg_range` and
  `validated_range_basis`.
  - `table_*` are filled only for a backend with a chamber-property table and
    a complete, finite Yg range; otherwise they are null.
  - `validated_range_basis` states what `validated_pressure_range_Pa` /
    `validated_Yg_range` are: the table range, or the stated analytic range
    of `reference_constant` (`[1, 1]`), or defaults. It never claims a
    validated range.
  - The values of `validated_pressure_range_Pa` and `validated_Yg_range` are
    unchanged.

### Fixed

- `--backend` now validates the configuration that will actually run:
  - The legacy/homogeneous exclusion, the sections each backend requires, and the cache
    settings apply to the overriding backend.
  - `--validate-config` reports invalid combinations (exit code 2).
  - The file is first read on its own. Errors found in that step are reported first, with
    the same message as without the override.
  - Value checks (for example, `p_a >= p_fit_min`) run afterwards on the effective
    configuration. With several problems, the order of validation decides which error
    appears first.
  - Overriding to `reference_constant` keeps the documented Phase A-5 defaults when the
    section is absent. A partial section in a file written for another backend is still
    completed with the same defaults, as before.
  - In the tested conditions, numerical results before and after the change were
    identical. See `verification/cli/CLI_BACKEND_OVERRIDE_ADR.md`.

### Validation

- Added unit coverage for warning scope, duplicate suppression, and the
  round-off threshold used to avoid a false nozzle warning at machine precision.
- Added phase-fraction validation tests:
  - missing, non-numeric, NaN/inf, and out-of-range Yg on an active two-phase
    backend, through the gate, `main()`, and direct `summarize()`
  - legacy mode and backends without two-phase support are not affected
  - genuine out-of-scope classification is unchanged
  - the reference backend's analytic phase fractions
- Added targeted coverage for matching legacy-cache rejection, structured error
  context, unrelated-cache false-positive avoidance, and rebuild/cache-disabled
  escape paths.
- Added corrupted-cache probes for the mass-basis identities, semantics-version
  mismatch, structured stderr output, and compatibility with earlier schema-4
  caches that lack the additive semantics-version and `n_gas_per_kg_total` fields.
- Added `W_THERMAL_EFFICIENCY_PARTIAL` scope, direction, idempotence, non-verdict,
  and summary-text coverage.
- Added generated/cache/interpolated probes for `gamma_s <= 1`, disjoint invalid
  pressure intervals, structured stderr context, and no-silent-clipping behavior.
- Added Q18 tests for single-warning idempotence, ledger-only exit code 5,
  explicit ledger-only downgrade, non-overridable gates, and diagnostic files
  written before exit.
- Added CLI `--backend` override tests: two-stage validation, the same first error with
  or without an override, reference defaults for an absent or partial section, the
  backend value in the file, and migrated v0.3.0/v0.4.3/v0.4.4 documents.
- Added semantic-label regression tests (`tests/test_cleanup_semantic_labels.py`)
  and G3-b falsification tests (`tests/test_a5_1_g3b_falsification.py`).
  They cover status tokens and previous-token mapping, unchanged `total_MW`
  rejection, deprecated aliases, and the density/sonic/`n` definitions.
  Evidence tool: `tools/a5_1_cea_semantic_probe.py` (independent CEA probe for
  G1). It produces evidence only and does not approve G1.
- Added `tests/test_cleanup_p3_compat.py`, which covers:
  - per-backend semantic status and its basis
  - unknown cache schemas
  - sonic-column classification, including non-convertible entries and a
    reused cache with altered fields
  - checks that the cache file's bytes and mtime are unchanged
  - range fields with incomplete Yg ranges and the reference analytic range
  - summary and thermo-dump outputs
- Updated the semantic-label tests.
- Added a direct-`summarize()` check for legacy and two-phase-inactive runs.
- Added `tests/test_selftest_backend_modes.py`.
- Added `tests/test_n6_homogeneous_equals_legacy_totals.py` (10/09 N-6).
  - On g4 and g5, the homogeneous model equals `single_phase_legacy` in total
    quantities.
  - Each mode generates its own CEA table (the cache key includes the mode).
  - The test checks that the two stored tables are identical apart from
    `cache_key`.
  - This depends on the P2 recursion fix.
- The golden regression test now writes its outputs under pytest's
  `tmp_path` (cleanup P5).
  - For the `cea_python` cases (g2-g6), the CEA cache directory is set
    explicitly to `tmp_path/results_golden_<id>/thermo_cache`. The
    `reference_constant` case (g1) has no cache.
  - The tracked `results_golden_*` directories and the frozen inputs are no
    longer written by test runs.
  - Golden values are unchanged.

## [v0.5.0-alpha] - 2026-10-02

### Changed

- Aligned the program identity, configuration schema, command examples, and
  generated result metadata with `GRIBS_v0.5.0-alpha.py`.
- Promoted `gribs_config.json` to the native `0.5.0-alpha` schema.
- Added the explicit homogeneous-equilibrium two-phase configuration to the
  native `0.5.0-alpha` configuration.
- Added an auditable `0.4.4-alpha` to `0.5.0-alpha` configuration migration
  that preserves all physical and numerical settings.
- Preserved staged migration from `0.3.0-alpha` through `0.4.3-alpha` and
  `0.4.4-alpha` to `0.5.0-alpha`.
- No calculation model, physical equation, or numerical integration setting
  was changed by the A-0 version-alignment work.

### Validation

- Python syntax compilation completed successfully under Python 3.14.4.
- `--version` reports `GRIBS 0.5.0-alpha`.
- The native `0.5.0-alpha` configuration validates without migration
  warnings.
- A legacy `0.4.3-alpha` configuration migrates successfully through
  `0.4.4-alpha` to `0.5.0-alpha`.
- The standard `Ae/At = 1` self-test configuration passes all 15 checks.
- The complete internal-ballistics simulation and post-run conservation
  checks pass.
- The pre-A-0 and post-A-0 time histories have identical dimensions of
  8,690 rows by 37 columns.
- All 295,460 compared numerical CSV values are exactly identical, with
  maximum absolute and relative differences of zero.
- All common numerical values under `summary.json` `results` agree within a
  relative tolerance of `1e-12`.

### Known limitations

- The pre-existing C-D nozzle T4 failure at `Ae/At = 4` remains:
  mass-flow continuity is maintained, but the measured thrust jump is
  `1.04e+00`.
- The T4 issue is assigned to Phase A, A-2. It was reproduced before and
  after A-0 and was not introduced or modified by the version-alignment work.
- Alpha release; independent validation remains necessary before engineering
  or safety-critical use.

## [v0.4.3-alpha] - 2026-09-20

### Changed

- Updated the public program identifier to `GRIBS v0.4.3-alpha`.
- Updated the configuration schema identifier to `0.4.3-alpha`.
- Updated command examples and user-facing version strings to use `GRIBS_v0.4.3-alpha.py`.
- Corrected comments and documentation so that they accurately match the implemented behavior.
- Corrected the solver-facing thermochemistry interface documentation to state that property evaluations made by the ODE must be side-effect free and inexpensive.
- Clarified that `cea_legacy_executable` is a transitional compatibility backend retained for regression comparison.
- No changes were made to the core calculation logic relative to the supplied v0.4.2-alpha implementation.

### Thermochemistry changes relative to the v0.3 series

- Added the recommended `cea_python` backend based on the official NASA CEA Python package.
- Renamed the former `cea2` backend to `cea_legacy_executable`.
- Removed the manual `legacy_fit` gas-property backend.
- Added explicit, mandatory backend selection with no default and no silent fallback.
- Added backend-specific cache identities and consistency checks.
- Added thermochemistry package, library, database, and cache provenance.
- Added physical validation of pressure-indexed chamber-property tables.
- Added optional theoretical CEA rocket-performance diagnostics for comparison only.

### Configuration

- Updated `schema_version` to `0.4.3-alpha`.
- Standardized bulk solid-propellant density calculation as:

  ```text
  rho_p = packing_fraction / sum_i(w_i / rho_i)
  ```

- Clarified that CEA combustion-product gas density is never used as solid propellant density.
- Added strict validation of required fields, data types, numeric ranges, backend-specific options, and unknown keys.
- Added automatic migration support for the recognized v0.3 schema while reporting every migration action.

### Command-line interface

- Added `--backend` to override the configured backend for one run.
- Added `--validate-config` to validate the JSON configuration without initializing thermochemistry.
- Added `--dump-thermo` to export the pressure-indexed chamber-property table.
- Added `--no-cache` to force rebuilding of the chamber-property table.
- Added `--version` to report the installed program version.

### Outputs and diagnostics

- Expanded `summary.json` with program, Python, platform, dependency, configuration, cache, and thermochemistry provenance.
- Added explicit separation between GRIBS effective performance values and theoretical CEA diagnostic values.
- Improved the output figure layout and automatic fitting of the key-results panel.
- Renamed the default cache output concept from the v0.3 CEA-specific cache to a backend-aware thermochemistry cache.

### Compatibility

- The v0.4 configuration schema is not a drop-in replacement for the v0.3 schema.
- Normal v0.4 configurations must select either `cea_python` or `cea_legacy_executable`.
- The old backend name `cea2` is recognized only by the explicit v0.3 migration path.
- The removed backend name `legacy_fit` is rejected and is never replaced automatically.
- The established unsteady chamber-pressure, grain-regression, burn-rate, nozzle-flow, throat-erosion, and blowdown models are retained.

### Validation

- Python syntax compilation completed successfully.
- JSON syntax validation completed successfully.
- `--version` reports `GRIBS 0.4.3-alpha`.
- `--validate-config` accepts the supplied `0.4.3-alpha` configuration.
- Full numerical results still require validation in an environment with the selected NASA CEA backend and all Python dependencies installed.

### Known limitations

- Alpha release, not certified for safety-critical use.
- Chemical equilibrium does not represent finite-rate chemistry.
- Burn-rate and loss coefficients remain formulation-specific and hardware-specific empirical inputs.
- The constituent-density mixing rule assumes additive constituent volumes before packing correction.
- External executable compatibility must be validated by each user selecting `cea_legacy_executable`.

## [v0.3.1-alpha] - 2026-09-18

### Added

- Added a unified `gribs_config.json` file for all standard user inputs.
- Added selection between `cea2` and `legacy_fit` thermochemistry backends.
- Added propellant reactant composition, constituent density, and initial-temperature input in the unified JSON configuration.
- Added ideal additive-volume mixture-density calculation:

  ```text
  rho_ideal = 1 / sum_i(w_i / rho_i)
  ```

- Added packing-fraction correction for bulk propellant density.
- Added JSON configuration for the burn law, erosive burning, grain geometry, nozzle geometry, flow separation, throat erosion, environment, igniter, thermochemistry, solver, blowdown, and outputs.
- Added configuration source, original configuration, resolved runtime configuration, and derived inputs to `summary.json`.
- Added script-relative discovery of the default JSON file and local external CEA runtime.
- Added explicit reporting of ideal mixture density, packing fraction, and bulk propellant density.

### Changed

- Moved standard input management from source-level Python edits to a complete JSON configuration.
- Moved CEA reactants from a separate reactant JSON file into `gribs_config.json`.
- Made CEA2 a selectable JSON backend rather than a source-level selection.
- Changed the runtime `Config` dataclass into an internal resolved-configuration container rather than the standard user input surface.
- Made the output directory and output filenames configurable through JSON.
- Updated documentation and source comments for the v0.3 configuration architecture.

### Fixed

- Added the missing return value from CEA batch parsing.
- Added script-relative lookup for `fcea2` to support Visual Studio Code Run and arbitrary shell working directories.
- Added explicit executable-permission diagnostics on POSIX systems.
- Reduced each legacy CEA request to eight pressure points for compatibility with the tested `fcea2` output limits while retaining 81 total grid points.
- Removed obsolete source-level command-line override examples.
- Removed obsolete `--list_params` documentation and residual CLI handling.
- Corrected duplicate source section numbering.
- Clarified that CEA product-gas density is not solid grain bulk density.

### Preserved

The following established calculation logic was retained:

- unsteady chamber-pressure equation
- cylindrical-bore grain geometry
- Saint-Robert burn law
- optional Lenoir-Robert erosive burning
- choked and unchoked nozzle branches
- optional flow separation
- optional throat erosion
- post-burnout blowdown
- pressure-dependent gas-property interpolation
- LSODA, BDF, and Radau integration options
- mass and impulse quadratures as ODE states
- numerical self-tests and verification metrics

### External dependency notice

The legacy NASA CEA executable and databases are not distributed by GRIBS. Users selecting the `cea2` backend must separately provide compatible copies of `fcea2`, `thermo.lib`, and `trans.lib` and must comply with the applicable terms.

### Known limitations

- Alpha release, not certified for safety-critical use.
- External CEA compatibility must be validated by each user.
- The constituent-density mixing rule assumes additive constituent volumes before packing correction.
- Burn-rate and loss coefficients remain formulation-specific and hardware-specific empirical inputs.
