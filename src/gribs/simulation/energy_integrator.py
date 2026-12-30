"""Energy-mode integrator core (A-6 stage 2, C10; contract 164 sections 1b, 1c, 2b-4.1..2b-4.4, 3-B).

The state is [M, E_cv, x, Rt, m_out, impulse, m_gen, W_burn, H_out, Q]: the mass M and the total energy E_cv of the contents,
the burn depth x, the throat radius, the discharged and generated mass, the impulse, and three accumulators of the energy terms
(the net burn-surface term, the energy carried out by the discharge, the wall heat) that exist only so that the closure of
E_cv can be checked (energy/ledger.py).  The element inventories are B_e = M times the element fractions of the initial fill
(contract U1: the propellant and the initial fill have the same element fractions, so they stay fixed).

Each right-hand side recovers (p, T) from (E_cv, V_free, B_e) with energy/recovery.py, then
  burn rate         r = burn_rate(p)  (the legacy function of p and the geometry),
  burning mass flow mdot_burn = rho_p A_b r,   rho_p = Config.rho_p (the one density of the solid; B-15: no energy_model key),
  outflow enthalpy  h = u + p V_free / M = E_cv / M + p V_free / M   (the thermodynamic density of the gas mixture is M / V_free:
                    it is taken from the STATE, never from the settings),
  nozzle flow       NumericalPath.nozzle: nozzle_state_from_chamber (the closed form; the chamber state is the stagnation state, the
                    contents at rest; H0_out = h_cv, the stagnation enthalpy of the contents at rest, H-05), or, for the evaluations
                    that cross or start on a phase-transition plateau of a declared transition, the numerical isentrope
                    (energy/numerical_path.py; group H-I of U-H25-5),
  balance           first_law_rhs with the burn-surface net term of form (a), h_s at T_grain_inf (at p if p_ref is given);
                    with kappa_T or alpha_V given, the net term is mdot*u_s(T_grain_inf, p) (balance.u_s_compressible).
The solid density rho_p and the gas density M / V_free are two different quantities (contract 164 section 1c): they are not
compared, and each has one role, in a function of its own below.

The equilibrium provider and the element fractions are EnergyRunInputs: given by the caller, or built from the configuration
by energy/wiring.py (C11).  gamma_s of the nozzle flow is the equilibrium isentropic exponent of the provider's state (CEA
EqSolution.gamma_s, the legacy definition); a state without a finite gamma_s > 1 stops the run, and the range of gamma_s met by
a run is part of its provenance (gamma_s_min / gamma_s_max: the states off a plateau; on a plateau the gamma_s of the recovery is the
phase-fraction interpolation of the two sides, an approximation that the numerical flow does not use: gamma_s_plateau_interpolated_*).  An igniter is rejected by the configuration check.
"""
from __future__ import annotations

import math
import time
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np
from scipy.integrate import solve_ivp

import gribs.config
import gribs.nozzle
import gribs.propellant.burning
import gribs.simulation.integrator
from gribs.config import Config, geometry, web_thickness
from gribs.constants import R_UNIVERSAL
from gribs.energy.balance import BalanceTerms, Flow, burn_surface_term, first_law_rhs, h0_out_from_chamber, \
    h_s_at_pressure, h_s_for_burn_surface, u_s_compressible
from gribs.energy.initial import initial_state_from_fill
from gribs.energy.ledger import closure_residuals
from gribs.energy.nozzle_from_state import _choke_threshold_pressure
from gribs.energy.numerical_path import NumericalPath, NumericalPathSettings
from gribs.energy.exceptions import NoRootOutsidePlateauError, StateRecoveryError
from gribs.energy.recovery import latent_heat_check, recover_state
from gribs.energy.state import RecoveredState
from gribs.energy.wiring import EnergyRunInputs, build_energy_inputs

IM, IE, IX, IRT, IMO, IIMP, IMG, IWB, IHO, IQ = range(10)


def _burn_mass_flow(c: Config, A_b: float, r: float) -> float:
    """mdot_burn = rho_p A_b r [kg/s]: the ONLY reading of Config.rho_p (contract 164 1c); (c, 1, 1) is the p_ref term's density."""
    return c.rho_p * A_b * r


def _outflow_enthalpy(E_cv: float, M: float, p: float, V_free: float) -> float:
    """h = u + p V_free / M [J/kg], with u = E_cv / M (the contents at rest): the ONLY use of the thermodynamic density of the
    gas mixture, M / V_free, and it comes from the state (contract 164 section 1c); no setting enters."""
    return E_cv / M + p * V_free / M


class _EnergyModel:
    def __init__(self, c: Config, inputs: EnergyRunInputs, *, numerical_path_settings: Optional[NumericalPathSettings] = None):
        self.c, self.inputs, self.e = c, inputs, c.energy
        self.xw = web_thickness(c)
        self.At0 = math.pi * c.R_t0 ** 2
        self.Ae = c.eps_nozzle * self.At0
        self.h_s = h_s_for_burn_surface(self.e.burn_surface, products_enthalpy_basis=getattr(
            inputs.provider, "enthalpy_convention", "undeclared"))
        self._last = None
        self.gamma_range = [math.inf, -math.inf]       # the range of gamma_s of the states off a plateau met by the run (provenance)
        self.gamma_plateau_range = [math.inf, -math.inf]   # the same for the states on a plateau (the interpolation of the recovery)
        # the closed form or the numerical flow (energy/numerical_path.py); None keeps DEFAULT_SETTINGS
        self.numeric = (NumericalPath(c, inputs) if numerical_path_settings is None
                        else NumericalPath(c, inputs, numerical_path_settings))

    def B_e(self, M: float) -> dict:
        return {k: M * v for k, v in self.inputs.element_fractions.items()}

    def recover(self, M: float, E_cv: float, V_free: float) -> RecoveredState:
        key = (M, E_cv, V_free)
        if self._last is None or self._last[0] != key:
            self._last = (key, recover_state(E_cv, V_free, self.B_e(M), self.inputs.provider, self.e.condensed,
                                             self.e.recovery, T_search_K=self.e.recovery_search.temperature_search_K,
                                             starts_K=self.e.recovery_search.start_temperatures_K))
        return self._last[1]

    def gamma_of(self, rec: RecoveredState) -> float:
        """gamma_s of the recovered state (the equilibrium isentropic exponent); a missing or inadmissible value is an error."""
        g = rec.gamma_s
        if g is None or not (math.isfinite(g) and g > 1.0):
            raise StateRecoveryError(f"the nozzle flow needs the equilibrium isentropic exponent gamma_s > 1 from the provider's "
                                     f"state, got {g!r} at T = {rec.T_K:.9g} K, p = {rec.p_Pa:.9g} Pa")
        rng = self.gamma_plateau_range if rec.on_plateau else self.gamma_range
        rng[0], rng[1] = min(rng[0], g), max(rng[1], g)
        return g

    def terms(self, y, burning: bool, t=None) -> dict:
        c, e = self.c, self.e
        M, E_cv = float(y[IM]), float(y[IE])
        if not (math.isfinite(M) and M > 0.0 and math.isfinite(E_cv)):
            raise ValueError(f"the state left its range: M = {M!r} kg, E_cv = {E_cv!r} J")
        x = min(max(float(y[IX]), 0.0), self.xw)
        Rt = max(float(y[IRT]), 1.0e-9)
        At = math.pi * Rt * Rt
        Ri, Lp, Ab, V_free = geometry(x, c)
        # t: where the integrator evaluated the right-hand side or an event, not necessarily an accepted step
        with _evaluation_time(t):
            rec = self.recover(M, E_cv, V_free)
        p, T = rec.p_Pa, rec.T_K
        if burning and Ab > 0.0:
            r = gribs.propellant.burning.burn_rate(p, c, Ab, Ri)
        else:
            r, Ab = 0.0, 0.0
        mdot_burn = _burn_mass_flow(c, Ab, r)
        R_eff = R_UNIVERSAL * rec.n_gas_kmol / rec.m_total_kg
        gamma_s = self.gamma_of(rec)
        nz, margin = self.numeric.nozzle(rec=rec, p_stag=p, T_stag=T, R_eff=R_eff, gamma_s=gamma_s, Yg=rec.Yg, At=At, Ae=self.Ae, c=c,
                                         B_e=self.B_e(M), key=(M, E_cv, V_free), t=t)
        mdot_out = nz["mdot_total"]
        H0_out = h0_out_from_chamber(_outflow_enthalpy(E_cv, M, p, V_free), 0.0)
        solid = e.burn_surface.solid_enthalpy
        p_ref = solid.reference_pressure_Pa
        kappa_T, alpha_V = solid.isothermal_compressibility_1_Pa, solid.volumetric_expansion_1_K
        if kappa_T is None and alpha_V is None:
            h_s = self.h_s if p_ref is None else h_s_at_pressure(self.h_s, p, p_ref, _burn_mass_flow(c, 1.0, 1.0))  # = rho_p
            burn_net = burn_surface_term(mdot_burn, h_s, p, Ab, r, form=e.burn_surface.form)
        else:   # p_ref is required with either key (energy_validation)
            burn_net = mdot_burn * u_s_compressible(
                self.h_s, e.burn_surface.grain_far_temperature_K, p, p_ref, _burn_mass_flow(c, 1.0, 1.0),  # = rho_p
                0.0 if kappa_T is None else kappa_T, 0.0 if alpha_V is None else alpha_V)
        Q = 0.0 if e.wall.adiabatic else float(e.wall.heat_rate_W)
        dE = first_law_rhs(BalanceTerms(Qdot_in=Q, burn_surface_net=burn_net, outflows=(Flow(mdot_out, H0_out),)))
        return dict(rec=rec, gamma_s=gamma_s, p=p, T=T, x=x, At=At, Ab=Ab, r=r, V_free=V_free, mdot_burn=mdot_burn, nz=nz, mdot_out=mdot_out,
                    H0_out=H0_out, burn_net=burn_net, Q=Q, dE=dE, choke_margin_numeric=margin)

    def rhs(self, burning: bool):
        c = self.c

        def rhs(t, y):
            k = self.terms(y, burning, t)
            dRt = c.ero_throat_c * (k["p"] / c.p_ref) ** c.ero_throat_m
            return np.array([k["mdot_burn"] - k["mdot_out"], k["dE"], k["r"], dRt, k["mdot_out"], k["nz"]["F"],
                             k["mdot_burn"], k["burn_net"], k["mdot_out"] * k["H0_out"], k["Q"]])
        return rhs

    def choke_margin(self, y, t=None) -> float:
        """> 0 when choked.  The closed form: p - p_thr [Pa].  When the numerical flow is used: eps - G* / G(p_a) (see NumericalPath)."""
        k = self.terms(y, False, t)
        if k["choke_margin_numeric"] is not None:
            return k["choke_margin_numeric"]
        eps = self.Ae / k["At"]
        return k["p"] - _choke_threshold_pressure(self.c.p_a, eps, k["gamma_s"])


@contextmanager
def _evaluation_time(t):
    """Appends the time t [s] to the message of a NoRootOutsidePlateauError raised inside; t None leaves the stop as it is."""
    try:
        yield
    except NoRootOutsidePlateauError as exc:
        if t is None:
            raise
        raise NoRootOutsidePlateauError(f"{exc}; evaluation time t = {t:.10g} s") from exc


def _finite_or_none(v: float):
    """A range end that no state set (still +-inf) is None in the provenance (JSON has no infinity)."""
    return v if math.isfinite(v) else None


def _event(fn, terminal=True, direction=0.0):
    fn.terminal = terminal
    fn.direction = direction
    return fn


@dataclass(frozen=True)
class WallBudget:
    """The wall-clock limit of one run_model_energy call (burning and blowdown phases together, as the legacy budget).
    limit_s, the clock and the check interval can be passed in (a test injects a counting clock); the defaults are the legacy
    values: INTEGRATION_MAX_WALL_S (read when default() is called), time.monotonic and a check every 1024 evaluations."""
    limit_s: float
    clock: Callable[[], float] = time.monotonic
    check_every: int = 1024

    @staticmethod
    def default() -> "WallBudget":
        return WallBudget(limit_s=gribs.simulation.integrator.INTEGRATION_MAX_WALL_S)


class _WallClock:
    """One start time and one count of right-hand-side evaluations for both phases of a run."""

    def __init__(self, budget: WallBudget):
        self.budget, self.n, self.t_start = budget, 0, budget.clock()

    def tick(self, t: float) -> None:
        self.n += 1
        b = self.budget
        if self.n % b.check_every == 0 and b.clock() - self.t_start > b.limit_s:
            raise gribs.simulation.integrator.IntegrationBudgetError(
                f"{gribs.simulation.integrator.IntegrationBudgetError.code}: wall time above {b.limit_s:g} s (t = {t:.9g} s).")


def _counted(fun, wall: _WallClock):
    state = {"calls": 0}

    def counted(t, y):
        state["calls"] += 1
        if state["calls"] > gribs.simulation.integrator.INTEGRATION_MAX_RHS_CALLS:
            raise gribs.simulation.integrator.IntegrationBudgetError(
                f"{gribs.simulation.integrator.IntegrationBudgetError.code}: more than "
                f"{gribs.simulation.integrator.INTEGRATION_MAX_RHS_CALLS} right-hand-side evaluations (t = {t:.9g} s).")
        wall.tick(t)
        return fun(t, y)
    return counted, state


def run_model_energy(c: Config, inputs: Optional[EnergyRunInputs] = None, *, wall_budget: Optional[WallBudget] = None,
                     numerical_path_settings: Optional[NumericalPathSettings] = None) -> dict:
    """Integrate the burning phase and (optionally) the blowdown phase of an energy-mode configuration.  Without inputs they
    are built from the configuration (energy/wiring.py).  wall_budget (default: WallBudget.default(), the legacy 300 s) limits the
    wall-clock time of the two phases together; it stops the run with IntegrationBudgetError (exit code 4).
    numerical_path_settings (default None = DEFAULT_SETTINGS) is a hook for tools and tests only; it is not in the config or the JSON schema."""
    gribs.config.validate(c)
    if getattr(c, "energy", None) is None:
        raise ValueError("run_model_energy needs a configuration with an energy_model section")
    if inputs is None:
        inputs = build_energy_inputs(c)
    gribs.simulation.integrator.require_implemented_transition_policy(c)
    model = _EnergyModel(c, inputs, numerical_path_settings=numerical_path_settings)
    e, At0, Ae, xw = c.energy, model.At0, model.Ae, model.xw

    _Ri, _Lp, _Ab, V_free0 = geometry(0.0, c)
    start = initial_state_from_fill(e.initial_fill.temperature_K, c.p0_init, dict(inputs.element_fractions), V_free0,
                                    inputs.provider, e.condensed)
    M0, E0 = start.mass_kg, start.E_cv
    latent_records = latent_heat_check(M0, V_free0, model.B_e(M0), inputs.provider, e.condensed, e.recovery)   # once, at t = 0
    y0 = np.array([M0, E0, 0.0, c.R_t0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    with _evaluation_time(0.0):     # t is not passed to terms: the record of the numerical path keeps its first_time_s
        init_regime = model.terms(y0, False)["nz"]["regime"]
    if c.unchoked_policy == "stop" and init_regime != "choked":
        raise ValueError("Initial state is not choked: policy 'stop' has nothing to integrate.")
    atol = np.array([1.0e-12, 1.0e-3, c.atol_x, 1.0e-14, 1.0e-12, 1.0e-9, 1.0e-12, 1.0e-3, 1.0e-3, 1.0e-3])

    ev_burn = _event(lambda t, y: y[IX] - xw, True, +1.0)
    ev_unch = _event(lambda t, y: model.choke_margin(y, t), c.unchoked_policy == "stop", -1.0)
    ev_rech = _event(lambda t, y: model.choke_margin(y, t), False, +1.0)
    ev_amb = _event(lambda t, y: model.terms(y, False, t)["p"] - c.p_a * 1.0005, True, -1.0)
    names = ["burnout", "unchoked", "rechoked", "ambient"]

    wall = _WallClock(wall_budget if wall_budget is not None else WallBudget.default())
    f1, calls1 = _counted(model.rhs(True), wall)
    sol1 = solve_ivp(f1, (0.0, c.t_max), y0, method=c.method, events=[ev_burn, ev_unch, ev_rech, ev_amb],
                     dense_output=True, rtol=c.rtol, atol=atol, max_step=c.max_step_burn, first_step=1.0e-7)
    if not sol1.success:
        raise RuntimeError(f"Burning-phase integration failed: {sol1.message}")
    stop1 = "time-limit"
    for nm, te in zip(names, sol1.t_events):
        if nm in ("burnout", "ambient") and len(te):
            stop1 = nm
            break
        if nm == "unchoked" and c.unchoked_policy == "stop" and len(te):
            stop1 = "choking-loss"
            break

    sol2, stop2, calls2 = None, "not-run", {"calls": 0}
    if c.blowdown and stop1 == "burnout":
        y_bo = sol1.y[:, -1].copy()
        y_bo[IX] = xw
        ev_amb2 = _event(lambda t, y: model.terms(y, False, t)["p"] - c.p_a * 1.0005, True, -1.0)
        ev_unch2 = _event(lambda t, y: model.choke_margin(y, t), c.unchoked_policy == "stop", -1.0)
        f2, calls2 = _counted(model.rhs(False), wall)
        sol2 = solve_ivp(f2, (sol1.t[-1], sol1.t[-1] + c.blowdown_tmax), y_bo, method=c.method,
                         events=[ev_amb2, ev_unch2], dense_output=True, rtol=c.rtol, atol=atol, max_step=c.max_step_blow)
        if not sol2.success:
            raise RuntimeError(f"Blowdown integration failed: {sol2.message}")
        stop2 = "ambient" if len(sol2.t_events[0]) else "time-limit"
        if c.unchoked_policy == "stop" and len(sol2.t_events[1]):
            stop2 = "choking-loss"

    return dict(sol_burn=sol1, sol_blow=sol2, stop_burn=stop1, stop_blow=stop2,
                integration_budget={"rhs_calls": calls1["calls"] + calls2["calls"]},
                Ae=Ae, At0=At0, M0=M0, E0=E0, init_regime=init_regime, latent_heat_check=latent_records,
                t_events={nm: [float(v) for v in te] for nm, te in zip(names, sol1.t_events)},
                model=model, warnings=model.numeric.warnings(),
                provenance=dict(inputs.provenance, gamma_s_min=_finite_or_none(model.gamma_range[0]),
                                gamma_s_max=_finite_or_none(model.gamma_range[1]),
                                gamma_s_plateau_interpolated_min=_finite_or_none(model.gamma_plateau_range[0]),
                                gamma_s_plateau_interpolated_max=_finite_or_none(model.gamma_plateau_range[1]),
                                **model.numeric.provenance()))


def closure_history(run: dict) -> list:
    """The closure residuals at every node of the solution of a run (burning phase, then blowdown)."""
    model: _EnergyModel = run["model"]
    out = []
    for sol in (run["sol_burn"], run["sol_blow"]):
        if sol is None:
            continue
        for j in range(sol.t.size):
            y = sol.y[:, j]
            M = float(y[IM])
            _Ri, _Lp, _Ab, V_free = geometry(min(max(float(y[IX]), 0.0), model.xw), model.c)
            with _evaluation_time(float(sol.t[j])):
                rec = model.recover(M, float(y[IE]), V_free)
            out.append(closure_residuals(
                M=M, M0=run["M0"], m_gen=float(y[IMG]), m_out=float(y[IMO]), B_e=model.B_e(M), E_cv=float(y[IE]),
                E0=run["E0"], Q_cum=float(y[IQ]), W_burn_cum=float(y[IWB]), H_out_cum=float(y[IHO]),
                V_gas=rec.V_gas_m3, V_free=V_free))
    return out
