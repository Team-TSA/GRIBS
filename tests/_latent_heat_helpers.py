"""Shared by test_energy_latent_heat_check.py and test_energy_h22_latent_tolerance.py: the synthetic provider, the configuration and
`run` of a whole energy run for the latent-heat check (moved unchanged from test_energy_latent_heat_check.py)."""
import dataclasses
import json
from dataclasses import asdict
from pathlib import Path

import gribs.config
import gribs.config.loader
import gribs.simulation.energy_integrator as ei
from gribs.config import Config
from gribs.constants import R_UNIVERSAL
from gribs.energy.balance import ABSOLUTE_ENTHALPY_BASIS
from gribs.energy.provider import TPState

ROOT = Path(__file__).resolve().parents[1]
G1 = json.loads((ROOT / "cases" / "golden" / "g1_reference_constant.json").read_text(encoding="utf-8"))
RU = R_UNIVERSAL
TREF = 298.15

# ---- the provider and the configuration of a whole run (L-03, L-04, L-07; as in test_energy_plateau_integration) ----------------
MW, RUN_YG, RUN_YC, GAMMA = 24.0, 0.7, 0.3, 1.2
RUN_CP, H_SURFACE, T_FLAME = 1300.0, -2.0e6, 3000.0
RUN_H_S, RUN_H_L = -1.6e7, -1.5e7
CV_RUN, R_RUN = RU / MW / (GAMMA - 1.0), RU / MW
RUN_T_M = 7000.0                                                    # above every temperature of the run: it never reaches T_m


def run_h(ref, T):
    return ref + RUN_CP * (T - TREF)


U_G0_RUN = (H_SURFACE - RUN_YC * run_h(RUN_H_L, T_FLAME)) / RUN_YG - CV_RUN * (T_FLAME - 300.0) - R_RUN * T_FLAME


@dataclasses.dataclass(frozen=True)
class RunPlateau:
    enthalpy_convention = ABSOLUTE_ENTHALPY_BASIS
    t_m: float = RUN_T_M

    def tp(self, T, p, B_e):
        liquid = T > self.t_m
        u = RUN_YG * (U_G0_RUN + CV_RUN * (T - 300.0)) + RUN_YC * run_h(RUN_H_L if liquid else RUN_H_S, T)
        return TPState(u_J_per_kg=u, n_gas_per_kg=RUN_YG / MW, Yg=RUN_YG,
                       condensed_mass_fraction={"OX(L)" if liquid else "OX(s)": RUN_YC}, gamma_s=GAMMA)


@dataclasses.dataclass(frozen=True)
class Counting:
    """Records the temperature of every tp call in `log` (a list passed in; appending is not an assignment)."""
    inner: object
    log: list

    @property
    def enthalpy_convention(self):
        return self.inner.enthalpy_convention

    def tp(self, T, p, B_e):
        self.log.append(T)
        return self.inner.tp(T, p, B_e)


def phase_data(species, kind, density, enthalpy):
    return {"species": species, "phase": kind, "density_kg_m3": density, "cp_J_kgK": RUN_CP, "enthalpy_reference_J_kg": enthalpy,
            "reference_temperature_K": TREF}


RECOVERY_DOC = {"phase_fraction_tolerance": 1.0e-6, "root_tolerance": 1.0e-10, "plateau_edge_tolerance": 1.0e-6,
                "temperature_search_K": [200.0, 8000.0], "start_temperatures_K": [600.0, 3000.0]}
FRACTIONS = {"C": 0.3, "H": 0.7}


def energy_doc(tol, t_m=RUN_T_M, h_liquid=RUN_H_L):
    condensed = {"volume": "neglected",
                 "phases": [phase_data("OX(s)", "solid", 3990.0, RUN_H_S), phase_data("OX(L)", "liquid", 3000.0, h_liquid)],
                 "transitions": [{"solid_species": "OX(s)", "liquid_species": "OX(L)", "melting_temperature_K": t_m}]}
    if tol is not None:
        condensed["latent_heat_check_tolerance_rel"] = tol
    return {"initial_fill": {"temperature_K": 300.0, "composition": "main_propellant_products", "element_tolerance": 1.0e-6},
            "wall": {"adiabatic": True},
            "burn_surface": {"form": "a", "grain_far_temperature_K": 293.0,
                             "solid_enthalpy": {"reference_J_kg": H_SURFACE, "reference_temperature_K": 293.0, "cp_J_kgK": 1300.0}},
            "condensed": condensed, "recovery": RECOVERY_DOC}


def run_config(tol, h_liquid=RUN_H_L):
    c0 = gribs.config.loader.configuration_from_document(
        {**G1, "two_phase_model": {**G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
         "energy_model": energy_doc(tol, h_liquid=h_liquid)}).config
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    return sub(**{**asdict(c0), "rtol": 1.0e-8, "R_p": 0.0045, "t_max": 0.01, "blowdown": False})


def run(tol, provider=None, h_liquid=RUN_H_L):
    c = run_config(tol, h_liquid)
    return c, ei.run_model_energy(c, ei.EnergyRunInputs(provider=provider or RunPlateau(), element_fractions=FRACTIONS))
