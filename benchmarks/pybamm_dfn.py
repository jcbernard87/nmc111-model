"""The uniform-particle corrected model and PyBaMM's half-cell DFN on the same cell (docs/validation.md section 3).

PyBaMM's electrolyte potential is measured with a lithium reference electrode, while nmc111-model's is electrostatic,
with Nernst terms in the OCP and at the foil (D-16). The cell voltages are the same when c_Li_ref = c_bulk, so PyBaMM
gets the OCP without a Nernst term.
"""
from __future__ import annotations

import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from typing import NamedTuple, Optional

import numpy as np
from scipy.interpolate import PchipInterpolator

os.environ.setdefault("PYBAMM_DISABLE_TELEMETRY", "true")

import pybamm  # noqa: E402
from pybamm.parameters.lithium_ion_parameters import U_asymptotes  # noqa: E402

from nmc_model.logcore import Transport  # noqa: E402
from nmc_model.uniform import kinetics  # noqa: E402
from nmc_model.uniform.params import Params  # noqa: E402
from nmc_model.uniform.simulate import run  # noqa: E402

OPTIONS = {"working electrode": "positive", "particle": "uniform profile"}
# PyBaMM holds the conductivity constant below 10 mol/m3, a concentration the depleted 100 um cell goes below
KAPPA_FLOOR = 1.0e-3      # [mol/m3]
TOL = 1e-7      # of PyBaMM's solver; at 1e-8 its steps shrink to nothing on the finer meshes


@contextmanager
def _kappa_floor(c: float):
    tol = pybamm.settings.tolerances
    old, tol["kappa_e__c_e"] = tol["kappa_e__c_e"], c
    try:
        yield
    finally:
        tol["kappa_e__c_e"] = old


def pybamm_parameters(p: Params) -> pybamm.ParameterValues:
    """The cell `p` as PyBaMM parameter values (SI units, 1 m2 of electrode)."""
    if p.mode != "corrected" or p.particle_model != "uniform":
        raise ValueError("the comparison needs mode='corrected' and particle_model='uniform'")
    if (p.alpha_a, p.alpha_c) != (0.5, 0.5):
        raise ValueError("PyBaMM's symmetric Butler-Volmer kinetics need alpha_a = alpha_c = 0.5")
    if p.c_Li_ref != p.c_bulk:
        raise ValueError("the voltage references agree only for c_Li_ref = c_bulk")
    F_pb, R_pb = pybamm.constants.F.value, pybamm.constants.R.value
    rtf = p.R * p.T / p.F
    T = rtf * F_pb / R_pb                                    # the same RT/F with PyBaMM's R and F
    cs_max = kinetics.cs_max(p)
    tr = Transport(D0=p.D, t_plus=p.t_plus, c_bulk=p.c_bulk, kappa_bg=p.kappa_bg, R=p.R, T=p.T, F=p.F)

    def ocp(sto):
        x = 2 * sto - 1
        # Redlich-Kister: a_k [x^(k+1) - 2 k sto (1 - sto) x^(k-1)]
        rk, x_km1, x_k = kinetics._AK[0] * x, 1.0, x         # the k = 0 term, x^(k-1) and x^k for k = 1
        for k, a in enumerate(kinetics._AK[1:], start=1):
            rk = rk + a * (x_k * x - 2 * k * sto * (1 - sto) * x_km1)
            x_km1, x_k = x_k, x_k * x
        ideal = rtf * pybamm.log((1 - sto) / sto)
        return kinetics._U_REF + ideal + rk - U_asymptotes(sto)      # PyBaMM adds its own end terms: take them out

    # PyBaMM replaces powers of the solution by a form smoothed below 1e-3, so the square roots are written with exp
    def root(x):
        return pybamm.exp(0.5 * pybamm.log(x))

    def j0(c_e, c_s_surf, c_s_max, T):
        th = c_s_surf / c_s_max
        return 1.0e4 * p.F * p.k_rxn * cs_max * root(c_e * 1.0e-6 * th * (1 - th))

    def j0_li(c_e, c_Li, T):
        return 1.0e4 * p.F * p.k_Li * root(c_e * 1.0e-6 * p.c_Li_ref)

    def kappa(c_e, T):
        return 100.0 * (p.F ** 2 * c_e * 1.0e-6 * (tr.Dp + tr.Dm) / (p.R * p.T) + p.kappa_bg)

    pv = pybamm.ParameterValues("Xu2019")                    # a lithium-metal half cell; what matters is replaced
    pv.update({
        "Separator thickness [m]": p.L_sep * 1.0e-2,
        "Positive electrode thickness [m]": p.L_cath * 1.0e-2,
        "Electrode height [m]": 1.0,
        "Electrode width [m]": 1.0,
        "Current function [A]": p.i_app * 1.0e4,
        "Contact resistance [Ohm]": 0,
        "Lower voltage cut-off [V]": p.V_min,
        "Upper voltage cut-off [V]": 5.0,
        # lithium foil: no film (PyBaMM's default half cell has one, about 6 mV at 1C) and no ohmic drop
        "SEI resistivity [Ohm.m]": 0.0,
        "Negative electrode OCP [V]": 0.0,
        "Negative electrode conductivity [S.m-1]": 1.0e12,
        "Exchange-current density for lithium metal electrode [A.m-2]": j0_li,
        # cathode
        "Positive electrode conductivity [S.m-1]": (1.0 - p.eps) * p.sigma * 100.0,
        "Positive electrode Bruggeman coefficient (electrode)": 0.0,
        "Positive electrode porosity": p.eps,
        "Positive electrode Bruggeman coefficient (electrolyte)": 1.0 - p.bruggeman,
        "Positive electrode active material volume fraction": p.vf_AM,
        "Positive particle radius [m]": p.R_p * 1.0e-2,
        "Maximum concentration in positive electrode [mol.m-3]": cs_max * 1.0e6 * p.F / F_pb,
        "Initial concentration in positive electrode [mol.m-3]": p.cs_init * 1.0e6 * p.F / F_pb,
        "Positive electrode OCP [V]": ocp,
        "Positive electrode OCP entropic change [V.K-1]": 0.0,
        "Positive electrode exchange-current density [A.m-2]": j0,
        # separator and electrolyte
        "Separator porosity": p.eps_sep,
        "Separator Bruggeman coefficient (electrolyte)": math.log(p.eps_sep / p.tau_sep) / math.log(p.eps_sep),
        "Initial concentration in electrolyte [mol.m-3]": p.c_bulk * 1.0e6,
        "Cation transference number": p.t_plus,
        "Thermodynamic factor": 1.0,
        "Electrolyte diffusivity [m2.s-1]": p.D * 1.0e-4,
        "Electrolyte conductivity [S.m-1]": kappa,
        "Ambient temperature [K]": T,
        "Reference temperature [K]": T,
        "Initial temperature [K]": T,
    })
    return pv


class Curve(NamedTuple):
    equiv: np.ndarray        # electrons per formula unit passed
    voltage: np.ndarray      # [V]
    x_um: np.ndarray         # nodes of the concentration profile, from the foil [um]
    c_e: np.ndarray          # electrolyte concentration after a quarter of the nominal discharge time [mol/cm3]
    capacity: float          # electrons per formula unit at V_min


class Comparison(NamedTuple):
    max_dv: float            # largest and mean |dV| from 2 % to 95 % of the smaller capacity [V]
    mean_dv: float
    d_capacity: float        # b - a [electrons per formula unit]
    max_dc_rel: float        # largest |dc|/c_bulk of the concentration profiles


def run_nmc(p: Params, refine: int, t_end: Optional[float] = None) -> Curve:
    """nmc111-model's discharge to V_min. Each level of `refine` halves the default mesh spacing and the time step."""
    n = 2 ** refine
    dt = 0.9 / (p.C_rate * n)
    q = p.with_(sep_node=2 + 20 * n, nj=3 + 98 * n, t_max=40000 * n * dt, n_steps=40000 * n,
                write_interval=3.6 / p.C_rate, profile_file=os.devnull, profile_vars="c",
                profile_times=str(900.0 / p.C_rate))
    r = run(q, max_steps=None if t_end is None else math.ceil(t_end / dt))
    if r.exit_reason != "cutoff_low":
        raise RuntimeError(f"nmc111-model did not reach {p.V_min} V at {p.C_rate}C: {r.exit_reason}")
    a = r.array
    _, x, vals = r.profiles[0]
    return Curve(a[:, 2], a[:, 1], x, vals["c"], float(a[-1, 2]))


def run_pybamm(p: Params, refine: int, t_end: Optional[float] = None, overrides: Optional[dict] = None) -> Curve:
    """PyBaMM's discharge to V_min, on the same mesh as run_nmc; `overrides` replace parameter values."""
    n = 2 ** refine
    pv = pybamm_parameters(p)
    pv.update(overrides or {})
    with _kappa_floor(KAPPA_FLOOR):
        model = pybamm.lithium_ion.DFN(OPTIONS)
    # By default PyBaMM averages the conductivity arithmetically onto the separator|cathode face, which makes its
    # voltage first order in the mesh; the harmonic mean is second order
    methods = {**model.default_spatial_methods,
               "macroscale": pybamm.FiniteVolume({"harmonic flux coefficients": True})}
    sim = pybamm.Simulation(model, parameter_values=pv, spatial_methods=methods,
                            var_pts={"x_n": 5, "x_s": 20 * n, "x_p": 78 * n, "r_n": 5, "r_p": 5},
                            solver=pybamm.IDAKLUSolver(rtol=TOL, atol=TOL))
    t_max = 1.1 * 3600.0 / p.C_rate if t_end is None else t_end
    sol = sim.solve([0.0, t_max], t_interp=np.linspace(0.0, t_max, 2201))
    if "Minimum voltage" not in str(sol.termination):
        raise RuntimeError(f"PyBaMM did not reach {p.V_min} V at {p.C_rate}C: {sol.termination}")
    equiv = 1000.0 * p.i_specific * sol.t / 3600.0 * p.M * 3.6 / p.F
    mesh = [sim.mesh[d] for d in ("separator", "positive electrode")]
    x = np.concatenate([m.nodes for m in mesh]) - mesh[0].edges[0]
    c = sol["Electrolyte concentration [mol.m-3]"].entries
    k = int(np.argmin(np.abs(sol.t - 900.0 / p.C_rate)))
    return Curve(equiv, sol["Voltage [V]"].entries, x * 1.0e6, c[:, k] * 1.0e-6, float(equiv[-1]))


def voltage_difference(a: Curve, b: Curve):
    """Charge from 2 % to 95 % of the smaller capacity, and the voltage of b - a there [V]."""
    def volts(r, q):
        keep = np.concatenate([[True], np.diff(r.equiv) > 0])
        return PchipInterpolator(r.equiv[keep], r.voltage[keep])(q)
    cap = min(a.capacity, b.capacity)
    q = np.linspace(0.02 * cap, 0.95 * cap, 1000)
    return q, volts(b, q) - volts(a, q)


def compare(a: Curve, b: Curve, c_bulk: float = 1.0e-3) -> Comparison:
    dv = np.abs(voltage_difference(a, b)[1])
    inside = (b.x_um >= a.x_um[0]) & (b.x_um <= a.x_um[-1])
    dc = b.c_e[inside] - np.interp(b.x_um[inside], a.x_um, a.c_e)
    return Comparison(float(dv.max()), float(dv.mean()), b.capacity - a.capacity, float(np.abs(dc).max()) / c_bulk)


# The discharges end at 3.0 V. Down to the model's default 2.5 V, the particles would fill to within 1e-8 to 1e-11 of
# theta = 1: no more capacity, but a vacancy fraction that PyBaMM, which solves for theta itself, cannot resolve.
BASE = Params(mode="corrected", V_min=3.0)
CASES = {f"24um_{c:g}C": BASE.with_(C_rate=c) for c in (0.5, 1.0, 2.0, 5.0)}
CASES["100um_12C"] = BASE.with_(L_cath_um=100.0, C_rate=12.0)      # limited by the electrolyte
LEVELS = {name: (1, 2) for name in CASES}      # the two finest refinements of each case; the finest are compared
LEVELS["24um_5C"] = LEVELS["100um_12C"] = (2, 3)


def transport_error(p: Params) -> dict:
    """PyBaMM values with a defect of D-2's kind: separator transport built with the cathode's porosity."""
    return {"Separator Bruggeman coefficient (electrolyte)": math.log(p.eps / p.tau_sep) / math.log(p.eps_sep)}


def _case(name: str):
    p = CASES[name]
    nmc, pb = ([run_code(p, r) for r in LEVELS[name]] for run_code in (run_nmc, run_pybamm))
    return name, nmc[1], pb[1], compare(nmc[1], pb[1]), compare(nmc[0], pb[0]), compare(*nmc), compare(*pb)


def main(plot: str = "pybamm.png") -> None:
    """Print the table of docs/validation.md section 3 and write its plot."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
        rows = list(pool.map(_case, CASES))
    print("| Case | Capacity, nmc111-model | Difference | Max dV [uV] | Mean dV [uV] | Max dc/c_bulk "
          "| Max dV one level coarser [uV] | nmc111-model's own change [uV] | PyBaMM's [uV] |\n" + "|---" * 9 + "|")
    fig, (top, low) = plt.subplots(2, 1, figsize=(7, 7), height_ratios=(3, 1), sharex=True, layout="constrained")
    for i, (name, a, b, d, coarse, da, db) in enumerate(rows):
        print(f"| {name} | {a.capacity:.5f} | {d.d_capacity:+.1e} | {d.max_dv * 1e6:.1f} | {d.mean_dv * 1e6:.1f} "
              f"| {d.max_dc_rel:.1e} | {coarse.max_dv * 1e6:.1f} | {da.max_dv * 1e6:.1f} | {db.max_dv * 1e6:.1f} |")
        top.plot(a.equiv, a.voltage, color=f"C{i}", label=name.replace("um_", " µm, "))
        top.plot(b.equiv[60::60], b.voltage[60::60], "o", ms=4, mfc="none", color=f"C{i}")
        q, dv = voltage_difference(a, b)
        low.plot(q, dv * 1e6, color=f"C{i}")
    top.set(ylabel="Voltage [V]", title="Lines: nmc111-model. Circles: PyBaMM DFN")
    top.legend(loc="center", bbox_to_anchor=(0.45, 0.4), ncols=3)
    low.set(xlabel="Electrons per formula unit", ylabel="PyBaMM − nmc111-model [µV]")
    fig.savefig(plot, dpi=130)
    p = CASES["24um_1C"]
    wrong = compare(run_nmc(p, 1), run_pybamm(p, 1, overrides=transport_error(p)))
    print(f"\nWith the cathode's porosity in PyBaMM's separator at 1C: max dV {wrong.max_dv * 1e6:.0f} uV")


if __name__ == "__main__":
    main(*sys.argv[1:])
