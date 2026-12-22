"""The uniform-particle corrected model against PyBaMM's half-cell DFN (benchmarks/pybamm_dfn.py; docs/validation.md
section 3). Skipped without PyBaMM: pip install -e ".[benchmark,test]"."""
import math
import os

import numpy as np
import pytest

os.environ.setdefault("PYBAMM_DISABLE_TELEMETRY", "true")
pybamm = pytest.importorskip("pybamm")

from nmc_model.logcore import logit  # noqa: E402
from nmc_model.uniform import kinetics  # noqa: E402
from nmc_model.uniform.logmodel import LogUniformModel  # noqa: E402
from nmc_model.uniform.params import Params  # noqa: E402


Y0, Y1 = pybamm.StateVector(slice(0, 1)), pybamm.StateVector(slice(1, 2))


def _in_a_run(pv, symbol, *y):
    """The value of `symbol` as the solver sees it. PyBaMM smooths powers of the solution but not of constants, so
    constants would hide a wrong exchange current."""
    return pv.process_symbol(symbol).evaluate(y=np.array(y)[:, None]).item()


@pytest.fixture(scope="module")
def mapped():
    from benchmarks.pybamm_dfn import OPTIONS, pybamm_parameters
    p = Params(mode="corrected")
    return p, pybamm_parameters(p), pybamm.LithiumIonParameters(OPTIONS)


@pytest.mark.parametrize("theta", [1.0e-3, 0.01, 0.3, 0.5, 0.8, 0.99, 0.999])
def test_mapping_ocp(mapped, theta):
    """PyBaMM's OCP, with everything PyBaMM adds to it, is nmc111-model's at c = c_bulk."""
    p, pv, lp = mapped
    got = pv.evaluate(lp.p.prim.U(pybamm.Scalar(theta), lp.T_ref))
    assert got == pytest.approx(float(LogUniformModel(p).kin.ocp(0.0, logit(theta))), rel=1e-12)


@pytest.mark.parametrize("theta", [0.01, 0.5, 0.99])
@pytest.mark.parametrize("c", [0.1e-3, 1.0e-3, 2.0e-3])
def test_mapping_exchange_current(mapped, theta, c):
    p, pv, lp = mapped
    got = _in_a_run(pv, lp.p.prim.j0(Y0, Y1 * lp.p.prim.c_max, lp.T_ref), c * 1.0e6, theta)
    want = float(kinetics.exchange_current(p, c, theta * kinetics.cs_max(p)))
    assert got == pytest.approx(want * 1.0e4, rel=1e-12)


@pytest.mark.parametrize("c", [0.1e-3, 1.0e-3, 2.0e-3])
def test_mapping_foil_and_electrolyte(mapped, c):
    """The foil's exchange current, the conductivity and the diffusion potential of a dilute binary salt."""
    p, pv, lp = mapped
    ce = pybamm.Scalar(c * 1.0e6)
    j0 = _in_a_run(pv, lp.j0_Li_metal(Y0, pybamm.Scalar(1.0), lp.T_ref), c * 1.0e6, 0.0)
    assert j0 == pytest.approx(float(kinetics.li_exchange_current(p, c)) * 1.0e4, rel=1e-12)
    tr = LogUniformModel(p).tr
    kappa = p.F ** 2 * c * (tr.Dp + tr.Dm) / (p.R * p.T) + p.kappa_bg
    assert pv.evaluate(lp.kappa_e(ce, lp.T_ref)) == pytest.approx(kappa * 100.0, rel=1e-12)
    # against a lithium reference: (1 - 2 t+) from the diffusion potential plus 1 from the reference's Nernst term
    assert pv.evaluate(lp.chi(ce, lp.T_ref)) == pytest.approx((tr.Dm - tr.Dp) / (tr.Dm + tr.Dp) + 1.0, rel=1e-12)


def test_mapping_scales(mapped):
    """The same RT/F, capacity per electrode volume, applied current and effective transport."""
    p, pv, lp = mapped
    assert pv.evaluate(lp.R * lp.T_ref / lp.F) == pytest.approx(p.R * p.T / p.F, rel=1e-12)
    assert pv.evaluate(lp.p.prim.c_max * lp.F) == pytest.approx(kinetics.cs_max(p) * p.F * 1.0e6, rel=1e-12)
    assert pv["Current function [A]"] == pytest.approx(p.i_app * 1.0e4, rel=1e-12)
    assert pv["Separator porosity"] ** pv["Separator Bruggeman coefficient (electrolyte)"] == pytest.approx(
        p.eps_sep / p.tau_sep, rel=1e-12)
    assert p.eps ** pv["Positive electrode Bruggeman coefficient (electrolyte)"] == pytest.approx(
        p.eps / p.tortuosity, rel=1e-12)


def test_mapping_rejects_what_pybamm_cannot_match():
    from benchmarks.pybamm_dfn import pybamm_parameters
    for bad in ({"alpha_a": 0.4}, {"particle_model": "crystal"}, {"mode": "faithful"}):
        with pytest.raises(ValueError):
            pybamm_parameters(Params(**{"mode": "corrected", **bad}))


def test_isothermal_reference_is_physical(mapped):
    p, pv, _ = mapped
    assert math.isclose(pv["Ambient temperature [K]"], p.T, rel_tol=1e-4)


def test_compare_measures_a_known_offset():
    from benchmarks.pybamm_dfn import Curve, compare
    q = np.linspace(0.0, 0.8, 801)
    x = np.linspace(0.0, 49.0, 50)
    a = Curve(q, 3.4 - 0.1 * q, x, np.full(50, 1.0e-3), 0.80)
    b = Curve(q, 3.401 - 0.1 * q, x, np.full(50, 1.01e-3), 0.79)
    d = compare(a, b)
    assert d.max_dv == pytest.approx(1.0e-3, rel=1e-9)
    assert d.mean_dv == pytest.approx(1.0e-3, rel=1e-9)
    assert d.d_capacity == pytest.approx(-0.01, rel=1e-9)
    assert d.max_dc_rel == pytest.approx(0.01, rel=1e-9)


@pytest.mark.parametrize("code", ["run_nmc", "run_pybamm"])
def test_a_run_that_stops_early_is_an_error(code):
    """A discharge that does not reach V_min must not be compared over the shorter range."""
    from benchmarks import pybamm_dfn
    with pytest.raises(RuntimeError, match="did not reach"):
        getattr(pybamm_dfn, code)(Params(mode="corrected", C_rate=2.0), refine=0, t_end=300.0)


# Largest voltage difference allowed between the codes [V]
MAX_DV = {"24um_0.5C": 5.0e-6, "24um_1C": 5.0e-6, "24um_2C": 5.0e-6, "24um_5C": 5.0e-6, "100um_15C": 1.0e-4}


def test_every_case_is_tested():
    from benchmarks.pybamm_dfn import CASES
    assert set(CASES) == set(MAX_DV)


@pytest.mark.parametrize("name", MAX_DV)
def test_agreement(name):
    """Both codes are converged to 0.1 mV on the plateau, and agree to MAX_DV and 1e-3 electrons per formula unit."""
    from benchmarks.pybamm_dfn import CASES as cells
    from benchmarks.pybamm_dfn import LEVELS, compare, run_nmc, run_pybamm
    p = cells[name]
    nmc = [run_nmc(p, r) for r in LEVELS[name]]
    pb = [run_pybamm(p, r) for r in LEVELS[name]]
    for coarse, fine in (nmc, pb):
        d = compare(coarse, fine)
        assert d.max_dv < 1.0e-4 and abs(d.d_capacity) < 1.0e-3, d
    d = compare(nmc[1], pb[1])
    assert d.max_dv < MAX_DV[name], d
    assert abs(d.d_capacity) < 1.0e-3, d
    assert d.max_dc_rel < 1.0e-3, d


def test_detects_a_transport_error():
    """The benchmark sees a defect of D-2's kind: separator transport built with the cathode's porosity."""
    from benchmarks.pybamm_dfn import CASES as cells
    from benchmarks.pybamm_dfn import compare, run_nmc, run_pybamm, transport_error
    p = cells["24um_1C"]
    assert compare(run_nmc(p, 1), run_pybamm(p, 1, overrides=transport_error(p))).max_dv > 1.0e-4


def test_thick_cell_is_limited_by_the_electrolyte():
    """The 100 um case tests transport: it delivers less than 90 % of the 24 um cell's capacity at the same rate."""
    from benchmarks.pybamm_dfn import CASES as cells
    from benchmarks.pybamm_dfn import run_nmc
    p = cells["100um_15C"]
    assert run_nmc(p, 0).capacity < 0.9 * run_nmc(p.with_(L_cath_um=24.0), 0).capacity
