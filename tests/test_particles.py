"""The interface the particle models share (nmc_model.particles)."""
import numpy as np
import pytest

from nmc_model.agglomerate import AggParams
from nmc_model.agglomerate_corrected import AggStepper
from nmc_model.uniform.params import Params
from nmc_model.uniform.simulate import Result, UniformStepper, run

SMALL = dict(mode="corrected", nj=24, sep_node=8, nj_crystal=6, t_max=36000.0, n_steps=3600)


@pytest.fixture(params=["uniform", "crystal", "agglomerate"])
def stepper(request):
    if request.param == "agglomerate":
        return AggStepper(AggParams(mode="corrected", nj=24, sep_node=8, nja=6, dt_s=10.0))
    return UniformStepper(Params(particle_model=request.param, **SMALL), backend="fortran")


def test_a_state_survives_packing(stepper):
    """pack and unpack give the same state back, as new arrays; flat holds every value once."""
    m = stepper.model
    st = m.newton_step(m.initial_state(), 10.0, stepper.p.i_1C)
    back = m.unpack(dict(m.pack(st)))
    assert type(back) is type(st)
    for a, b in zip(m.arrays(st), m.arrays(back)):
        assert np.array_equal(a, b) and not np.shares_memory(a, b)
    assert all(a.ndim == 2 for _, a in m.pack(st))
    assert m.flat(st).size == sum(a.size for a in m.arrays(st))


def test_a_nan_anywhere_is_found(stepper):
    m = stepper.model
    assert m.is_finite(m.initial_state())
    for k in range(len(m.arrays(m.initial_state()))):
        st = m.initial_state()
        m.arrays(st)[k][-1, -1] = np.nan
        assert not m.is_finite(st)


def test_the_profiles_and_columns_match_the_model(stepper):
    """Each model has the lithiation profiles it names, and the extra columns are theirs at the cathode's ends."""
    m = stepper.model
    st = m.newton_step(m.initial_state(), 10.0, stepper.p.i_1C)
    _, vals = stepper.profile(st, stepper.p.i_1C)
    assert set(vals) == {"c", "phi1", "phi2", *m.theta_names}
    extra = m.theta_columns(st)
    if "theta_surf" in vals:
        first, last = m.nodes[0], m.nodes[-1]
        want = [vals["theta_surf"][first], vals["theta"][first], vals["theta_surf"][last], vals["theta"][last]]
        np.testing.assert_allclose(extra, want, rtol=1e-14)
    else:
        assert extra == ()


def test_the_full_table_and_chosen_columns_are_written_alike(tmp_path):
    """Choosing every column gives the full table."""
    r = run(Params(particle_model="crystal", steps="cc C=1 t=20", **SMALL))
    r.write(tmp_path / "full.txt")
    r.columns = ("Time Voltage Equivalence Anode_Eta anode_exchange_c Edge_c0 Current Step Li_Nernst "
                 "Th_surf_sep Th_mean_sep Th_surf_col Th_mean_col")
    r.write(tmp_path / "chosen.txt")
    full = (tmp_path / "full.txt").read_text()
    assert full == (tmp_path / "chosen.txt").read_text()
    assert len(full.splitlines()) == 2 + len(r.rows)
    Result().write(tmp_path / "empty.txt")                  # no rows: the faithful header alone
    assert (tmp_path / "empty.txt").read_text().split()[0] == "State"
