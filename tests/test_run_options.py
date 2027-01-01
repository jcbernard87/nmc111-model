"""Options of a run, and where its files go."""
import inspect

import numpy as np
import pytest

from nmc_model import agglomerate, agglomerate_corrected
from nmc_model.__main__ import main
from nmc_model.agglomerate import AggParams
from nmc_model.uniform import simulate
from nmc_model.uniform.params import Params
from nmc_model.uniform.simulate import run


def _check_last_row(run, dt, write_interval):
    """run(max_steps) ends with a row of its last state, and writes no row twice."""
    for n in (0, 5, int(write_interval / dt), int(write_interval / dt) + 1):
        r = run(n)
        times = r.array[:, 0]
        assert r.exit_reason == "max_steps" and r.steps == n
        assert abs(times[-1] * 3600.0 - n * dt) < 1e-6, (n, times)
        assert (np.diff(times) > 0).all(), (n, times)


@pytest.mark.parametrize("model", ["uniform", "crystal"])
def test_a_run_stopped_by_max_steps_writes_its_last_state(model):
    p = Params(mode="corrected", particle_model=model)
    _check_last_row(lambda n: run(p, max_steps=n), p.dt, p.write_interval)


def test_an_agglomerate_run_stopped_by_max_steps_writes_its_last_state():
    p = AggParams(mode="corrected", nj=30, sep_node=12, nja=10)
    _check_last_row(lambda n: agglomerate_corrected.run_corrected(p, max_steps=n), p.dt, p.write_interval)


def test_pivot_is_rejected_in_corrected_mode():
    """It was accepted and had no effect."""
    with pytest.raises(ValueError, match="pivot needs mode='faithful'"):
        run(Params(mode="corrected"), pivot="legacy", max_steps=1)


def test_every_output_file_goes_to_the_working_folder(tmp_path, monkeypatch):
    """The table went next to the input file, the profiles and the restart file to the working folder."""
    (tmp_path / "inputs").mkdir()
    (tmp_path / "work").mkdir()
    (tmp_path / "inputs" / "a.nml").write_text(
        "&numerics\n  mode = 'corrected'\n/\n&protocol\n  steps = 'cc C=1 t=5'\n/\n"
        "&output\n  file = 'table.txt', profile_file = 'profiles.txt', restart_write = 'state.txt'\n/\n")
    monkeypatch.chdir(tmp_path / "work")
    assert main(["../inputs/a.nml"]) == 0
    assert sorted(f.name for f in (tmp_path / "work").iterdir()) == ["profiles.txt", "state.txt", "table.txt"]
    assert [f.name for f in (tmp_path / "inputs").iterdir()] == ["a.nml"]


def test_every_model_has_the_same_default_backend():
    defaults = {inspect.signature(f).parameters["backend"].default
                for f in (simulate.run, agglomerate.run, agglomerate_corrected.run_corrected,
                          agglomerate_corrected.AggStepper, agglomerate_corrected.CorrectedModel.newton_step)}
    assert defaults == {"fortran"}


@pytest.mark.parametrize("name", ["ramp_start", "ramp_factor"])
def test_the_fixed_current_ramp_is_not_a_parameter(name):
    """Both were accepted and had no effect: the original's ramp (I/50, then 1.5 times more per step) is fixed."""
    with pytest.raises(TypeError, match=name):
        AggParams(**{name: 2.0})
