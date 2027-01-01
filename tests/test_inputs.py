"""The input files, the Python reader and the compiled programs' defaults agree."""
import re
import subprocess
from dataclasses import replace
from pathlib import Path

import pytest

from nmc_model.agglomerate import AggParams
from nmc_model.inputs import load, run_file
from nmc_model.uniform.params import Params

ROOT = Path(__file__).resolve().parents[1]
SHORT = "cc C=1 t=120"   # a short run keeps the comparisons quick


def test_input_files_hold_the_defaults():
    p, model, out = load(ROOT / "input" / "uniform.nml")
    assert model == "uniform" and out == "Time_Voltage.txt"
    assert p == Params(mode="corrected")
    p, model, _ = load(ROOT / "input" / "agglomerate.nml")
    assert model == "agglomerate"
    assert p == replace(AggParams(mode="corrected"), tau_agg=-1.0, sigma_agg=-1.0)


def _short(text, name):
    text, n = re.subn(r"steps = '[^']*'", f"steps = '{SHORT}'", text)
    assert n == 1
    return text.replace("file = 'Time_Voltage.txt'", f"file = '{name}'")


@pytest.mark.parametrize("model", ["uniform", "agglomerate"])
def test_programs_default_to_the_input_file(model, fortran_exe, cpp_exe, tmp_path):
    """A minimal input (model and mode only) gives the same run as the full input file, in every language."""
    full = _short((ROOT / "input" / f"{model}.nml").read_text(), "full.txt")
    minimal = (f"&model\n  particle_model = '{model}'\n/\n&numerics\n  mode = 'corrected'\n/\n"
               f"&protocol\n  steps = '{SHORT}'\n/\n&output\n  file = 'min.txt'\n/\n")
    (tmp_path / "full.nml").write_text(full)
    (tmp_path / "min.nml").write_text(minimal)
    outputs = []
    for exe in (fortran_exe, cpp_exe):
        for nml, name in (("full.nml", "full.txt"), ("min.nml", "min.txt")):
            subprocess.run([str(exe), nml], cwd=tmp_path, check=True, capture_output=True)
            outputs.append((tmp_path / name).read_bytes())
    run_file(tmp_path / "full.nml", out=tmp_path / "py.txt")
    outputs.append((tmp_path / "py.txt").read_bytes())
    if model == "agglomerate":
        assert all(o == outputs[0] for o in outputs)
    else:
        assert all(o == outputs[0] for o in outputs[:4])   # Python agrees to rtol 1e-5 (test_cross_language)


def test_agglomerate_runs_are_corrected_by_default(fortran_exe, cpp_exe, tmp_path):
    """Without `mode`, the Fortran and C++ programs took 'faithful' and asked for values that are not distributed."""
    text = (f"&model\n  particle_model = 'agglomerate'\n/\n&cell\n  nj = 30\n/\n&agglomerate\n  nja = 12\n/\n"
            f"&protocol\n  steps = '{SHORT}'\n/\n&output\n  file = 'out.txt'\n/\n")
    with_mode = text + "&numerics\n  mode = 'corrected'\n/\n"
    outputs = []
    for nml in (text, with_mode):
        (tmp_path / "in.nml").write_text(nml)
        for exe in (fortran_exe, cpp_exe):
            r = subprocess.run([str(exe), "in.nml"], cwd=tmp_path, capture_output=True, text=True)
            assert r.returncode == 0, r.stdout + r.stderr
            outputs.append((tmp_path / "out.txt").read_bytes())
        run_file(tmp_path / "in.nml", out=tmp_path / "py.txt")
        outputs.append((tmp_path / "py.txt").read_bytes())
    assert all(o == outputs[0] for o in outputs)


@pytest.mark.parametrize("model,missing", [("uniform", "k_rxn and sigma"), ("agglomerate", "D_agg")])
def test_faithful_needs_the_fitted_values(model, missing, fortran_exe, cpp_exe, tmp_path):
    nml = tmp_path / "f.nml"
    nml.write_text(f"&model\n  particle_model = '{model}'\n/\n&numerics\n  mode = 'faithful'\n/\n")
    for exe in (fortran_exe, cpp_exe):
        r = subprocess.run([str(exe), str(nml)], cwd=tmp_path, capture_output=True, text=True)
        assert r.returncode != 0 and missing in (r.stdout + r.stderr)
    with pytest.raises(ValueError):
        load(nml)


BAD = [
    ("&model\n  particle_model = 'agglomerat'\n/\n", "particle_model must be 'uniform', 'crystal' or 'agglomerate'"),
    ("&model\n  particle_model = 'crystal'\n/\n&cell\n  nj_crystal = 3\n/\n", "nj_crystal must be at least 4, got 3"),
    ("&active\n  crystal_shape = 'sphre'\n/\n",
     "crystal_shape must be one of ('slab', 'cylinder', 'sphere'), got 'sphre'"),
    ("&model\n  particle_model = 'crystal'\n/\n&numerics\n  mode = 'faithful'\n/\n",
     "particle_model='crystal' needs mode='corrected'"),
    ("&numerics\n  mode = 'correctd'\n/\n", "mode must be 'faithful' or 'corrected'"),
    ("&protocol\n  steps = 'cx C=1'\n/\n", "unknown step type"),
    ("&cell\n  nj = 30, sep_node = 2\n/\n", "sep_node must be at least 3"),
    ("&cell\n  nj = 24, sep_node = 22\n/\n", "nj - sep_node must be at least 3"),
    ("&model\n  particle_model = 'agglomerate'\n/\n&agglomerate\n  nja = 3\n/\n", "nja must be at least 4"),
    ("&initial\n  cs_init = 0.01\n/\n", "unknown namelist group &initial"),
    ("&cell\n  cs_init = 0.01\n/\n", ("cs_init", "&cell")),          # a name in the wrong group
    ("&cell\n  nj = 50.7\n/\n", "integer"),                                     # was cut to 50
    ("&cell\n  nj = '30'\n/\n", "integer"),
    ("&cell\n  eps = 0.4\n", "&cell has no closing /"),                         # left eps at its default
    ("&cell\n  eps = 0.4 0.9\n/\n", "&cell: expected name = value"),            # kept 0.4
    ("&cell\n  eps = , nj = 30\n/\n", "&cell: expected name = value"),
    ("&cell\n  eps = 0.4, EPS = 0.5\n/\n", "'eps' appears twice in &cell"),     # kept the last
    ("&cell\n  eps = nan\n/\n", "'eps' must be a finite number"),
    ("&cell\n  eps = 1e999\n/\n", "'eps' must be a finite number"),
    ("&numerics\n  mode = corrected\n/\n", "corrected"),                       # no quotes
    ("cell\n  nj = 30\n/\n", "text outside a namelist group"),                 # no &
    ("&protocol\n  steps = 'cc C=1 C=2'\n/\n", "appears twice"),
    ("&protocol\n  steps = 'cv V=nan t=60'\n/\n", "bad number"),
    ("&protocol\n  steps = 'cc C=1x'\n/\n", "bad number"),
    # settings that the agglomerate model ignored
    ("&model\n  particle_model = 'agglomerate'\n/\n&operation\n  phi2_init = 0.0, n_steps = 10\n/\n",
     "the agglomerate model in corrected mode does not use: phi2_init, n_steps"),
    ("&model\n  particle_model = 'agglomerate'\n/\n&agglomerate\n  D_agg = 1.0d-10\n/\n",
     "the agglomerate model in corrected mode does not use: d_agg"),
    ("&model\n  particle_model = 'agglomerate'\n/\n&active\n  R_p = 1.0d-5\n/\n&numerics\n  mode = 'faithful'\n/\n",
     "the agglomerate model does not use: r_p"),
    ("&cell\n  nj = 30\n/\n&cell\n  nj = 40\n/\n", "namelist group &cell appears twice"),
]


def _bad_nml(text, tmp_path):
    if "mode = " not in text:
        text += "&numerics\n  mode = 'corrected'\n/\n"
    nml = tmp_path / "bad.nml"
    nml.write_text(text + "&output\n  file = 'out.txt'\n/\n")
    return nml


@pytest.mark.parametrize("text,msg", BAD)
def test_programs_reject_bad_values(text, msg, fortran_exe, cpp_exe, tmp_path):
    """A bad option value, mesh size, group or misplaced name, or a typing mistake, stops each program with a
    non-zero exit and that specific message (not just the key's name, which a generic 'unknown name' error would
    also contain) (#5). Most typing mistakes were skipped silently, or read differently by the three."""
    nml = _bad_nml(text, tmp_path)
    # a wrong type is found by the Fortran library, whose message names the group but not the type
    for exe in (fortran_exe, cpp_exe):
        want = "&cell" if msg == "integer" and exe == fortran_exe else msg
        msgs = want if isinstance(want, tuple) else (want,)
        r = subprocess.run([str(exe), str(nml)], cwd=tmp_path, capture_output=True, text=True)
        assert r.returncode != 0 and all(m in r.stdout + r.stderr for m in msgs), (exe, r.stdout + r.stderr)


@pytest.mark.parametrize("text,msg", BAD)
def test_python_rejects_bad_values(text, msg, tmp_path):
    from nmc_model.protocol import parse
    with pytest.raises(ValueError) as err:
        p, _, _ = load(_bad_nml(text, tmp_path))
        parse(p.steps, p)                           # the protocol is parsed when a run starts
    assert all(m in str(err.value) for m in (msg if isinstance(msg, tuple) else (msg,))), str(err.value)


def test_a_quoted_path_with_slashes_is_one_value(fortran_exe, cpp_exe, tmp_path):
    """A '/' inside a quoted value (an output path with directories) does not end the namelist group: the C++
    and Python readers ended the group there, so the output file name was lost."""
    out = tmp_path / "sub" / "out.txt"
    out.parent.mkdir()
    nml = tmp_path / "in.nml"
    nml.write_text(f"&numerics\n  mode = 'corrected'\n/\n&protocol\n  steps = 'cc C=1 t=60'\n/\n"
                   f"&output\n  file = '{out}', write_interval = 30.0\n/\n")
    for exe in (fortran_exe, cpp_exe):
        out.unlink(missing_ok=True)
        r = subprocess.run([str(exe), str(nml)], cwd=tmp_path, capture_output=True, text=True)
        assert r.returncode == 0 and out.exists(), (exe, r.stdout + r.stderr)
    p, _, file = load(nml)
    assert file == str(out) and p.write_interval == 30.0


# values no run can use, as entries of the input file
IMPOSSIBLE = [
    ("cell", "nj = 24, sep_node = 22", "nj - sep_node must be at least 3"),
    ("cell", "sep_node = 2", "sep_node must be at least 3"),
    ("cell", "eps = 1.5", "eps must be between 0 and 1"),
    ("cell", "eps = -0.1", "eps must be between 0 and 1"),
    ("cell", "eps_sep = 0", "eps_sep must be above 0"),
    ("cell", "eps_AM = 0", "eps_AM must be above 0"),
    ("cell", "L_sep = -1e-3", "L_sep must be positive"),
    ("electrolyte", "t_plus = 1", "t_plus must be between 0 and 1"),
    ("active", "k_rxn = 0", "k_rxn must be positive"),
    ("operation", "n_steps = 0", "n_steps must be at least 1"),
    ("operation", "cs_init = 0", "cs_init must be positive"),
    ("operation", "V_min = 4.5", "V_min must be below V_max"),
    ("output", "write_interval = 0", "write_interval must be positive"),
    ("numerics", "rtol = 0, atol = 0", "rtol and atol must not both be 0"),
    ("numerics", "newton_max_iter = 0", "newton_max_iter must be at least 1"),
    ("numerics", "dt_min = 10, dt_max = 5", "dt_min must be at most dt_max"),
    ("protocol", "cycles = 0", "cycles must be at least 1"),
    ("protocol", "cycles = -3", "cycles must be at least 1"),
]


def _impossible_nml(group, entry, tmp_path):
    """A corrected-mode input file with the entry added to its group."""
    groups = {"numerics": ["mode = 'corrected'"], "output": ["file = 'out.txt'"]}
    groups.setdefault(group, []).append(entry)
    nml = tmp_path / "bad.nml"
    nml.write_text("".join(f"&{g}\n  " + ", ".join(e) + "\n/\n" for g, e in groups.items()))
    return nml


@pytest.mark.parametrize("group,entry,msg", IMPOSSIBLE)
def test_python_rejects_impossible_values(group, entry, msg, tmp_path):
    with pytest.raises(ValueError, match=msg):
        load(_impossible_nml(group, entry, tmp_path))


@pytest.mark.parametrize("group,entry,msg", IMPOSSIBLE)
def test_programs_reject_impossible_values(group, entry, msg, fortran_exe, cpp_exe, tmp_path):
    """Each program stops before the run; most of these ran to meaningless results or failed later."""
    nml = _impossible_nml(group, entry, tmp_path)
    for exe in (fortran_exe, cpp_exe):
        r = subprocess.run([str(exe), str(nml)], cwd=tmp_path, capture_output=True, text=True, timeout=60)
        assert r.returncode != 0 and msg in r.stdout + r.stderr, (exe, r.stdout + r.stderr)


AGG_IMPOSSIBLE = [
    ("nja = 3", "nja must be at least 4"),
    ("dt_s = 0", "dt_s must be positive"),
    ("mass_loading = -0.02", "mass_loading must be positive"),
    ("eps_agg = 1", "eps_agg must be between 0 and 1"),
    ("percent_active = 1.5", "percent_active must be above 0"),
]


@pytest.mark.parametrize("entry,msg", AGG_IMPOSSIBLE)
def test_impossible_agglomerate_values_are_rejected(entry, msg, fortran_exe, cpp_exe, tmp_path):
    nml = _impossible_nml("agglomerate", entry, tmp_path)
    nml.write_text("&model\n  particle_model = 'agglomerate'\n/\n" + nml.read_text())
    for exe in (fortran_exe, cpp_exe):
        r = subprocess.run([str(exe), str(nml)], cwd=tmp_path, capture_output=True, text=True, timeout=60)
        assert r.returncode != 0 and msg in r.stdout + r.stderr, (exe, r.stdout + r.stderr)


def test_params_built_in_python_are_checked():
    """The mesh was checked only for values read from an input file."""
    for cls in (Params, AggParams):
        with pytest.raises(ValueError, match="nj - sep_node must be at least 3, got -12"):
            cls(nj=10, sep_node=22)
        with pytest.raises(ValueError, match="sigma must be finite"):
            cls(sigma=float("nan"))
        with pytest.raises(ValueError, match="cycles must be at least 1"):
            replace(cls(), cycles=-3)
    for entry, msg in AGG_IMPOSSIBLE:
        name, value = entry.split(" = ")
        with pytest.raises(ValueError, match=msg):
            AggParams(**{name: float(value)})
