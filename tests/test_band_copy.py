"""The C++ program's embedded BAND solver is the bandsolver library's, number for number (see band_copy.cpp)."""
import subprocess


def test_embedded_solver_matches_bandsolver(cpp_exe):
    exe = cpp_exe.with_name("band_copy" + cpp_exe.suffix)   # built with the C++ program
    r = subprocess.run([str(exe)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
