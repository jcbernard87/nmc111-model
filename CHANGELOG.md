# Changelog

## Unreleased

- **Comparison with PyBaMM** (#18): the uniform-particle corrected model and PyBaMM's half-cell DFN agree within 0.02 mV between 2 % and 95 % of the capacity, from 0.5C to an electrolyte-limited discharge (docs/validation.md section 3). New optional extra `benchmark`, `benchmarks/pybamm_dfn.py`, `tests/test_pybamm.py` and a weekly workflow. No change to the model.
- **Fix (Fortran and C++ programs):** an agglomerate input without `mode` runs in corrected mode, as in Python. Before, these two programs took `'faithful'` and asked for fitted values that are not distributed. The uniform model's default stays `'faithful'`.
- **Fix (Python, uniform model, faithful mode):** a charge (negative `c_rate`) or zero current stopped with "math domain error" on the first output row. Like the Fortran and C++ programs, Python now writes NaN voltages on charge and infinite ones at zero current (D-12).
- **Strict input files** (all three implementations): a typing mistake in the input file is now an error. Before, an integer setting with a fraction was cut (`nj = 50.7` ran with 50; Fortran rejected it), a group without its closing `/` was skipped and left its settings at their defaults, and extra values, repeated names, NaN and infinity were accepted. Text outside the groups, and repeated keys and NaN in `steps`, are errors too. With `particle_model = 'agglomerate'`, settings that this model does not use (e.g. `n_steps`, or `D_agg` in corrected mode) were ignored; they are errors now. Files that the three programs read alike are read as before.
- **Checked parameters** (all three implementations): values no run can use are an error with the parameter's name, when a `Params` or `AggParams` is built in Python and before the run starts in the Fortran and C++ programs. Before, a porosity above 1, `write_interval = 0` or a mesh without cathode nodes (checked for input files only) ran to meaningless numbers or stopped later with an unrelated message. `cycles` below 1 ran one cycle; it is an error now. Valid inputs give the same output.
- **Fix (Python):** a run stopped by `max_steps` ends with a row of its last state, like every other exit. Before, the last steps since the last row were missing, and the final profile belonged to no row.
- **`pivot` (Python):** `run(p, pivot=...)` is an error in corrected mode, which always uses partial pivoting and ignored it.
- **Output paths (Python):** `python -m nmc_model` writes the table relative to the working folder, like the profiles, the restart file and the Fortran and C++ programs. Before, it went next to the input file.
- **Agglomerate model (Python):** `AggParams` no longer has `ramp_start` and `ramp_factor`, which had no effect: the original's current ramp is fixed. `run_corrected` uses bandsolver's Fortran backend by default, like the other models.
- **Particle models share their code (Python, internal):** the crystal and agglomerate models use one condensed Newton iteration (`particles.py`), and every output table is written by one function. Output files are unchanged.
- **Shorter routines in the Fortran and C++ programs (internal):** each is still one program with the same output. The C++ `main` of over 700 lines is now a cell, an output and a protocol driver; the Fortran program is split the same way.
- **Embedded solver checked against bandsolver:** a test compares the C++ program's own copy of the BAND solver with the library (v0.1.3) on 1,600 random systems, singular ones included. They agree exactly.
- **Unused code removed (internal):** the corrected uniform model in concentration form, which no run used since the log variables, is gone from all three languages. `Assembler` accepts faithful mode only. Output is unchanged.

## 0.4.0 (2026-11-10)

- **bandsolver 0.1.3** (CMake fetch, CI, README): its Fortran small-block solve is faster and bit-identical, so the output is unchanged. CI runs on macOS 15 (GitHub retired its macOS 14 runners on 2 November 2026).
- **Configurable output** (corrected mode, both models, all three languages; #12): `columns` chooses the time-series columns; `profile_file` writes c, φ₁, φ₂ and θ (and the crystal or agglomerate surface θ) against x in one long table, with every `profile_every`-th output row, at `profile_times` and at the end; `profile_vars` chooses the variables. Off by default: the output is unchanged.
- **Restart files** (corrected mode, both models, all three languages; #13): `restart_write` writes the final state, time, capacity and current; `restart_read` starts a run from it. A continued run repeats the run it continues exactly (byte for byte in Fortran and C++); the implementations read each other's files.
- **CI** (#17): every supported Python version (3.9-3.13), coverage in the run summary.

## 0.3.0 (2026-10-14)

- **Fix:** a '/' inside a quoted value (an output path with directories) ended the namelist group in the C++ and Python readers, so the C++ program stopped with "cannot write" and Python lost the value. Both now treat quoted text as text, as the Fortran program does.
- **Crystal model** (`particle_model = 'crystal'`, corrected mode, all three languages; #4): the uniform model with solid-state diffusion in each cathode volume's crystal (sphere, cylinder or slab), ported from lfp-model: Fick's law in the log-odds, vertex-centred finite volumes in r, the crystals condensed into the electrode's Newton step. Default `D_c` = 5.162 × 10⁻¹² cm²/s, the original program's value. Four more output columns (surface and mean θ of the crystals next to the separator and the collector); `input/crystal.nml`. Fortran and C++ byte-identical, Python to the printed precision; validated as in lfp-model (exact constant-flux solution, second order in r and x, first order in t, conservation, the full Jacobian, the uniform limit).
- **Adaptive time stepping** (corrected mode, both models, all three languages; #8): `dt_mode = 'adaptive'` chooses each time step from backward Euler's local error estimate (linear predictor), against `rtol` and `atol`, within `dt_min` and `dt_max`; steps land on the output times. Agglomerate runs stay byte-identical across Python, Fortran and C++. The default stays `dt_mode = 'fixed'`, so existing inputs give the same output.

## 0.2.1 (2026-10-05)

- **Fix (D-20):** the OCP's Redlich-Kister sum evaluated 0/0 at θ = 1/2 exactly, so U was NaN there and a corrected run started at θ = 1/2 stopped at once (all three languages). Corrected mode evaluates the k = 0 term as 2θ − 1 alone; output elsewhere is bit-identical. Faithful mode keeps the original's arithmetic.
- **Input checks:** mesh sizes are validated (`sep_node` ≥ 3, `nj` − `sep_node` ≥ 3, `nja` ≥ 4); the Fortran program rejects unknown namelist groups (it skipped them silently) and names the offending entry; the C++ program rejects a name in the wrong group (it accepted any group); Python rejects a misspelled `mode` for the agglomerate model too; all three reject a group that appears twice (Fortran read the first, C++ merged them, Python kept the last). Messages agree across the three languages.
- **Tests and CI:** bad input rejected by all three implementations (#5), the OCP electrolyte term (#6), monotonic relaxation of an agglomerate rest (#7); ruff lint and a required Windows job (#9, #10); tests read text files as UTF-8.

## 0.2.0 (2026-10-04)

- **Driver fixes** (corrected mode, both models, all three languages): a cc discharge ends only at its `Vmin` and a charge only at its `Vmax`, as documented (both bounds were applied, so a step starting beyond the other bound stopped at once as a cutoff); when a time step cannot be solved, the exit row is the last converged sub-step, not the state at the start of the time step (the capacity of the partial step was lost). Faithful mode is unchanged. Found while porting the Zn/MnO₂ model.
- **Constant voltage** (corrected mode, both models, all three languages): a collapsed current bracket is accepted only within 10⁻⁶ V of the set voltage (#1); a CV step proceeds in sub-steps when no current holds the voltage for a whole time step (#3): a 4.2 V hold right after a 2C discharge stopped with `particles_full` and now runs to its current limit. The agglomerate Newton judges divergence on the damped electrode update (#2).

## 0.1.0 (2026-10-01)

First public version.

- Two particle models of an NMC111 half cell: uniform particles, and porous agglomerates of crystals.
- Fortran (`fortran/nmc.f90`), C++ (`cpp/nmc.cpp`) and Python (`nmc_model`) implementations that read one namelist input file and write the same output.
- Faithful mode reproduces the original research programs' output byte for byte, given the original's fitted parameter values, which are not distributed.
- Corrected mode fixes the defects listed in `docs/deviations.md`. For the agglomerate model:
  - a consistent double-porosity coupling with one reaction description
  - the local electrolyte at the agglomerate surfaces
  - one electrolyte (t₊ = 0.375) in the separator, the cathode and the agglomerate pores
  - a fully coupled, condensed Newton step for both scales
- Both models, corrected mode:
  - the cell voltage against the lithium foil
  - Newton iteration with exact kinetic derivatives
  - voltage cutoffs
  - the diffusion current in the ionic-current residual
  - a Butler–Volmer lithium counter electrode
- Physical limits handled smoothly in corrected mode: log-concentration and log-odds unknowns, Scharfetter–Gummel ion fluxes and a small background conductivity, so exhausted electrolyte (for example in agglomerate cores) and full or empty particles are reached without clipping or solver failures; runs that cannot continue stop with a physical exit reason (`electrolyte_depleted`, `particles_full`, `particles_empty`).
- Cycling protocols in corrected mode: constant current, constant voltage and rest steps, repeated `cycles` times (`docs/protocol.md`).
- Generic, documented public defaults (`docs/parameters.md`).
- Test suite (conservation of lithium and salt, independent residual, Jacobian, time and mesh convergence, protocols, cross-language agreement), CI, and three tutorial notebooks.
