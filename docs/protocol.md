# Cycling protocols

In corrected mode the cell is driven by a **protocol**: a list of steps that run in order, optionally repeated. Faithful mode ignores the protocol and runs the original constant-current discharge. Both particle models use the same protocols (the Python driver is `nmc_model/driver.py`).

The protocol is given in the `&protocol` group of the input file, read identically by the Fortran, C++ and Python implementations:

```fortran
&protocol
  steps  = 'cc C=0.5 Vmin=3.0; rest t=1800; cc C=-0.5 Vmax=4.3; cv V=4.3 Imin=0.05; rest t=1800'
  cycles = 3
/
```

Without a `&protocol` group (or with `steps = ''`) the protocol is a single step, `cc C=<C_rate> Vmin=<V_min> Vmax=<V_max>`, i.e. a constant-current discharge.

## Steps

Steps are separated by `;`. Each step is a keyword followed by `key=value` settings (case-insensitive, any order):

| Step | Settings | Ends when |
|---|---|---|
| `cc` | `C` = C-rate (1/h), **positive = discharge, negative = charge** (required); `t` = maximum duration [s]; `Vmin`, `Vmax` [V] (default: the global `V_min`, `V_max`) | the voltage reaches `Vmin` (discharge) or `Vmax` (charge), or `t` has elapsed |
| `cv` | `V` = held voltage [V] (required); `t` = maximum duration [s]; `Imin` = current magnitude, as a C-rate, below which the step ends | \|I\| ≤ `Imin`, or `t` has elapsed |
| `rest` | `t` = duration [s] (required) | `t` has elapsed |

A step with no possible end (for example `cv` with neither `t` nor `Imin`) is rejected. `cycles = n` runs the whole list n times.

**C-rate.** 1C is the current that would pass the theoretical capacity of the cathode's active material in one hour: I = Q_th × (active mass per area). For the uniform model the active mass is L_cath·ε_AM·ρ; for the agglomerate model it is `percent_active`·`mass_loading`.

## How steps are solved

- **Time step.** Every step uses a fixed Δt: `t_max/n_steps` for the uniform model (1 s by default) and `dt_s` for the agglomerate model (1 s by default). A step's last time step is shortened so the step ends exactly at `t`.
- **Adaptive time step** (`dt_mode = 'adaptive'`; the default is `'fixed'`). The time step is chosen from an estimate of backward Euler's local error: the difference between the new state and the linear predictor through the two states before it, times h/(h + h_prev), in the RMS norm weighted by `atol + rtol·|x|`. The state is ln(c/c_bulk), Φ₁, Φ₂ [V] and the log-odds of θ (in the electrode and in every agglomerate node), so one absolute tolerance suits every variable. A step whose error exceeds 1 is redone with h·max(0.2, 0.9/√err); after an accepted step h grows by up to 2×, bounded by `dt_min` and `dt_max` (0: `write_interval`). Steps are shortened to land on the output times and on the end of a step. Each step of the protocol starts with Δt and no predictor, since a change of current or voltage is a discontinuity. On a 2C discharge and rest at the default tolerances (`rtol = atol = 10⁻⁴`), the uniform model takes 469 steps against 2434 fixed 1 s steps (voltage error 0.007 mV against 0.019 mV, from fixed 0.25 s steps) and the agglomerate model 395 against 2329 (0.026 mV against 0.016 mV). Both models, corrected mode only.
- **Newton.** Each time step is solved to convergence by Newton's method (docs/model.md section 8). If Newton fails, the sub-step is halved (down to 10⁻¹⁰ s), and after each success it doubles again up to Δt. After 200 failures within one time step the run stops. Near a full particle the voltage falls steeply, so the cutoff is approached with geometrically shrinking sub-steps.
- **Voltage cutoffs.** A sub-step that crosses a cutoff by more than 0.1 mV is repeated with half the length, so a `cc` step ends within 0.1 mV of its cutoff.
- **Constant current and rest** use the applied current directly (rest: I = 0).
- **Constant voltage.** The current is unknown: each time step finds the current I for which the cell voltage equals `V`, to |V − V_set| ≤ 10⁻⁹ V. The root is bracketed, starting from the previous step's current and expanding through I = 0, and then found by the Illinois variant of regula falsi. A current the cell cannot carry for the whole time step (Newton fails) counts as lying beyond the set voltage, which keeps the search monotone. If the bracket collapses without reaching the set voltage, the state is accepted only within 10⁻⁶ V of `V`; otherwise the step has failed. If no current holds `V` for a whole time step (e.g. a hold right after a discharge), the step is retried over half the time, down to 10⁻¹⁰ s, and the hold continues from there.
- **Cell voltage.** The voltage between the current collector and the lithium foil, V = Φ₁(collector) − U_Li − η_Li(I), with the foil at 0 V (docs/model.md section 7). U_Li = (RT/F)·ln(c(0)/c_Li,ref) is the foil's Nernst potential. The lithium counter electrode is a symmetric Butler–Volmer interface, η_Li = (RT/(αF))·asinh(I/(2 i₀,Li)) with α = 0.5 and i₀,Li from the electrolyte concentration at x = 0 (deviation D-12).

## Output

Every output file (`file`, `profile_file`, `restart_write`) has its path relative to the folder the program is run in, in all three implementations.

In corrected mode `Time_Voltage.txt` has these columns:

| Column | Header | Meaning |
|---|---|---|
| 1 | State | `D` (I > 0), `C` (I < 0) or `R` (I = 0) |
| 2 | Time (hours) | |
| 3 | Voltage (Volts) | the cell voltage against the lithium foil |
| 4 | Equivalence | electron equivalents passed per formula unit |
| 5 | Anode_Eta (mV) | −η_Li, negative on discharge |
| 6 | anode_exchange_c (mA/cm2) | i₀,Li |
| 7 | Edge_c0 (mol/cm3) | electrolyte concentration at the foil |
| 8 | Current (mA/cm2) | applied current density, positive on discharge |
| 9 | Step | 1-based index of the step in the expanded list (cycles × steps) |
| 10 | Li_Nernst (mV) | the foil's Nernst potential U_Li |
| 11 | x_front (LixNMC) | agglomerate model only: surface-crystal lithiation of the agglomerate next to the separator |
| 12 | c_collector (mol/cm3) | agglomerate model only: electrolyte concentration at the current collector |

Rows are written every `write_interval` seconds (default 18 s) and at the start and end of every step.

The run's exit reason is `end_of_protocol` when every step completed, or `nan` or `max_time` (99 h) otherwise. When a time step cannot be solved, the reason names the physical limit the cell has reached: `electrolyte_depleted` (the electrolyte in the electrode or in the agglomerate pores has fallen below 10⁻³ of c_bulk somewhere), `particles_full` or `particles_empty` (some particles or crystals within 10⁻³ of full or empty); `solver_fail` if none applies. The last row then reports the last converged sub-step, where the limit was reached. A single-step protocol reports how that step ended (`cutoff_low`, `cutoff_high`, `duration` or `current_limit`).

## Choosing the output

Both are corrected mode, in `&output`, both models, and off by default (the output is then as above).

- **Columns** (`columns`): the time-series columns to write, by name, comma- or blank-separated, case-insensitive (e.g. `columns = 'Voltage, Current'`). The state and the time are always written; the others keep their order and formats. Each model offers its own columns (the crystal model's `Th_*`, the agglomerate model's `x_front` and `c_collector`); an unknown name stops the run.
- **Profiles** (`profile_file`): the state against position, in one long table: two header rows (names, units), then one row per node per profile time with `Time` [h], `x` [µm] and the variables `c` [mol/cm³], `phi1`, `phi2` [V, against the lithium foil], `theta` (the particle θ; the volume-mean θ of the crystal or agglomerate) and, for the crystal and agglomerate models, `theta_surf` (θ at the crystal or agglomerate surface). `profile_vars` chooses some (default: all). A value that does not exist at a node is NaN.
- **When:** profiles are written on output rows, so they never change the time steps: with every `profile_every`-th row (counting the first as 0), at the first row at or after each time in `profile_times` [s], and with the last row.

## Restart files

`restart_write = '<file>'` (group `&output`) writes the state at the end of a run: the electrode state, the crystal or agglomerate state, the time, the capacity and the last current, in plain text with 17 significant digits (an exact round trip). `restart_read = '<file>'` starts a run from it: the protocol runs from its first step at that state, time and capacity, and a first constant-voltage step starts its current search from the stored current. A run continued this way repeats the run it continues exactly (byte for byte in the Fortran and C++ programs, apart from round-off in Li_Nernst; `tests/test_restart.py`); its first output row repeats the last row of that run. The particle model and the mesh sizes must match the input. The three implementations read each other's files. Both models, corrected mode only; both are empty (off) by default.
