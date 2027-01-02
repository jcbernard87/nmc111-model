# Validation

Measured on macOS arm64 (gfortran 14.2, Apple clang 16, Python 3.13, numpy 2.5, bandsolver 0.1.2) on 2026-09-29, except section 3: measured on 2026-12-22 on GitHub Actions (Ubuntu 24.04, gfortran 14, Python 3.12, bandsolver 0.1.3). The public checks (`pytest tests`) recompute everything, and no results are stored in the repository. The exception is section 3: its tests need PyBaMM, so they run in their own workflow, and its plot is stored.

## 1. Reproduction of the original programs (private)

The original programs and their archived outputs are kept privately, together with the fitted values the agglomerate model needs (see parameters.md). The agglomerate model's archived runs were produced on an x86-64 Linux cluster, and their outputs stop at the cluster's 20-minute job limit. The uniform-particle model's archived run was produced on the author's Mac.

- **Reference builds.** The original agglomerate snapshots were rebuilt with `gfortran -O0 -finit-local-zero`: zero-initialization reproduces the cluster's behaviour for an uninitialized output timer (deviation D-19). Over the archived prefixes, the rebuilt runs agree with the cluster outputs to within 0.01 mV in cell voltage (the last printed digit) for all ten runs.
- **Exact reproduction requirements.**
  - Reproducing the original programs' arithmetic bit for bit requires bandsolver to be built **without fused multiply-add contraction** (`-ffp-contract=off`). The original programs, built at `-O0`, never fuse. In the agglomerate model a last-bit difference at the first step grows about tenfold per step.
  - It also needs bandsolver's archival singular-block rule (`pivot="legacy", singular="exact"`, bandsolver ≥ 0.1.2). At step 290 of some runs a block is nearly singular; the original divides by its tiny pivot, where bandsolver's default rule would stop.

| Model | Implementation | Result |
|---|---|---|
| Uniform-particle | Python, Fortran, C++ | byte-identical to the archived output (211 lines) |
| Agglomerate | Fortran, C++ | byte-identical to the rebuilt original over the full length of all 10 archived snapshots |
| Agglomerate | Python | byte-identical to the rebuilt original for the first 1500 steps of all 10 snapshots (full runs take hours in Python); the internal state is bitwise identical over the first 14 steps |

## 2. Corrected mode (public, `tests/`)

Both models' corrected mode uses the log variables and exponential-fitting fluxes of docs/model.md section 8.

| Check | Result |
|---|---|
| Agglomerate model: lithium in the crystals vs the charge passed, 1C discharge to 3.0 V | equal to 10⁻¹² (test); measured 2 × 10⁻¹⁶ |
| Agglomerate model: salt in the macro-pores plus the agglomerate pores | constant to 10⁻¹³ (test) |
| Full (uncondensed) residuals of both scales after one condensed Newton step | ≤ 10⁻⁹ of their size at a perturbed state, every equation |
| Newton convergence from a perturbed iterate, including a state with drained agglomerate cores | quadratic (for example 2.1 × 10⁻³ → 1.3 × 10⁻⁶ → 6.4 × 10⁻¹³) |
| Charge balance of each agglomerate, i₁,in + i₂,in | zero to the Newton tolerance (≤ 10⁻⁷ of i₁,in) |
| Drained agglomerate cores (τ_agg = 22 400 at 1C, 2 240 at 3C) | the discharge runs smoothly to the 3.0 V cutoff, with the pore salt down to 2 × 10⁻¹² c_bulk; lithium conserved to round-off |
| Charge to nearly empty crystals (cycle with a 4.4 V CV step) | completes; θ < 10⁻³ at the end, with no clipping |
| Uniform model: assembled residual vs an independent node-by-node implementation (tests/uniform_reference_residual.py) | agree to 10⁻¹⁰ relative |
| Uniform model: `bandsolver.check_jacobian` at a mid-discharge state | max error < 10⁻⁴ (finite-difference noise) |
| Uniform model: salt and lithium over 1800 s at 1C; separator current | conserved to 10⁻¹²; i₂ = I to 10⁻⁹, no anion flux |
| Uniform model: discharge to the cutoff | reaches 2.5 V at 0.54979 electron equivalents (1C, 2C), the same capacity as the earlier c-variable formulation |
| Rest at equilibrium (no current, Φ₁ = U everywhere), both models | no change to 10⁻¹² |
| Time-step convergence: agglomerate (voltage after 600 s at 2C, Δt = 20 … 2.5 s); uniform (Li-face concentration at 8 s) | orders 0.92, 0.96; 0.96, 0.98 (backward Euler: 1) |
| Mesh convergence: agglomerate radial (4 … 32 volumes) and electrode (8 … 64 cathode volumes); uniform (26 … 201 nodes) | orders 1.99, 2.00; 2.00, 2.00; 2.47, 2.28 (approaching 2) |
| Fortran vs Python vs C++, agglomerate model: 1C, 2C, a full cycle, drained cores | identical output files (apart from round-off, about 10⁻¹⁰ mV, in the Li_Nernst column while c at the foil relaxes to c_ref) |
| Fortran vs C++, uniform model, 1C and 2C | identical files; Python agrees to rtol 10⁻⁵ |

A 1C discharge of the agglomerate model with 30 electrode nodes, 10 agglomerate nodes and 10 s steps takes about 0.4 s in Fortran or C++ and 1.5 s in Python.

## 3. Comparison with PyBaMM (public, `tests/test_pybamm.py`)

The uniform-particle corrected model and [PyBaMM](https://pybamm.org) 26.12.1.0's half-cell Doyle-Fuller-Newman model (`working electrode: positive`, `particle: uniform profile`) solve the same equations with independent code, discretizations (box method and finite volumes) and time integrators (backward Euler and SUNDIALS IDA). [`benchmarks/pybamm_dfn.py`](../benchmarks/pybamm_dfn.py) runs both on the same cell. A [workflow](../.github/workflows/pybamm.yml) repeats the comparison weekly and on pull requests that change the model.

| Case | Capacity [equivalents] | PyBaMM − nmc111-model | Max \|ΔV\| | Mean \|ΔV\| | Max \|Δc\|/c_bulk | Max \|ΔV\| one level coarser | nmc111-model's own change | PyBaMM's own change |
|---|---|---|---|---|---|---|---|---|
| 24 µm, 0.5C | 0.54979 | −1 × 10⁻⁶ | 2.6 µV | 0.6 µV | 5 × 10⁻⁶ | 0.3 µV | 0.2 µV | 2.6 µV |
| 24 µm, 1C | 0.54979 | −6 × 10⁻⁷ | 1.3 µV | 0.3 µV | 3 × 10⁻⁶ | 0.3 µV | 0.2 µV | 1.4 µV |
| 24 µm, 2C | 0.54979 | −3 × 10⁻⁷ | 0.7 µV | 0.1 µV | 2 × 10⁻⁶ | 0.4 µV | 0.2 µV | 0.9 µV |
| 24 µm, 5C | 0.54979 | +1 × 10⁻⁷ | 2.8 µV | 0.2 µV | 8 × 10⁻⁷ | 6.4 µV | 3.7 µV | 0.7 µV |
| 100 µm, 12C, to 3.0 V | 0.44871 | −6 × 10⁻⁶ | 15.3 µV | 2.6 µV | 4 × 10⁻⁵ | 44.6 µV | 33.0 µV | 3.7 µV |

Voltages are compared at equal charge from 2 % to 95 % of the capacity, concentration profiles after 900 s divided by the C-rate. That is before the electrolyte runs out in the 100 µm case, so depletion is checked through the voltage and capacity only. "Own change" is the largest voltage change when a code's mesh (and nmc111-model's time step) is refined from half the final resolution. The tests require the codes to agree within 5 µV (24 µm) and 0.1 mV (100 µm), each code's own change to be below 0.1 mV, capacities within 10⁻³ equivalents and concentrations within 10⁻³ c_bulk.

- **At 5C and 12C, what remains is nmc111-model's discretization error.** The difference is smaller than nmc111-model's own change, larger than PyBaMM's, and falls by half or more with one refinement.
- **From 0.5C to 2C, what remains is a rounding error in PyBaMM.** Its solid-phase charge balance multiplies the full potential, about 3.9 V, by a matrix whose rows add up to zero only to rounding. This acts as a constant extra current of about 6 × 10⁻⁶ A/m², so the capacity shifts in proportion to 1/C-rate, independently of the solver tolerance. The shift changes sign and size with the mesh and the conductivity; refining the mesh does not remove it. The matrix's row sums predict it: at 0.5C on the compared mesh, −1.14 × 10⁻⁶ equivalents against −1.11 × 10⁻⁶ measured, and with σ raised from 0.1 to 1 S/cm, +3.23 × 10⁻⁵ against +3.18 × 10⁻⁵. nmc111-model's own change is 0.2 µV at these rates.
- **The 100 µm case tests electrolyte transport.** At 12C it delivers 82 % of the 24 µm cell's capacity (90 % at 10C), because the electrolyte runs out at the back of the cathode. The rate is chosen for that, not as a practical one. This case ends at 3.0 V instead of 2.5 V: PyBaMM's solver fails near 2.76 V, where the salt there is down to about 2 × 10⁻⁵ c_bulk. nmc111-model, which solves for ln c, continues to 2.5 V.
- **The comparison detects a transport defect.** Building PyBaMM's separator transport with the cathode's porosity, a defect like D-2, shifts the 1C voltage by 555 µV.

**Mapping.** Both codes get the same OCP (the Redlich-Kister polynomial and the ideal logarithmic term), exchange currents, capacity, effective transport and RT/F. `test_mapping_*` checks the OCP, exchange currents, conductivity, capacity and RT/F as PyBaMM evaluates them, and the current and effective transport as passed in; `test_agreement` covers the rest. PyBaMM's temperature is set so that its RT/F equals nmc111-model's rounded constants, and its particle concentrations are scaled to give the same capacity with its own Faraday constant. Its salt balance keeps that constant, which differs by 3 × 10⁻⁶ relative. Its electrolyte potential is measured against a lithium reference and nmc111-model's is electrostatic (D-16); the cell voltages are the same because c_Li,ref = c_bulk. nmc111-model's small background conductivity carries no salt, while in PyBaMM it is part of the electrolyte's conductivity; it is 5 × 10⁻⁷ of the conductivity at c_bulk and matters only near complete depletion. PyBaMM's solver tolerance is 10⁻⁷: at 10⁻⁸ it fails on the finer meshes, and where both finish the voltages differ by at most 0.3 µV. Five of PyBaMM's defaults are changed:

| PyBaMM default | Here |
|---|---|
| A film resistance on the lithium foil | set to zero |
| Extra terms added to the OCP near θ = 0 and 1 | subtracted from the OCP passed in |
| Powers of solution variables smoothed below 10⁻³ | exchange currents written with exp and log, which are not smoothed |
| Conductivity averaged arithmetically onto the face between separator and cathode, which makes the voltage first order in the mesh | harmonic mean, second order (`"harmonic flux coefficients"`); with the default the largest difference is 4.7 to 12.8 µV from 1C to 5C and 74.9 µV in the 100 µm case |
| Conductivity held constant below 10 mol/m³ | limit lowered to 10⁻³ mol/m³ (changes the 100 µm case by 1 µV and 1 × 10⁻⁵ equivalents) |

![Voltage curves of both codes and their difference](pybamm.png)

The comparison covers the corrected mode with uniform particles at constant current. It says nothing about parameter values, the crystal and agglomerate models, or experiments.

## 4. Not covered yet

- Comparison with experimental data. This is done privately and is never published with the repository.
