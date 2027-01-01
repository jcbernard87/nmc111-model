"""Corrected-mode time driver shared by both models (docs/protocol.md).

A protocol of constant-current, constant-voltage and rest steps is run with backward Euler,
each step solved to convergence by the model's Newton step. The driver is independent of the
model: it works with any *stepper*, an object with

- ``p``: parameters with the protocol fields (``steps``, ``cycles``, ``C_rate``, ``V_min``,
  ``V_max``, ``write_interval``, ``dt``, ``i_1C``, ``mass_area``)
- ``initial_state()``
- ``newton_step(state, h, I) -> state``: one converged backward-Euler step, or ``SolverFailure``
- ``voltage(state, I) -> float``: the cell voltage against the lithium foil
- ``row(t, state, mAhg, I, k) -> tuple``: one output row
- ``finite(state) -> bool``
- ``limit_reason(state) -> str or None`` (optional): the physical limit the state has reached, if any,
  used as the exit reason when a step cannot be solved (see LIMIT_* below)

Sub-steps are halved when Newton fails, voltage cutoffs are located to within EVENT_DV, and a
constant-voltage step finds its current by bracketing (see cv_step), in sub-steps if no current holds
the voltage for a whole time step (cv_advance).

With p.dt_mode = 'adaptive' the time step is chosen from an estimate of backward Euler's local error:
the difference between the new state and the linear predictor through the last two states, times
h/(h + h_prev), in the weighted RMS norm with weights atol + rtol*|x| (the stepper's state, or
stepper.flat(state), is ln c, potentials and log-odds, so one atol suits every variable). A step whose
error exceeds 1 is redone with a smaller h; steps are shortened to land on the output times. Each
protocol step starts again from p.dt, without a predictor (a step change of current or voltage is a
discontinuity).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

from .protocol import Step, expand


class SolverFailure(RuntimeError):
    pass


EVENT_DV = 1.0e-4      # a cutoff crossing is located to within this voltage [V] ...
MIN_SUBSTEP = 1.0e-10     # [s] Newton failures halve the sub-step down to this, then give up ...
MAX_FAILURES = 200        # ... or give up after this many Newton failures within one time step
# Physical limits reported as the exit reason when a step cannot be solved
LIMIT_DEPLETED = 1.0e-3   # electrolyte below this fraction of c_bulk anywhere: 'electrolyte_depleted'
LIMIT_THETA = 1.0e-3      # particles within this of full (or empty): 'particles_full' / 'particles_empty'


def limit_reason(c_min: float, c_bulk: float, theta_min: float, theta_max: float):
    """The physical limit a state has reached, or None."""
    if c_min < LIMIT_DEPLETED * c_bulk:
        return "electrolyte_depleted"
    if theta_max > 1.0 - LIMIT_THETA:
        return "particles_full"
    if theta_min < LIMIT_THETA:
        return "particles_empty"
    return None
EVENT_MIN_DT = 1.0e-12  # ... or this sub-step length [s]
CV_TOL = 1.0e-9        # [V]
CV_ACCEPT = 1.0e-6     # [V] a collapsed bracket is accepted only this close to the set voltage


@dataclass
class ProtocolResult:
    rows: list = field(default_factory=list)
    exit_reason: str = ""
    steps: int = 0
    final_state: Any = None
    end: tuple = (0.0, 0.0, 0.0)          # (t [s], capacity [mAh/g], current [A]) at the end, for a restart


def advance(stepper, state, dt: float, I: float, *, margin=None):
    """Advance by dt with backward Euler, halving the sub-step on Newton failure.

    `margin(state)` is the distance to the nearest voltage cutoff (negative once crossed). A
    sub-step that crosses by more than EVENT_DV is retried with half the length, so the step
    ends within EVENT_DV of the cutoff. Newton failures halve the sub-step, down to MIN_SUBSTEP and
    at most MAX_FAILURES times per step, then raise SolverFailure; after each success the sub-step doubles again
    (up to dt), so a
    failure does not leave the rest of the step crawling at a tiny sub-step.
    Returns (state, time advanced, stopped).
    """
    t_done, h, failures = 0.0, dt, 0
    while t_done < dt:
        h = min(h, dt - t_done)
        try:
            new = stepper.newton_step(state, h, I)
        except SolverFailure as e:
            failures += 1
            if h / 2 < MIN_SUBSTEP or failures >= MAX_FAILURES:
                e.state, e.t_done = state, t_done        # the progress made before giving up
                raise
            h = h / 2
            continue
        if margin is not None:
            m = margin(new)
            if m < 0.0:
                if m < -EVENT_DV and h / 2 >= EVENT_MIN_DT:
                    h = h / 2
                    continue
                return new, t_done + h, True
        state, t_done = new, t_done + h
        h = 2.0 * h
    return state, t_done, False


def cv_step(stepper, state, h: float, V_set: float, I_guess: float):
    """One time step at constant voltage: find the current I with V(I) = V_set.

    f(I) = V(I) - V_set decreases with I. A current the cell cannot carry for the whole step
    (Newton fails) is treated as f = +inf when charging and -inf when discharging, which keeps
    f monotone. The root is bracketed (expanding from the previous current, through I = 0) and
    then found by the Illinois variant of regula falsi, with bisection when a bound is infinite.
    """
    p = stepper.p
    states = {}

    def f(I):
        try:
            new = stepper.newton_step(state, h, I)
        except SolverFailure:
            return math.inf if I < 0 else -math.inf
        states[I] = new
        return stepper.voltage(new, I) - V_set

    I = I_guess
    fI = f(I)
    if abs(fI) <= CV_TOL:
        return states[I], I
    # bracket: a < b with f(a) > 0 > f(b)
    grow = max(abs(I), 1.0e-2 * p.i_1C)
    a = b = None
    fa = fb = None
    for _ in range(60):
        if fI > 0:
            a, fa = I, fI
            if b is not None:
                break
            I = 0.0 if I < 0 else I + grow
        else:
            b, fb = I, fI
            if a is not None:
                break
            I = 0.0 if I > 0 else I - grow
        grow *= 2.0
        fI = f(I)
        if abs(fI) <= CV_TOL:
            return states[I], I
    if a is None or b is None:
        raise SolverFailure("constant-voltage current could not be bracketed")
    side = 0
    for _ in range(200):
        if math.isfinite(fa) and math.isfinite(fb):
            I = (a * fb - b * fa) / (fb - fa)
            if not (a < I < b):
                I = 0.5 * (a + b)
        else:
            I = 0.5 * (a + b)
        fI = f(I)
        if abs(fI) <= CV_TOL or (b - a) <= 1.0e-14 * p.i_1C:
            # a collapsed bracket can sit on the edge of the currents for which a step converges, next
            # to a state far from V_set: accept only a state on the set voltage
            if I in states and abs(fI) <= CV_ACCEPT:
                return states[I], I
            raise SolverFailure("constant-voltage step: no feasible current at the set voltage")
        if fI > 0:
            a, fa = I, fI
            if side == 1 and math.isfinite(fb):
                fb *= 0.5
            side = 1
        else:
            b, fb = I, fI
            if side == -1 and math.isfinite(fa):
                fa *= 0.5
            side = -1
    raise SolverFailure("constant-voltage current iteration did not converge")


def cv_advance(stepper, state, h: float, V_set: float, I_guess: float):
    """A constant-voltage sub-step: cv_step over h, halved (down to MIN_SUBSTEP) while no current holds V_set
    for that long. Returns (state, I, time advanced); the protocol continues the hold from there."""
    while True:
        try:
            new, I = cv_step(stepper, state, h, V_set, I_guess)
            return new, I, h
        except SolverFailure:
            if h / 2 < MIN_SUBSTEP:
                raise
            h = h / 2


def run_protocol(stepper, *, max_steps: Optional[int] = None, result=None, start=None) -> ProtocolResult:
    """Run the protocol p.steps (repeated p.cycles times). `start` = (state, t, mAhg, I) continues from a
    restart: the protocol runs from its first step at that state, time and capacity, and a constant-voltage
    first step starts from the current I, as it would after the run the restart came from."""
    p = stepper.p
    steps = expand(p)
    state = stepper.initial_state() if start is None else start[0]
    dt = p.dt
    t, mAhg, n_done = (0.0, 0.0, 0) if start is None else (start[1], start[2], 0)
    res = result if result is not None else ProtocolResult()

    def first_current(st: Step) -> float:
        return st.C * p.i_1C if st.kind == "cc" else 0.0

    def finish(reason, k, I, row=True):
        if row:
            res.rows.append(stepper.row(t, state, mAhg, I, k))
        res.exit_reason, res.steps, res.final_state, res.end = reason, n_done, state, (t, mAhg, I)
        return res

    adaptive = getattr(p, "dt_mode", "fixed") == "adaptive"
    if adaptive:
        flat = getattr(stepper, "flat", np.ravel)
        h_max = p.dt_max if p.dt_max > 0 else p.write_interval

    I = first_current(steps[0])
    res.rows.append(stepper.row(t, state, mAhg, I, 1))
    if start is not None and steps[0].kind == "cv":
        I = start[3]
    last_write = t
    reason = ""
    for k, st in enumerate(steps, start=1):
        t_step = 0.0
        if st.kind != "cv":
            I = first_current(st)
        h_next, prev = dt, None              # adaptive: the next step, and (state, step) before this one
        while True:
            if max_steps is not None and n_done >= max_steps:
                return finish("max_steps", k, I, row=t > last_write)     # unless the last row holds this state
            if adaptive:
                h = min(h_next, h_max, last_write + p.write_interval - t)
                if st.t is not None:
                    h = min(h, st.t - t_step)
                clipped, I_start = h < h_next, I
            else:
                h = dt if st.t is None else min(dt, st.t - t_step)
            try:
                if st.kind == "cv":
                    new, I, h_done = cv_advance(stepper, state, h, st.V, I)
                    stopped = st.Imin is not None and abs(I) <= st.Imin * p.i_1C
                    why = "current_limit"
                else:
                    margin = None
                    if st.kind == "cc":
                        def margin(sn, I=I, st=st):
                            # a discharge ends at Vmin, a charge at Vmax (the other bound is not its cutoff)
                            v = stepper.voltage(sn, I)
                            return v - st.Vmin if I > 0 else (st.Vmax - v if I < 0 else min(v - st.Vmin, st.Vmax - v))
                    new, h_done, stopped = advance(stepper, state, h, I, margin=margin)
                    why = "cutoff_low" if stopped and stepper.voltage(new, I) <= st.Vmin else "cutoff_high"
            except SolverFailure as e:
                # keep the sub-steps completed before the failure: the limit is judged where it was reached
                if getattr(e, "t_done", 0.0) > 0.0:
                    mAhg = mAhg + 1000.0 * (I / p.mass_area) * e.t_done / 3600.0
                    state, t, n_done = e.state, t + e.t_done, n_done + 1
                why = getattr(stepper, "limit_reason", lambda s: None)(state)
                return finish(why or "solver_fail", k, I)
            if adaptive and not stopped:
                x0, xn = flat(state), flat(new)
                fac = 2.0
                if prev is not None:
                    xp, hp = prev
                    pred = x0 + (h_done / hp) * (x0 - xp)
                    terms = ((xn - pred) / (p.atol + p.rtol * np.abs(xn))) ** 2
                    s = 0.0
                    for v in terms.tolist():         # summed in order, as in the Fortran and C++ programs
                        s += v
                    err = h_done / (h_done + hp) * math.sqrt(s / terms.size)
                    fac = 2.0 if err == 0.0 else min(2.0, max(0.2, 0.9 / math.sqrt(err)))
                    if err > 1.0 and h_done > p.dt_min:
                        h_next, I = max(p.dt_min, h_done * fac), I_start     # redo the step, shorter
                        continue
                prev = (x0, h_done)
                if not (clipped and fac >= 1.0):     # a step shortened to land on a write time keeps h_next
                    h_next = max(p.dt_min, h_done * fac)
            mAhg = mAhg + 1000.0 * (I / p.mass_area) * h_done / 3600.0
            state, t, t_step, n_done = new, t + h_done, t_step + h_done, n_done + 1
            if not stepper.finite(state):
                return finish("nan", k, I)
            if stopped or (st.t is not None and t_step >= st.t * (1.0 - 1.0e-12)):
                res.rows.append(stepper.row(t, state, mAhg, I, k))
                last_write = t
                reason = why if stopped else "duration"
                break
            if t - last_write >= p.write_interval * (1.0 - 1.0e-12 if adaptive else 1.0):
                res.rows.append(stepper.row(t, state, mAhg, I, k))
                last_write = t
            if t >= 99.0 * 3600.0:
                return finish("max_time", k, I)
    res.exit_reason = reason if len(steps) == 1 else "end_of_protocol"
    res.steps, res.final_state, res.end = n_done, state, (t, mAhg, I)
    return res
