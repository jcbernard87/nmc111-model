"""What the particle models of corrected mode share: the bookkeeping of their state and the Newton iteration.

The uniform model's state is the electrode array (nj, 4). With crystals or agglomerates it is an object with two
arrays: the electrode's and the particles', one particle per cathode volume (`nodes`).
"""
from __future__ import annotations

import math

import numpy as np

import bandsolver

from .driver import SolverFailure
from .logcore import DIVERGED, bounded, converged, equilibrate, physical_update

SOLVER_ERRORS = (bandsolver.NonFiniteError, bandsolver.SingularBlockError)


class ParticleModel:
    """A particle model: the state is one array, unless `arrays` and `state` say otherwise."""

    theta_names = ("theta",)                            # the lithiation profiles it has

    def arrays(self, st) -> tuple:
        """The state's arrays, the electrode's first."""
        return (st,)

    def state(self, *arrays):
        """The state made of these arrays."""
        return arrays[0]

    def electrode(self, st) -> np.ndarray:
        """The electrode's array (nj, 4)."""
        return self.arrays(st)[0]

    def is_finite(self, st) -> bool:
        return all(bool(np.all(np.isfinite(a))) for a in self.arrays(st))

    def flat(self, st) -> np.ndarray:
        """The state as one vector, for the adaptive driver's error estimate."""
        return np.concatenate([a.ravel() for a in self.arrays(st)])

    def pack(self, st) -> list:
        """The state as the named two-dimensional arrays of a restart file."""
        return [(name, a.reshape(len(a), -1)) for name, a in zip(("c", "xc"), self.arrays(st))]

    def unpack(self, packed: dict):
        """The state from the arrays of a restart file."""
        like = self.arrays(self.initial_state())
        return self.state(*(packed[name].reshape(a.shape).copy() for name, a in zip(("c", "xc"), like)))

    def theta_columns(self, st) -> tuple:
        """Extra columns of the output table."""
        return ()

    # ------------------------------------------------------------------ Newton
    def newton_step(self, old, dt: float, I: float, *, backend: str = "fortran", start=None, history=None):
        """One backward-Euler step from `old`. `start` is the first iterate (default: `old`); `history` collects
        each iteration's update."""
        st = (old if start is None else start).copy()
        prev = math.inf
        for _ in range(self.p.newton_max_iter):
            dx = self.newton_update(st, old, dt, I, backend)
            lam = self.step_length(dx)
            st = self.state(*(a + lam * d for a, d in zip(self.arrays(st), dx)))
            upd = self.update_size(st, dx)
            if history is not None:
                history.append(upd)
            raw = self.raw_update(dx, lam)
            if not math.isfinite(raw) or raw > DIVERGED:
                break
            if lam == 1.0 and converged(upd, prev, self.p.newton_tol):
                return st
            prev = upd
        raise SolverFailure("Newton did not converge")

    def newton_update(self, st, old, dt, I, backend) -> tuple:
        """The solution of the linearized equations at `st`, one array per array of the state."""
        R, A, B, D = self.el.residual_and_blocks(st, old, dt, I)
        A, B, D, G = equilibrate(A, B, D, -R)
        try:
            return (bandsolver.solve(A, B, D, G, backend=backend),)
        except SOLVER_ERRORS as e:
            raise SolverFailure(str(e)) from e

    def step_length(self, dx) -> float:
        return bounded(dx)

    def update_size(self, st, dx) -> float:
        return physical_update(st, dx[0])

    def raw_update(self, dx, lam) -> float:
        """The update by which divergence is judged."""
        return float(np.max(np.abs(dx[0])))


class CondensedModel(ParticleModel):
    """Crystals or agglomerates, condensed into the electrode's diagonal blocks in each Newton iteration, so the
    electrode system stays block-tridiagonal. A subclass gives `particle` (its name), `nodes`, `weights` (volume
    fractions of the particle's nodes), `cs`, `cs_max` and `linearize`."""

    theta_names = ("theta", "theta_surf")

    def theta_summary(self, st):
        """Lithiation of every particle: (at the surface, volume mean), each (nl,)."""
        th = self.cs(st) / self.cs_max
        return th[:, -1], th @ self.weights

    def theta_columns(self, st) -> tuple:
        surface, mean = self.theta_summary(st)          # at the first and last particle
        return float(surface[0]), float(mean[0]), float(surface[-1]), float(mean[-1])

    def newton_update(self, st, old, dt, I, backend) -> tuple:
        """`linearize` gives the electrode's R, A, B, D without the particles' response; the particles' A, B, D
        (nl, n, m, m) and right-hand sides (4, nl, n, m): minus their residual, and minus its derivative with
        respect to the electrode's u, phi1 and phi2; and how the electrode's first three rows depend on the
        particles' last nodes: w (nl,) times J (nl, 3, nodes * m)."""
        (Re, Ae, Be, De), (A, B, D, rhs), (w, J) = self.linearize(st, old, dt, I)
        nl, n, m = rhs.shape[1:]
        A, B, D, *r = equilibrate(A, B, D, *rhs)
        try:                                            # all particles stacked into one system, factored once
            fac = bandsolver.factor(*(M.reshape(-1, m, m) for M in (A, B, D)), backend=backend)
            sol = [fac.solve(q.reshape(-1, m)).reshape(nl, n, m) for q in r]
        except SOLVER_ERRORS as e:
            raise SolverFailure(f"{self.particle} solve: {e}") from e
        dx0, Z = sol[0], np.stack(sol[1:], axis=-1)     # Z (nl, n, m, 3): response to the electrode's u, phi1, phi2
        k = J.shape[2]
        last = n - k // m
        Be[self.nodes, :3, :3] += w[:, None, None] * np.einsum("lrk,lkc->lrc", J, Z[:, last:].reshape(nl, k, 3))
        G = -Re
        G[self.nodes, :3] -= w[:, None] * np.einsum("lrk,lk->lr", J, dx0[:, last:].reshape(nl, k))
        Ae, Be, De, G = equilibrate(Ae, Be, De, G)
        try:
            dxe = bandsolver.solve(Ae, Be, De, G, backend=backend)
        except SOLVER_ERRORS as e:
            raise SolverFailure(f"electrode solve: {e}") from e
        dxp = dx0 + np.einsum("lnkc,lc->lnk", Z, dxe[self.nodes, :3])
        return dxe, dxp.reshape(self.arrays(st)[1].shape)

    def raw_update(self, dx, lam) -> float:
        # the damped electrode update: near theta = 0 or 1 a linearized log-odds update of the particles is
        # legitimately huge, and through the condensation it also inflates the undamped electrode update;
        # `bounded` scales both down
        return lam * super().raw_update(dx, lam)
