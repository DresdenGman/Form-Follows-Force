"""SIMP compliance minimization on a regular 2-D or 3-D grid.

Modified SIMP (Sigmund 2007), as used by Andreassen et al. (2011)::

    E(x) = Emin + x^p (E0 − Emin)

The objective is compliance c = Uᵀ K U, summed over load cases. The volume
constraint is applied to the physical density of designable elements. Passive
solid and passive void cells are overwritten after every update.

This module implements the published formulation. It does not include the
all-rights-reserved MATLAB source from DTU.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from formfollowsforce import fem2d, fem3d
from formfollowsforce.filters import DensityFilter, heaviside_projection, sensitivity_filter, tanh_projection
from formfollowsforce.optimizers import MMAState, mma_update, optimality_criteria


@dataclass
class OptimizeResult:
    x: np.ndarray
    xphys: np.ndarray
    compliance: float
    """Compliance of the returned physical density, reanalyzed after the last update."""

    compliance_printed: float
    """Compliance printed on the last iteration, before that iteration's update.

    This is the number the 88-line educational code writes to the console, and
    it is the convention behind the published MBB figures. In the robust
    formulation it is the eroded-design objective.
    """

    volume_fraction: float
    iterations: int
    converged: bool
    history: list[dict] = field(default_factory=list)
    frames: list[np.ndarray] = field(default_factory=list)
    young: float = 1.0
    nu: float = 0.3
    emin: float = 1e-9
    penal: float = 3.0
    rmin: float = 1.5
    filter_mode: str = "sensitivity"
    optimizer: str = "oc"
    dim: int = 2
    compliance_eroded: float = 0.0
    """Worst-case (eroded) compliance when ``filter_mode='robust'``; otherwise 0."""

    def summary(self) -> dict:
        return {
            "compliance_final": self.compliance,
            "compliance_printed": self.compliance_printed,
            "compliance_eroded": self.compliance_eroded,
            "volume_fraction": self.volume_fraction,
            "iterations": self.iterations,
            "converged": self.converged,
            "penal": self.penal,
            "rmin": self.rmin,
            "filter": self.filter_mode,
            "optimizer": self.optimizer,
            "shape": list(self.xphys.shape),
            "young": self.young,
            "nu": self.nu,
            "emin": self.emin,
            "dim": self.dim,
        }


def _simp_modulus(xphys: np.ndarray, penal: float, young: float, emin: float) -> np.ndarray:
    return emin + xphys**penal * (young - emin)


def optimize(
    forces: np.ndarray,
    fixed: np.ndarray,
    *,
    nelx: int,
    nely: int,
    nelz: int | None = None,
    volfrac: float = 0.4,
    penal: float = 3.0,
    rmin: float = 1.5,
    young: float = 1.0,
    emin: float = 1e-9,
    nu: float = 0.3,
    filter_mode: str = "sensitivity",
    optimizer: str = "oc",
    maxiter: int = 200,
    change_tol: float = 0.01,
    move: float = 0.2,
    passive_solid: np.ndarray | None = None,
    passive_void: np.ndarray | None = None,
    weights: np.ndarray | None = None,
    beta_max: float = 16.0,
    eta_delta: float = 0.12,
    store_every: int = 1,
    mirror: str | None = None,
    verbose: bool = False,
    x_init: np.ndarray | None = None,
    beta0: float = 1.0,
    precond: str = "jacobi",
    beta_every: int = 8,
) -> OptimizeResult:
    """Minimize compliance of a rectangular design domain.

    Parameters
    ----------
    forces:
        Load vector of length ndof, or an (ndof, nload) array of load cases.
    fixed:
        Boolean mask, True where the displacement is held at 0.
    filter_mode:
        ``sensitivity``, ``density``, ``heaviside``, or ``robust``. Robust is
        the three-field projection of Wang, Lazarov, and Sigmund: the objective
        is the eroded design, the volume constraint is the dilated design, and
        the returned field is the intermediate projection.
    beta_every:
        With ``heaviside`` or ``robust``, beta doubles every ``beta_every``
        iterations (or when the change drops under ``change_tol``), up to
        ``beta_max``. The default 8 is what rounds 1-3 used.
    precond:
        3-D CG preconditioner, ``"jacobi"`` (default, rounds 1-3) or
        ``"amg"`` (smoothed aggregation, needs pyamg; round 4).
    volfrac:
        Target mean physical density on **designable** elements. Passive solid
        and passive void do not count toward the budget or the quota.
    mirror:
        ``"x"``, ``"y"``, or ``"z"`` to average the design with its mirror
        image after every update. Axis names match the array axes
        ``(y, x)`` in 2-D and ``(x, y, z)`` in 3-D — see ``mirror_axis``.
    """
    if filter_mode not in {"sensitivity", "density", "heaviside", "robust"}:
        raise ValueError(f"unknown filter_mode {filter_mode}")
    if not 0.0 < eta_delta < 0.5:
        raise ValueError("eta_delta must lie in (0, 0.5)")
    eta_eroded = min(0.9, 0.5 + eta_delta)
    eta_dilated = max(0.1, 0.5 - eta_delta)
    if optimizer not in {"oc", "mma"}:
        raise ValueError(f"unknown optimizer {optimizer}")
    dim = 2 if nelz is None else 3
    if dim == 2:
        shape = (nely, nelx)
        ke0 = fem2d.element_stiffness(1.0, nu)
        edof = fem2d.element_dof_map(nelx, nely)
        assemble, solve, energies = fem2d.assemble, fem2d.solve, fem2d.element_energies
    else:
        assert nelz is not None
        shape = (nelx, nely, nelz)
        ke0 = fem3d.element_stiffness(1.0, nu)
        edof = fem3d.element_dof_map(nelx, nely, nelz)
        assemble, solve, energies = fem3d.assemble, fem3d.solve, fem3d.element_energies

    if forces.shape[0] != fixed.shape[0]:
        raise ValueError("forces and fixed must share the same dof count")
    solid = np.zeros(shape, dtype=bool) if passive_solid is None else np.asarray(passive_solid, dtype=bool)
    void = np.zeros(shape, dtype=bool) if passive_void is None else np.asarray(passive_void, dtype=bool)
    if solid.shape != shape or void.shape != shape:
        raise ValueError(f"passive masks must have shape {shape}")
    if np.any(solid & void):
        raise ValueError("an element cannot be both passive solid and passive void")
    designable = ~(solid | void)
    n_design = int(designable.sum())
    if n_design == 0:
        raise ValueError("no designable elements")
    target_sum = float(volfrac) * n_design

    load_w = None
    if forces.ndim == 2:
        load_w = np.ones(forces.shape[1]) if weights is None else np.asarray(weights, dtype=float)
        if load_w.shape != (forces.shape[1],):
            raise ValueError("weights must match the number of load cases")

    filt = DensityFilter(shape, rmin)
    if x_init is None:
        x = np.full(shape, float(volfrac), dtype=float)
    else:
        x = np.clip(np.asarray(x_init, dtype=float), 0.0, 1.0)
        if x.shape != shape:
            raise ValueError(f"x_init shape {x.shape} != {shape}")
    x[solid] = 1.0
    x[void] = 0.0
    beta = float(beta0)
    if beta < 0:
        raise ValueError("beta0 must be non-negative")
    mma_state = MMAState()
    history: list[dict] = []
    frames: list[np.ndarray] = []
    change = 1.0
    iteration = 0
    printed = 0.0
    xphys = x.copy()
    last_U = None

    def physical_of(design: np.ndarray, beta_value: float) -> np.ndarray:
        if filter_mode == "sensitivity":
            phys = design.copy()
        else:
            tilde = filt.apply(design)
            if filter_mode == "heaviside":
                phys, _ = heaviside_projection(tilde, beta_value)
            else:
                phys = tilde
        phys = phys.copy()
        phys[solid] = 1.0
        phys[void] = 0.0
        return phys

    def _projected(design: np.ndarray, eta: float) -> tuple[np.ndarray, np.ndarray]:
        tilde = filt.apply(design)
        field, deriv = tanh_projection(tilde, beta, eta)
        field = field.copy()
        field[solid] = 1.0
        field[void] = 0.0
        return field, deriv

    def volume_of_designable(design: np.ndarray) -> np.ndarray:
        """Return a field whose sum equals the designable physical volume.

        Used inside the OC/MMA bisection. Passive cells contribute 0 so the
        target sum stays ``volfrac * n_design``. The robust formulation
        constrains the dilated projection.
        """
        if filter_mode == "robust":
            phys, _ = _projected(design, eta_dilated)
        else:
            phys = physical_of(design, beta)
        masked = np.zeros_like(phys)
        masked[designable] = phys[designable]
        return masked

    eroded_objective = 0.0
    while change > change_tol and iteration < maxiter:
        iteration += 1
        deriv_eroded = None
        deriv_dilated = None
        if filter_mode == "robust":
            x_eroded, deriv_eroded = _projected(x, eta_eroded)
            _, deriv_dilated = _projected(x, eta_dilated)
            x_plot, _ = _projected(x, 0.5)
            xphys = x_eroded
        else:
            xphys = physical_of(x, beta)
            x_plot = xphys
        moduli = _simp_modulus(xphys, penal, young, emin)
        K = assemble(moduli, ke0, edof)
        if dim == 3:
            U = solve(K, forces, fixed, u0=last_U, rtol=1e-5, precond=precond, shape=shape)
        else:
            U = solve(K, forces, fixed, u0=last_U)
        last_U = U
        ce = energies(U, ke0, edof)
        if load_w is None:
            compliance = float(np.sum(moduli * ce))
            dc_phys = -penal * (young - emin) * xphys ** (penal - 1.0) * ce
        else:
            # element_energies already summed the load cases. Recompute weighted.
            # energies() sums unweighted columns; weight them explicitly.
            if U.ndim == 1:
                compliance = float(np.sum(moduli * ce))
                dc_phys = -penal * (young - emin) * xphys ** (penal - 1.0) * ce
            else:
                compliance = 0.0
                dc_phys = np.zeros_like(xphys)
                dofs = edof.reshape(-1, edof.shape[-1])
                flat_mod = moduli.ravel()
                acc = np.zeros(dofs.shape[0])
                for col, w in enumerate(load_w):
                    ue = U[dofs, col]
                    ce_k = np.einsum("ei,ij,ej->e", ue, ke0, ue)
                    compliance += float(w * np.sum(flat_mod * ce_k))
                    acc += w * ce_k
                ce_w = acc.reshape(shape)
                dc_phys = -penal * (young - emin) * xphys ** (penal - 1.0) * ce_w
        printed = compliance

        if filter_mode == "sensitivity":
            dc = sensitivity_filter(xphys, dc_phys, filt)
            dv = np.ones_like(x)
        elif filter_mode == "density":
            dc = filt.chain(dc_phys)
            dv = filt.chain(np.ones_like(x))
        elif filter_mode == "robust":
            # Objective depends on the eroded field; the volume constraint on the dilated field.
            dc = filt.chain(dc_phys * deriv_eroded)
            dv = filt.chain(deriv_dilated)
        else:
            tilde = filt.apply(x)
            _, dx_dtilde = heaviside_projection(tilde, beta)
            dc = filt.chain(dc_phys * dx_dtilde)
            dv = filt.chain(dx_dtilde)
        dc = dc.copy()
        dv = dv.copy()
        dc[solid | void] = 0.0
        dv[solid | void] = 0.0

        if optimizer == "oc":
            xnew = optimality_criteria(
                x, dc, dv, target_sum, move=move, physical=volume_of_designable
            )
        else:
            xnew, mma_state = mma_update(
                x, dc, dv, target_sum, mma_state, move=move, physical=volume_of_designable
            )
        xnew = xnew.copy()
        xnew[solid] = 1.0
        xnew[void] = 0.0
        xnew = _mirror(xnew, mirror, dim)
        xnew[solid] = 1.0
        xnew[void] = 0.0
        change = float(np.max(np.abs(xnew - x)))
        x = xnew
        if filter_mode == "robust":
            dilated_now, _ = _projected(x, eta_dilated)
            vol = float(dilated_now[designable].mean()) if n_design else 0.0
        else:
            vol = float(xphys[designable].mean()) if n_design else 0.0
        history.append(
            {
                "iteration": iteration,
                "compliance": compliance,
                "volume_fraction_designable": vol,
                "change": change,
                "beta": beta,
            }
        )
        if store_every and (iteration % store_every == 0 or change <= change_tol):
            frames.append(x_plot.copy())
        eroded_objective = compliance
        if verbose:
            print(
                f"it {iteration:4d}  c={compliance:.6g}  vol={vol:.3f}  "
                f"ch={change:.4f}  beta={beta:.3g}",
                flush=True,
            )
        if filter_mode in {"heaviside", "robust"} and beta < beta_max and (iteration % beta_every == 0 or change <= change_tol):
            beta = min(beta_max, beta * 2.0)
            change = 1.0

    if filter_mode == "robust":
        xphys, _ = _projected(x, 0.5)
    else:
        xphys = physical_of(x, beta)
    moduli = _simp_modulus(xphys, penal, young, emin)
    K = assemble(moduli, ke0, edof)
    if dim == 3:
        U = solve(K, forces, fixed, u0=last_U, rtol=1e-6, precond=precond, shape=shape)
    else:
        U = solve(K, forces, fixed, u0=last_U)
    ce = energies(U, ke0, edof)
    if load_w is None or U.ndim == 1:
        final_c = float(np.sum(moduli * ce))
    else:
        final_c = 0.0
        dofs = edof.reshape(-1, edof.shape[-1])
        flat_mod = moduli.ravel()
        for col, w in enumerate(load_w):
            ue = U[dofs, col]
            ce_k = np.einsum("ei,ij,ej->e", ue, ke0, ue)
            final_c += float(w * np.sum(flat_mod * ce_k))
    if not frames or not np.array_equal(frames[-1], xphys):
        frames.append(xphys.copy())
    return OptimizeResult(
        x=x,
        xphys=xphys,
        compliance=final_c,
        compliance_printed=printed,
        volume_fraction=float(xphys[designable].mean()),
        iterations=iteration,
        converged=change <= change_tol,
        history=history,
        frames=frames,
        compliance_eroded=eroded_objective if filter_mode == "robust" else 0.0,
        young=young,
        nu=nu,
        emin=emin,
        penal=penal,
        rmin=rmin,
        filter_mode=filter_mode,
        optimizer=optimizer,
        dim=dim,
    )


def _mirror(x: np.ndarray, mirror: str | None, dim: int) -> np.ndarray:
    if mirror is None:
        return x
    if dim == 2:
        # shape (nely, nelx) = (y, x)
        names = {"y": 0, "x": 1}
    else:
        names = {"x": 0, "y": 1, "z": 2}
    out = x
    for char in mirror:
        axis = names[char]
        out = 0.5 * (out + np.flip(out, axis=axis))
    return out


def reanalyze(
    xphys: np.ndarray,
    forces: np.ndarray,
    fixed: np.ndarray,
    *,
    threshold: float | None = 0.5,
    penal: float = 1.0,
    young: float = 1.0,
    emin: float = 1e-9,
    nu: float = 0.3,
    rtol: float | None = None,
    precond: str = "jacobi",
) -> dict:
    """Forward FEA of a frozen density field. This is a simulation, not a test.

    If ``threshold`` is not None, densities at or above it become 1 and the
    rest become 0 before the solve (penal should stay 1 for a binary solid).
    Returns compliance, volume fraction, and von Mises summaries. The maximum
    von Mises sits next to point loads and is not a material allowable.
    """
    field = np.asarray(xphys, dtype=float)
    if threshold is not None:
        field = (field >= threshold).astype(float)
    moduli = emin + field**penal * (young - emin)
    if field.ndim == 2:
        nely, nelx = field.shape
        ke0 = fem2d.element_stiffness(1.0, nu)
        edof = fem2d.element_dof_map(nelx, nely)
        K = fem2d.assemble(moduli, ke0, edof)
        U = fem2d.solve(K, forces, fixed)
        ce = fem2d.element_energies(U, ke0, edof)
        vm = fem2d.von_mises(U, edof, moduli, nu)
    elif field.ndim == 3:
        nelx, nely, nelz = field.shape
        ke0 = fem3d.element_stiffness(1.0, nu)
        edof = fem3d.element_dof_map(nelx, nely, nelz)
        K = fem3d.assemble(moduli, ke0, edof)
        U = fem3d.solve(K, forces, fixed, rtol=1e-8 if rtol is None else rtol, precond=precond, shape=field.shape)
        ce = fem3d.element_energies(U, ke0, edof)
        vm = fem3d.von_mises(U, edof, moduli, nu)
    else:
        raise ValueError("xphys must be 2-D or 3-D")
    compliance = float(np.sum(moduli * ce))
    solid = field >= (0.5 if threshold is None else threshold)
    # After thresholding, field is already 0/1, so solid is the material set.
    if threshold is not None:
        solid = field > 0.5
    vm_solid = vm[solid] if np.any(solid) else np.array([0.0])
    return {
        "compliance": compliance,
        "volume_fraction": float(field.mean()),
        "volume_elements": float(field.sum()),
        "n_elements": int(field.size),
        "max_von_mises_solid": float(vm_solid.max()),
        "p95_von_mises_solid": float(np.percentile(vm_solid, 95)),
        "median_von_mises_solid": float(np.median(vm_solid)),
        "threshold": threshold,
        "label": "simulation",
        "von_mises": vm,
        "displacement": U,
        "field": field,
    }
