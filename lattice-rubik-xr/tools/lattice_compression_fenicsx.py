#!/usr/bin/env python3
"""
Lattice Rubik -> FEniCSx compression test
=========================================

Reads the layout JSON exported by lattice_rubik_xr.html ("JSON (layout)" button),
rebuilds every unit cell as solid voxels (same geometry, density and rotation as the app),
and runs a linear-elastic uniaxial compression test in FEniCSx (dolfinx >= 0.10).

    Compression axis : y (vertical in the app). Bottom platen fixed, top platen pushed down.
    Platens          : "bonded" (no lateral slip at either face) - default
                       "frictionless" (faces may slide sideways; rigid motions removed)
    Output           : effective modulus, reaction force, relative density,
                       strain in each of the three layers, von Mises stress field.

Usage
-----
    python lattice_compression_fenicsx.py --layout lattice_rubik_layout.json
    python lattice_compression_fenicsx.py --layout my.json --vox 28 --Es 110000 --nu 0.34 --strain 0.01
    python lattice_compression_fenicsx.py            # built-in "graded" demo layout

Outputs (in --out, default ./compression_results):
    summary.json          numbers (E_eff, force, density, layer strains, ...)
    layer_strains.csv     strain of bottom / middle / top layer
    stress.png            mid-plane von Mises slice + per-layer strain bars
    result.vtu (+ .pvd)   displacement + von Mises for ParaView (warp by vector to see deformation)

Install (conda/mamba, recommended):
    mamba create -n fenicsx -c conda-forge fenics-dolfinx mpich pyvista matplotlib scipy
    (Windows: use WSL2 / Ubuntu, or the dolfinx Docker image)

Notes / limits
--------------
* Linear elasticity, small strain: valid for the initial stiffness of the lattice, NOT for
  buckling, plateau stress or densification. See NEXT STEPS at the bottom of this file.
* Partial-volume voxels: each voxel's stiffness is scaled by its solid fraction (4x4x4 samples),
  so volume is exact-ish but strut surfaces are smeared over ~1 voxel. Re-run with a larger --vox
  until E_eff changes by less than a few percent (mesh-convergence check).
* Only the largest face-connected piece of solid that touches both platens is kept; loose
  fragments (which carry no load) are reported and dropped.
* von Mises is the stress in the solid material; the map shows voxels that are >= 50 % solid.
* Runs in serial (one process).
"""
import argparse, json, os, time
import numpy as np

# ---------------------------------------------------------------------------
# 1. Unit-cell geometry (identical to the web app; cell occupies [-0.5, 0.5]^3)
# ---------------------------------------------------------------------------
CORNERS = np.array([[x, y, z] for x in (-.5, .5) for y in (-.5, .5) for z in (-.5, .5)])
FACEC = np.array([[.5, 0, 0], [-.5, 0, 0], [0, .5, 0], [0, -.5, 0], [0, 0, .5], [0, 0, -.5]])


def _corner_pairs(test):
    return [(CORNERS[i], CORNERS[j]) for i in range(8) for j in range(i + 1, 8) if test(CORNERS[i], CORNERS[j])]


def _ndiff(a, b):
    return int(np.sum(a != b))


def strut_pairs(t):
    c0 = np.zeros(3)
    if t == "sc":
        return _corner_pairs(lambda a, b: _ndiff(a, b) == 1)
    if t == "bcc":
        return [(c, c0) for c in CORNERS]
    if t == "bccz":
        return [(c, c0) for c in CORNERS] + _corner_pairs(lambda a, b: _ndiff(a, b) == 1 and a[1] != b[1])
    if t == "fcc":
        return _corner_pairs(lambda a, b: _ndiff(a, b) == 2)
    if t == "octet":
        p = _corner_pairs(lambda a, b: _ndiff(a, b) == 2)
        p += [(FACEC[i], FACEC[j]) for i in range(6) for j in range(i + 1, 6) if abs(FACEC[i] @ FACEC[j]) < 1e-9]
        return p
    if t == "diamond":
        p = []
        for tt in ([.25, .25, .25], [.25, .75, .75], [.75, .25, .75], [.75, .75, .25]):
            tt = np.array(tt)
            for s in [(sx, sy, sz) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]:
                if sum(v < 0 for v in s) % 2 == 1:
                    p.append((tt - .5, tt + .25 * np.array(s) - .5))
        return p
    raise ValueError(t)


TAU = 2 * np.pi


def _gyr(x, y, z):
    X, Y, Z = TAU * x, TAU * y, TAU * z
    return np.sin(X) * np.cos(Y) + np.sin(Y) * np.cos(Z) + np.sin(Z) * np.cos(X)


def _spP(x, y, z):
    return np.cos(TAU * x) + np.cos(TAU * y) + np.cos(TAU * z)


def _dia(x, y, z):
    X, Y, Z = TAU * x, TAU * y, TAU * z
    sx, sy, sz, cx, cy, cz = np.sin(X), np.sin(Y), np.sin(Z), np.cos(X), np.cos(Y), np.cos(Z)
    return sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz


STRUT_TYPES = {"sc", "bcc", "bccz", "fcc", "octet", "diamond"}
TPMS_TYPES = {"gyroid", "schwarzP", "tpmsD"}


def is_solid(t, p, m):
    """p: (N,3) points in cell-local coords; m: relative density multiplier (app slider)."""
    x, y, z = p[:, 0], p[:, 1], p[:, 2]
    if t == "void":
        return np.zeros(len(p), bool)
    if t in TPMS_TYPES:
        if t == "gyroid":
            f, th = _gyr(x, y, z), 0.32 * m
            return np.abs(f) <= th
        if t == "tpmsD":
            f, th = _dia(x, y, z), 0.30 * m
            return np.abs(f) <= th
        return _spP(x, y, z) - (m - 1) * 1.6 <= 0
    r = 0.045 * m
    solid = np.zeros(len(p), bool)
    nodes = []
    for a, b in strut_pairs(t):
        ab = b - a
        tt = np.clip(((p - a) @ ab) / (ab @ ab), 0, 1)
        d2 = np.sum((p - (a + tt[:, None] * ab)) ** 2, axis=1)
        solid |= d2 <= r * r
        nodes += [a, b]
    for n in np.unique(np.round(nodes, 6), axis=0):
        solid |= np.sum((p - n) ** 2, axis=1) <= (1.15 * r) ** 2
    return solid


def quat_to_R(q):
    x, y, z, w = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def demo_layout():
    """App preset 'Graded': octet bottom, BCC middle, simple cubic top."""
    cells = [{"i": i, "j": j, "k": k, "type": ["octet", "bcc", "sc"][j], "quaternion_xyzw": [0, 0, 0, 1]}
             for k in range(3) for j in range(3) for i in range(3)]
    return {"grid": [3, 3, 3], "cell_size_mm": 10, "relative_density": 1.0, "cells": cells}


def voxelize(layout, vox, density=None, sub=4):
    """Partial-volume voxel grid phi[ix, iy, iz] in [0, 1], vox voxels per cell edge (3*vox per side).
    Each voxel is sampled at sub^3 points; phi is the solid fraction. Stiffness is later scaled by phi,
    so thin struts keep their true volume instead of vanishing or doubling at voxel boundaries."""
    n = 3 * vox
    phi = np.zeros((n, n, n), np.float32)
    m = float(density if density is not None else layout.get("relative_density", 1.0))
    c = (np.arange(vox * sub) + 0.5) / (vox * sub) - 0.5     # sub-sample centres in a cell
    P = np.stack(np.meshgrid(c, c, c, indexing="ij"), -1).reshape(-1, 3)
    cache = {}
    for cell in layout["cells"]:
        q = tuple(np.round(cell.get("quaternion_xyzw", [0, 0, 0, 1]), 4))
        key = (cell["type"], q)
        if key not in cache:
            local = P @ quat_to_R(q)                          # = R^T p  (undo the cubie rotation)
            f = is_solid(cell["type"], local, m).reshape(vox, sub, vox, sub, vox, sub)
            cache[key] = f.mean(axis=(1, 3, 5))
        i, j, k = cell["i"], cell["j"], cell["k"]
        phi[i * vox:(i + 1) * vox, j * vox:(j + 1) * vox, k * vox:(k + 1) * vox] = cache[key]
    return phi


def keep_load_path(phi):
    """Largest face-connected group of (partly) solid voxels touching both bottom (y=0) and top."""
    from scipy import ndimage
    solid = phi > 0
    lab, nlab = ndimage.label(solid)                         # 6-connectivity (shared faces)
    bottom, top = set(np.unique(lab[:, 0, :])) - {0}, set(np.unique(lab[:, -1, :])) - {0}
    spanning = list(bottom & top)
    if not spanning:
        raise SystemExit("No solid path connects the two platens (a full layer of voids?).")
    sizes = ndimage.sum(solid, lab, spanning)
    keep = lab == spanning[int(np.argmax(sizes))]
    return keep, float(phi[solid & ~keep].sum())


# ---------------------------------------------------------------------------
# 2. FEniCSx model
# ---------------------------------------------------------------------------
def run(args):
    from mpi4py import MPI
    import basix.ufl, ufl
    from dolfinx import mesh, fem, io, default_scalar_type
    from dolfinx.fem.petsc import LinearProblem

    layout = json.load(open(args.layout)) if args.layout else demo_layout()
    a = float(args.cell_mm or layout.get("cell_size_mm", 10.0))
    vox, h = args.vox, a / args.vox
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()

    phi = voxelize(layout, vox, args.density)
    keep, dropped = keep_load_path(phi)
    n = keep.shape[0]
    rel_density = float((phi * keep).sum() / n ** 3)
    dropped = dropped / n ** 3
    print(f"voxels: {n}^3, elements {keep.sum()}, relative density {rel_density:.4f}, loose solid dropped {dropped:.2e} (volume fraction)")

    # hexahedral mesh from solid voxels only (dolfinx tensor-product vertex order)
    ix, iy, iz = np.nonzero(keep)
    nid = lambda i, j, k: (i * (n + 1) + j) * (n + 1) + k
    off = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1)]
    cells = np.stack([nid(ix + dx, iy + dy, iz + dz) for dx, dy, dz in off], 1)
    used, cells = np.unique(cells, return_inverse=True)
    cells = cells.reshape(-1, 8).astype(np.int64)
    ui, rest = np.divmod(used, (n + 1) ** 2)
    uj, uk = np.divmod(rest, n + 1)
    X = np.stack([ui, uj, uk], 1).astype(np.float64) * h
    domain = mesh.create_mesh(MPI.COMM_WORLD, cells,
                              ufl.Mesh(basix.ufl.element("Lagrange", "hexahedron", 1, shape=(3,))), X)
    tdim = domain.topology.dim
    H = n * h

    # material: isotropic linear elastic base material
    E, nu = args.Es, args.nu
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    Q0 = fem.functionspace(domain, ("DG", 0))
    ncell = domain.topology.index_map(tdim).size_local
    mids = mesh.compute_midpoints(domain, tdim, np.arange(ncell, dtype=np.int32))
    gi = np.floor(mids / h).astype(int)                       # voxel index of each mesh cell
    frac = fem.Function(Q0, name="solid_fraction")
    frac.x.array[Q0.dofmap.list[:ncell, 0]] = phi[gi[:, 0], gi[:, 1], gi[:, 2]]
    eps = lambda w: ufl.sym(ufl.grad(w))
    sig = lambda w: frac * (lam * ufl.tr(eps(w)) * ufl.Identity(3) + 2 * mu * eps(w))

    V = fem.functionspace(domain, ("Lagrange", 1, (3,)))
    tol = 1e-6 * h
    bot_f = mesh.locate_entities_boundary(domain, tdim - 1, lambda x: np.isclose(x[1], 0.0, atol=tol))
    top_f = mesh.locate_entities_boundary(domain, tdim - 1, lambda x: np.isclose(x[1], H, atol=tol))
    dU = -args.strain * H                                     # compressive displacement of top platen
    bcs = []
    if args.bc == "bonded":
        bcs.append(fem.dirichletbc(np.zeros(3, dtype=default_scalar_type),
                                   fem.locate_dofs_topological(V, tdim - 1, bot_f), V))
        bcs.append(fem.dirichletbc(np.array([0.0, dU, 0.0], dtype=default_scalar_type),
                                   fem.locate_dofs_topological(V, tdim - 1, top_f), V))
    else:  # frictionless: only u_y prescribed, plus minimal constraints against rigid sliding/spin
        for facets, val in ((bot_f, 0.0), (top_f, dU)):
            d = fem.locate_dofs_topological(V.sub(1), tdim - 1, facets)
            bcs.append(fem.dirichletbc(default_scalar_type(val), d, V.sub(1)))
        bot_nodes = mesh.locate_entities_boundary(domain, 0, lambda x: np.isclose(x[1], 0.0, atol=tol))
        # pin x,z of one bottom node and x of a second one far away in z
        coords = mesh.compute_midpoints(domain, 0, bot_nodes)
        p0 = bot_nodes[np.argmin(np.linalg.norm(coords[:, [0, 2]], axis=1))]
        p1 = bot_nodes[np.argmax(coords[:, 2] - np.abs(coords[:, 0]))]
        for comp, verts in ((0, [p0, p1]), (2, [p0])):
            d = fem.locate_dofs_topological(V.sub(comp), 0, np.array(verts, dtype=np.int32))
            bcs.append(fem.dirichletbc(default_scalar_type(0.0), d, V.sub(comp)))

    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    a_form = ufl.inner(sig(u), eps(v)) * ufl.dx
    L_form = ufl.inner(fem.Constant(domain, default_scalar_type((0.0, 0.0, 0.0))), v) * ufl.dx
    opts = {"ksp_type": "cg", "ksp_rtol": 1e-9, "pc_type": "gamg",
            "pc_gamg_coarse_eq_limit": 1000, "mg_levels_ksp_type": "chebyshev",
            "mg_levels_pc_type": "jacobi", "mg_levels_ksp_chebyshev_esteig_steps": 20}
    if args.direct:
        opts = {"ksp_type": "preonly", "pc_type": "lu", "pc_factor_mat_solver_type": "mumps"}
    try:
        problem = LinearProblem(a_form, L_form, bcs=bcs, petsc_options=opts, petsc_options_prefix="lat_")
    except TypeError:  # dolfinx < 0.10
        problem = LinearProblem(a_form, L_form, bcs=bcs, petsc_options=opts)
    # rigid-body near-nullspace helps GAMG on elasticity
    if not args.direct:
        A = problem.A
        x = V.tabulate_dof_coordinates()
        from petsc4py import PETSc
        bs = 3
        ndofs = V.dofmap.index_map.size_local
        basis = [np.zeros(ndofs * bs) for _ in range(6)]
        for c in range(3):
            basis[c][c::3] = 1.0
        xx, yy, zz = x[:ndofs, 0], x[:ndofs, 1], x[:ndofs, 2]
        basis[3][0::3], basis[3][1::3] = -yy, xx
        basis[4][0::3], basis[4][2::3] = zz, -xx
        basis[5][2::3], basis[5][1::3] = yy, -zz
        Q, _ = np.linalg.qr(np.stack(basis, 1))            # orthonormal rigid-body modes
        ns = PETSc.NullSpace().create(
            vectors=[PETSc.Vec().createWithArray(Q[:, i].copy(), comm=domain.comm) for i in range(6)],
            comm=domain.comm)
        problem.solver.getOperators()[0].setNearNullSpace(ns)
    uh = problem.solve()
    uh = uh[0] if isinstance(uh, tuple) else uh
    its = problem.solver.getIterationNumber()
    reason = problem.solver.getConvergedReason()
    print(f"solve: {problem.solver.getType()} {its} its, converged reason {reason}, {time.time() - t0:.1f}s")
    if reason < 0:
        raise SystemExit("Linear solver did not converge: try --direct")

    # reaction force on top platen = virtual work with w_y = 1 on the top face
    w = fem.Function(V)
    top_y = fem.locate_dofs_topological(V.sub(1), tdim - 1, top_f)
    w.x.array[top_y] = 1.0
    Fy = fem.assemble_scalar(fem.form(ufl.inner(sig(uh), eps(w)) * ufl.dx))
    area = (n * h) ** 2
    stress = -Fy / area                                       # MPa if Es in MPa and mm geometry
    E_eff = stress / args.strain

    # layer strains from mean u_y on the planes y = a, 2a
    xdof = V.tabulate_dof_coordinates()
    uy = uh.x.array.reshape(-1, 3)[:, 1]
    levels = [0.0, a, 2 * a, 3 * a]
    mean_uy = []
    for yl in levels:
        sel = np.isclose(xdof[:, 1], yl, atol=1e-6 * a)
        mean_uy.append(float(uy[sel].mean()) if sel.any() else np.nan)
    layer_strain = [-(mean_uy[i + 1] - mean_uy[i]) / a for i in range(3)]

    # von Mises (cell-wise)
    # von Mises of the stress inside the solid material (not smeared over the voxel)
    sm = lam * ufl.tr(eps(uh)) * ufl.Identity(3) + 2 * mu * eps(uh)
    s = sm - ufl.tr(sm) / 3 * ufl.Identity(3)
    vm = fem.Function(Q0, name="von_Mises_MPa")
    vm.interpolate(fem.Expression(ufl.sqrt(1.5 * ufl.inner(s, s)), Q0.element.interpolation_points))
    uh.name = "displacement_mm"
    vmv = vm.x.array[Q0.dofmap.list[:ncell, 0]]                 # von Mises per mesh cell
    fv = frac.x.array[Q0.dofmap.list[:ncell, 0]]

    with io.VTKFile(domain.comm, os.path.join(args.out, "result.pvd"), "w") as f:
        f.write_function([uh], 0.0)
    with io.VTKFile(domain.comm, os.path.join(args.out, "cell_fields.pvd"), "w") as f:
        f.write_function([vm, frac], 0.0)

    types_by_layer = {j: sorted({c["type"] for c in layout["cells"] if c["j"] == j}) for j in range(3)}
    summary = dict(cell_size_mm=a, vox_per_cell=vox, voxel_mm=h, Es_MPa=E, nu=nu, bc=args.bc,
                   applied_strain=args.strain, relative_density=float(rel_density),
                   dofs=int(V.dofmap.index_map.size_global * 3), reaction_force_N=float(-Fy),
                   mean_stress_MPa=float(stress), E_eff_MPa=float(E_eff), E_eff_over_Es=float(E_eff / E),
                   layer_strain={"bottom": layer_strain[0], "middle": layer_strain[1], "top": layer_strain[2]},
                   layer_types=types_by_layer, vm_p99_MPa_in_solid=float(np.percentile(vmv[fv >= 0.5], 99)), loose_solid_dropped_volfrac=dropped,
                   solver_iterations=int(its), runtime_s=round(time.time() - t0, 1))
    json.dump(summary, open(os.path.join(args.out, "summary.json"), "w"), indent=2)
    with open(os.path.join(args.out, "layer_strains.csv"), "w") as f:
        f.write("layer,cell_types,strain\n")
        for j, nm in enumerate(["bottom", "middle", "top"]):
            f.write(f"{nm},{' '.join(types_by_layer[j])},{layer_strain[j]:.6e}\n")
    print(json.dumps(summary, indent=2))

    # figure: von Mises (maximum through the depth) + strain carried by each layer
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 8, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titlelocation": "left"})
    vm_grid = np.full(keep.shape, np.nan)
    # map DG0 values back to voxels via cell midpoints (dolfinx may reorder cells)
    vm_grid[gi[:, 0], gi[:, 1], gi[:, 2]] = np.where(phi[gi[:, 0], gi[:, 1], gi[:, 2]] >= 0.5, vmv, np.nan)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        proj = np.nanmax(vm_grid, axis=2)                      # maximum through the depth (z)
    names = ["bottom", "middle", "top"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw={"width_ratios": [1.15, 1]})
    vmax = np.nanpercentile(vm_grid, 99)
    im = ax1.imshow(proj.T, origin="lower", extent=[0, H, 0, H], cmap="viridis", vmin=0, vmax=vmax)
    for yl in (a, 2 * a):
        ax1.axhline(yl, color="#6B6B6B", lw=.6, ls="--")
    ax1.set(xlabel="x (mm)", ylabel="height y (mm), load direction",
            title="Peak von Mises stress through the depth")
    ax1.set_yticks([0, a, 2 * a, 3 * a])
    cb = fig.colorbar(im, ax=ax1, pad=0.03, extend="max")
    cb.set_label("von Mises stress (MPa)", fontsize=8)
    order = np.argsort(layer_strain)[::-1]
    soft = names[order[0]]
    ax2.barh([f"{nm}\n({', '.join(types_by_layer[j])})" for j, nm in enumerate(names)],
             np.array(layer_strain) * 100, color="#2b6f9e", height=.6)
    for j, e in enumerate(layer_strain):
        ax2.text(e * 100, j, f" {e * 100:.2g} %", va="center", fontsize=8)
    ax2.axvline(args.strain * 100, color="#6B6B6B", lw=.8, ls=":")
    ax2.text(args.strain * 100, 2.45, " applied mean strain", fontsize=7, color="#6B6B6B", va="bottom")
    ax2.set_xlim(0, max(layer_strain) * 100 * 1.3)
    ax2.set_ylim(-.5, 2.8)
    ax2.set(xlabel="compressive strain in layer (%)",
            title=f"The {soft} layer takes most of the strain")
    fig.text(0.01, -0.02, f"E_eff = {E_eff:.3g} MPa ({E_eff / E:.3g} Es), relative density {rel_density:.3f}, "
             f"{vox} voxels per cell, Es = {E:g} MPa, {args.bc} platens, {args.strain * 100:g} % strain",
             fontsize=7, color="#6B6B6B")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "stress.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--layout", help="JSON exported by the Lattice Rubik app (default: graded demo)")
    ap.add_argument("--vox", type=int, default=32, help="voxels per cell edge (default 32)")
    ap.add_argument("--density", type=float, default=None, help="override the app's relative density / thickness slider (0.5-1.6)")
    ap.add_argument("--cell-mm", type=float, default=None, help="override cell size in mm")
    ap.add_argument("--Es", type=float, default=2000.0, help="base-material Young's modulus, MPa (default 2000, a typical photopolymer resin)")
    ap.add_argument("--nu", type=float, default=0.35, help="base-material Poisson ratio (default 0.35)")
    ap.add_argument("--strain", type=float, default=0.01, help="applied compressive strain (default 0.01 = 1%%)")
    ap.add_argument("--bc", choices=["bonded", "frictionless"], default="bonded")
    ap.add_argument("--direct", action="store_true", help="use MUMPS direct solver instead of CG+GAMG")
    ap.add_argument("--out", default="compression_results")
    run(ap.parse_args())


if __name__ == "__main__":
    main()

# ---------------------------------------------------------------------------
# NEXT STEPS (beyond linear elasticity)
# * Plateau / collapse: replace the linear solve by a nonlinear one
#   (dolfinx.fem.petsc.NonlinearProblem + Newton) with a hyperelastic (neo-Hookean) energy
#   and step the top displacement 0 -> 30 %; strut buckling then appears.
# * Metals (Ti-6Al-4V, 316L): add J2 plasticity (return mapping at quadrature points);
#   see the dolfinx "elastoplasticity" demos / dolfinx-external-operator.
# * Faster design loops: homogenise each cell type once (6 load cases on one cell with
#   periodic BCs) and solve the 3x3x3 block with 27 anisotropic stiffness tensors.
# ---------------------------------------------------------------------------
