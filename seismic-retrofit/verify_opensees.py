#!/usr/bin/env python3
"""
verify_opensees.py
==================
Verification of the OpenSees frame model against an INDEPENDENT 2D direct-stiffness
solver written from scratch in NumPy (no OpenSees inside the solver).

Both models use the same frame as seismic_frame_study.py (BASE and RETROFIT):
  - gross concrete sections, Ec = 5000*sqrt(fck) (IS 456), no cracking, no P-Delta
  - same lumped masses
Compared quantities:
  - first 3 natural periods (generalised eigenvalue problem K phi = w^2 M phi)
  - roof displacement under the IS 1893 lateral pattern (Q_i ~ W_i h_i^2) totalling 100 kN
Also reports how the nonlinear fiber model's initial periods compare with the
gross-section elastic model.
"""
import math
import numpy as np
import scipy.linalg as sla
import openseespy.opensees as ops

import seismic_frame_study as sfs

G = sfs.G


def frame_geometry(cfg):
    ns, nb, H, L = cfg["n_storey"], cfg["n_bay"], cfg["h_storey"], cfg["l_bay"]
    nodes = {}
    for f in range(ns + 1):
        for c in range(nb + 1):
            nodes[sfs.nid(f, c)] = (c * L, f * H)
    elems = []  # (i, j, kind)
    for f in range(1, ns + 1):
        for c in range(nb + 1):
            elems.append((sfs.nid(f - 1, c), sfs.nid(f, c), "column"))
        for c in range(nb):
            elems.append((sfs.nid(f, c), sfs.nid(f, c + 1), "beam"))
    masses = {}
    for f in range(1, ns + 1):
        for c in range(nb + 1):
            trib = cfg["w_beam"] * L * (0.5 if c in (0, nb) else 1.0)
            masses[sfs.nid(f, c)] = trib / G
    return nodes, elems, masses


def props(cfg, kind):
    Ec = 5000 * math.sqrt(cfg["fck"]) * 1e3  # kPa
    b, h = (cfg["col_b"], cfg["col_h"]) if kind == "column" else (cfg["beam_b"], cfg["beam_h"])
    return Ec, b * h, b * h ** 3 / 12


def lateral_pattern(cfg):
    ns, H = cfg["n_storey"], cfg["h_storey"]
    W = {f: cfg["w_beam"] * cfg["l_bay"] * cfg["n_bay"] for f in range(1, ns + 1)}
    wh2 = {f: W[f] * (f * H) ** 2 for f in W}
    s = sum(wh2.values())
    return {f: 100.0 * wh2[f] / s for f in W}   # kN per floor, total 100 kN


# ------------------------------------------------------------------ NumPy solver
def numpy_solver(cfg):
    nodes, elems, masses = frame_geometry(cfg)
    tags = sorted(nodes)
    idx = {t: i for i, t in enumerate(tags)}
    ndof = 3 * len(tags)
    K = np.zeros((ndof, ndof))
    M = np.zeros((ndof, ndof))
    for i, j, kind in elems:
        E, A, I = props(cfg, kind)
        (xi, yi), (xj, yj) = nodes[i], nodes[j]
        L = math.hypot(xj - xi, yj - yi)
        c, s = (xj - xi) / L, (yj - yi) / L
        k = np.array([
            [E*A/L, 0, 0, -E*A/L, 0, 0],
            [0, 12*E*I/L**3, 6*E*I/L**2, 0, -12*E*I/L**3, 6*E*I/L**2],
            [0, 6*E*I/L**2, 4*E*I/L, 0, -6*E*I/L**2, 2*E*I/L],
            [-E*A/L, 0, 0, E*A/L, 0, 0],
            [0, -12*E*I/L**3, -6*E*I/L**2, 0, 12*E*I/L**3, -6*E*I/L**2],
            [0, 6*E*I/L**2, 2*E*I/L, 0, -6*E*I/L**2, 4*E*I/L]])
        T = np.zeros((6, 6))
        R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        T[:3, :3] = R
        T[3:, 3:] = R
        kg = T.T @ k @ T
        dofs = [3*idx[i], 3*idx[i]+1, 3*idx[i]+2, 3*idx[j], 3*idx[j]+1, 3*idx[j]+2]
        K[np.ix_(dofs, dofs)] += kg
    for t, m in masses.items():
        M[3*idx[t], 3*idx[t]] += m
        M[3*idx[t]+1, 3*idx[t]+1] += m
    fixed = [d for t in tags if nodes[t][1] == 0 for d in (3*idx[t], 3*idx[t]+1, 3*idx[t]+2)]
    free = [d for d in range(ndof) if d not in fixed]
    Kf, Mf = K[np.ix_(free, free)], M[np.ix_(free, free)]

    # periods: condense out massless rotational DOFs (static condensation)
    mdiag = np.diag(Mf)
    a = np.where(mdiag > 0)[0]
    b = np.where(mdiag == 0)[0]
    Kc = Kf[np.ix_(a, a)] - Kf[np.ix_(a, b)] @ np.linalg.solve(Kf[np.ix_(b, b)], Kf[np.ix_(b, a)])
    w2 = sla.eigh(Kc, np.diag(mdiag[a]), eigvals_only=True)
    T = sorted([2 * math.pi / math.sqrt(x) for x in w2], reverse=True)[:3]

    # static roof displacement
    F = np.zeros(ndof)
    pat = lateral_pattern(cfg)
    for f, q in pat.items():
        for c in range(cfg["n_bay"] + 1):
            F[3*idx[sfs.nid(f, c)]] += q / (cfg["n_bay"] + 1)
    u = np.linalg.solve(Kf, F[free])
    ufull = np.zeros(ndof)
    ufull[free] = u
    roof = ufull[3*idx[sfs.nid(cfg["n_storey"], 0)]]
    return T, roof * 1000


# ------------------------------------------------------------------ OpenSees elastic
def opensees_elastic(cfg):
    nodes, elems, masses = frame_geometry(cfg)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for t, (x, y) in nodes.items():
        ops.node(t, x, y)
        if y == 0:
            ops.fix(t, 1, 1, 1)
    for t, m in masses.items():
        ops.mass(t, m, m, 0.0)
    ops.geomTransf("Linear", 1)
    for e, (i, j, kind) in enumerate(elems, 1):
        E, A, I = props(cfg, kind)
        ops.element("elasticBeamColumn", e, i, j, A, E, I, 1)
    T = [2 * math.pi / math.sqrt(l) for l in ops.eigen("-fullGenLapack", 3)]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for f, q in lateral_pattern(cfg).items():
        for c in range(cfg["n_bay"] + 1):
            ops.load(sfs.nid(f, c), q / (cfg["n_bay"] + 1), 0.0, 0.0)
    ops.system("BandGeneral"); ops.numberer("RCM"); ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0); ops.algorithm("Linear"); ops.analysis("Static")
    ops.analyze(1)
    roof = ops.nodeDisp(sfs.nid(cfg["n_storey"], 0), 1) * 1000
    ops.wipe()
    return T, roof


def fiber_periods(cfg):
    meta, _ = sfs.build_model(cfg)
    T = sfs.modal_periods(3)
    ops.wipe()
    return T


def pct(a, b):
    return 100 * abs(a - b) / b


if __name__ == "__main__":
    ops.logFile("opensees.log", "-noEcho")
    for cfg in (sfs.BASE, sfs.RETROFIT):
        Tn, rn = numpy_solver(cfg)
        To, ro = opensees_elastic(cfg)
        Tf = fiber_periods(cfg)
        print(f"\n=== {cfg['name']} ===")
        for k in range(3):
            print(f"  T{k+1}: NumPy {Tn[k]:.4f} s | OpenSees elastic {To[k]:.4f} s "
                  f"| diff {pct(To[k], Tn[k]):.3f}% | OpenSees fiber {Tf[k]:.4f} s")
        print(f"  Roof disp @100 kN: NumPy {rn:.3f} mm | OpenSees elastic {ro:.3f} mm "
              f"| diff {pct(ro, rn):.3f}%")
        print(f"  Fiber vs gross-elastic T1: {100*(Tf[0]-To[0])/To[0]:+.1f}%")
