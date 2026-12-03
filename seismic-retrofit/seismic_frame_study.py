#!/usr/bin/env python3
"""
seismic_frame_study.py
======================
Nonlinear seismic study of a 2D RC moment frame in OpenSeesPy.

What it does (one command, ~1-3 min per configuration):
  1. Builds an N-storey, N-bay RC frame: force-based beam-column elements,
     fiber sections (confined core / unconfined cover = Concrete02, rebar = Steel02),
     P-Delta transformation on columns.
  2. Gravity analysis, then eigenvalue analysis -> modal periods T1, T2, T3.
  3. Pushover (IS 1893 lateral pattern, Q_i ~ W_i h_i^2) -> capacity curve,
     initial stiffness, base shear at first rebar yield, peak base shear,
     ultimate drift (at 20% strength drop), displacement ductility,
     plastic-hinge formation sequence.
  4. Nonlinear time-history analysis for each ground motion, scaled so that
     Sa(T1, 5%) matches the IS 1893:2016 spectrum, with 5% Rayleigh damping
     -> peak inter-storey drift per storey, peak roof displacement,
     peak base shear, hinge locations, cover spalling / core crushing flags.
  5. Repeats everything for a "retrofit" design (bigger, more reinforced columns)
     so you can report a before/after drift reduction.
  6. Stores every run in a SQLite database (results.db).
  7. Optionally compares periods with your ETABS model (--etabs T1 T2 T3).

Units: kN, m, s  (stresses in kPa).

Ground motions
--------------
Download real records (PEER NGA-West2, free account: https://ngawest2.berkeley.edu)
in .AT2 format, e.g. Imperial Valley 1940 (El Centro), Northridge 1994, Kobe 1995,
then run:
    python seismic_frame_study.py --records RSN6_IMPVALL.I_I-ELC180.AT2 RSN953_NORTHR_MUL009.AT2 ...

    python seismic_frame_study.py --demo
runs with a SYNTHETIC record only to check that everything works.
Do NOT put demo numbers on your resume - they don't come from a real earthquake.

Edit BASE / RETROFIT below to match the frame you model in ETABS.
"""
import argparse
import datetime
import json
import math
import re
import sqlite3

import numpy as np
import openseespy.opensees as ops

G = 9.81  # m/s^2

# --------------------------------------------------------------------------
# FRAME CONFIGURATIONS  (edit these to match your ETABS model)
# --------------------------------------------------------------------------
BASE = dict(
    name="baseline",
    n_storey=3, n_bay=3, h_storey=3.2, l_bay=5.0,          # m
    col_b=0.35, col_h=0.35, col_bar_dia=0.016, col_bars_face=3,
    beam_b=0.30, beam_h=0.45, beam_bar_dia=0.016, beam_bars_face=3,
    cover=0.04,                                             # m (to bar centre)
    fck=25.0, fy=415.0,                                     # MPa (M25, Fe415)
    w_beam=30.0,                                            # kN/m on every beam (DL + 0.25 LL)
)
RETROFIT = dict(BASE, name="retrofit",
                col_b=0.45, col_h=0.45, col_bar_dia=0.020, col_bars_face=4)

SCENARIO = ""   # set in main(), e.g. 'Z=0.16 DBE'
ES = 2.0e8          # rebar modulus, kPa
N_IP = 5            # integration points per element


def nid(floor, line):
    """Node tag: floor*100 + column line (1-based)."""
    return floor * 100 + line + 1


# --------------------------------------------------------------------------
# MODEL
# --------------------------------------------------------------------------
def define_materials(cfg):
    fc = cfg["fck"] * 1e3
    ft = 0.7 * math.sqrt(cfg["fck"]) * 1e3          # IS 456 flexural tensile strength
    # 1: unconfined cover concrete
    ops.uniaxialMaterial("Concrete02", 1, -fc, -0.002, -0.2 * fc, -0.0035, 0.1, ft, ft / 0.002)
    # 2: confined core concrete (K = 1.25, simplified Mander/Kent-Park)
    fcc = 1.25 * fc
    ops.uniaxialMaterial("Concrete02", 2, -fcc, -0.0035, -0.2 * fcc, -0.015, 0.1, ft, ft / 0.002)
    # 3: reinforcing steel
    ops.uniaxialMaterial("Steel02", 3, cfg["fy"] * 1e3, ES, 0.01, 18.0, 0.925, 0.15)


def rc_fiber_section(tag, b, h, cover, bar_dia, bars_face):
    y1, z1 = h / 2.0, b / 2.0
    yc, zc = y1 - cover, z1 - cover
    a_bar = math.pi * bar_dia ** 2 / 4.0
    ny = max(int(h / 0.02), 10)
    ops.section("Fiber", tag)
    ops.patch("rect", 2, ny, 1, -yc, -zc, yc, zc)        # confined core
    ops.patch("rect", 1, ny, 1, -y1, zc, y1, z1)         # side covers
    ops.patch("rect", 1, ny, 1, -y1, -z1, y1, -zc)
    ops.patch("rect", 1, 2, 1, -y1, -zc, -yc, zc)        # bottom cover
    ops.patch("rect", 1, 2, 1, yc, -zc, y1, zc)          # top cover
    ops.layer("straight", 3, bars_face, a_bar, yc, zc, yc, -zc)     # top bars
    ops.layer("straight", 3, bars_face, a_bar, -yc, zc, -yc, -zc)   # bottom bars


def build_model(cfg):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ns, nb, H, L = cfg["n_storey"], cfg["n_bay"], cfg["h_storey"], cfg["l_bay"]

    for f in range(ns + 1):
        for c in range(nb + 1):
            ops.node(nid(f, c), c * L, f * H)
    for c in range(nb + 1):
        ops.fix(nid(0, c), 1, 1, 1)

    define_materials(cfg)
    rc_fiber_section(1, cfg["col_b"], cfg["col_h"], cfg["cover"], cfg["col_bar_dia"], cfg["col_bars_face"])
    rc_fiber_section(2, cfg["beam_b"], cfg["beam_h"], cfg["cover"], cfg["beam_bar_dia"], cfg["beam_bars_face"])
    ops.geomTransf("PDelta", 1)
    ops.geomTransf("Linear", 2)
    ops.beamIntegration("Lobatto", 1, 1, N_IP)
    ops.beamIntegration("Lobatto", 2, 2, N_IP)

    meta = {}  # ele tag -> info
    for f in range(1, ns + 1):
        for c in range(nb + 1):
            e = 1000 + f * 10 + c
            ops.element("forceBeamColumn", e, nid(f - 1, c), nid(f, c), 1, 1)
            meta[e] = dict(kind="column", storey=f, line=c + 1,
                           h=cfg["col_h"], cover=cfg["cover"],
                           label=f"Column storey {f}, line {c + 1}")
        for c in range(nb):
            e = 2000 + f * 10 + c
            ops.element("forceBeamColumn", e, nid(f, c), nid(f, c + 1), 2, 2)
            meta[e] = dict(kind="beam", storey=f, line=c + 1,
                           h=cfg["beam_h"], cover=cfg["cover"],
                           label=f"Beam floor {f}, bay {c + 1}")

    # lumped masses from beam loads (horizontal + vertical DOFs)
    floor_weight = {}
    for f in range(1, ns + 1):
        floor_weight[f] = 0.0
        for c in range(nb + 1):
            trib = cfg["w_beam"] * L * (0.5 if c in (0, nb) else 1.0)  # kN
            m = trib / G
            ops.mass(nid(f, c), m, m, 0.0)
            floor_weight[f] += trib
    return meta, floor_weight


def apply_gravity(cfg, meta):
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for e, info in meta.items():
        if info["kind"] == "beam":
            ops.eleLoad("-ele", e, "-type", "-beamUniform", -cfg["w_beam"])
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-8, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    if ops.analyze(10) != 0:
        raise RuntimeError("Gravity analysis failed")
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()


def modal_periods(n=3):
    lam = ops.eigen("-fullGenLapack", n)
    return [2 * math.pi / math.sqrt(l) for l in lam]


# --------------------------------------------------------------------------
# PLASTIC-HINGE MONITOR (section strains at element ends)
# --------------------------------------------------------------------------
class HingeMonitor:
    def __init__(self, meta, fy):
        self.meta = meta
        self.ey = fy * 1e3 / ES
        self.keys = [(e, ip) for e in meta for ip in (1, N_IP)]
        self.max_es = {k: 0.0 for k in self.keys}
        self.min_ec_edge = {k: 0.0 for k in self.keys}
        self.min_ec_core = {k: 0.0 for k in self.keys}
        self.first_yield = {}  # key -> (order, x)  x = time or roof drift

    def update(self, x):
        for k in self.keys:
            e, ip = k
            info = self.meta[e]
            d = ops.eleResponse(e, "section", ip, "deformation")
            eps0, kap = d[0], d[1]
            yb = info["h"] / 2 - info["cover"]
            ye = info["h"] / 2
            es = max(abs(eps0 - yb * kap), abs(eps0 + yb * kap))
            ec_edge = min(eps0 - ye * kap, eps0 + ye * kap)
            ec_core = min(eps0 - yb * kap, eps0 + yb * kap)
            self.max_es[k] = max(self.max_es[k], es)
            self.min_ec_edge[k] = min(self.min_ec_edge[k], ec_edge)
            self.min_ec_core[k] = min(self.min_ec_core[k], ec_core)
            if es >= self.ey and k not in self.first_yield:
                self.first_yield[k] = (len(self.first_yield) + 1, x)

    def report(self):
        rows = []
        for k in self.keys:
            e, ip = k
            info = self.meta[e]
            end = "bottom" if (info["kind"] == "column" and ip == 1) else \
                  "top" if info["kind"] == "column" else ("left" if ip == 1 else "right")
            rows.append(dict(
                element=e, label=info["label"], end=end, kind=info["kind"], storey=info["storey"],
                max_steel_strain=self.max_es[k],
                strain_ductility=self.max_es[k] / self.ey,
                yielded=k in self.first_yield,
                yield_order=self.first_yield.get(k, (None, None))[0],
                yield_at=self.first_yield.get(k, (None, None))[1],
                cover_spalled=self.min_ec_edge[k] <= -0.0035,
                core_crushed=self.min_ec_core[k] <= -0.015,
            ))
        return rows


# --------------------------------------------------------------------------
# PUSHOVER
# --------------------------------------------------------------------------
def run_pushover(cfg, target_drift=0.04, du=0.001):
    meta, floor_w = build_model(cfg)
    apply_gravity(cfg, meta)
    ns, nb, H = cfg["n_storey"], cfg["n_bay"], cfg["h_storey"]
    h_tot = ns * H

    # IS 1893 distribution: Q_i proportional to W_i * h_i^2, total = 1 kN
    wh2 = {f: floor_w[f] * (f * H) ** 2 for f in floor_w}
    s = sum(wh2.values())
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for f in range(1, ns + 1):
        for c in range(nb + 1):
            ops.load(nid(f, c), wh2[f] / s / (nb + 1), 0.0, 0.0)

    roof = nid(ns, 0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-6, 50)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", roof, 1, du)
    ops.analysis("Static")

    mon = HingeMonitor(meta, cfg["fy"])
    disp, shear = [0.0], [0.0]
    v_first_yield = None
    stop_reason = f"target drift {100*target_drift:.0f}% reached"
    n_steps = int(target_drift * h_tot / du)
    for _ in range(n_steps):
        ok = ops.analyze(1)
        if ok != 0:
            for alg in (("ModifiedNewton", "-initial"), ("KrylovNewton",), ("NewtonLineSearch",)):
                ops.algorithm(*alg)
                ok = ops.analyze(1)
                ops.algorithm("Newton")
                if ok == 0:
                    break
        if ok != 0:
            stop_reason = "numerical non-convergence (treat as ultimate)"
            break
        d = ops.nodeDisp(roof, 1)
        v = ops.getLoadFactor(2)           # total lateral load = base shear (kN)
        disp.append(d)
        shear.append(v)
        n_before = len(mon.first_yield)
        mon.update(d / h_tot)
        if v_first_yield is None and len(mon.first_yield) > n_before:
            v_first_yield = v
        if max(shear) > 0 and v < 0.8 * max(shear) and d > disp[int(np.argmax(shear))]:
            stop_reason = "20% strength drop"
            break

    disp, shear = np.array(disp), np.array(shear)
    i_pk = int(np.argmax(shear))
    k0 = shear[3] / disp[3]                 # initial (uncracked) stiffness
    # effective yield: secant stiffness through 0.6*Vpeak (ASCE 41 bilinear idealisation)
    i06 = int(np.argmax(shear >= 0.6 * shear[i_pk]))
    ke = shear[i06] / disp[i06]
    dy_eff = shear[i_pk] / ke
    du_ult = disp[-1]
    out = dict(
        initial_stiffness_kN_per_m=k0,
        base_shear_first_yield_kN=v_first_yield,
        peak_base_shear_kN=shear[i_pk],
        peak_base_shear_over_W=shear[i_pk] / sum(floor_w.values()),
        roof_drift_at_peak_pct=100 * disp[i_pk] / h_tot,
        ultimate_roof_drift_pct=100 * du_ult / h_tot,
        displacement_ductility=du_ult / dy_eff,
        effective_yield_drift_pct=100 * dy_eff / h_tot,
        stopped_by=stop_reason,
        roof_disp_under_100kN_mm=1000 * 100.0 / k0,
        seismic_weight_kN=sum(floor_w.values()),
        curve=dict(roof_disp_m=disp.tolist(), base_shear_kN=shear.tolist()),
    )
    out["hinges"] = mon.report()
    ops.wipe()
    return out


# --------------------------------------------------------------------------
# GROUND MOTIONS & SCALING
# --------------------------------------------------------------------------
def load_at2(path):
    with open(path, "r", errors="ignore") as f:
        lines = f.readlines()
    head = None
    for i, ln in enumerate(lines[:10]):
        m = re.search(r"NPTS\s*=\s*(\d+).*?DT\s*=\s*([0-9.Ee+-]+)", ln, re.I)
        if m:
            head = (i, int(m.group(1)), float(m.group(2)))
            break
    if head is None:
        raise ValueError(f"Could not read NPTS/DT header in {path}")
    i, npts, dt = head
    vals = []
    for ln in lines[i + 1:]:
        vals += [float(v) for v in ln.split()]
    return np.array(vals[:npts]), dt     # acceleration in g


def synthetic_record(dt=0.01, dur=20.0, pga=0.3, seed=1):
    rng = np.random.default_rng(seed)
    n = int(dur / dt)
    t = np.arange(n) * dt
    x = rng.standard_normal(n)
    X = np.fft.rfft(x)
    fr = np.fft.rfftfreq(n, dt)
    X[(fr < 0.5) | (fr > 10)] = 0
    x = np.fft.irfft(X, n)
    env = np.where(t < 2, (t / 2) ** 2, np.where(t < 10, 1.0, np.exp(-0.3 * (t - 10))))
    x *= env
    return x / np.max(np.abs(x)) * pga, dt


def sdof_sa(acc_g, dt, T, zeta=0.05):
    """Pseudo-spectral acceleration (g) of a record at period T (Newmark average accel.)."""
    w = 2 * math.pi / T
    m, k, c = 1.0, w * w, 2 * zeta * w
    gam, bet = 0.5, 0.25
    kh = k + gam / (bet * dt) * c + m / (bet * dt * dt)
    A = m / (bet * dt) + gam / bet * c
    B = m / (2 * bet) + dt * (gam / (2 * bet) - 1) * c
    u = v = 0.0
    p_prev = -acc_g[0] * G
    a = p_prev / m
    umax = 0.0
    for ag in acc_g[1:]:
        p = -ag * G
        du = (p - p_prev + A * v + B * a) / kh
        dv = gam / (bet * dt) * du - gam / bet * v + dt * (1 - gam / (2 * bet)) * a
        da = du / (bet * dt * dt) - v / (bet * dt) - a / (2 * bet)
        u, v, a, p_prev = u + du, v + dv, a + da, p
        umax = max(umax, abs(u))
    return w * w * umax / G


def is1893_sa_g(T):
    """IS 1893:2016 Sa/g, medium soil (Type II), 5% damping."""
    if T < 0.10:
        return 1 + 15 * T
    if T <= 0.55:
        return 2.5
    if T <= 4.0:
        return 1.36 / T
    return 0.34


def target_sa(T, zone_z, level, importance):
    z = zone_z if level == "MCE" else zone_z / 2.0
    return z * importance * is1893_sa_g(T)


# --------------------------------------------------------------------------
# NONLINEAR TIME HISTORY
# --------------------------------------------------------------------------
def run_time_history(cfg, acc_g, dt_rec, scale, zeta=0.05):
    meta, _ = build_model(cfg)
    apply_gravity(cfg, meta)
    T = modal_periods(3)
    w1, w3 = 2 * math.pi / T[0], 2 * math.pi / T[2]
    a0 = zeta * 2 * w1 * w3 / (w1 + w3)
    a1 = zeta * 2 / (w1 + w3)
    ops.rayleigh(a0, 0.0, 0.0, a1)

    ops.timeSeries("Path", 3, "-dt", dt_rec, "-values", *acc_g.tolist(), "-factor", scale * G)
    ops.pattern("UniformExcitation", 3, 1, "-accel", 3)

    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-6, 50)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")

    ns, nb, H = cfg["n_storey"], cfg["n_bay"], cfg["h_storey"]
    mon = HingeMonitor(meta, cfg["fy"])
    peak_idr = np.zeros(ns)
    peak_roof = peak_vb = 0.0
    collapsed = False
    dt = dt_rec
    n_steps = len(acc_g)
    for step in range(n_steps):
        ok = ops.analyze(1, dt)
        if ok != 0:  # sub-step with alternative algorithms
            for alg in (("ModifiedNewton", "-initial"), ("KrylovNewton",), ("NewtonLineSearch",)):
                ops.algorithm(*alg)
                ok = ops.analyze(10, dt / 10)
                ops.algorithm("Newton")
                if ok == 0:
                    break
        if ok != 0:
            collapsed = True
            break
        u = [ops.nodeDisp(nid(f, 0), 1) for f in range(ns + 1)]
        idr = np.abs(np.diff(u)) / H
        peak_idr = np.maximum(peak_idr, idr)
        peak_roof = max(peak_roof, abs(u[-1]))
        ops.reactions()
        vb = abs(sum(ops.nodeReaction(nid(0, c), 1) for c in range(nb + 1)))
        peak_vb = max(peak_vb, vb)
        mon.update(ops.getTime())
        if peak_idr.max() > 0.10:          # 10% drift = treat as collapse
            collapsed = True
            break
    out = dict(
        periods=T, peak_idr_pct=(100 * peak_idr).tolist(),
        max_idr_pct=float(100 * peak_idr.max()),
        critical_storey=int(np.argmax(peak_idr)) + 1,
        peak_roof_disp_mm=1000 * peak_roof, peak_base_shear_kN=peak_vb,
        collapsed=collapsed, rayleigh=(a0, a1),
    )
    out["hinges"] = mon.report()
    ops.wipe()
    return out


# --------------------------------------------------------------------------
# DATABASE
# --------------------------------------------------------------------------
SCHEMA = """
CREATE TABLE IF NOT EXISTS runs(
  id INTEGER PRIMARY KEY AUTOINCREMENT, created TEXT, config TEXT, config_json TEXT,
  scenario TEXT, analysis TEXT, record TEXT, scale REAL, t1 REAL, t2 REAL, t3 REAL,
  max_idr_pct REAL, critical_storey INTEGER, peak_roof_mm REAL, peak_base_shear_kN REAL,
  collapsed INTEGER, summary_json TEXT);
CREATE TABLE IF NOT EXISTS storey_drift(run_id INTEGER, storey INTEGER, peak_idr_pct REAL);
CREATE TABLE IF NOT EXISTS hinges(run_id INTEGER, element INTEGER, label TEXT, end_loc TEXT,
  max_steel_strain REAL, strain_ductility REAL, yielded INTEGER, yield_order INTEGER,
  yield_at REAL, cover_spalled INTEGER, core_crushed INTEGER);
CREATE INDEX IF NOT EXISTS ix_runs ON runs(config, analysis, record);
"""


def save_run(con, cfg, analysis, record, scale, periods, res):
    cur = con.cursor()
    summary = {k: v for k, v in res.items() if k not in ("hinges", "curve")}
    cur.execute(
        "INSERT INTO runs(created,config,config_json,scenario,analysis,record,scale,t1,t2,t3,max_idr_pct,"
        "critical_storey,peak_roof_mm,peak_base_shear_kN,collapsed,summary_json) "
        "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (datetime.datetime.now().isoformat(timespec="seconds"), cfg["name"], json.dumps(cfg), SCENARIO,
         analysis, record, scale, *periods[:3], res.get("max_idr_pct"), res.get("critical_storey"),
         res.get("peak_roof_disp_mm"), res.get("peak_base_shear_kN"),
         int(res.get("collapsed", False)), json.dumps(summary)))
    rid = cur.lastrowid
    for s, d in enumerate(res.get("peak_idr_pct", []), 1):
        cur.execute("INSERT INTO storey_drift VALUES (?,?,?)", (rid, s, d))
    for h in res["hinges"]:
        cur.execute("INSERT INTO hinges VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                    (rid, h["element"], h["label"], h["end"], h["max_steel_strain"],
                     h["strain_ductility"], int(h["yielded"]), h["yield_order"], h["yield_at"],
                     int(h["cover_spalled"]), int(h["core_crushed"])))
    con.commit()
    return rid


# --------------------------------------------------------------------------
# REPORTING
# --------------------------------------------------------------------------
def hinge_lines(hinges, n=5):
    y = sorted([h for h in hinges if h["yielded"]], key=lambda h: h["yield_order"])
    lines = [f"    {h['yield_order']:>2}. {h['label']} ({h['end']}), "
             f"strain ductility {h['strain_ductility']:.1f}" for h in y[:n]]
    return y, lines


def mechanism(hinges, cfg):
    """Classify the plastic mechanism from which element ends yielded."""
    ns, nb = cfg["n_storey"], cfg["n_bay"]
    y = [h for h in hinges if h["yielded"]]
    if not y:
        return "elastic response (no plastic hinges formed)"
    cols = [h for h in y if h["kind"] == "column"]
    n_beam = sum(1 for h in y if h["kind"] == "beam")
    for s_ in range(1, ns + 1):
        ends = {(h["element"], h["end"]) for h in cols if h["storey"] == s_}
        if len(ends) >= 2 * (nb + 1):       # top AND bottom of every column in a storey
            return (f"soft-storey (column-sway) mechanism in storey {s_} "
                    f"[{n_beam} beam + {len(cols)} column hinges]")
    upper_cols = [h for h in cols if not (h["storey"] == 1 and h["end"] == "bottom")]
    if n_beam and not upper_cols:
        return (f"beam-sway mechanism (strong-column/weak-beam), column hinges only at base "
                f"[{n_beam} beam + {len(cols)} column hinges]")
    return f"mixed beam-column hinging [{n_beam} beam + {len(cols)} column hinges]"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records", nargs="*", default=[], help="PEER .AT2 files")
    ap.add_argument("--demo", action="store_true", help="use a synthetic record (testing only)")
    ap.add_argument("--zone", type=float, default=0.16, help="IS 1893 zone factor Z (II .10, III .16, IV .24, V .36)")
    ap.add_argument("--level", choices=["DBE", "MCE"], default="DBE")
    ap.add_argument("--importance", type=float, default=1.0)
    ap.add_argument("--etabs", nargs="*", type=float, help="ETABS periods T1 T2 T3 (s) for validation")
    ap.add_argument("--etabs-roof-mm", type=float, help="ETABS roof disp (mm) under the same 100 kN lateral load")
    ap.add_argument("--db", default="results.db")
    ap.add_argument("--configs", nargs="*", default=["baseline", "retrofit"])
    args = ap.parse_args()
    ops.logFile("opensees.log", "-noEcho")
    global SCENARIO
    SCENARIO = f"Z={args.zone} {args.level}"

    records = []
    for p in args.records:
        acc, dt = load_at2(p)
        records.append((p.split("/")[-1], acc, dt))
    if args.demo:
        acc, dt = synthetic_record()
        records.append(("SYNTHETIC_DEMO", acc, dt))
    if not records:
        print("No ground motions given: running modal + pushover only. Use --records or --demo.")

    con = sqlite3.connect(args.db)
    con.executescript(SCHEMA)
    cfgs = {"baseline": BASE, "retrofit": RETROFIT}
    results = {}

    for name in args.configs:
        cfg = cfgs[name]
        print(f"\n=== {name.upper()} : {cfg['n_storey']}-storey {cfg['n_bay']}-bay frame, "
              f"columns {cfg['col_b']*1000:.0f}x{cfg['col_h']*1000:.0f} mm ===")
        meta, _ = build_model(cfg)
        apply_gravity(cfg, meta)
        T = modal_periods(3)
        ops.wipe()
        print("  periods (s): " + ", ".join(f"T{i+1}={t:.3f}" for i, t in enumerate(T)))

        po = run_pushover(cfg)
        save_run(con, cfg, "pushover", None, None, T, po)
        print(f"  pushover: V_first_yield={po['base_shear_first_yield_kN']:.0f} kN, "
              f"V_peak={po['peak_base_shear_kN']:.0f} kN ({po['peak_base_shear_over_W']:.2f} W), "
              f"ultimate drift={po['ultimate_roof_drift_pct']:.2f}%, mu={po['displacement_ductility']:.1f}")

        ths = []
        for rname, acc, dt in records:
            sa_rec = sdof_sa(acc, dt, T[0])
            sa_tgt = target_sa(T[0], args.zone, args.level, args.importance)
            sf = sa_tgt / sa_rec
            th = run_time_history(cfg, acc, dt, sf)
            th.update(record=rname, scale=sf, pga_scaled_g=float(np.max(np.abs(acc)) * sf))
            save_run(con, cfg, "time_history", rname, sf, T, th)
            ths.append(th)
            print(f"  NLTHA {rname}: SF={sf:.2f}, PGA={th['pga_scaled_g']:.2f} g, "
                  f"max IDR={th['max_idr_pct']:.2f}% (storey {th['critical_storey']}), "
                  f"roof={th['peak_roof_disp_mm']:.0f} mm, collapsed={th['collapsed']}")
        results[name] = dict(T=T, po=po, ths=ths, cfg=cfg)

    con.close()

    # ---------------- RESUME NUMBERS ----------------
    print("\n" + "=" * 72 + "\nNUMBERS FOR YOUR RESUME (fill the [X] placeholders)\n" + "=" * 72)
    if any(r == "SYNTHETIC_DEMO" for r, _, _ in records):
        print("!! DEMO RECORD USED - time-history numbers are NOT from a real earthquake.\n")
    for name, r in results.items():
        cfg, po, ths = r["cfg"], r["po"], r["ths"]
        print(f"\n[{name}] {cfg['n_storey']}-storey {cfg['n_bay']}-bay RC frame")
        print(f"  Fundamental period T1 = {r['T'][0]:.3f} s")
        print(f"  Pushover: yield base shear ~ {po['base_shear_first_yield_kN']:.0f} kN, "
              f"peak {po['peak_base_shear_kN']:.0f} kN, ultimate roof drift {po['ultimate_roof_drift_pct']:.2f}%, "
              f"ductility {po['displacement_ductility']:.1f}  (stopped by: {po['stopped_by']})")
        y, lines = hinge_lines(po["hinges"])
        print(f"  Pushover hinge sequence ({len(y)} hinges formed): ")
        print("\n".join(lines))
        print(f"  Pushover mechanism: {mechanism(po['hinges'], cfg)}")
        if ths:
            mean_idr = np.mean([t["max_idr_pct"] for t in ths])
            crit = max(set(t["critical_storey"] for t in ths), key=[t["critical_storey"] for t in ths].count)
            print(f"  NLTHA over {len(ths)} record(s): mean peak IDR = {mean_idr:.2f}%, "
                  f"most critical storey = {crit}, collapses = {sum(t['collapsed'] for t in ths)}")
            worst = max(ths, key=lambda t: t["max_idr_pct"])
            y, lines = hinge_lines(worst["hinges"])
            print(f"  Worst record ({worst['record']}): {len(y)} hinges, "
                  f"{sum(h['cover_spalled'] for h in worst['hinges'])} cover-spalling locations, "
                  f"{sum(h['core_crushed'] for h in worst['hinges'])} core-crushing locations")
            print("\n".join(lines))
            print(f"  Mechanism: {mechanism(worst['hinges'], cfg)}")

    if "baseline" in results and "retrofit" in results and results["baseline"]["ths"]:
        b = np.mean([t["max_idr_pct"] for t in results["baseline"]["ths"]])
        rr = np.mean([t["max_idr_pct"] for t in results["retrofit"]["ths"]])
        print(f"\nRETROFIT: mean peak IDR {b:.2f}% -> {rr:.2f}%  ({100*(b-rr)/b:.0f}% reduction)")

    if args.etabs and "baseline" in results:
        print("\nVALIDATION vs ETABS (baseline):")
        for i, te in enumerate(args.etabs[:3]):
            to = results["baseline"]["T"][i]
            print(f"  T{i+1}: OpenSees {to:.3f} s vs ETABS {te:.3f} s -> {100*abs(to-te)/te:.1f}% difference")
    if args.etabs_roof_mm and "baseline" in results:
        ro = results["baseline"]["po"]["roof_disp_under_100kN_mm"]
        print(f"  Roof disp @100 kN: OpenSees {ro:.2f} mm vs ETABS {args.etabs_roof_mm:.2f} mm "
              f"-> {100*abs(ro-args.etabs_roof_mm)/args.etabs_roof_mm:.1f}% difference")
    elif "baseline" in results:
        print(f"\nFor ETABS validation: apply the same IS 1893 pattern totalling 100 kN in ETABS "
              f"(cracked-section modifiers OFF) and compare roof disp with "
              f"{results['baseline']['po']['roof_disp_under_100kN_mm']:.2f} mm; "
              f"rerun with --etabs T1 T2 T3 --etabs-roof-mm <value>.")
    print(f"\nAll runs stored in {args.db} (tables: runs, storey_drift, hinges).")


if __name__ == "__main__":
    main()
