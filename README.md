# Computational Structural Analysis with OpenSeesPy

Nonlinear seismic analysis and column retrofit of reinforced-concrete moment frames in **OpenSeesPy**, verified against an independent direct-stiffness solver, plus a set of OpenSees modelling exercises (beams, trusses, frames, pushover).

Research project under Prof. Meera Raghunandan, Department of Civil Engineering, IIT Bombay · Jun – Oct 2026 · Shreyansh Tripathi

## 1. Seismic study: baseline vs. retrofitted RC frame

`seismic-retrofit/seismic_frame_study.py` builds a parametric N-storey, N-bay RC frame and runs the full analysis chain in one command:

1. **Model**: force-based beam-column elements with **fiber sections** (confined core and unconfined cover in Concrete02, rebar in Steel02), P-Delta on columns, M25 concrete and Fe415 steel.
2. **Gravity** then **eigenvalue analysis** for the first three periods.
3. **Pushover** with the IS 1893 lateral pattern (Qᵢ ∝ Wᵢhᵢ²): capacity curve, first yield, peak base shear, ductility, hinge sequence.
4. **Nonlinear time-history analysis** for each ground motion, scaled so Sa(T₁, 5%) matches the **IS 1893:2016** design spectrum, with 5% Rayleigh damping.
5. Repeats everything for a **retrofit** design and logs every run (drifts per storey, roof displacement, base shear, hinge states) to SQLite.

**Frame studied:** 3 storeys × 3 bays, 3.2 m storeys, 5 m bays, beams 300 × 450 mm. The retrofit enlarges the columns from **350 × 350 to 450 × 450 mm** and raises longitudinal steel about **2.1×** (3–16 mm to 4–20 mm bars per face).

### Results (IS 1893 Zone III, 7 recorded ground motions per case)

| | Baseline | Retrofit | Change |
| --- | --- | --- | --- |
| Fundamental period T₁ (after gravity, P-Delta) | 0.631 s | 0.487 s | −23% |
| Pushover peak base shear | 233.7 kN | 347.1 kN | **+48%** |
| Mean peak inter-storey drift, DBE | 0.280% | 0.190% | **−32%** |
| Mean peak inter-storey drift, MCE | 0.721% | 0.440% | **−39%** |
| Worst single record, MCE | 1.07% | 0.56% | −48% |
| Mean peak roof displacement, MCE | 50.0 mm | 33.9 mm | −32% |

No run collapsed. The retrofit also moves the critical storey: under MCE the baseline frame's largest drift is in storey 1 for 3 of 7 records, while the retrofitted frame's is always in storey 2.

![Drift profiles](seismic-retrofit/figures/drift_profiles_zone3.png)

The database holds all 32 runs (2 configurations × 2 hazard levels × [1 pushover + 7 time-histories]), 84 storey-drift rows and 1,344 hinge records: [`results/results.db`](seismic-retrofit/results/results.db). Per-case means: [`summary_time_history_zone3.csv`](seismic-retrofit/results/summary_time_history_zone3.csv). The figure and the CSV are rebuilt from the database by [`make_figures.py`](seismic-retrofit/make_figures.py).

### Verification

`verify_opensees.py` rebuilds the same frames in a **direct-stiffness solver written from scratch in NumPy** (no OpenSees inside) and compares gross-section elastic results:

| | T₁ | T₂ | T₃ | Roof disp. at 100 kN |
| --- | --- | --- | --- | --- |
| Baseline, NumPy vs OpenSees | 0.5982 / 0.5982 s | 0.1929 / 0.1929 s | 0.1170 / 0.1170 s | 10.550 / 10.550 mm |
| Retrofit, NumPy vs OpenSees | 0.4590 / 0.4590 s | 0.1360 / 0.1360 s | 0.0739 / 0.0739 s | 6.414 / 6.414 mm |

All agree to better than 0.01% ([`verification.txt`](seismic-retrofit/results/verification.txt)).

### Run it

```bash
pip install -r requirements.txt
cd seismic-retrofit
python verify_opensees.py                                   # independent check, ~1 min
python seismic_frame_study.py --demo                        # smoke test with a synthetic record
python seismic_frame_study.py --zone 0.16 --level MCE --records *.AT2
python make_figures.py                                      # drift-profile figure + summary CSV from results.db
```

Options: `--zone` (IS 1893 Z: 0.10, 0.16, 0.24, 0.36), `--level DBE|MCE`, `--importance`, `--configs baseline retrofit`, `--etabs T1 T2 T3` to compare periods with an ETABS model. Edit `BASE` / `RETROFIT` at the top of the script to model a different frame.

Ground-motion records come from the [PEER NGA-West2 database](https://ngawest2.berkeley.edu) (free account) in `.AT2` format and are not redistributed here. The seven used: `A-ELC180`, `A-ZAK360`, `EIL-EW`, `ElCentro1940_NS`, `HOS180`, `RIO270`, `WGK-N`.

## 2. OpenSees modelling exercises

| File | Problem |
| --- | --- |
| `01_simply_supported_beam.py` | Roller–pin beam, 20 elastic elements, deflection and force diagrams |
| `02_continuous_beam.py` | Multi-span continuous beam with interior supports |
| `03_truss_bridge.py` | 2D truss bridge spanning 1,030 ft |
| `04_truss_with_inclined_chord.py` | Truss with a vertical and an inclined chord |
| `05_frame_support_reactions.py` | Frame: support reactions and beam end forces (`05_output.txt`) |
| `opensees-manual-examples/` | OpenSees Example 1a (cantilever pushover with gravity) and 1b (portal frame), each as the manual version and a simplified rewrite |
| `cantilever_elastic.tcl` | The same kind of cantilever in OpenSees Tcl |

**Windows setup note:** openseespy wheels need a matching Python version; a Python 3.10 virtual environment (`py -3.10 -m venv venv310`) works reliably.

## References

- McKenna, F. et al. *OpenSees: Open System for Earthquake Engineering Simulation.* https://opensees.berkeley.edu
- BIS (2016). *IS 1893 (Part 1): Criteria for Earthquake Resistant Design of Structures.*
- BIS (2000). *IS 456: Plain and Reinforced Concrete – Code of Practice.*
