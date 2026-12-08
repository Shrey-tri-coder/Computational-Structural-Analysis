#!/usr/bin/env python3
"""Rebuild the drift-profile figure and the per-case summary table from results.db.

    python make_figures.py                       # reads results/results.db
    python make_figures.py --db my_runs.db --zone-label "Zone IV"

Writes figures/drift_profiles_zone3.png and results/summary_time_history_zone3.csv
(names can be changed with --tag).
"""
import argparse
import csv
import sqlite3
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
COLOURS = {"baseline": "#c8754f", "retrofit": "#3a6ea5"}


def load(db):
    con = sqlite3.connect(db)
    runs = con.execute(
        "SELECT id, config, scenario, record, max_idr_pct, peak_roof_mm, peak_base_shear_kN "
        "FROM runs WHERE analysis = 'time_history'"
    ).fetchall()
    drift = {}
    for run_id, storey, idr in con.execute("SELECT run_id, storey, peak_idr_pct FROM storey_drift"):
        drift.setdefault(run_id, {})[storey] = idr
    con.close()
    return runs, drift


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=str(HERE / "results" / "results.db"))
    ap.add_argument("--zone-label", default="Zone III")
    ap.add_argument("--tag", default="zone3")
    args = ap.parse_args()

    runs, drift = load(args.db)
    levels = sorted({r[2].split()[-1] for r in runs})  # e.g. DBE, MCE
    configs = ["baseline", "retrofit"]

    # ---- summary table ----
    rows = []
    for level in levels:
        for cfg in configs:
            sel = [r for r in runs if r[1] == cfg and r[2].endswith(level)]
            if not sel:
                continue
            rows.append({
                "level": level, "config": cfg, "records": len(sel),
                "mean_idr_pct": round(float(np.mean([r[4] for r in sel])), 3),
                "max_idr_pct": round(float(np.max([r[4] for r in sel])), 3),
                "mean_roof_mm": round(float(np.mean([r[5] for r in sel])), 3),
                "mean_base_shear_kN": round(float(np.mean([r[6] for r in sel])), 3),
            })
    out_csv = HERE / "results" / f"summary_time_history_{args.tag}.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # ---- drift profiles ----
    fig, axes = plt.subplots(1, len(levels), figsize=(4.6 * len(levels), 3.9), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, level in zip(axes, levels):
        for cfg in configs:
            sel = [r for r in runs if r[1] == cfg and r[2].endswith(level)]
            profiles = [[drift[r[0]][s] for s in sorted(drift[r[0]])] for r in sel]
            storeys = np.arange(1, len(profiles[0]) + 1)
            for p in profiles:
                ax.plot(p, storeys, color=COLOURS[cfg], alpha=0.25, lw=1)
            ax.plot(np.mean(profiles, axis=0), storeys, color=COLOURS[cfg], lw=2.5, marker="o",
                    label=f"{cfg} (mean of {len(profiles)})")
        ax.set_title(f"{args.zone_label}, {level}")
        ax.set_xlabel("peak inter-storey drift (%)")
        ax.set_yticks(storeys)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("storey")
    axes[-1].legend(frameon=False, fontsize=8)
    fig.suptitle(f"Nonlinear time-history: {len(profiles)} recorded ground motions, baseline vs retrofitted columns",
                 fontsize=10)
    fig.tight_layout()
    out_png = HERE / "figures" / f"drift_profiles_{args.tag}.png"
    out_png.parent.mkdir(exist_ok=True)
    fig.savefig(out_png, dpi=150)
    print(f"wrote {out_csv} and {out_png}")


if __name__ == "__main__":
    main()
