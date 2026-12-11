"""Figure: bound tests against run B (convergence, best KGE per seed, best-parameter positions).

Usage: run analyse_bound_tests.py first, then from the same folder:
    python plot_bound_tests.py
Writes Athabasca_bound_tests_vs_runB.png.
"""
import json
import numpy as np, netCDF4 as nc, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

s = json.load(open("summary.json"))
C = {"runB_default": "#257de0", "runB_shape1": "#f47230", "runB_theta": "#00b894"}
L = {"runB_default": "Run B (Nov bounds)", "runB_shape1": "routingGammaShape ≥ 1.0", "runB_theta": "theta_sat ≥ 0.35"}
LS = {1: "-", 2: "--", 3: ":"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#999", "xtick.color": "#666", "ytick.color": "#666"})
fig = plt.figure(figsize=(11, 7.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.6, 1], height_ratios=[1, 1.15], hspace=.42, wspace=.25)
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1]); c = fig.add_subplot(gs[1, :])
for k, v in s.items():
    o = nc.Dataset(f"{v['run']}/output/athabasca_run000{v['seed']}_calibration.nc")["objective"][:, 0].astype(float)
    o[(o > 1e30) | np.isnan(o)] = -9
    a.plot(np.arange(1, len(o) + 1), np.maximum.accumulate(o), color=C[v["run"]], ls=LS[v["seed"]], lw=1.6)
a.set_ylim(.74, .905); a.set_xlim(0, 5000); a.set_xlabel("Model runs"); a.set_ylabel("Best KGE so far")
a.set_title("(a) Convergence (line style = seed 42 / 43 / 44)", loc="left", fontsize=10)
a.legend([Line2D([], [], color=C[r], lw=2) for r in C], [L[r] for r in C], frameon=True,
         facecolor="white", edgecolor="none", framealpha=1, loc="lower right")
a.grid(axis="y", color="#eee")
for j0, r in enumerate(C):
    j = j0 * 1.5
    vals = [s[f"{r}/s{i}"]["best"] for i in (1, 2, 3)]
    b.scatter([j] * 3, vals, s=60, color=C[r], edgecolor="white", lw=2, zorder=3)
    b.hlines(np.mean(vals), j - .25, j + .25, color="#191919", lw=2)
    b.text(j + .3, np.mean(vals), f"mean {np.mean(vals):.3f}", va="center", fontsize=8.5)
b.set_xticks([0, 1.5, 3]); b.set_xticklabels(["Run B", "Shape ≥ 1", "theta ≥ 0.35"]); b.set_xlim(-.5, 4.1)
b.set_ylabel("Best KGE (2016–2019)"); b.set_title("(b) Best KGE per seed", loc="left", fontsize=10)
b.grid(axis="y", color="#eee")
P = list(s["runB_default/s1"]["rel"]); off = {"runB_default": -.22, "runB_shape1": 0, "runB_theta": .22}
for k, v in s.items():
    for i, p in enumerate(P):
        c.scatter(i + off[v["run"]], v["rel"][p], s=34, color=C[v["run"]], edgecolor="white", lw=1, zorder=3)
c.set_xticks(range(len(P))); c.set_xticklabels(P, rotation=35, ha="right"); c.set_ylim(-.06, 1.06)
c.set_ylabel("Position in own range\n(0 = lower, 1 = upper bound)")
c.axhspan(-.06, .02, color="#f3f3f3", zorder=0); c.axhspan(.98, 1.06, color="#f3f3f3", zorder=0)
c.set_title("(c) Best parameter sets, each in its run's own range (shaded = within 2% of a bound)", loc="left", fontsize=10)
for i in range(len(P)):
    c.axvline(i + .5, color="#eee", lw=.8)
fig.savefig("Athabasca_bound_tests_vs_runB.png", dpi=160, bbox_inches="tight")
