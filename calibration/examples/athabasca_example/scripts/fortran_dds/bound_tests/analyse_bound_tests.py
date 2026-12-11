"""Summarise the Athabasca DDS bound tests against run B.

Usage (from the folder that holds runB_default/, runB_shape1/ and runB_theta/):
    python analyse_bound_tests.py .
Reads <run>/output/athabasca_run000{1,2,3}_calibration.nc (run index 1/2/3 = seeds 42/43/44),
prints one line per run and writes summary.json in the current folder.
"""
import sys, glob, json
import numpy as np, netCDF4 as nc

root = sys.argv[1] if len(sys.argv) > 1 else "."
P = ["k_soil", "theta_sat", "aquiferBaseflowExp", "aquiferBaseflowRate", "qSurfScale", "summerLAI",
     "frozenPrecipMultip", "Fcapil", "tempCritRain", "heightCanopyTop", "heightCanopyBottom",
     "windReductionParam", "vGn_n", "routingGammaScale", "routingGammaShape"]
out = {}
for run in ["runB_default", "runB_shape1", "runB_theta"]:
    for f in sorted(glob.glob(f"{root}/{run}/output/*_calibration.nc")):
        d = nc.Dataset(f); seed = int(d.run_index)
        obj = np.ma.filled(d["objective"][:, 0].astype(float), np.nan)
        fail = d["trial_failed"][:].astype(int)
        obj[fail == 1] = np.nan; obj[obj > 1e30] = np.nan
        i = int(np.nanargmax(obj))
        bnd = {p: (float(d[p].lower_bound), float(d[p].upper_bound), d[p].transformation) for p in P}
        vals = {p: d[p][:].astype(float) for p in P}
        best = {p: float(vals[p][i]) for p in P}
        def rel(p, x):
            lo, hi, t = bnd[p]
            if t == "log":
                return (np.log10(x) - np.log10(lo)) / (np.log10(hi) - np.log10(lo))
            return (x - lo) / (hi - lo)
        run_best = np.fmax.accumulate(np.nan_to_num(obj, nan=-9e9))
        ok = obj[~np.isnan(obj)]
        out[f"{run}/s{seed}"] = dict(
            run=run, seed=seed, best=float(obj[i]), best_trial=i + 1, n=len(obj), failed=int(fail.sum()),
            median=float(np.median(ok)), ge085=float((ok >= 0.85).mean()), lt0=float((ok < 0).mean()),
            conv={k: float(run_best[k - 1]) for k in (500, 1000, 2000, 3000, 4000, 5000)},
            best_params=best, rel={p: float(rel(p, best[p])) for p in P}, bounds={p: bnd[p][:2] for p in P},
            frac_shape_lt2=float((vals["routingGammaShape"] < 2).mean()),
            frac_theta_lt039=float((vals["theta_sat"] < 0.39).mean()))
json.dump(out, open("summary.json", "w"), indent=1)
for k, v in out.items():
    b = v["best_params"]
    print(f"{k:18s} best={v['best']:.4f} @trial {v['best_trial']:4d} failed={v['failed']:3d} "
          f"median={v['median']:.3f} | shape={b['routingGammaShape']:.3f} "
          f"scale={b['routingGammaScale']:.3g} theta={b['theta_sat']:.4f} | "
          f"trials shape<2={v['frac_shape_lt2']:.1%} theta<0.39={v['frac_theta_lt039']:.1%}")
