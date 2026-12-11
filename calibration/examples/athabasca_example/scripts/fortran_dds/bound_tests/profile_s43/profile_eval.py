"""Evaluate fixed parameter sets one after another with Arman's SUMMA wrapper (based on one_eval.py).
Wrapper: Arman's SUMMA Python wrapper, https://github.com/Armanhd/summa/tree/feature/python-wrapper
Usage: python -u profile_eval.py <config.toml> <profile_params.csv> <results.csv>
Results are appended after every run, so a time-out keeps everything finished so far."""
import sys, csv, time, ctypes as C
W = "/anvil/projects/x-ees250064/summa-codes-test/summa-arman-wrapper"
sys.path.insert(0, W + "/summa_python_wrapper/python_wrapper")
from summa_ctypes import SummaModel

cfg, params_csv, out_csv = sys.argv[1:4]
t0 = time.time()
m = SummaModel(W + "/build/cmake_build/libsumma.so", cfg)
print("initialized in %.1f s" % (time.time() - t0), flush=True)
P = m.parameters; n = len(P); names = [p["name"] for p in P]

# Check that parameters are passed in physical units (as in one_eval.py): the default k_soil
# must lie inside [1e-8, 1e-2]; a log10 value would be negative.
x = (C.c_double * n)(); msg = C.create_string_buffer(4096)
m.lib.summa_py_get_defaults.argtypes = [C.c_int, C.POINTER(C.c_double), C.POINTER(C.c_char), C.c_int]
m.lib.summa_py_get_defaults.restype = C.c_int
assert m.lib.summa_py_get_defaults(n, x, msg, 4096) == 0, msg.value
ks = list(x)[names.index("k_soil")]
assert 1e-8 <= ks <= 1e-2, "k_soil default %g is not in physical units; stop and check" % ks
print("parameter order:", names, flush=True)

rows = list(csv.DictReader(open(params_csv)))
with open(out_csv, "a", newline="") as f:
    w = csv.writer(f)
    if f.tell() == 0:
        w.writerow(["run_id", "profile", "profile_value", "kge", "success", "minutes", "message"])
    for r in rows:
        v = [float(r[p]) for p in names]
        t1 = time.time()
        try:
            if not m.feasible(v):
                res = {"success": False, "objectives": [float("nan")], "message": "infeasible (bounds or ordering)"}
            else:
                res = m.evaluate(v)
        except Exception as e:
            res = {"success": False, "objectives": [float("nan")], "message": repr(e)}
        obj = res["objectives"]; kge = obj[0] if isinstance(obj, (list, tuple)) else obj
        mins = (time.time() - t1) / 60
        w.writerow([r["run_id"], r["profile"], r["profile_value"], kge, res["success"], "%.1f" % mins,
                    str(res.get("message", "")).replace("\n", " ")])
        f.flush()
        print("%-12s KGE=%s  %.1f min  %s" % (r["run_id"], kge, mins, res.get("message", "")), flush=True)
m.finalize()
print("done in %.1f h" % ((time.time() - t0) / 3600), flush=True)
