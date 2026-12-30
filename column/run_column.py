"""python column/run_column.py <thermo|biosteam|openmodelica>: run the nine phenol rates, write ../results/column_<tool>.csv."""
import sys, os, csv, time, importlib
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from case import *
t = sys.argv[1]; t0 = time.time(); res = importlib.import_module(t + "_column").run()
w = csv.writer(open(os.path.join(H, "..", "results", f"column_{t}.csv"), "w", newline=""), lineterminator="\n"); w.writerow("phenol_lbmol_h,mch,toluene,phenol,T_top_C,balance_rel,converged,aspen_mch".split(","))
for q, a, r in zip(PHENOL, ASPEN, res): w.writerow([q, *(f"{v:.6f}" for v in r["x"]), f"{r['T_top']:.3f}", f"{r['bal']:.1e}", r["converged"], a]); print("COL", t, q, f"{r['x'][0]:.5f} Aspen {a:.5f} {(r['x'][0]-a)*100:+.3f} mol%", r["converged"], f"{r['bal']:.0e}")
print(f"COL {time.time()-t0:.0f} s")
