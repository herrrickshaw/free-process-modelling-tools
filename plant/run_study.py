"""Run the 100-case study. Usage: python run_study.py <NeqSim|Thermo> <out.csv> [n] [start]. Prints progress and time left."""
import sys, time, csv, os
from plant import Plant
import backends
HDR = ["case", "crude_kmol_h", "power_kW", "rvp_psia", "converged", "iterations", "balance_rel", "seconds", "error"]
def main(name, out, n=100, start=0):
    X = [[float(v) for v in r] for r in csv.reader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "scaled_testplan.csv")))][start:start + n]; p = Plant(getattr(backends, name)()); t0 = time.time()
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(HDR)
        for j, x in enumerate(X):
            i = start + j
            t = time.time()
            try: r = p.run(x, tol=1e-6); w.writerow([i] + [f"{r[k]:.8g}" if isinstance(r[k], float) else r[k] for k in HDR[1:7]] + [f"{time.time()-t:.2f}", ""])
            except Exception as e: w.writerow([i, "", "", "", False, "", "", f"{time.time()-t:.2f}", f"{type(e).__name__}: {str(e)[:120]}"])
            f.flush(); el = time.time() - t0
            if (j + 1) % 10 == 0: print(f"{name} [{j+1}/{len(X)}] {el:.0f}s elapsed, ~{el/(j+1)*(len(X)-j-1):.0f}s left", flush=True)
if __name__ == "__main__": main(sys.argv[1], sys.argv[2], *(int(a) for a in sys.argv[3:5]))
