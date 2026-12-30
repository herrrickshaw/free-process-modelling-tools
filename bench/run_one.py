"""python run_one.py <adapter>: run every task the adapter defines, write ../results/raw/<adapter>.json."""
import sys, json, time, importlib, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tasks import TASKS
import adapters._util
name = sys.argv[1]; m = importlib.import_module("adapters." + name); out = {}
for t in TASKS:
    if not hasattr(m, t): continue
    t0 = time.time()
    try: v, model = getattr(m, t)(); out[t] = dict(value=float(v), model=model, seconds=round(time.time() - t0, 3))
    except Exception as e: out[t] = dict(error=f"{type(e).__name__}: {str(e)[:200]}", seconds=round(time.time() - t0, 3))
    print(f"{name:12} {t:13}", out[t].get("value", out[t].get("error")), out[t].get("model", ""), flush=True)
d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "raw"); os.makedirs(d, exist_ok=True); json.dump(out, open(os.path.join(d, name + ".json"), "w"), indent=1)
