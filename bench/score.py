"""Score results/raw/*.json against tasks.py. Writes results/benchmark.csv and the tables between markers in README.md."""
import json, csv, os, glob, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tasks import TASKS, SELF
LABEL = {"neqsim_": "NeqSim", "dwsim_recorded": "DWSIM (recorded)", "idaes_": "IDAES", "openmodelica_": "OpenModelica + OMChemSim", "biosteam_": "BioSTEAM", "tespy_": "TESPy", "thermo_": "thermo + fluids + ht", "cantera_": "Cantera", "coolprop": "CoolProp", "iapws_": "iapws", "feos_": "FeOs", "teqp_": "teqp", "pandapipes_": "pandapipes"}
def judge(t, v): d = TASKS[t]; e = v - d["ref"]; return (e, abs(e) <= d["tol"]) if d.get("abs") else (e / d["ref"] * 100, abs(e / d["ref"]) <= d["tol"])
def table():
    raw = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(R, "results", "raw", "*.json"))}; rows = []
    for k in LABEL:
        for t in TASKS:
            x = raw.get(k, {}).get(t)
            if x is None: continue
            if "value" not in x: rows.append([LABEL[k], t, TASKS[t]["ref"], "", TASKS[t]["unit"], "", "", "failed", x["error"]]); continue
            e, ok = judge(t, x["value"]); rows.append([LABEL[k], t, TASKS[t]["ref"], f"{x['value']:.6g}", TASKS[t]["unit"], f"{e:.3g}", "C" if TASKS[t].get("abs") else "%", "same equation as reference" if (k, t) in SELF else "within" if ok else "outside", x["model"]])
    return rows
def md(rows):
    c = {(r[0], r[1]): r for r in rows}; tools = [LABEL[k] for k in LABEL if any(r[0] == LABEL[k] for r in rows)]
    def cell(a, t):
        r = c.get((a, t))
        if not r: return "–"
        if r[7] == "failed": return "failed"
        s = f"{float(r[5]):+.2f}" + (" °C" if r[6] == "C" else "%"); return f"({s})" if r[7].startswith("same") else s if r[7] == "within" else f"**{s}**"
    h = "| Tool | " + " | ".join(f"`{t}`" for t in TASKS) + " |\n|" + "---|" * (len(TASKS) + 1) + "\n"
    return h + "\n".join(f"| {a} | " + " | ".join(cell(a, t) for t in TASKS) + " |" for a in tools)
def put(txt, tag, body): a, b = f"<!-- {tag} -->", f"<!-- /{tag} -->"; i, j = txt.index(a) + len(a), txt.index(b); return txt[:i] + "\n" + body + "\n" + txt[j:]
if __name__ == "__main__":
    rows = table(); w = csv.writer(open(os.path.join(R, "results", "benchmark.csv"), "w", newline=""), lineterminator="\n"); w.writerow("tool,task,reference,value,unit,difference,difference_unit,verdict,model".split(",")); w.writerows(rows)
    print(md(rows)); p = os.path.join(R, "README.md")
    if os.path.exists(p):
        s = put(open(p).read(), "BENCH", md(rows)); s = put(s, "TASKS", "| Task | What | Reference | Limit |\n|---|---|---|---|\n" + "\n".join(f"| `{t}` | {d['what']} | {d['ref']:.6g} {d['unit'].replace('C','°C') if d['unit']=='C' else d['unit']}, {d['src']} | {'±%g °C' % d['tol'] if d.get('abs') else '±%g%%' % (d['tol']*100)} |" for t, d in TASKS.items())); sys.path.insert(0, os.path.join(R, "plant")); import score_plant; s = put(s, "PLANT", score_plant.md()); sys.path.insert(0, os.path.join(R, "column")); import score_column; s = put(s, "COLUMN", score_column.md()); open(p, "w").write(s)
