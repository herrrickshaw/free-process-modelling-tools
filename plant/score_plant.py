"""Compare each plant result with the paper's Aspen HYSYS values. Prints a Markdown table."""
import csv, json, os
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, "..", "results"); K = ("crude_kmol_h", "power_kW", "rvp_psia")
num = lambda f: [[float(v) for v in r] for r in csv.reader(open(os.path.join(H, "data", f)))]
def load():
    hy = num("HYSYS_result.csv"); pub = [r[:3] for r in num("DWSIM_result.csv")]
    pub = [None if min(r) < 0 or (i and r == pub[i - 1]) else r for i, r in enumerate(pub)]            # -9999 = unsolved; a copy of the row before = stale solver state
    rer = [r[1:4] if r[0] else None for r in json.load(open(os.path.join(H, "data", "dwsim_10.2.16_rerun.json")))]
    def mine(f):
        p = os.path.join(R, f); o = [None] * 100; n = 0
        if not os.path.exists(p): return None, 0
        for r in csv.DictReader(open(p)): n += 1; o[int(r["case"])] = [float(r[k]) for k in K] if r["converged"] == "True" else None
        return o, n
    return hy, [("NeqSim 3.32.0 flashes", *mine("plant_neqsim.csv")), ("thermo 0.6.1 flashes", *mine("plant_thermo.csv")), ("DWSIM 10.2.16 (recorded rerun)", rer, 100), ("DWSIM 6.7/7 (published)", pub, 100)]
def stats(o, hy):
    ix = [i for i in range(100) if o[i]]; e = [[abs(o[i][j] / hy[i][j] - 1) * 100 for i in ix] for j in range(3)]; return len(ix), [(sum(x) / len(x), max(x)) for x in e]
def md():
    hy, sets = load(); out = ["| Source | Usable cases | Oil flow: mean (max) | Power: mean (max) | Vapour pressure: mean (max) |", "|---|---|---|---|---|"]
    for n, o, k in sets:
        if o and k: c, s = stats(o, hy); out.append(f"| {n} | {c} of {k} run | " + " | ".join(f"{a:.2f}% ({b:.2f}%)" for a, b in s) + " |")
    return "\n".join(out)
if __name__ == "__main__": print(md())
