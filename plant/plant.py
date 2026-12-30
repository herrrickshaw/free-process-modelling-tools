"""Oil and gas separation plant of Andreasen (2022, doi 10.3311/PPch.19678), one flowsheet on interchangeable thermodynamics.

Only the flashes come from the tool under test. The unit operations and the recycle loop are the same plain Python for every backend, so a
difference between backends is a difference in thermodynamics, not in flowsheeting. Peng-Robinson, with the paper's critical constants and kij.
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
FLUID = json.load(open(os.path.join(HERE, "fluid.json")))
MWS = [c["MW"] for c in FLUID["compounds"]]
ETA = 0.75                                                                  # adiabatic efficiency of every machine (paper, section 2.1)


class Stream:
    """Component flows (mol/s) with a flashed state: T (K), P (Pa), h (J/mol), s (J/mol/K)."""
    def __init__(self, n, st): self.n, self.st, self.F = n, st, sum(n)
    @property
    def H(self): return self.F * self.st["h"]


class Plant:
    def __init__(self, backend): self.b = backend
    def mix_n(self, ss): return [sum(x) for x in zip(*(s.n for s in ss))]
    def tp(self, n, T, P): F = sum(n); return Stream(n, self.b.tp([x / F for x in n], T, P))
    def ph(self, n, H, P, T0): F = sum(n); return Stream(n, self.b.ph([x / F for x in n], H / F, P, T0))
    def mixer(self, ss):
        ss = [s for s in ss if s is not None and s.F > 1e-9]
        return self.ph(self.mix_n(ss), sum(s.H for s in ss), min(s.st["P"] for s in ss), max(ss, key=lambda s: s.F).st["T"])
    def sep(self, s):
        v, x, y = s.st["vf"], s.st["x"], s.st["y"]; T, P = s.st["T"], s.st["P"]
        gas = Stream([s.F * v * a for a in y], dict(T=T, P=P, h=s.st["hv"], s=s.st["sv"])) if v > 1e-12 else None
        liq = Stream([s.F * (1 - v) * a for a in x], dict(T=T, P=P, h=s.st["hl"], s=s.st["sl"])) if v < 1 - 1e-12 else None
        return gas, liq
    def tset(self, s, T, dP): return self.tp(s.n, T, s.st["P"] - dP)
    def valve(self, s, P): return self.ph(s.n, s.H, P, s.st["T"])
    def machine(self, s, P):
        if s is None: return None, 0.0
        F = s.F; z = [x / F for x in s.n]; iso = self.b.ps(z, s.st["s"], P, s.st["T"])
        h2 = s.st["h"] + (iso["h"] - s.st["h"]) / ETA; o = self.ph(s.n, h2 * F, P, iso["T"]); return o, (o.H - s.H) / 1000.0

    def run(self, x, tol=1e-7, maxit=200):
        """x: the ten factors of scaled_testplan.csv (C, barg). Returns export liquid (kmol/h), power (kW), RVP (psia as in the paper) and diagnostics."""
        C = 273.15; bar = lambda g: (1.013 + g) * 1e5
        T1, P1, P2, T3, P3, Ts1, Ts2, Ts3, Pb, Tr = x[0] + C, bar(x[1]), bar(x[2]), x[3] + C, bar(x[4]), x[5] + C, x[6] + C, x[7] + C, bar(x[8]), x[9] + C
        F = FLUID["feed"]["molar_flow_mol_s"]; z = [c["z"] for c in FLUID["compounds"]]; t = sum(z); feed = self.tp([F * a / t for a in z], FLUID["feed"]["T_K"], P1)
        g1, l1 = self.sep(self.tset(feed, T1, 0.5e5)); v1 = self.valve(l1, P2 + 0.5e5)
        tear = {k: None for k in ("s27", "s45", "s32", "s41", "s49", "s48")}; hist = []
        for it in range(1, maxit + 1):
            m2 = self.mixer([v1, tear["s27"], tear["s45"]]); h2 = self.valve(m2, m2.st["P"] - 0.5e5)            # 20-HA-02 at zero duty, 0.5 bar drop
            g2, l2 = self.sep(h2); v2 = self.valve(l2, P3 + 0.5e5)
            g3, l3 = self.sep(self.tset(self.mixer([v2, tear["s32"], tear["s41"]]), T3, 0.5e5))
            sc3g, sc3l = self.sep(self.tset(g3, Ts3, 0.3e5)); s41, w5 = self.machine(sc3l, v2.st["P"]); s40, w3 = self.machine(sc3g, g2.st["P"])
            sc2g, sc2l = self.sep(self.tset(self.mixer([g2, s40]), Ts2, 1e5)); s33, w2 = self.machine(sc2g, g1.st["P"])
            sc1g, sc1l = self.sep(self.tset(self.mixer([g1, s33, tear["s49"]]), Ts1, 1e5)); s42, w1 = self.machine(sc1g, sc1g.st["P"] + Pb - P1 + 1.5e5)
            dg, dl = self.sep(self.tset(s42, 303.15, 1e5))
            cold = tear["s48"] or dg; Q = self.tset(cold, 302.15, 0.5e5).H - cold.H if tear["s48"] else 0.0                 # 25-HA-01: dry gas leaves at 29 C
            s52 = self.ph(dg.n, dg.H - Q, dg.st["P"] - 0.5e5, 290.0); ltg, ltl = self.sep(self.tset(s52, Tr, 0.5e5))
            new = dict(s27=sc1l, s45=dl, s32=sc2l, s41=s41, s49=ltl, s48=ltg)
            err = max(sum(abs(a - b) for a, b in zip(s.n if s else [0] * len(z), tear[k].n if tear[k] else [0] * len(z))) for k, s in new.items()) / F
            tear = new; hist.append(err)
            if err < tol: break
        exp = self.tset(ltg, 302.15, 0.5e5); _, w4 = self.machine(exp, 189.6e5)
        oil = self.tset(l3, 321.65, 0.0); _, wp = self.machine(oil, bar(60))
        nin, nout = feed.n, [a + b for a, b in zip(l3.n, ltg.n)]
        return dict(crude_kmol_h=l3.F * 3.6, power_kW=w1 + w2 + w3 + w4 + wp, rvp_psia=self.rvp(oil) / 1e5 * 14.5, converged=err < tol, iterations=it,
                    balance_rel=max(abs(a - b) for a, b in zip(nin, nout)) / F, gas_kmol_h=ltg.F * 3.6, gas_MW=sum(a * m for a, m in zip(ltg.n, MWS)) / ltg.F,
                    oil_MW=sum(a * m for a, m in zip(l3.n, MWS)) / l3.F, powers=dict(HP=w1, MP=w2, LP=w3, export=w4, pump=wp))

    def rvp(self, s, T=310.95, ratio=4.0):
        """Pressure at 37.8 C where vapour volume is four times liquid volume (the paper's script)."""
        z = [a / s.F for a in s.n]; lo, hi = 0.05e5, 8e5
        for _ in range(60):
            P = (lo * hi) ** 0.5; q = self.b.tp(z, T, P); r = q["vf"] * q["vv"] / max((1 - q["vf"]) * q["vl"], 1e-30) if q["vf"] < 1 else 1e9
            if r > ratio: lo = P
            else: hi = P
            if hi / lo - 1 < 1e-7: break
        return (lo * hi) ** 0.5
