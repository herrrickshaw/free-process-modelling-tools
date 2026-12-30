"""Flash backends for plant.py. Each has tp(z,T,P), ph(z,h,P,T0), ps(z,s,P,T0) and returns T,P,h,s,vf,x,y and phase h,s,molar volumes (SI, per mole)."""
from plant import FLUID
C = FLUID["compounds"]


class NeqSim:
    NAMES = {"Carbon dioxide": "CO2", "Methane": "methane", "Ethane": "ethane", "Propane": "propane", "Isobutane": "i-butane", "N-butane": "n-butane",
             "Isopentane": "i-pentane", "N-pentane": "n-pentane", "N-hexane": "n-hexane"}
    def __init__(self):
        from neqsim import jneqsim as J
        self.O = J.thermodynamicoperations.ThermodynamicOperations; f = J.thermo.system.SystemPrEos(300.0, 10.0)
        for i, c in enumerate(C):
            if c["pseudo"]: f.addTBPfraction(f"P{i}", c["z"], c["MW"] / 1000, c["SG"])
            else: f.addComponent(self.NAMES[c["name"]], c["z"])
        order = [str(x) for x in f.getComponentNames()]; self.ix = [next(k for k, n in enumerate(order) if n == (f"P{i}_PC" if c["pseudo"] else self.NAMES[c["name"]])) for i, c in enumerate(C)]
        for ph in range(f.getMaxNumberOfPhases()):
            for i, c in enumerate(C):
                p = f.getPhase(ph)
                if p is None: continue
                k = p.getComponent(self.ix[i]); k.setTC(c["Tc_K"]); k.setPC(c["Pc_Pa"] / 1e5); k.setAcentricFactor(c["omega"])
        f.setMixingRule("classic"); nm = {c["name"]: self.ix[i] for i, c in enumerate(C)}; n = len(C)
        K = {(nm[a], nm[b]): v for a, b, v in FLUID["kij"]}
        for i in range(n):
            for j in range(i + 1, n): f.setBinaryInteractionParameter(i, j, float(K.get((i, j), K.get((j, i), 0.0))))
        f.useVolumeCorrection(False); f.setMultiPhaseCheck(False); self.base = f; self.n = n
    def _sys(self, z, T, P):
        f = self.base.clone(); a = [0.0] * self.n
        for i, k in enumerate(self.ix): a[k] = float(max(z[i], 1e-30))
        f.setMolarComposition(a); f.setTemperature(float(T)); f.setPressure(P / 1e5); return f
    def _out(self, f):
        f.init(3); nt = f.getTotalNumberOfMoles(); g = f.hasPhaseType("gas"); l = f.getNumberOfPhases() > (1 if g else 0)
        o = dict(T=f.getTemperature(), P=f.getPressure() * 1e5, h=f.getEnthalpy() / nt, s=f.getEntropy() / nt); G = f.getPhase("gas") if g else None
        L = next((f.getPhase(i) for i in range(f.getNumberOfPhases()) if str(f.getPhase(i).getType()) != "GAS"), None)
        o["vf"] = 0.0 if G is None else (1.0 if L is None else float(G.getBeta())); q = G or L
        for t, p in (("v", G or L), ("l", L or G)):
            m = p.getNumberOfMolesInPhase(); o["h" + t], o["s" + t], o["v" + t] = p.getEnthalpy() / m, p.getEntropy() / m, p.getMolarVolume() * 1e-5
            o["y" if t == "v" else "x"] = [float(p.getComponent(k).getx()) for k in self.ix]
        return {k: (v if isinstance(v, list) else float(v)) for k, v in o.items()}
    def tp(self, z, T, P): f = self._sys(z, T, P); self.O(f).TPflash(); return self._out(f)
    def ph(self, z, h, P, T0): f = self._sys(z, T0, P); self.O(f).TPflash(); f.init(3); self.O(f).PHflash(float(h * f.getTotalNumberOfMoles()), 0); return self._out(f)
    def ps(self, z, s, P, T0): f = self._sys(z, T0, P); self.O(f).TPflash(); f.init(3); self.O(f).PSflash(float(s * f.getTotalNumberOfMoles())); return self._out(f)


class Thermo:
    CAS = {"Carbon dioxide": "124-38-9", "Methane": "74-82-8", "Ethane": "74-84-0", "Propane": "74-98-6", "Isobutane": "75-28-5", "N-butane": "106-97-8",
           "Isopentane": "78-78-4", "N-pentane": "109-66-0", "N-hexane": "110-54-3"}
    def __init__(self):
        from thermo import CEOSGas, CEOSLiquid, PRMIX, FlashVL, ChemicalConstantsPackage, PropertyCorrelationsPackage, HeatCapacityGas
        n = len(C); nm = {c["name"]: i for i, c in enumerate(C)}; k = [[0.0] * n for _ in range(n)]
        for a, b, v in FLUID["kij"]: k[nm[a]][nm[b]] = k[nm[b]][nm[a]] = v
        cp = [HeatCapacityGas(CASRN="" if c["pseudo"] else self.CAS[c["name"]], MW=c["MW"], similarity_variable=(3 * c["MW"] / 14.027) / c["MW"]) for c in C]   # pseudo: CH2 ratio
        cc = ChemicalConstantsPackage(MWs=[c["MW"] for c in C], Tcs=[c["Tc_K"] for c in C], Pcs=[c["Pc_Pa"] for c in C], omegas=[c["omega"] for c in C], Tbs=[c["Tb_K"] or 194.7 for c in C],
                                      Vcs=[c["Vc_m3_kmol"] / 1000 for c in C], names=[c["name"] for c in C], CASs=[c["name"] for c in C])
        pr = PropertyCorrelationsPackage(cc, HeatCapacityGases=cp, skip_missing=True); kw = dict(Tcs=cc.Tcs, Pcs=cc.Pcs, omegas=cc.omegas, kijs=k)
        self.f = FlashVL(cc, pr, liquid=CEOSLiquid(PRMIX, kw, HeatCapacityGases=cp), gas=CEOSGas(PRMIX, kw, HeatCapacityGases=cp))
    def _out(self, r):
        g, l = r.gas, (r.liquids[0] if r.liquids else None); o = dict(T=r.T, P=r.P, h=r.H(), s=r.S(), vf=float(r.VF or 0.0) if g is not None and l is not None else (1.0 if g is not None else 0.0))
        for t, p in (("v", g if g is not None else l), ("l", l if l is not None else g)): o["h" + t], o["s" + t], o["v" + t] = p.H(), p.S(), p.V(); o["y" if t == "v" else "x"] = list(p.zs)
        return o
    def tp(self, z, T, P):
        """Mole fractions are floored at 1e-10: with traces near 1e-18 (heavy ends in a scrubbed gas) thermo 0.6.1 raises OscillationError."""
        z = [max(a, 1e-10) for a in z]; t = sum(z); return self._out(self.f.flash(T=T, P=P, zs=[a / t for a in z]))
    def _spec(self, z, key, val, P, T0):
        """thermo 0.6.1's own PH flash raised UnboundLocalError on these fluids, so T is solved by a secant on TP flashes (dh/dT, ds/dT > 0)."""
        Ta, a = T0, self.tp(z, T0, P); Tb = T0 + 2.0; b = self.tp(z, Tb, P); scale = 8.0 if key == "h" else 0.03
        for _ in range(40):
            if abs(b[key] - val) < 1e-5 * scale: return b
            Tn = Tb + max(-60.0, min(60.0, (val - b[key]) * (Tb - Ta) / (b[key] - a[key]))); Ta, a = Tb, b; Tb = Tn; b = self.tp(z, Tb, P)
        raise RuntimeError(f"{key} flash did not converge")
    def ph(self, z, h, P, T0): return self._spec(z, "h", h, P, T0)
    def ps(self, z, s, P, T0): return self._spec(z, "s", s, P, T0)
