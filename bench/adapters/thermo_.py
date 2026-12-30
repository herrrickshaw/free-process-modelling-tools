"""thermo, fluids and ht (ChEDL). Property and correlation libraries: the unit operations are one-line balances on their results."""
import math
from thermo import ChemicalConstantsPackage, CEOSGas, CEOSLiquid, PRMIX, FlashPureVLS, FlashVL, IAPWS95Liquid, IAPWS95Gas, iapws_correlations
from thermo.phases import IAPWS95
wc, _ = ChemicalConstantsPackage.from_IDs(["water"])
W = FlashPureVLS(wc, iapws_correlations, gas=IAPWS95Gas(T=300, P=1e5, zs=[1]), liquids=[IAPWS95Liquid(T=300, P=1e5, zs=[1])], solids=[])
def pr(ids, cls=FlashVL):
    c, p = ChemicalConstantsPackage.from_IDs(ids); k = dict(Tcs=c.Tcs, Pcs=c.Pcs, omegas=c.omegas); g, l = (q(PRMIX, k, HeatCapacityGases=p.HeatCapacityGases) for q in (CEOSGas, CEOSLiquid))
    return cls(c, p, gas=g, liquids=[l], solids=[]) if cls is FlashPureVLS else cls(c, p, gas=g, liquid=l)
def hw(T, P): return W.flash(T=T, P=P).H_mass() / 1000
def water_heat(): return hw(353.15, 101325) - hw(298.15, 101325), "IAPWS-95"
def water_boil(): return hw(383.15, 101325) - hw(298.15, 101325), "IAPWS-95"
def water_pump(): a = W.flash(T=298.15, P=101325); b = W.flash(S=a.S(), P=5e5); return 10 * (b.H_mass() - a.H_mass()) / .75 / 1000, "IAPWS-95"
def ch4_density(): return pr(["methane"], FlashPureVLS).flash(T=250, P=60e5).rho_mass(), "Peng-Robinson"
def ch4_compress(): f = pr(["methane"], FlashPureVLS); a = f.flash(T=298.15, P=1e5); return (f.flash(S=a.S(), P=5e5).H_mass() - a.H_mass()) / .75 / 1000, "Peng-Robinson"
def ch4_valve(): f = pr(["methane"], FlashPureVLS); a = f.flash(T=298.15, P=50e5); return f.flash(H=a.H(), P=20e5).T - 273.15, "Peng-Robinson"
def c567_flash(): return pr(["pentane", "hexane", "heptane"]).flash(T=342.15, P=101300, zs=[.25, .45, .3]).VF, "Peng-Robinson"
def hx_ua():
    from ht import effectiveness_NTU_method
    T1, T2 = 360.0, 320.0
    for _ in range(50):                                                     # mean heat capacities from the enthalpies, then ht's NTU method
        c1 = (hw(400, 3.04e5) - hw(T1, 3.04e5)) / (400 - T1); c2 = (hw(T2, 101325) - hw(300, 101325)) / (T2 - 300)
        r = effectiveness_NTU_method(mh=1, mc=2, Cph=c1 * 1000, Cpc=c2 * 1000, UA=2500, Thi=400, Tci=300, subtype="counterflow"); T1, T2 = r["Tho"], r["Tco"]
    return r["Q"] / 1000, "IAPWS-95 with ht effectiveness-NTU"
def wgs_eq():
    from scipy.optimize import brentq
    from thermo import HeatCapacityGas
    from chemicals import Hfg, S0g
    cas = dict(CO="630-08-0", H2O="7732-18-5", CO2="124-38-9", H2="1333-74-0"); nu = dict(CO=-1, H2O=-1, CO2=1, H2=1); T = 800.0; dH = dS = 0.0
    for k, n in nu.items():
        cp = HeatCapacityGas(CASRN=cas[k], MW=1.0); dH += n * (Hfg(cas[k]) + cp.T_dependent_property_integral(298.15, T)); dS += n * (S0g(cas[k]) + cp.T_dependent_property_integral_over_T(298.15, T))
    K = math.exp(-(dH - T * dS) / 8.314462618 / T); return brentq(lambda x: x * x - K * (1 - x) ** 2, 1e-9, 1 - 1e-9), "ideal gas, chemicals formation data"
def pipe_dp():
    from fluids import friction_factor, Reynolds
    rho, mu = W.flash(T=293.15, P=20e5).rho_mass(), 1.0016e-3; v = 10 / rho / (math.pi * .01 / 4); f = friction_factor(Re=Reynolds(V=v, D=.1, rho=rho, mu=mu), eD=5e-4); return f * 1000 / .1 * rho * v * v / 2 / 1000, "fluids friction_factor"
