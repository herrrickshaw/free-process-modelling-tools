"""iapws: IAPWS-95 water only."""
from iapws import IAPWS95
w = lambda T, P: IAPWS95(T=T, P=P)
def water_heat(): return w(353.15, .101325).h - w(298.15, .101325).h, "IAPWS-95"
def water_boil(): return w(383.15, .101325).h - w(298.15, .101325).h, "IAPWS-95"
def water_pump(): a = w(298.15, .101325); return 10 * (IAPWS95(P=.5, s=a.s).h - a.h) / .75, "IAPWS-95"
