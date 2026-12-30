"""CoolProp: reference equations of state called through its high-level interface."""
from CoolProp.CoolProp import PropsSI as P
def dh(f, T1, p1, T2, p2): return (P("H", "T", T2, "P", p2, f) - P("H", "T", T1, "P", p1, f)) / 1000
def machine(f, T, p1, p2, m, eta):
    h, s = P("H", "T", T, "P", p1, f), P("S", "T", T, "P", p1, f); return m * (P("H", "S", s, "P", p2, f) - h) / eta / 1000
def water_heat(): return dh("Water", 298.15, 101325, 353.15, 101325), "IAPWS-95"
def water_boil(): return dh("Water", 298.15, 101325, 383.15, 101325), "IAPWS-95"
def water_pump(): return machine("Water", 298.15, 101325, 5e5, 10, .75), "IAPWS-95"
def ch4_density(): return P("D", "T", 250, "P", 60e5, "Methane"), "Setzmann-Wagner"
def ch4_compress(): return machine("Methane", 298.15, 1e5, 5e5, 1, .75), "Setzmann-Wagner"
def ch4_valve(): return P("T", "H", P("H", "T", 298.15, "P", 50e5, "Methane"), "P", 20e5, "Methane") - 273.15, "Setzmann-Wagner"
def c567_flash():
    import CoolProp.CoolProp as CP
    a = CP.AbstractState("PR", "n-Pentane&n-Hexane&n-Heptane"); a.set_mole_fractions([.25, .45, .30]); a.update(CP.PT_INPUTS, 101300, 342.15); return a.Q(), "Peng-Robinson"
