"""Cantera: built-in pure-fluid water and methane, and GRI-Mech 3.0 thermochemistry for equilibrium."""
import cantera as ct
def dh(T2): f = ct.Water(); f.TP = 298.15, 101325; a = f.h; f.TP = T2, 101325; return (f.h - a) / 1000, "built-in water (Reynolds)"
def water_heat(): return dh(353.15)
def water_boil(): return dh(383.15)
def machine(f, T, p1, p2, m): f.TP = T, p1; a = f.h; f.SP = f.s, p2; return m * (f.h - a) / .75 / 1000
def water_pump(): return machine(ct.Water(), 298.15, 101325, 5e5, 10), "built-in water (Reynolds)"
def ch4_density(): f = ct.Methane(); f.TP = 250, 60e5; return f.density, "built-in methane (Reynolds)"
def ch4_compress(): return machine(ct.Methane(), 298.15, 1e5, 5e5, 1), "built-in methane (Reynolds)"
def ch4_valve(): f = ct.Methane(); f.TP = 298.15, 50e5; f.HP = f.h, 20e5; return f.T - 273.15, "built-in methane (Reynolds)"
def wgs_eq():
    g = ct.Solution(thermo="ideal-gas", species=[s for s in ct.Species.list_from_file("gri30.yaml") if s.name in ("CO", "H2O", "CO2", "H2")])
    g.TPX = 800, 1e5, "CO:1,H2O:1"; g.equilibrate("TP"); return 1 - g["CO"].X[0] / .5, "ideal gas, GRI-Mech 3.0"
