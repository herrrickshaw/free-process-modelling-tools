"""BioSTEAM with thermosteam: its default (ideal enthalpy, activity-coefficient) property package and its own units."""
import biosteam as bst
def setup(ids): bst.settings.set_thermo(ids, cache=False); bst.main_flowsheet.clear()
def heat(T2):
    setup(["Water"]); s = bst.Stream("a", Water=3600, units="kg/hr", T=298.15, P=101325); h = bst.HXutility("H", ins=s, T=T2, rigorous=True); h.simulate(); return (h.outs[0].H - s.H) / 3600, "default package"
def water_heat(): return heat(353.15)
def water_boil(): return heat(383.15)
# water_pump is not scored: BioSTEAM's Pump picks its own efficiency from a cost correlation, so 75% cannot be set.
def ch4_compress():
    setup(["CH4"]); s = bst.Stream("a", CH4=3600, units="kg/hr", T=298.15, P=1e5, phase="g"); c = bst.units.IsentropicCompressor("K", ins=s, P=5e5, eta=.75); c.simulate(); return (c.outs[0].H - s.H) / 3600, "default package (ideal gas)"
def ch4_density(): setup(["CH4"]); s = bst.Stream("a", CH4=1, T=250, P=60e5, phase="g"); return s.rho, "default package"
def ch4_valve():
    setup(["CH4"]); s = bst.Stream("a", CH4=3600, units="kg/hr", T=298.15, P=50e5, phase="g"); v = bst.IsenthalpicValve("V", ins=s, P=20e5); v.simulate(); return v.outs[0].T - 273.15, "default package (ideal enthalpy)"
def c567_flash():
    setup(["Pentane", "Hexane", "Heptane"]); s = bst.Stream("a", Pentane=.25, Hexane=.45, Heptane=.3); f = bst.Flash("F", ins=s, T=342.15, P=101300); f.simulate(); return f.outs[0].F_mol, "default package (Dortmund UNIFAC)"
