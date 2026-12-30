"""TESPy: network of its own components on CoolProp fluids."""
from tespy.networks import Network
from tespy.components import Source, Sink, SimpleHeatExchanger, Pump, Compressor, Valve, HeatExchanger, Pipe
from tespy.connections import Connection
def line(comp, inlet, outlet):
    n = Network(iterinfo=False); n.units.set_defaults(temperature="kelvin", pressure="pascal", enthalpy="J/kg", mass_flow="kg/s"); a, b = Source("a"), Sink("b")
    c1, c2 = Connection(a, "out1", comp, "in1"), Connection(comp, "out1", b, "in1"); n.add_conns(c1, c2); c1.set_attr(**inlet); c2.set_attr(**outlet); n.solve("design"); assert n.converged; return c1, c2
def flow(c): return lambda: None
def _dh(c1, c2): return c1.m.val_SI * (c2.h.val_SI - c1.h.val_SI) / 1000
def heat(T2): return _dh(*line(SimpleHeatExchanger("h"), dict(fluid={"water": 1}, m=1, T=298.15, p=101325), dict(T=T2, p=101325))), "CoolProp water"
def water_heat(): return heat(353.15)
def water_boil(): return heat(383.15)
def water_pump(): p = Pump("p"); p.set_attr(eta_s=.75); return _dh(*line(p, dict(fluid={"water": 1}, m=10, T=298.15, p=101325), dict(p=5e5))), "CoolProp water"
def ch4_compress(): p = Compressor("p"); p.set_attr(eta_s=.75); return _dh(*line(p, dict(fluid={"methane": 1}, m=1, T=298.15, p=1e5), dict(p=5e5))), "CoolProp methane"
def ch4_valve(): return line(Valve("v"), dict(fluid={"methane": 1}, m=1, T=298.15, p=50e5), dict(p=20e5))[1].T.val_SI - 273.15, "CoolProp methane"
def hx_ua():
    n = Network(iterinfo=False); n.units.set_defaults(temperature="kelvin", pressure="pascal", enthalpy="J/kg", mass_flow="kg/s"); x = HeatExchanger("x")
    h1, h2 = Connection(Source("h"), "out1", x, "in1"), Connection(x, "out1", Sink("ho"), "in1"); c1, c2 = Connection(Source("c"), "out1", x, "in2"), Connection(x, "out2", Sink("co"), "in1"); n.add_conns(h1, h2, c1, c2)
    h1.set_attr(fluid={"water": 1}, m=1, T=400, p=3.04e5); c1.set_attr(fluid={"water": 1}, m=2, T=300, p=101325); h2.set_attr(p=2.94e5, T=360); c2.set_attr(p=96325); n.solve("design"); h2.set_attr(T=None); x.set_attr(UA=2500); n.solve("design"); assert n.converged
    return -_dh(h1, h2), "CoolProp water"
def pipe_dp():
    p = Pipe("p"); p.set_attr(L=1000, D=.1, ks=5e-5, Q=0); a, b = line(p, dict(fluid={"water": 1}, m=10, T=293.15, p=20e5), {}); return (a.p.val_SI - b.p.val_SI) / 1000, "Darcy, CoolProp water"
