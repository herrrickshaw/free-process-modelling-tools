"""NeqSim: its own process equipment. Water uses its IF97 fluid, hydrocarbons Peng-Robinson."""
from neqsim import jneqsim as J
S, E = J.thermo.system, J.process.equipment
def st(cls, comp, T, P, m, mr="classic"):
    f = cls(float(T), float(P)); [f.addComponent(k, float(v)) for k, v in comp.items()]
    if mr is not None: f.setMixingRule(mr)
    s = E.stream.Stream("s", f); s.setFlowRate(float(m), "kg/sec"); s.setTemperature(float(T), "K"); s.setPressure(float(P), "bara"); s.run(); return s
def W(T, P, m): return st(S.SystemWaterIF97, {"water": 1}, T, P, m, None)
def heat(T2): h = E.heatexchanger.Heater("h", W(298.15, 1.01325, 1)); h.setOutTemperature(T2); h.run(); return h.getDuty() / 1000, "IAPWS-IF97"
def water_heat(): return heat(353.15)
def water_boil(): return heat(383.15)
def water_pump(): p = E.pump.Pump("p", W(298.15, 1.01325, 10)); p.setOutletPressure(5.0); p.setIsentropicEfficiency(.75); p.run(); return p.getPower() / 1000, "IAPWS-IF97"
def ch4_density(): s = st(S.SystemPrEos, {"methane": 1}, 250, 60, 1); s.getFluid().initProperties(); return s.getFluid().getDensity("kg/m3"), "Peng-Robinson"
def ch4_compress(): c = E.compressor.Compressor("c", st(S.SystemPrEos, {"methane": 1}, 298.15, 1, 1)); c.setOutletPressure(5.0); c.setIsentropicEfficiency(.75); c.run(); return c.getPower() / 1000, "Peng-Robinson"
def ch4_valve(): v = E.valve.ThrottlingValve("v", st(S.SystemPrEos, {"methane": 1}, 298.15, 50, 1)); v.setOutletPressure(20.0); v.run(); return v.getOutletStream().getTemperature("C"), "Peng-Robinson"
def hx_ua():
    e = E.heatexchanger.HeatExchanger("x", W(400, 3.04, 1), W(300, 1.01325, 2)); e.setUAvalue(2500.0); e.setFlowArrangement("concentric tube counterflow"); e.run(); return abs(e.getDuty()) / 1000, "IAPWS-IF97"
def c567_flash():
    f = st(S.SystemPrEos, {"n-pentane": .25, "n-hexane": .45, "n-heptane": .3}, 342.15, 1.013, 1).getFluid(); return f.getPhase("gas").getBeta(), "Peng-Robinson"
def wgs_eq():
    s = st(S.SystemSrkEos, {"CO": .5, "hydrogen": 1e-8, "water": .5, "CO2": 1e-8}, 800, 1, 1); r = E.reactor.GibbsReactor("g", s); r.setUseAllDatabaseSpecies(False); r.setEnergyMode("isothermal")
    r.setMaxIterations(20000); r.setDampingComposition(.01); r.setConvergenceTolerance(1e-6); r.run(); f = r.getOutletStream().getFluid(); return 1 - f.getComponent("CO").getz() / .5, "SRK, Gibbs reactor"
def pipe_dp():
    p = E.pipeline.PipeBeggsAndBrills("p", st(S.SystemSrkEos, {"water": 1}, 293.15, 20, 10)); p.setLength(1000.0); p.setDiameter(.1); p.setPipeWallRoughness(5e-5); p.setAngle(0.0); p.setElevation(0.0); p.run()
    return (20 - p.getOutletStream().getPressure("bara")) * 100, "Beggs-Brill; SRK water density"
