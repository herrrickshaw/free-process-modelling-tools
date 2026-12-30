"""IDAES: equation-oriented unit models on its Helmholtz water, and its generic cubic framework for hydrocarbons. Solver: IPOPT from `idaes get-extensions`."""
import logging; logging.disable(logging.CRITICAL)
import idaes
from pyomo.environ import ConcreteModel, SolverFactory, value, units as u, check_optimal_termination
from idaes.core import FlowsheetBlock, LiquidPhase, VaporPhase, Component
from idaes.models.properties import iapws95
from idaes.models.unit_models import Heater, Pump, HeatExchanger, Compressor, Valve, Flash
from idaes.models.unit_models.heat_exchanger import delta_temperature_lmtd_callback, HeatExchangerFlowPattern
from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock
from idaes.models.properties.modular_properties.state_definitions import FTPx
from idaes.models.properties.modular_properties.eos.ceos import Cubic, CubicType
from idaes.models.properties.modular_properties.phase_equil import SmoothVLE
from idaes.models.properties.modular_properties.phase_equil.bubble_dew import LogBubbleDew
from idaes.models.properties.modular_properties.phase_equil.forms import log_fugacity
from idaes.models.properties.modular_properties.pure import RPP4, NIST
S = SolverFactory("ipopt"); S.options = {"tol": 1e-8, "max_iter": 300}
def ok(m): assert check_optimal_termination(S.solve(m))
def fs(water=True):
    m = ConcreteModel(); m.fs = FlowsheetBlock(dynamic=False)
    if water: m.fs.p = iapws95.Iapws95ParameterBlock()
    return m
hw = lambda T, P: value(iapws95.htpx(T=T * u.K, P=P * u.Pa)); MW = 0.01801526800
def feed(b, m, T, P): b.flow_mol[0].fix(m / MW); b.enth_mol[0].fix(hw(T, P)); b.pressure[0].fix(P)
def heat(T2):
    m = fs(); m.fs.u = Heater(property_package=m.fs.p); feed(m.fs.u.inlet, 1, 298.15, 101325); m.fs.u.outlet.enth_mol[0].fix(hw(T2, 101325)); m.fs.u.initialize(); ok(m); return value(m.fs.u.heat_duty[0]) / 1000, "IAPWS-95"
def water_heat(): return heat(353.15)
def water_boil(): return heat(383.15)
def water_pump():
    m = fs(); m.fs.u = Pump(property_package=m.fs.p); feed(m.fs.u.inlet, 10, 298.15, 101325); m.fs.u.outlet.pressure[0].fix(5e5); m.fs.u.efficiency_pump.fix(.75); m.fs.u.initialize(); ok(m); return value(m.fs.u.work_mechanical[0]) / 1000, "IAPWS-95, incompressible pump work"
def hx_ua():
    m = fs(); m.fs.u = HeatExchanger(delta_temperature_callback=delta_temperature_lmtd_callback, flow_pattern=HeatExchangerFlowPattern.countercurrent, hot_side={"property_package": m.fs.p}, cold_side={"property_package": m.fs.p})
    feed(m.fs.u.hot_side_inlet, 1, 400, 3.04e5); feed(m.fs.u.cold_side_inlet, 2, 300, 101325); m.fs.u.area.fix(1); m.fs.u.overall_heat_transfer_coefficient[0].fix(2500); m.fs.u.initialize(); ok(m); return value(m.fs.u.heat_duty[0]) / 1000, "IAPWS-95, LMTD"
# Tc, Pc, omega, MW, ideal-gas cp A..D (Reid, Prausnitz and Poling 4th ed., as printed in open course tables), Antoine-type start values are not needed for a fixed-T-P flash
DAT = {"c1": (190.564, 4599200, .01142, .01604246, None), "c5": (469.7, 3370000, .251, .07214878, None), "c6": (507.6, 3025000, .297, .08617536, None), "c7": (540.2, 2740000, .35, .100202, None)}
def cubic(names, two):
    comps = {}
    for n in names:
        Tc, Pc, w, mw, _ = DAT[n]; psat = {"A": -6.8, "B": 1.2, "C": -2.7, "D": -2.5}
        comps[n] = {"type": Component, "pressure_sat_comp": RPP4, "phase_equilibrium_form": {("Vap", "Liq"): log_fugacity}, "parameter_data": {"mw": (mw, u.kg / u.mol), "pressure_crit": (Pc, u.Pa), "temperature_crit": (Tc, u.K), "omega": w,
            "pressure_sat_comp_coeff": {k: (v, None) for k, v in psat.items()}}}
        if not two: comps[n].pop("phase_equilibrium_form"); comps[n].pop("pressure_sat_comp"); comps[n]["parameter_data"].pop("pressure_sat_comp_coeff")
    ph = {"Vap": {"type": VaporPhase, "equation_of_state": Cubic, "equation_of_state_options": {"type": CubicType.PR}}}
    if two: ph = {"Liq": {"type": LiquidPhase, "equation_of_state": Cubic, "equation_of_state_options": {"type": CubicType.PR}}, **ph}
    c = {"components": comps, "phases": ph, "base_units": dict(time=u.s, length=u.m, mass=u.kg, amount=u.mol, temperature=u.K), "state_definition": FTPx, "state_bounds": {"flow_mol": (0, 1, 1000, u.mol / u.s), "temperature": (150, 340, 600, u.K), "pressure": (1e4, 1e5, 1e7, u.Pa)},
         "pressure_ref": (101325, u.Pa), "temperature_ref": (298.15, u.K), "parameter_data": {"PR_kappa": {(a, b): 0.0 for a in names for b in names}}}
    if two: c.update(phases_in_equilibrium=[("Vap", "Liq")], phase_equilibrium_state={("Vap", "Liq"): SmoothVLE}, bubble_dew_method=LogBubbleDew)
    return c
def state(names, two, T, P, z):
    m = fs(False); m.fs.p = GenericParameterBlock(**cubic(names, two)); m.fs.s = m.fs.p.build_state_block([1], defined_state=True); s = m.fs.s[1]; s.flow_mol.fix(1); s.temperature.fix(T); s.pressure.fix(P)
    for n, a in zip(names, z): s.mole_frac_comp[n].fix(a)
    return m, s
def ch4_density(): m, s = state(["c1"], False, 250, 60e5, [1.0]); s.dens_mol_phase["Vap"]; m.fs.s.initialize(); ok(m); return value(s.dens_mol_phase["Vap"]) * .01604246, "Peng-Robinson"
def c567_flash(): m, s = state(["c5", "c6", "c7"], True, 342.15, 101300, [.25, .45, .3]); m.fs.s.initialize(); ok(m); return value(s.phase_frac["Vap"]), "Peng-Robinson"
