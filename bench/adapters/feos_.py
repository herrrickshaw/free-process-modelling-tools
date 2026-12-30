"""FeOs: PC-SAFT with published pure-component parameters (Gross and Sadowski 2001). Methane density and the C5-C7 flash."""
import feos
from feos import EquationOfState, Parameters, PureRecord, Identifier, State, PhaseEquilibrium
import si_units as si
import numpy as np
PCS = {"methane": (16.043, 1.0, 3.7039, 150.03), "n-pentane": (72.146, 2.6896, 3.7729, 231.20), "n-hexane": (86.177, 3.0576, 3.7983, 236.77), "n-heptane": (100.203, 3.4831, 3.8049, 238.40)}
def eos(names):
    r = [PureRecord(Identifier(name=n), PCS[n][0], m=PCS[n][1], sigma=PCS[n][2], epsilon_k=PCS[n][3]) for n in names]
    return EquationOfState.pcsaft(Parameters.new_pure(r[0]) if len(r) == 1 else Parameters.from_records(r, []))
def ch4_density(): s = State(eos(["methane"]), temperature=250 * si.KELVIN, pressure=60 * si.BAR); return s.mass_density() / (si.KILOGRAM / si.METER**3), "PC-SAFT"
def c567_flash(): p = PhaseEquilibrium.tp_flash(eos(["n-pentane", "n-hexane", "n-heptane"]), 342.15 * si.KELVIN, 101300 * si.PASCAL, np.array([.25, .45, .3]) * si.MOL); return p.vapor_phase_fraction, "PC-SAFT"
