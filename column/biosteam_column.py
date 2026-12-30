"""The same column in BioSTEAM (MESHDistillation) with its original-UNIFAC option.

BioSTEAM 2.56.2 did not converge this case from a cold start with any one of its four algorithms, and some runs returned a wrong answer without an error
(for example pure phenol as the distillate). What works: a partly converged 'sequential modular' run at one mean pressure as the starting point, then
'simultaneous correction' and 'inside out', then the pressure profile, then each phenol rate from the last. A point counts as converged only if the
distillate flow is right, the balance closes and two algorithms agree.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, biosteam as bst, thermosteam as tmo
from case import *
def again(c, *algorithms):
    for a in algorithms: c.algorithms, c.methods = (a,), [c.default_methods[a]]; c._run()
    return [float(c.outs[0].imol[i] / c.outs[0].F_mol) for i in IDS]
def run():
    bst.settings.set_thermo(tmo.Thermo(tmo.Chemicals([tmo.Chemical("MCH", search_ID="108-87-2"), tmo.Chemical("Toluene"), tmo.Chemical("Phenol")]), Gamma=tmo.equilibrium.UNIFACActivityCoefficients)); bst.main_flowsheet.clear()
    f = bst.Stream("f", MCH=FEED[0] * 3.6, Toluene=FEED[1] * 3.6, T=T_FEED, P=P_FEED); s = bst.Stream("s", Phenol=PHENOL[0] * LB * 3.6, T=T_FEED, P=P_FEED); out = []
    c = bst.MESHDistillation("C", ins=[s, f], outs=["d", "b"], N_stages=N, feed_stages=[SOLVENT_STAGE - 1, FEED_STAGE - 1], reflux=REFLUX, bottoms_product_to_feed=(200 + PHENOL[0]) / (400 + PHENOL[0]),
                             full_condenser=True, P=sum(P) / N, LHK=("MCH", "Toluene"), algorithms=("sequential modular",), maxiter=300, max_attempts=1, use_cache=True)
    c._run(); again(c, "simultaneous correction", "inside out")
    c.P = np.array(P)
    for st, p in zip(c.stages, P):
        for o in (st, getattr(st, "partition", None)):
            if o is not None and hasattr(o, "P"): o.P = p
    again(c, "inside out", "simultaneous correction", "phenomena")
    for q in PHENOL:
        s.imol["Phenol"] = q * LB * 3.6; b = (200 + q) / (400 + q); c.stage_specifications[-1] = ("Flow", b); c.stages[-1].partition.F = b
        x1 = again(c, "inside out", "simultaneous correction"); x = again(c, "inside out"); d, w = c.outs; bal = max(abs(d.imol[i] + w.imol[i] - f.imol[i] - s.imol[i]) for i in IDS) / (f.F_mol + s.F_mol)
        out.append(dict(x=x, T_top=d.T - 273.15, bal=float(bal), converged=bool(max(abs(a - b) for a, b in zip(x, x1)) < 1e-5 and abs(d.F_mol / 3.6 / D - 1) < 1e-4 and bal < 1e-5)))
    return out
