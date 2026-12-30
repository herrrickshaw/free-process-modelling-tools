"""An independent column: thermo's UNIFAC, vapour pressures and heats of vaporisation inside a plain Newton solver for the MESH equations."""
import numpy as np
from thermo import UNIFAC, ChemicalConstantsPackage
from thermo.unifac import UFSG, UFIP
from case import *
c, pr = ChemicalConstantsPackage.from_IDs(["methylcyclohexane", "toluene", "phenol"])
GE = UNIFAC.from_subgroups(T=380.0, xs=[1 / 3] * 3, chemgroups=[{1: 1, 2: 5, 3: 1}, {9: 5, 11: 1}, {9: 5, 17: 1}], subgroups=UFSG, interaction_data=UFIP, version=0)   # CH3/CH2/CH, ACH/ACCH3, ACH/ACOH
PS, HV, CG = pr.VaporPressures, pr.EnthalpyVaporizations, pr.HeatCapacityGases
def K(T, x, P): g = GE.to_T_xs(T, list(x)).gammas(); return np.array([g[i] * PS[i](T) / P for i in range(3)])
def hv(T): return np.array([CG[i].T_dependent_property_integral(298.15, T) for i in range(3)])
def hl(T): return hv(T) - np.array([HV[i](T) for i in range(3)])                              # ideal enthalpies: no heat of mixing
def unpack(u): u = u.reshape(N, 5); return u[:, :3], u[:, 3] * 100.0, u[:, 4]                 # liquid component flows (per mol/s of D), T/100, vapour flows
def residual(u, F, HF):
    l, T, V = unpack(u); L = l.sum(1); x = l / L[:, None]; k = np.array([K(T[i], x[i], P[i]) for i in range(N)]); y = k * x; v = V[:, None] * y; r = np.zeros((N, 5))
    r[:, :3] = F - l; r[1:, :3] += l[:-1] - v[1:]; r[:-1, :3] += v[1:]; r[0, :3] -= x[0]       # total condenser: distillate has the reflux composition
    r[:, 3] = np.log(y.sum(1)); H = np.array([hl(t) for t in T]); G = np.array([hv(t) for t in T]); hL = (l * H).sum(1); hV = (v * G).sum(1)
    r[1:-1, 4] = (hL[:-2] - hL[1:-1] - hV[1:-1] + hV[2:] + HF[1:-1]) / 3e4
    r[0, 4] = V[0]; r[-1, 4] = L[0] - REFLUX; return r.ravel()
def jac(u, F, HF, f0):
    J = np.zeros((5 * N, 5 * N))                                                             # block tridiagonal: 15 perturbed evaluations give every column
    for c in range(3):
        for q in range(5):
            w = u.copy(); ix = np.arange(c, N, 3) * 5 + q; h = 1e-6 * np.maximum(1e-3, np.abs(u[ix])); w[ix] += h; d = residual(w, F, HF) - f0
            for n, j in enumerate(ix): s = j // 5; a, b = max(0, s - 1) * 5, min(N, s + 2) * 5; J[a:b, j] = d[a:b] / h[n]
    J[-1] = 0; J[-1, :3] = 1.0; return J                                                     # the reflux equation is in the last row but belongs to stage 1
def start(F):
    """Constant molar overflow and a composition-independent temperature line, a few damped substitutions."""
    tot = F.sum(1).cumsum(); V = np.full(N, REFLUX + 1.0); V[0] = 0; L = V[1:].tolist() + [0]; L = np.array([(V[i + 1] if i < N - 1 else 0) + tot[i] - 1 for i in range(N)]); T = np.linspace(377, 440, N); x = np.full((N, 3), 1 / 3)
    for _ in range(40):
        k = np.array([K(T[i], x[i], P[i]) for i in range(N)]); xn = np.empty_like(x)
        for j in range(3):
            M = np.diag(-(L + np.where(np.arange(N) == 0, 1.0, V * k[:, j]))) + np.diag(L[:-1], -1) + np.diag(V[1:] * k[1:, j], 1); xn[:, j] = np.linalg.solve(M, -F[:, j])
        xn = np.clip(xn, 1e-9, None); xn /= xn.sum(1)[:, None]; x = .6 * x + .4 * xn
        for i in range(N): T[i] -= np.clip(np.log((K(T[i], x[i], P[i]) * x[i]).sum()) / .03, -8, 8)
    return np.hstack([x * L[:, None], T[:, None] / 100, V[:, None]]).ravel()
def solve(phenol, u=None):
    F = np.zeros((N, 3)); S = np.array([0, 0, phenol * LB]) / D; Fd = np.array(FEED) / D; F[SOLVENT_STAGE - 1] += S; F[FEED_STAGE - 1] += Fd; HF = F @ hl(T_FEED)       # both feeds are liquid
    u = start(F) if u is None else u.copy(); f = residual(u, F, HF); it = 0
    while np.abs(f).max() > 1e-9 and it < 100:
        du = np.linalg.solve(jac(u, F, HF, f), -f); a = 1.0; it += 1
        neg = du.reshape(N, 5)[:, :3] < 0; z = u.reshape(N, 5)[:, :3]; a = min(1.0, .9 * float(np.min(-z[neg] / du.reshape(N, 5)[:, :3][neg]))) if neg.any() else 1.0
        a = min(a, .15 / max(1e-12, np.abs(du.reshape(N, 5)[:, 3]).max()))
        for _ in range(12):
            g = residual(u + a * du, F, HF)
            if np.isfinite(g).all() and np.linalg.norm(g) < np.linalg.norm(f) * 1.05: break
            a /= 2
        u, f = u + a * du, g
    l, T, V = unpack(u); x = l / l.sum(1)[:, None]
    return dict(x=x[0], T_top=T[0] - 273.15, T_bot=T[-1] - 273.15, iterations=it, bal=float(np.abs(F.sum(0) - x[0] - l[-1]).max()), converged=bool(np.abs(f).max() <= 1e-9), u=u)
def run():
    u, out = None, []
    for q in PHENOL: r = solve(q, u); u = r.pop("u") if r["converged"] else None; out.append(r)
    return out
