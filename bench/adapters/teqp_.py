"""teqp (NIST): equation-of-state evaluation. Here its canonical Peng-Robinson model; the pressure solve is a few lines of Newton."""
import teqp, numpy as np
def ch4_density():
    m = teqp.canonical_PR([190.564], [4599200.0], [0.01142]); z = np.array([1.0]); T, P = 250.0, 60e5; R = m.get_R(z); r = P / R / T
    for _ in range(100):
        f = lambda q: q * R * T * (1 + m.get_Ar01(T, q, z)) - P; r -= f(r) / ((f(r * 1.000001) - f(r)) / (r * 1e-6))
    return r * 0.01604246, "Peng-Robinson"
