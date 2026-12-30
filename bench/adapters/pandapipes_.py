"""pandapipes: hydraulic networks only."""
import pandapipes as pp
def pipe_dp():
    n = pp.create_empty_network(fluid="water"); a, b = (pp.create_junction(n, pn_bar=20, tfluid_k=293.15) for _ in range(2)); pp.create_ext_grid(n, a, p_bar=20, t_k=293.15); pp.create_sink(n, b, mdot_kg_per_s=10)
    try: pp.create_pipe_from_parameters(n, a, b, length_km=1, inner_diameter_mm=100, k_mm=.05)
    except TypeError: pp.create_pipe_from_parameters(n, a, b, length_km=1, diameter_m=.1, k_mm=.05)
    pp.pipeflow(n, friction_model="colebrook"); r = n.res_junction.p_bar; return (r[a] - r[b]) * 100, "Colebrook"
