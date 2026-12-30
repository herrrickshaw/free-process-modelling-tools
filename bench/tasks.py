"""The shared tasks. `ref` is computed from a source outside the tools being scored wherever one exists; `tol` was fixed before scoring."""
TASKS = {
 "water_heat":   dict(unit="kW",    ref=230.13514, tol=0.005, what="Heat 1 kg/s of water from 25 to 80 C at 101.325 kPa", src="IAPWS-95", dwsim=("water-heater-cooler-tutorial", "base", "heater_duty", 1/3600)),
 "water_boil":   dict(unit="kW",    ref=2591.26451, tol=0.005, what="Heat 1 kg/s of water from 25 C to 110 C steam at 101.325 kPa", src="IAPWS-95", dwsim=("water-heater-cooler-tutorial", "through-boiling-to-110C", "heater_duty", 1/3600)),
 "water_pump":   dict(unit="kW",    ref=5.33093, tol=0.02, what="Pump 10 kg/s of water at 25 C from 101.325 to 500 kPa, 75% efficiency", src="IAPWS-95", dwsim=("water-pump-constructed", "base", "pump_duty", 1/3600)),
 "ch4_density":  dict(unit="kg/m3", ref=57.68612, tol=0.02, what="Density of methane at 250 K and 60 bar", src="Setzmann-Wagner equation", dwsim=None),
 "ch4_compress": dict(unit="kW",    ref=398.04621, tol=0.03, what="Compress 1 kg/s of methane from 25 C, 1 bar to 5 bar, 75% isentropic efficiency", src="Setzmann-Wagner equation", dwsim=("methane-compressor-constructed", "base", "compressor_duty", 1/3600)),
 "ch4_valve":    dict(unit="C",     ref=11.9907, tol=0.6, abs=True, what="Outlet temperature of methane throttled from 25 C, 50 bar to 20 bar", src="Setzmann-Wagner equation", dwsim=("methane-valve-isenthalpic-constructed", "base", "outlet_T", 1)),
 "hx_ua":        dict(unit="kW",    ref=172.11497, tol=0.01, what="Counter-current water exchanger, UA 2.5 kW/K: 1 kg/s at 126.85 C against 2 kg/s at 26.85 C", src="IAPWS-95 with Q = UA x LMTD", dwsim=("water-counter-current-exchanger-tutorial", "base", "hot_side_duty", -1/3600)),
 "c567_flash":   dict(unit="mol/mol", ref=0.43298, tol=0.05, what="Vapour fraction of 25/45/30 mol% n-pentane/n-hexane/n-heptane at 69 C, 101.3 kPa", src="Raoult's law with reference vapour pressures (an ideal-solution reference, so real-mixture models can differ slightly)", dwsim=("pentane-hexane-heptane-flash-fossee-exp7", "base", "feed_vapor_fraction", 1)),
 "wgs_eq":       dict(unit="mol/mol", ref=0.67278, tol=0.02, what="CO conversion at water-gas shift equilibrium, equimolar CO and steam, 526.85 C, 1 bar", src="NIST-JANAF log Kf at 800 K: K = 4.2267", dwsim=("water-gas-shift-equilibrium-reactor-fossee-exp4", "base", "vapor_monoxide_mass_fraction", "wgs")),
 "pipe_dp":      dict(unit="kPa",   ref=160.077, tol=0.02, what="Friction loss of 10 kg/s water at 20 C in 1000 m of 100 mm pipe, 0.05 mm roughness", src="Darcy-Weisbach with the Colebrook equation, solved by iteration", dwsim=None),
}

# Tools whose own equation is the reference: shown, but not evidence of accuracy.
SELF = {("coolprop", k) for k in ("ch4_density", "ch4_compress", "ch4_valve")} | {("tespy_", k) for k in ("ch4_compress", "ch4_valve")}
