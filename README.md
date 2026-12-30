# Free and open-source process modelling tools: a list and a benchmark

What free tools can you use instead of, or alongside, Aspen HYSYS for process modelling, and do they give the same answers? This repo lists them, runs 12 of them on the same ten small tasks (plus recorded DWSIM results), rebuilds a published 100-case oil and gas plant study to compare with HYSYS, and runs a 22-stage distillation column against Aspen Plus.

Runs were made on 30 December 2026 on Linux. **These are engineering checks, not certified design.** Check any tool against your own data before relying on it.

## Main results

- **An oil and gas plant can be modelled with free tools to within about 0.1% of HYSYS on average.** Over 100 cases, Peng-Robinson flashes from NeqSim solved 99, with mean differences of 0.03% in oil flow, 0.09% in power and 0.10% in vapour pressure.
- **A demanding distillation column matches Aspen Plus to within 0.25 mol% purity** in all three free routes tried: OpenModelica, BioSTEAM and `thermo`. Getting it to converge took work.
- **For water and steam, almost every tool agrees with the reference to within 0.1%.** Use steam tables, not a cubic equation of state.
- **The choice of equation matters more than the choice of tool.** Every Peng-Robinson result for methane throttling is about 1.5 °C too cold, whichever tool ran it. Reference equations fix that.
- **Some defaults can mislead.** See [things to watch](#things-to-watch).

## Which tool for which job

| Job | Start with |
|---|---|
| Drag-and-drop flowsheets, general chemicals | DWSIM; COCO on Windows |
| Gas, LNG, oil and pipelines from Python or Java | NeqSim |
| Optimisation and equation-oriented models | IDAES |
| Biorefineries with costing | BioSTEAM |
| Dynamic and control models | OpenModelica; NeqSim and DWSIM also run dynamics |
| Distillation columns | ChemSep LITE (inside COCO or alone) or DWSIM, neither tested here; BioSTEAM or OMChemSim, both tested |
| Power, steam and heat-pump cycles | TESPy |
| Reaction equilibrium and kinetics | Cantera |
| Properties and phase behaviour in Python | `thermo`, CoolProp, FeOs, teqp |
| Pipe networks | pandapipes; `fluids` for single lines |

## All the tools

"Open source" means the source code is published under an open licence. COCO and ChemSep LITE are free to use, but I found no open-source licence for the programs, so check their terms for commercial use.

### Process simulators and flowsheeting

| Tool | What it is for | Licence | Open source | Benchmarked here |
|---|---|---|---|---|
| [NeqSim](https://github.com/equinor/neqsim) | Gas, oil and LNG process simulation, by Equinor. Java and Python | Apache-2.0 | Yes | Yes, 3.32.0 |
| [DWSIM](https://github.com/DanWBR/dwsim11) | General simulator with a graphical flowsheet, steady-state and dynamic | GPL-3.0 | Yes; some functions need a paid membership | Recorded results from November 2026, not rerun here |
| [IDAES](https://github.com/IDAES/idaes-pse) | Equation-oriented modelling and optimisation in Python (Pyomo) | BSD | Yes | Yes, 2.14.0 |
| [BioSTEAM](https://github.com/BioSTEAMDevelopmentGroup/biosteam) | Biorefinery design with techno-economic and life-cycle analysis | NCSA | Yes | Yes, 2.56.2 |
| [OpenModelica](https://openmodelica.org) | General dynamic modelling in the Modelica language | OSMC-PL | Yes | Yes, 1.28.0, with OMChemSim |
| [OMChemSim](https://github.com/FOSSEE/OMChemSim) | Chemical process library for OpenModelica, by FOSSEE (India) | BSD-3-Clause | Yes | Yes, commit 7956d7f |
| [TESPy](https://github.com/oemof/tespy) | Thermal cycles: power plants, heat pumps, refrigeration | MIT | Yes | Yes, 0.12.4 |
| [COCO](https://www.cocosimulator.org) | Steady-state CAPE-OPEN simulator (COFE, TEA, COUSCOUS, CORN) | Free of charge | **No open licence found** | No: Windows only |
| [ChemSep LITE](http://www.chemsep.org) | Distillation, absorption and extraction columns; up to 40 compounds and 300 stages. Ships with COCO | Free, limited edition | **No open licence found** for the program | No: Windows only |

### Properties, phase behaviour and reactions

| Tool | What it is for | Licence | Benchmarked here |
|---|---|---|---|
| [thermo](https://github.com/CalebBell/thermo) | Python property and flash library (ChEDL) | MIT | Yes, 0.6.1 |
| [fluids](https://github.com/CalebBell/fluids) and [ht](https://github.com/CalebBell/ht) | Fluid mechanics and heat transfer correlations (ChEDL) | MIT | Yes, 1.3.1 and 1.2.0 |
| [CoolProp](https://www.coolprop.org) | Reference equations of state for over 100 fluids | MIT | Yes, 8.2.0 |
| [Cantera](https://cantera.org) | Chemical kinetics and equilibrium | BSD-3-Clause | Yes, 3.2.0 |
| [FeOs](https://github.com/feos-org/feos) | PC-SAFT and related models | MIT or Apache-2.0 | Yes, 0.12.0 |
| [teqp](https://github.com/usnistgov/teqp) | Equation-of-state evaluation, by NIST | NIST notice | Yes, 0.23.2 |
| [iapws](https://github.com/jjgomera/iapws) | Water and steam | GPL-3.0 | Yes, 1.5.5 |
| [Phasepy](https://github.com/gustavochm/phasepy) | Phase equilibrium and interfaces | MIT | No |
| [Reaktoro](https://reaktoro.org) | Chemically reactive systems and geochemistry | LGPL-2.1 | No |
| [pycalphad](https://pycalphad.org) | Alloy phase diagrams | MIT | No |

### Networks, blowdown and process safety

| Tool | What it is for | Licence | Benchmarked here |
|---|---|---|---|
| [pandapipes](https://www.pandapipes.org) | Gas, water and heat networks | BSD-3-Clause | Yes, 0.19.0 |
| [HydDown](https://github.com/andr1976/HydDown) | Vessel filling and depressurisation | MIT | No |
| [ORS-openthermo](https://github.com/ORS-Consulting/ORS-openthermo) | Multicomponent vessel blowdown | MIT | No |
| [SLABx](https://github.com/lyullee/slabx) | Dense-gas dispersion | MIT | No |
| [DisperSim3D](https://github.com/DanWBR/DisperSim3D) | 3D gas dispersion and fire | GPL-3.0 | No |
| [HyRAM+](https://github.com/sandialabs/hyram) | Hydrogen releases and risk | GPL-3.0 | No |
| [PFTA](https://github.com/public-fta/pfta) | Fault trees | GPL-3.0 | No |

Know one that's missing? Open an issue with a link to its licence.

## Benchmark 1: ten small tasks

Difference from the reference. **Bold** is outside the limit, which was set per task without looking at which tools would pass. Brackets mean the tool uses the same equation as the reference, so the match proves nothing. A dash means the task was not set up for that tool, which doesn't mean the tool can't do it.

<!-- BENCH -->
| Tool | `water_heat` | `water_boil` | `water_pump` | `ch4_density` | `ch4_compress` | `ch4_valve` | `hx_ua` | `c567_flash` | `wgs_eq` | `pipe_dp` |
|---|---|---|---|---|---|---|---|---|---|---|
| NeqSim | -0.03% | -0.00% | +0.00% | +1.37% | -0.12% | **-1.52 °C** | **+7.89%** | -4.11% | -1.40% | -1.97% |
| DWSIM (recorded) | -0.03% | -0.00% | +0.01% | – | -0.09% | **-1.49 °C** | -0.01% | -4.89% | +0.05% | – |
| IDAES | +0.00% | -0.00% | -0.01% | **+3.30%** | – | – | -0.00% | -1.55% | – | – |
| OpenModelica + OMChemSim | **+0.77%** | +0.36% | +0.08% | – | -0.09% | **-1.49 °C** | – | -4.89% | – | – |
| BioSTEAM | -0.00% | -0.07% | – | -0.76% | +0.13% | **+13.00 °C** | – | -0.18% | – | – |
| TESPy | +0.00% | -0.00% | +0.00% | – | (+0.00%) | (+0.00 °C) | -0.00% | – | – | **-14.30%** |
| thermo + fluids + ht | -0.00% | -0.00% | -0.00% | **+3.31%** | -0.07% | **-1.54 °C** | -0.00% | -3.02% | -0.04% | +0.00% |
| Cantera | -0.07% | +0.00% | -0.01% | +0.06% | -0.03% | +0.08 °C | – | – | -0.03% | – |
| CoolProp | +0.00% | -0.00% | +0.00% | (+0.00%) | (+0.00%) | (+0.00 °C) | – | -2.92% | – | – |
| iapws | +0.00% | -0.00% | +0.00% | – | – | – | – | – | – | – |
| FeOs | – | – | – | +1.61% | – | – | – | -3.94% | – | – |
| teqp | – | – | – | **+3.31%** | – | – | – | – | – | – |
| pandapipes | – | – | – | – | – | – | – | – | – | +0.03% |
<!-- /BENCH -->

<!-- TASKS -->
| Task | What | Reference | Limit |
|---|---|---|---|
| `water_heat` | Heat 1 kg/s of water from 25 to 80 C at 101.325 kPa | 230.135 kW, IAPWS-95 | ±0.5% |
| `water_boil` | Heat 1 kg/s of water from 25 C to 110 C steam at 101.325 kPa | 2591.26 kW, IAPWS-95 | ±0.5% |
| `water_pump` | Pump 10 kg/s of water at 25 C from 101.325 to 500 kPa, 75% efficiency | 5.33093 kW, IAPWS-95 | ±2% |
| `ch4_density` | Density of methane at 250 K and 60 bar | 57.6861 kg/m3, Setzmann-Wagner equation | ±2% |
| `ch4_compress` | Compress 1 kg/s of methane from 25 C, 1 bar to 5 bar, 75% isentropic efficiency | 398.046 kW, Setzmann-Wagner equation | ±3% |
| `ch4_valve` | Outlet temperature of methane throttled from 25 C, 50 bar to 20 bar | 11.9907 °C, Setzmann-Wagner equation | ±0.6 °C |
| `hx_ua` | Counter-current water exchanger, UA 2.5 kW/K: 1 kg/s at 126.85 C against 2 kg/s at 26.85 C | 172.115 kW, IAPWS-95 with Q = UA x LMTD | ±1% |
| `c567_flash` | Vapour fraction of 25/45/30 mol% n-pentane/n-hexane/n-heptane at 69 C, 101.3 kPa | 0.43298 mol/mol, Raoult's law with reference vapour pressures (an ideal-solution reference, so real-mixture models can differ slightly) | ±5% |
| `wgs_eq` | CO conversion at water-gas shift equilibrium, equimolar CO and steam, 526.85 C, 1 bar | 0.67278 mol/mol, NIST-JANAF log Kf at 800 K: K = 4.2267 | ±2% |
| `pipe_dp` | Friction loss of 10 kg/s water at 20 C in 1000 m of 100 mm pipe, 0.05 mm roughness | 160.077 kPa, Darcy-Weisbach with the Colebrook equation, solved by iteration | ±2% |
<!-- /TASKS -->

Each cell's model and value are in [`results/benchmark.csv`](results/benchmark.csv).

### Things to watch

- **NeqSim, exchanger sized by UA:** 7.9% too much heat for hot water, and it doesn't satisfy Q = UA × LMTD. Repeating the calculation doesn't change it. Specify an outlet temperature instead, or check the LMTD.
- **BioSTEAM, throttling:** no cooling at all, because its default package has no real-gas enthalpy.
- **TESPy, rough pipe:** 14% low. It switches to the smooth-pipe formula when Re × roughness / diameter is below 65, and this pipe is at 64.
- **Peng-Robinson, methane at 60 bar:** density is 3.3% high in IDAES, `thermo` and teqp. NeqSim's default gives 1.4%.
- **OpenModelica 1.28.0 with OMChemSim:** multi-component feeds set by equations failed to compile. Feeds set through the stream's own parameters worked.
- **C5–C7 flash:** the reference assumes an ideal mixture, so small differences aren't errors. The spread among Peng-Robinson results comes from slightly different acentric factors.

## Benchmark 2: oil and gas plant, 100 cases against HYSYS

The plant is from A. Andreasen, [*Evaluation of an open-source chemical process simulator using a plant wide oil and gas separation plant flowsheet model as basis*](https://doi.org/10.3311/PPch.19678): 8,000 kmol/h of well fluid, three-stage separation, four compressors, six recycle streams and 17 compounds. Ten settings vary across the 100 cases.

<!-- PLANT -->
| Source | Usable cases | Oil flow: mean (max) | Power: mean (max) | Vapour pressure: mean (max) |
|---|---|---|---|---|
| NeqSim 3.32.0 flashes | 99 of 100 run | 0.03% (0.11%) | 0.09% (0.29%) | 0.10% (1.63%) |
| thermo 0.6.1 flashes | 32 of 40 run | 0.03% (0.11%) | 0.10% (0.27%) | 0.14% (1.64%) |
| DWSIM 10.2.16 (recorded rerun) | 100 of 100 run | 0.03% (0.10%) | 0.10% (0.49%) | 0.12% (1.67%) |
| DWSIM 6.7/7 (published) | 88 of 100 run | 0.11% (0.48%) | 0.35% (2.40%) | 0.37% (1.81%) |
<!-- /PLANT -->

- **What was tested:** the flowsheet and recycle loop are the same plain Python for NeqSim and `thermo`; only the flashes differ. This tests thermodynamics, not each tool's own flowsheet solver.
- **Unsolved cases:** NeqSim failed one enthalpy flash (case 38). `thermo` stopped with an oscillation error on several cases, and it takes about 30 seconds a case against under 1 second for NeqSim, so it was run on 40 cases only.
- **Vapour pressure outlier:** the largest difference, about 1.6%, is on case 31 for NeqSim, `thermo` and the DWSIM rerun alike, so that one HYSYS value may be the odd one out.
- **Published DWSIM results:** rows marked unsolved, or identical to the row before, are left out.

## Benchmark 3: distillation column against Aspen Plus

Phenol is added to a column to separate methylcyclohexane (MCH) from toluene, which boil too close together for ordinary distillation. It has 22 stages, two feeds, a total condenser, a reflux ratio of 8 and 200 lbmol/h of distillate, with the original UNIFAC model. The case and the Aspen Plus answers come from AspenTech's *Getting Started Building and Running a Process Model* (2006.5), chapters 2 and 3.

MCH purity of the distillate, with the difference from Aspen Plus in mol% in brackets:

<!-- COLUMN -->
| Phenol, lbmol/h | Aspen Plus | OpenModelica + OMChemSim | BioSTEAM | `thermo` + solver in this repo |
|---|---|---|---|---|
| 1200 | 97.26% | 97.26% (-0.00) | 97.42% (+0.17) | 97.51% (+0.25) |
| 1300 | 97.53% | 97.54% (+0.00) | 97.67% (+0.14) | 97.77% (+0.24) |
| 1400 | 97.77% | 97.77% (+0.00) | 97.88% (+0.11) | 97.99% (+0.22) |
| 1500 | 97.97% | 97.98% (+0.01) | 98.05% (+0.08) | 98.18% (+0.21) |
| 1600 | 98.14% | 98.15% (+0.01) | 98.21% (+0.06) | 98.34% (+0.20) |
| 1700 | 98.29% | 98.30% (+0.01) | 98.34% (+0.04) | 98.48% (+0.19) |
| 1800 | 98.42% | 98.43% (+0.01) | 98.45% (+0.03) | 98.60% (+0.18) |
| 1900 | 98.53% | 98.54% (+0.01) | 98.55% (+0.01) | 98.70% (+0.17) |
| 2000 | 98.63% | 98.64% (+0.01) | 98.64% (+0.00) | 98.79% (+0.16) |
<!-- /COLUMN -->

- **OpenModelica with OMChemSim:** the column model worked, but OMChemSim's own UNIFAC package didn't. It uses older variable names than the columns, so the same equations are supplied as a function here. That function matches `thermo` to 14 digits. The 2000 lbmol/h point needed start values from a lower rate.
- **BioSTEAM:** didn't converge from a cold start with any one of its four algorithms, and some runs returned a wrong answer without an error. Chaining the algorithms solved it. Always check the distillate flow and temperatures.
- **`thermo`:** has no column model. A small Newton solver in this repo uses its UNIFAC, vapour pressures and enthalpies, as an independent check.
- **Why they differ:** the model form is the same, so the remaining gaps are most likely from vapour pressure and enthalpy data.
- **Not run:** NeqSim 3.32.0 has a column, but phenol isn't in its compound database. IDAES and DWSIM have columns that weren't tried on this case. COCO and ChemSep LITE, the natural tools for this job, need Windows.

## Run it yourself

```bash
pip install -r requirements.txt        # NeqSim also needs Java
idaes get-extensions                   # solvers for IDAES
python bench/run_one.py neqsim_        # any file name in bench/adapters
python bench/score.py                  # rebuilds the tables above
python plant/run_study.py NeqSim results/plant_neqsim.csv
python plant/score_plant.py
python column/run_column.py biosteam   # or thermo, openmodelica
python -m unittest discover tests
```

For OpenModelica, install `openmodelica` from conda-forge, clone [OMChemSim](https://github.com/FOSSEE/OMChemSim) and the [Modelica Standard Library](https://github.com/modelica/ModelicaStandardLibrary) 4.0.0, and set `OMC`, `OMCHEMSIM` and `MSL` (see `bench/adapters/openmodelica_.py`).

To add a tool, copy an adapter, define the tasks it can do and run it.

## Limits

- Ten simple tasks can't rank whole simulators. Only one column is tested, and electrolytes, solids and dynamics are not.
- One person's setup of each tool: a better configuration may do better. Corrections are welcome.
- COCO and ChemSep LITE are described from their websites and were not run.
- DWSIM numbers come from [process-sim-bridge-public](https://github.com/herrrickshaw/process-sim-bridge-public), run in November 2026 on version 10.2.16 for the plant.

## Licence and credits

The code is under the MIT licence. Files in `plant/data` and the fluid in `plant/fluid.json` come from [andr1976/dwsim-paper](https://github.com/andr1976/dwsim-paper) (MIT, © 2021 Anders Andreasen; notice in `plant/data`), except the DWSIM 10.2.16 rerun. The column specification and its printed results are facts quoted from AspenTech's guide; no text or figures are copied. Product names belong to their owners, and none of them endorses this work.
