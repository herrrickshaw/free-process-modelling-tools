"""OpenModelica with FOSSEE's OMChemSim library. Set OMC (omc binary), OMCHEMSIM (Simulator/package.mo) and MSL (Modelica/package.mo of 4.0.0)."""
import os, re, subprocess, tempfile, functools
OMC, LIB = os.environ.get("OMC", "omc"), os.environ.get("OMCHEMSIM", "OMChemSim/Simulator/package.mo")
MSL = os.environ.get("MSL", "ModelicaStandardLibrary/Modelica/package.mo")
HEAD = '''package B
import data = Simulator.Files.ChemsepDatabase;
model MSR extends Simulator.Streams.MaterialStream; extends Simulator.Files.ThermodynamicPackages.RaoultsLaw; end MSR;
model MSP extends Simulator.Streams.MaterialStream; extends Simulator.Files.ThermodynamicPackages.PengRobinson; end MSP;
model CP extends Simulator.UnitOperations.AdiabaticCompressor; extends Simulator.Files.ThermodynamicPackages.PengRobinson; end CP;
%s
end B;'''
W = "parameter data.Water a; parameter Integer Nc=1; parameter data.GeneralProperties C[Nc]={a};"; M = W.replace("Water", "Methane")
FEED = "S1.T=%g; S1.P=%g; S1.F_p[1]=%r; S1.x_pc[1,:]={1};"
def sim(name, body, var):
    d = tempfile.mkdtemp(); open(f"{d}/b.mo", "w").write(HEAD % f"model {name} {body} end {name};")
    s = f'loadFile("{os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(MSL))), "Complex.mo")}"); loadFile("{os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(MSL))), "ModelicaServices", "package.mo")}"); loadFile("{os.path.abspath(MSL)}"); getErrorString(); loadFile("{os.path.abspath(LIB)}"); loadFile("b.mo"); getErrorString(); simulate(B.{name},stopTime=1,numberOfIntervals=1); getErrorString(); val({var},1.0);'
    open(f"{d}/r.mos", "w").write(s.replace("; ", ";\n")); r = subprocess.run([OMC, "r.mos"], cwd=d, capture_output=True, text=True, timeout=240).stdout; last = r.strip().splitlines()[-1]
    try: return float(last)
    except ValueError: raise RuntimeError(re.sub(r"\s+", " ", r)[-400:])
def heat(T2):
    b = W + "MSR S1(Nc=Nc,C=C),S2(Nc=Nc,C=C); Simulator.UnitOperations.Heater H(C=C,Nc=Nc,Eff=1,Pdel=0); equation connect(S1.Out,H.In); connect(H.Out,S2.In); " + FEED % (298.15, 101325, 1000 / 18.01528) + f"H.Tout={T2};"
    return sim("Heat", b, "H.Q") / 1000, "Raoult's law package"
def water_heat(): return heat(353.15)
def water_boil(): return heat(383.15)
def water_pump():
    b = W + "MSR S1(Nc=Nc,C=C),S2(Nc=Nc,C=C); Simulator.Streams.EnergyStream E1; Simulator.UnitOperations.CentrifugalPump P(C=C,Nc=Nc,Eff=0.75); equation connect(E1.Out,P.En); connect(S1.Out,P.In); connect(P.Out,S2.In); " + FEED % (298.15, 101325, 10000 / 18.01528) + "P.Pdel=398675;"
    return sim("Pmp", b, "E1.Q") / 1000, "Raoult's law package"
def ch4_compress():
    b = M + "MSP S1(Nc=Nc,C=C),S2(Nc=Nc,C=C,Tguess=450); Simulator.Streams.EnergyStream E1; CP K(C=C,Nc=Nc,Eff=0.75); equation connect(E1.Out,K.En); connect(S1.Out,K.In); connect(K.Out,S2.In); " + FEED % (298.15, 1e5, 1000 / 16.04246) + "K.Pdel=4e5;"
    return sim("Cmp", b, "E1.Q") / 1000, "Peng-Robinson"
def ch4_valve():
    b = M + "MSP S1(Nc=Nc,C=C),S2(Nc=Nc,C=C); Simulator.UnitOperations.Valve V(C=C,Nc=Nc); equation connect(S1.Out,V.In); connect(V.Out,S2.In); " + FEED % (298.15, 50e5, 1000 / 16.04246) + "V.Pout=20e5;"
    return sim("Vlv", b, "S2.T") - 273.15, "Peng-Robinson"
def c567_flash():
    b = "parameter data.Npentane a; parameter data.Nhexane b; parameter data.Nheptane c; parameter Integer Nc=3; parameter data.GeneralProperties C[Nc]={a,b,c}; MSP S1(Nc=Nc,C=C,IsFeed=true,T_feed=342.15,P_feed=101300,F_feed=1,z_feed={0.25,0.45,0.30});"      # feed set by equations fails to compile in OpenModelica 1.28.0
    return sim("Fls", b, "S1.xvap"), "Peng-Robinson"
