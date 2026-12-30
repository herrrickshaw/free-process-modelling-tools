"""The same column in OpenModelica with OMChemSim's DistCol. OMChemSim's own UNIFAC package (commit 7956d7f) uses older variable names than its columns and
did not start once bridged, so the original UNIFAC equations are supplied here as a function, in the pattern of OMChemSim's NRTL package. Environment as in bench/adapters/openmodelica_.py."""
import os, sys, re, subprocess, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bench"))
from adapters.openmodelica_ import OMC, LIB, MSL
from case import *
R_ = [.9011, .6744, .4469, .5313, 1.2663, .8952]; Q_ = [.848, .54, .228, .4, .968, .68]; NU = [[1, 5, 1, 0, 0, 0], [0, 0, 0, 5, 1, 0], [0, 0, 0, 5, 0, 1]]; MAIN = [1, 1, 1, 3, 4, 8]
A = {(1, 3): 61.13, (1, 4): 76.5, (1, 8): 1333.0, (3, 1): -11.12, (3, 4): 167.0, (3, 8): 1329.0, (4, 1): -69.7, (4, 3): -146.8, (4, 8): 884.9, (8, 1): 275.8, (8, 3): 25.34, (8, 4): 244.2}   # published UNIFAC table, as shipped with thermo
m = lambda M: "{" + ",".join("{" + ",".join(f"{v:g}" for v in r) + "}" for r in M) + "}"
v = lambda r: "{" + ",".join(f"{q:g}" for q in r) + "}"
AM = m([[A.get((i, j), 0.0) for j in MAIN] for i in MAIN])
def model(phenol, g=None):
    g = g or phenol                                                                          # phenol rate used only for the start values
    return f'''package B
import data = Simulator.Files.ChemsepDatabase; 
function gam "Original UNIFAC activity coefficients"
  input Real T; input Real z[3]; output Real g[3];
protected
  constant Real R[6]={v(R_)}, Q[6]={v(Q_)}, nu[3,6]={m(NU)}, a[6,6]={AM};
  constant Real r[3]={{sum(nu[i,:].*R) for i in 1:3}}, q[3]={{sum(nu[i,:].*Q) for i in 1:3}}, G[3,6]={{{{nu[i,k]*Q[k]/q[i] for k in 1:6}} for i in 1:3}};
  Real x[3], th[6], ta[6,6], S[6], b, J, L;
algorithm
  x := {{max(z[i],1e-12) for i in 1:3}}; x := x/sum(x);
  th := {{sum(x.*q.*G[:,k])/sum(x.*q) for k in 1:6}}; ta := {{{{exp(-a[n,k]/max(T,200)) for k in 1:6}} for n in 1:6}}; S := {{sum(th.*ta[:,k]) for k in 1:6}};
  for i in 1:3 loop
    J := r[i]/sum(x.*r); L := q[i]/sum(x.*q); g[i] := 1-J+log(J)-5*q[i]*(1-J/L+log(J/L)); L := 1;
    for k in 1:6 loop b := sum(G[i,:].*ta[:,k]); L := L-(th[k]*b/S[k]-G[i,k]*log(b/S[k])); end for;
    g[i] := exp(g[i]+q[i]*L);
  end for;
end gam;
model G
  parameter Integer Nc; parameter data.GeneralProperties C[Nc]; Real x_pc[3,Nc](each min=0, each max=1), P(min=0), T, Pbubl(min=0), Pdew(min=0), xliqdew_c[Nc](each start=1/3), K_c[Nc]; Boolean retrograde;
  Real Cpres_p[3], Hres_p[3], Sres_p[3], gma_c[Nc](each start=1.3), gmabubl_c[Nc](each start=1.3), gmadew_c[Nc](each start=1.3), philiqbubl_c[Nc], phivapdew_c[Nc], Pvap_c[Nc];
equation
  retrograde=false; gma_c=gam(T,x_pc[2,:]); gmabubl_c=gam(T,x_pc[1,:]); gmadew_c=gam(T,xliqdew_c); Cpres_p=zeros(3); Hres_p=zeros(3); Sres_p=zeros(3);
  for i in 1:Nc loop
    Pvap_c[i]=Simulator.Files.ThermodynamicFunctions.Psat(C[i].VP,T); K_c[i]=gma_c[i]*Pvap_c[i]/P; xliqdew_c[i]=x_pc[1,i]*Pdew/(gmadew_c[i]*Pvap_c[i]); philiqbubl_c[i]=1; phivapdew_c[i]=1;
  end for;
end G;
model MS extends Simulator.Streams.MaterialStream; extends G; end MS;
model Co extends Simulator.UnitOperations.DistillationColumn.Cond; extends G; end Co;
model Tr extends Simulator.UnitOperations.DistillationColumn.DistTray; extends G; end Tr;
model Re extends Simulator.UnitOperations.DistillationColumn.Reb; extends G; end Re;
model Col extends Simulator.UnitOperations.DistillationColumn.DistCol(redeclare Co condenser(Nc=Nc,C=C), redeclare Re reboiler(Nc=Nc,C=C), redeclare Tr tray[Nt-2](each Nc=Nc, each C=C)); end Col;
model M
  parameter data.Methylcyclohexane a; parameter data.Toluene b; parameter data.Phenol c; parameter Integer Nc=3; parameter data.GeneralProperties C[Nc]={{a,b,c}};
  MS S1(Nc=Nc,C=C,IsFeed=true,T_feed={T_FEED},P_feed={P_FEED},F_feed={400*LB},z_feed={{0.5,0.5,0}}), S2(Nc=Nc,C=C,IsFeed=true,T_feed={T_FEED},P_feed={P_FEED},F_feed={phenol*LB},z_feed={{0,0,1}});
  MS S3(Nc=Nc,C=C,Pg={P_TOP},Fg={D}), S4(Nc=Nc,C=C,Pg={P_BOT},Fg={(200+phenol)*LB}); Simulator.Streams.EnergyStream E1,E2;
  Col B1(Nc=Nc,C=C,Nt={N},Ni=2,InT_s={{{FEED_STAGE},{SOLVENT_STAGE}}},Pg={P_TOP},Fg={(400+g)*LB},zguess={{{200/(400+g)},{200/(400+g)},{g/(400+g)}}},RRguess=8,DFguess={200/(400+g)});
equation
  connect(S1.Out,B1.In_s[1]); connect(S2.Out,B1.In_s[2]); connect(B1.Dist,S3.In); connect(B1.Bot,S4.In); connect(B1.Cduty,E1.In); connect(B1.Rduty,E2.In);
  B1.condenser.P={P_TOP}; B1.reboiler.P={P_BOT}; B1.RR={REFLUX}; S4.F_p[1]={(200+phenol)*LB};
end M;
end B;'''
def solve(phenol, g=None, timeout=600):
    d = tempfile.mkdtemp(); open(f"{d}/b.mo", "w").write(model(phenol, g)); base = os.path.dirname(os.path.dirname(os.path.abspath(MSL)))
    s = [f'loadFile("{base}/Complex.mo")', f'loadFile("{base}/ModelicaServices/package.mo")', f'loadFile("{os.path.abspath(MSL)}")', f'loadFile("{os.path.abspath(LIB)}")', 'loadFile("b.mo")', "getErrorString()", "simulate(B.M,stopTime=1,numberOfIntervals=1)", "getErrorString()", *(f"val({v},1.0)" for v in ("B1.Dist.x_pc[1,1]", "B1.Dist.x_pc[1,2]", "B1.Dist.x_pc[1,3]", "B1.condenser.T", "B1.Bot.F", "B1.Bot.x_pc[1,1]", "B1.Bot.x_pc[1,2]", "B1.Bot.x_pc[1,3]"))]
    open(f"{d}/r.mos", "w").write(";\n".join(s) + ";\n"); r = subprocess.run([OMC, "r.mos"], cwd=d, capture_output=True, text=True, timeout=timeout).stdout
    try: v = [float(q) for q in r.strip().splitlines()[-8:]]
    except ValueError: raise RuntimeError(re.sub(r"\s+", " ", r)[-1500:])
    bal = max(abs(f * LB - D * a - v[4] * b) for f, a, b in zip((200, 200, phenol), v[:3], v[5:8])) / ((400 + phenol) * LB)
    return dict(x=v[:3], T_top=v[3] - 273.15, bal=bal, converged=bal < 1e-5)
def attempt(q):
    for g in (q, 1600, 1200):                                                                # 2000 lbmol/h needs start values from a lower rate
        try: return solve(q, g)
        except (RuntimeError, subprocess.TimeoutExpired): print("COL", q, "failed with start values for", g, flush=True)
    return dict(x=[float("nan")] * 3, T_top=float("nan"), bal=float("nan"), converged=False)
def run():
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(2) as p: return list(p.map(attempt, PHENOL))
