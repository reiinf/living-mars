"""Independent actual finite donor phase path, perturb Q93 counterexample."""
import model as m, phase as ph,json,hashlib
import numpy as np
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import brentq
v=json.loads((Path(__file__).parent.parent/'Q-93/verification.json').read_text())['phaseCounterexample'];A=np.asarray(v['originalA'])[None];C=np.array([v['Csoil']]);M=np.array([v['originalFrost']]);g=v['gamma'];U0=v['originalU']
def Sgas(A):
 s=A[:,:2].sum(1);T=m.TR+A[:,2]/(s*m.CP);p=m.G*s[1];ps=m.G*sum(s);tot=0.
 for j in range(2):
  C,I=A[j,:2];n=C+g*I;y=[C/n,g*I/n];mix=sum(x*np.log(x) for x in y if x>0)
  mean=quad(np.log,p if j==0 else 0.,ps if j==0 else p,epsabs=1e-8)[0]/(m.G*s[j])
  tot+=m.CP*s[j]*np.log(T[j])-m.q70.RT*n*(mean+mix)
 return tot
def Sg(T,mass):return C[0]*np.log(T)+mass*(m.CP*np.log(T)-m.q70.RT*m.q70.log_sat(T)-m.q70.latent(T)/T)
rows=[]
for dU in (-1700.,-50.,725.,2400.):
 U=np.array([U0+dU]);t=brentq(lambda x:C[0]*(x-m.TR)+M[0]*m.q70.hs(x)-U[0],85.,200.)
 newU,B,newM,T,dm,*_=ph.solve(m,U,A,M,C,g)
 ds=Sgas(B[0])-Sgas(A[0])+Sg(T[0],newM[0])-Sg(t,M[0])
 E=float(newU[0]+B[0,:,2].sum()-U[0]-A[0,:,2].sum());W=float(B[0,:,0].sum()+newM[0]-A[0,:,0].sum()-M[0])
 oldU,oldB,oldM,oldT,*_=m.legacy_phase(U,A,M,C,g);oldS=Sgas(oldB[0])-Sgas(A[0])+Sg(oldT[0],oldM[0])-Sg(t,M[0])
 rows.append(dict(dU=dU,Tbefore=t,Tafter=float(T[0]),dm=float(dm[0]),dS=float(ds),oldDS=float(oldS),E=E,C=W));assert abs(E)<1e-6 and abs(W)<1e-12 and ds>0 and oldS<0
out=dict(cases=rows,modelSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest(),phaseSHA=hashlib.sha256(Path('phase.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
