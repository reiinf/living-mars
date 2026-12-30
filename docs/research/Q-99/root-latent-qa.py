"""Independent direct reconstruction of stored conditional alternative donor path."""
import model as m, phase as ph,json,hashlib
import numpy as np
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import brentq
r=json.loads(Path('failure-state.json').read_text());v=json.loads(Path('latent-path.json').read_text())['cases'][0];j=15;A=np.asarray(r['A'])[j:j+1];U=np.asarray(r['U'])[j:j+1];M=np.asarray(r['frost'])[j:j+1];C=np.asarray(r['C'])[j:j+1];g=r['gamma']
t=brentq(lambda T:C[0]*(T-m.TR)+M[0]*m.q70.hs(T)-U[0],85.,200.)
dm=-v['sublimated'];hd=m.q70.hg(t);Un=U+dm*hd;Mn=M+dm;B=A.copy();B[:,0,0]-=dm;B[:,0,2]-=dm*hd
tn=brentq(lambda T:C[0]*(T-m.TR)+Mn[0]*m.q70.hs(T)-Un[0],85.,200.)
def Sgas(A):
 s=A[:,:2].sum(1);T=m.TR+A[:,2]/(s*m.CP);p=m.G*s[1];ps=m.G*sum(s);tot=0.
 for j in range(2):
  C,I=A[j,:2];n=C+g*I;y=[C/n,g*I/n];mix=sum(x*np.log(x) for x in y if x>0)
  mean=quad(np.log,p if j==0 else 0.,ps if j==0 else p,epsabs=1e-8)[0]/(m.G*s[j])
  tot+=m.CP*s[j]*np.log(T[j])-m.q70.RT*n*(mean+mix)
 return tot
def Sg(T,mass):return C[0]*np.log(T)+mass*(m.CP*np.log(T)-m.q70.RT*m.q70.log_sat(T)-m.q70.latent(T)/T)
ds=Sgas(B[0])-Sgas(A[0])+Sg(tn,Mn[0])-Sg(t,M[0]);E=float(Un[0]+B[0,:,2].sum()-U[0]-A[0,:,2].sum());W=float(B[0,:,0].sum()+Mn[0]-A[0,:,0].sum()-M[0])
dS=float(ds);assert abs(dS-v['columnGroundDeltaS'])<1e-6 and abs(E)<1e-6 and abs(W)<1e-12
out=dict(sublimatedKgM2=-dm,finiteLatentJm2=float(-dm*m.q70.latent(t)),TgroundAfter=tn,gasTafter=float(m.vars(B,g)[1][0,0]),columnGroundDS=dS,E=E,C=W,latentSourceSHA=hashlib.sha256(Path('latent-path.json').read_bytes()).hexdigest())
Path('root-latent-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
