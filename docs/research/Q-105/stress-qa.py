"""Finite conditional frost-domain stress cases; deliberately extreme synthetic
controls are not actual Martian conditions or extrapolation of an observation."""
import model as m,numpy as np,json,hashlib
from pathlib import Path
from scipy.integrate import quad
P=Path(__file__).parent
rng=np.random.default_rng(832105);g=1.332
def ent(u,A,f,C):
 T,ok=m.ground_state(np.array([u]),np.array([f]),np.array([C]),np.array([150.]));assert ok[0];t=T[0];s=A[:,:2].sum(1);Ta=m.TR+A[:,2]/(s*m.CP);pi=m.G*s[1];ps=m.G*sum(s);S=C*np.log(t)
 if f:S+=f*(m.CP*np.log(t)-m.q70.RT*m.q70.log_sat(t)-m.q70.latent(t)/t)
 for j,(lo,hi) in enumerate(((pi,ps),(0.,pi))):
  c,i=A[j,:2];nn=c+g*i;y=np.array([c,g*i])/nn;mix=sum(z*np.log(z) for z in y if z>0);S+=m.CP*s[j]*np.log(Ta[j])-m.q70.RT*nn*(quad(lambda q:2*q*np.log(lo+m.G*s[j]*q*q),0.,1.,epsabs=1e-10)[0]+mix)
 return S
out=[];reject={}
for j in range(160):
 tg=rng.choice([85.,85.01,100.,140.,150.,160.,190.,199.99,200.]);tl=rng.choice([80.,80.01,130.,200.,350.,400.]);tu=rng.uniform(100,300)
 C=10**rng.uniform(4.5,6.5);z=10**rng.uniform(-8,3) if j%5 else 0.
 c=10**rng.uniform(-6,2.4) if j%7 else 0.;i=10**rng.uniform(-3,1);cu=10**rng.uniform(-1,2.5);iu=10**rng.uniform(-3,1)
 A=np.array([[c,i,(c+i)*m.CP*(tl-m.TR)],[cu,iu,(cu+iu)*m.CP*(tu-m.TR)]]);u=C*(tg-m.TR)+z*m.q70.hs(tg)
 try:
  U,B,M,T,dm,pe,pmr,st=m.donor_phase(np.array([u]),A[None],np.array([z]),np.array([C]),g)
 except (ValueError,FloatingPointError) as e:
  key=str(e).split(' row ')[0];reject[key]=reject.get(key,0)+1;continue
 se=ent(U[0],B[0],M[0],C)-ent(u,A,z,C)
 en=U[0]+B[0,:,2].sum()-u-A[:,2].sum();ma=B[0,0,0]+M[0]-c-z
 assert se>=-1e-7 and abs(en)<1e-5 and abs(ma)<1e-9 and M[0]>=0 and (M[0]==0 or 85<=T[0]<=200)
 assert np.array_equal(B[0,1,:],A[1,:]) and B[0,0,1]==i
 out.append([j,float(dm[0]),float(se),float(en),float(ma),float(T[0])])
r=dict(modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),phaseSha=hashlib.sha256((P/'phase.py').read_bytes()).hexdigest(),cases=160,accepted=len(out),rejected=sum(reject.values()),reasons=reject,minEntropy=min(x[2]for x in out),energyClosureMax=max(abs(x[3])for x in out),massClosureMax=max(abs(x[4])for x in out),sublimation=sum(x[1]<0 for x in out),condensation=sum(x[1]>0 for x in out),rows=out)
(P/'stress-qa.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='rows'})
