"""Independent per-cell material, rotating energy, and axial impulse ledgers."""
from model import *
import json
from math import expm1
rng=np.random.default_rng(45192);m=cold.Mesh(0);p=backend().Parameters(Tmax=310);Cs=4e4;Cd=2e5;records=[]

def j(q,s,p):
 return cold.jrel(m,q[:,1:4])+cold.jbase(m,p)*(q[:,0]+s[:,0])+s[:,3]
for j0 in range(12):
 pp=replace(p,href=0. if j0%2==0 else 8e5);d=rng.uniform(15000,18000,m.n)/pp.g;T=rng.uniform(285,290,m.n) if j0%2==0 else rng.uniform(185,225,m.n);Ts=T+rng.uniform(-2,2,m.n)
 W=rng.uniform(200,350,m.n) if j0%2==0 else rng.uniform(.03,.20,m.n);V=np.array([sat_v(t,dd+ww,ww,pp,'liquid' if t>Tm else 'ice') for t,dd,ww in zip(T,d,W)]);L=np.where(T>Tm,W-V,0.)
 u=rng.normal(size=(m.n,3))*10;u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
 q=state(d+W,T,W,V,L,m,pp,u);q,T=phase(q,pp);s=surface_state(rng.uniform(.1,.5,m.n),Ts,Ts,m,pp,Cs,Cd);dt=30.;k=1e-8;lam=1e-5
 a,b,f=exchange(q,s,m,pp,dt,Cs,Cd,k,lam)
 # Independent first-stage analytic condensed withdrawal and second-stage donor momentum.
 ice=q[:,5]-q[:,6]-q[:,7];liq=q[:,7];fi=ice*(-expm1(-lam*dt));fl=liq*(-expm1(-lam*dt));mi=(fi+fl)[:,None]*u
 # At this step, withdrawal of co-moving condensate preserves u exactly; later vapour donor carries same u.
 mv=np.maximum(f['grant'],0)[:,None]*u;expected=mi+mv
 dJ=cold.jrel(m,expected);momerr=np.max(abs(q[:,1:4]-a[:,1:4]-expected));djerr=np.max(abs(b[:,3]-s[:,3]-dJ))
 Eerr=np.max(abs((a[:,4]+b[:,1]+b[:,2])-(q[:,4]+s[:,1]+s[:,2])))
 Jerr=np.max(abs(j(a,b,pp)-j(q,s,pp)));Werr=np.max(abs(a[:,5]+b[:,0]-q[:,5]-s[:,0]));Derr=np.max(abs(a[:,0]-a[:,5]-q[:,0]+q[:,5]))
 scale=max(np.max(abs(j(q,s,pp))),1.)
 assert momerr<1e-9 and djerr<1e-5 and Eerr<1e-6 and Jerr/scale<1e-14 and Werr<1e-10 and Derr<1e-10
 records.append(dict(warm=bool(j0%2==0),deposition=int(np.sum(f['grant']>0)),evaporation=int(np.sum(f['grant']<0)),ice=int(np.sum(fi>0)),liquid=int(np.sum(fl>0)),momentum_error=float(momerr),relative_impulse_error=float(djerr),Eerror=float(Eerr),Jrelative=float(Jerr/scale),water_error=float(Werr),dry_error=float(Derr)))
print(json.dumps(records,indent=2))
