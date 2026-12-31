"""Finite isobaric parcel research: conditional heterogeneous activation and kinetic growth envelope."""
from pathlib import Path
import sys,importlib.util,math,json,glob,hashlib
from dataclasses import replace
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q137q108',D/'Q-108/model.py');q108=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q108;spec.loader.exec_module(q108)
th=q108.th;p=q108.p
RHO=917.;SIGMA=.109;FRACTION=.01;TMIN=189.;TMAX=215.;D0=1.654e-5;PREF=101325.
# Formula follows Q45, deliberately independently scalar-evaluated in this module.
def psat(T):return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
def latent(T):return p.Rv*(5723.265+3.53068*T-.00728332*T*T)
def hv(T):return p.vapour_offset+p.href+p.cpv*T
def hi(T):return hv(T)-latent(T)
def h(T,d,w,i):return p.cp*d*T+(w-i)*hv(T)+i*hi(T)
def temp(H,d,w,i):
 T=(H-w*(p.vapour_offset+p.href)+i*latent(210))/(p.cp*d+p.cpv*w)
 for _ in range(5):T-=(h(T,d,w,i)-H)/(p.cp*d+p.cpv*w-i*p.Rv*(3.53068-2*.00728332*T))
 if not 155<=T<=273.16 or abs(h(T,d,w,i)-H)>1e-6:raise ValueError('outside ice-only caloric domain')
 return T
def critical(T,gate):
 if not TMIN<=T<=TMAX:return None
 # AIDA published approximate endpoints; interpolation is a scenario, not measured curve.
 if gate=='AIDA':return 1.1+(215-T)*.8/26
 # conservative 1.7 sensitivity (above 1.7 observed @203 K, not a universal bound)
 if gate=='high':return max(1.7,1.1+(215-T)*.8/26)
 raise ValueError('gate')
def pv(Pa,d,v):return Pa*p.Rv*v/(p.R*d+p.Rv*v)
def radius(i,N,r0):return (r0**3+max(0.,i)/(4*math.pi/3*RHO*N))**(1/3) if N>0 else 0.
def pressure_eq(T,r):return psat(T)*math.exp(2*SIGMA/(RHO*p.Rv*T*r)) if r else psat(T)
def flux(T,Pa,d,w,i,N,r0,alpha):
 if N==0 or alpha==0:return 0.
 r=radius(i,N,r0);delta=pv(Pa,d,w-i)-pressure_eq(T,r);D=D0*(T/273.15)**1.5*PREF/Pa
 # Series resistance with continuum diffusion and free-molecular collision;
 # particle/air same T, no separate heat-transfer resistance: conditional optimistic envelope.
 kinetic=4*math.pi*r*r*alpha/math.sqrt(2*math.pi*p.Rv*T)
 diffusion=4*math.pi*r*D/(p.Rv*T)
 return N*delta/(1/kinetic+1/diffusion)
def decode(q,Pa):
 d=q[0]-q[5];w=q[5];i=w-q[6]-q[7];H=q[4]-.5*np.dot(q[1:4],q[1:4])/q[0]
 if q[7]>1e-12 or min(w,i)<-1e-12:raise ValueError('ice-only finite parcel')
 i=max(0.,i);T=temp(H,d,w,i)
 return d,w,i,H,T

def run(q,Pa,seconds,dt,*,n=.2,r0=.8e-6,alpha=1.,gate='AIDA',cool=0.,seed='none',return_heat=False,cool_until=1200.):
 if not(0<=n<=3 and .12e-6<=r0<=1.6e-6 and 0<=alpha<=1 and Pa>0 and seconds>0 and dt>0):raise ValueError('scenario domain')
 d,w,i,H0,T0=decode(q,Pa);Ntotal=n*1e6*(p.R*d+p.Rv*(w-i))*T0/Pa
 if i>0 and (seed!='all' or Ntotal<=0):raise ValueError('existing ice requires explicit conditional nucleus inventory')
 N=Ntotal if i>0 else 0.;spent=N;H=H0;ledger=0.;peak=0.;rows=[];qout=q.copy();i0=i
 def row(t):
  T=temp(H,d,w,i);r=radius(i,N,r0);S=pv(Pa,d,w-i)/psat(T);return [t,H,T,i,w-i,N,Ntotal-spent,spent,r,S,ledger,flux(T,Pa,d,w,i,N,r0,alpha),Pa,critical(T,gate) or -1.]
 rows.append(row(0.));t=0.
 while t<seconds-1e-10:
  ds=min(dt,seconds-t);T=temp(H,d,w,i)
  # Explicit prescribed energy removal/addition history, not water. Optional reversed heat.
  Q=cool*max(0.,min(t+ds,cool_until)-t)
  if return_heat:Q-=cool*max(0.,min(t+ds,seconds)-max(t,seconds-cool_until))
  H+=Q;ledger+=Q;T=temp(H,d,w,i);S=pv(Pa,d,w-i)/psat(T)
  crit=critical(T,gate)
  # Only one conditional 1% response event from original inventory; not 1% per step.
  if N==0 and spent==0 and crit is not None and S>=crit and S>pressure_eq(T,r0)/psat(T) and Ntotal>0:
   N=FRACTION*Ntotal;spent=N
  if N>0:
   def rhs(x):
    tx=temp(H,d,w,x);return flux(tx,Pa,d,w,x,N,r0,alpha)
   f=rhs(i)
   if f>0 and i<w:
    # Find thermodynamic equilibrium before integrating; no crossing even stiff.
    # Q49 flat equilibrium is an upper bound; bracketing over all water may warm too far.
    qq=q.copy();qq[4]=H+.5*np.dot(q[1:4],q[1:4])/q[0];eq,_=q108.project_layer(qq[None],np.array([Pa/p.g]));bound=max(i,w-eq[0,6]);
    if bound>i:
     end=brentq(lambda x:x-i-ds*rhs(x),i,bound,xtol=1e-16) if bound-i>1e-16 else i
    else:end=i
   elif f<0 and i>0:
    F=lambda x:x-i-ds*rhs(x)
    # Ice-free endpoint if net sublimation can fully consume mantle.
    end=0. if F(0)>=0 else brentq(F,0.,i,xtol=1e-16)
   else:end=i
   i=min(max(end,0.),w);peak=max(peak,i)
   if i==0 and f<0:N=0.;spent=0. # fully evaporated mantle, returns original reservoir; can reactivate later.
  t+=ds;rows.append(row(t))
 arr=np.array(rows);qout[4]=H+.5*np.dot(q[1:4],q[1:4])/q[0];qout[6]=w-i
 eq,Te=q108.project_layer(qout[None],np.array([Pa/p.g]));return arr,qout,eq[0],float(Te[0])
COL=['seconds','H','T','ice','vapour','activeN_m2','unusedN_m2','allocatedN_m2','r','Sflat','externalQ','instantFlux','Pbase','criticalS']
def source_rows():
 files=sorted(list((D/'Q-114').glob('cold_unseeded-stage*.npz'))+list((D/'Q-126').glob('*stage*.npz')))
 rows=[];names=[]
 for f in files:
  names.append(str(f.relative_to(D)))
  with np.load(f) as a:
   q=a['post_q'];T=a['post_T'];delta=a['h_phase_delta'][:,:,1]
   for c in range(len(q)):
    for l in range(2):
     row=q[c,l].copy();Pa=p.g*(q[c,:,0].sum() if l==0 else row[0]);w=row[5]
     if w<=0 or row[7]>0:continue
     d,w,i,H,t=decode(row,Pa);S=pv(Pa,d,w-i)/psat(t)
     rows.append([len(names)-1,c,l,Pa,t,S,w,i,delta[c,l],*row])
 return names,np.array(rows)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def main():
 names,rows=source_rows();print('rows',rows.shape)
 # Actual stage maximum in each unseeded run; seeded vapor-only and seeded ice separate.
 pairs=[('q114',1,106,1),('q126_3h',11,106,1),('q126_sol',20,284,1),('q126_seed_vap',6,275,1)]
 seed=rows[(rows[:,0]==6)&(rows[:,2]==1)];seed=seed[np.argmax(seed[:,7])];pairs.append(('q126_seed_ice',int(seed[0]),int(seed[1]),1))
 sel=np.stack([rows[(rows[:,0]==a)&(rows[:,1]==b)&(rows[:,2]==c)][0] for _,a,b,c in pairs]);results=[];arrs={};configs=[]
 for idx,(label,*_) in enumerate(pairs):
  row=sel[idx];q=row[9:];Pa=row[3];d,w,i,H,T=decode(q,Pa)
  if i>0:
   variants=[('actual_seed_n02',0.,.2,1.,'AIDA',False,20),('actual_seed_n1',0.,1.,1.,'AIDA',False,20)]
  else:
   # True archived opening + isobaric externally cooled to 189–210K, no moisture addition.
   target=189.5 if idx==0 else 195. if idx in (1,2) else 200.
   C=(h(target,d,w,i)-H)/1200.
   variants=[('actual_no_cooling',0.,1.,1.,'AIDA',False,20),('cooled_n0',C,0.,1.,'AIDA',False,20),('cooled_n02',C,.2,1.,'AIDA',False,20),('cooled_n1',C,1.,1.,'AIDA',False,20),('cooled_n1_slow',C,1.,.01,'AIDA',False,20),('cooled_n1_high',C,1.,1.,'high',False,20),('cooled_n1_halfdt',C,1.,1.,'AIDA',False,10),('cooled_n1_reverse',C,1.,1.,'AIDA',True,20)]
  for name,C,n,alpha,g,rev,dt in variants:
   key=label+'_'+name;cfg=dict(n=n,r0=.8e-6,alpha=alpha,gate=g,cool=C,seed='all' if i>0 else 'none',return_heat=rev,cool_until=1200.)
   a,qf,eq,Te=run(q,Pa,4800.,dt,**cfg);arrs[key]=a;arrs[key+'_qfinal']=qf;arrs[key+'_eq']=eq
   cfgs=dict(key=key,index=idx,seconds=4800.,dt=dt,kwargs=cfg)
   res=dict(**cfgs,initialT=T,initialIce=i,initialVapor=w-i,finalT=float(a[-1,2]),peakIce=float(a[:,3].max()),finalIce=float(a[-1,3]),eqIce=float(w-eq[6]),eqT=Te,finalN=float(a[-1,5]),finalRadius=float(a[-1,8]),maxS=float(a[:,9].max()),firstActivation=float(a[np.flatnonzero(a[:,5]>0)[0],0]) if np.any(a[:,5]>0) else None,externalHeat=float(a[-1,10]),energyResidual=float(np.max(abs(a[:,1]-a[0,1]-a[:,10]))),waterResidual=float(np.max(abs(a[:,3]+a[:,4]-w))))
   results.append(res);print(key,'peak',res['peakIce'],'final',res['finalIce'],'eq',res['eqIce'],'r',res['finalRadius'],flush=True)
 # Source ledger summary counts and exact five openings, no duplicate full prior archives.
 groups=[]
 for j,name in enumerate(names):
  r=rows[rows[:,0]==j];u=r[r[:,7]<1e-12];g=r[(r[:,4]>=189)&(r[:,4]<=215)];groups.append(dict(path=name,sha256=sha(D/name),wet=len(r),vaporOnly=len(u),labT=len(g),SmaxVaporOnly=float(u[:,5].max()) if len(u) else None,basePressureRange=[float(r[:,3].min()),float(r[:,3].max())] if len(r) else []))
 arrs['openings']=sel;arrs['names']=np.array(names);np.savez_compressed(P/'states.npz',**arrs)
 out=dict(scope='conditional finite isobaric parcel, no calibration',columns=COL,groups=groups,totalWet=len(rows),cases=results,pairs=pairs,sourceHashes={str(f.relative_to(D)):sha(f) for f in [D/'Q-108/model.py',D/'Q-49/sphere/thermo.py',D/'Q-45/thermo/thermo.py',D/'Q-131/results.json',P/'model.py']})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
