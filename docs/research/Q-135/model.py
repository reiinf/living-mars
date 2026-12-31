"""Q135 entropy-certified finite vertical loaded packet (Q129 interface).
No external work/heat reservoir; old .08 pressure relaxation is upper bound only.
"""
from pathlib import Path
import sys,importlib.util,math,numpy as np,json,hashlib,time
P=Path(__file__).parent.resolve();D=P.parent
spec=importlib.util.spec_from_file_location('q135_q129',D/'Q-129/model.py');q129=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q129;spec.loader.exec_module(q129)
q=q129.q;x=q129.x;m=q129.m;W=q129.W;C=q129.C;N=q129.N;G=q.G;R=q.R;CP=q.CP;TR=q.TR;gam=q.gam
OLD_VERTICAL=q129.vertical
L=np.longdouble

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def intensive(A,T):
 c,i,f,h=(L(a)for a in A);t=L(T);n=c+L(gam)*i
 if n<=0:raise ValueError('finite packet gas')
 # thermal+ideal gas mixing chemical part; omit integrated pressure term.
 gas=L(CP)*np.log(t)-L(q.hg(T))/t
 muC=(gas-L(R)*np.log(c/n)) if c else L(np.inf)
 muI=(gas-L(R)*L(gam)*np.log(L(gam)*i/n)) if i else L(np.inf)
 solid=None
 return (L(1)/t,muC,muI,solid)
def pressure_receiver_prime(Ps,Pi,receiver):
 Ps=L(Ps);Pi=L(Pi)
 if receiver==1:return L(1)/Pi
 a=(Ps-Pi)/Pi
 if a< L(1e-4):
  # ( (1+a) log(1+a)-a )/a², alternating series near zero.
  b=L(0);pow=L(1)
  for k in range(2,12):b+=((-1)**k)*pow/L(k*(k-1));pow*=a
  return b/Pi
 return ((1+a)*np.log1p(a)-a)/(Pi*a*a)

def geometry(A):return q.geom(A)

def proposal(A,h,full=None):
 """Finite pure-donor trajectory; certification uses concavity of thermal+
 mixing entropy at fixed reference and monotonic pressure term derivative.
 f=.08 target and 6h timescale retained only as maximum proposed transfer.
 """
 A=np.asarray(A,float);A0=A.copy();z=q.geom(A);mass=z['mass'];d=(q129.FRACTION*mass.sum()-mass[0])*(-math.expm1(-q129.RATE*h));src=int(d>=0);dst=1-src;amount=abs(d)
 if not 0<=amount<mass[src]:raise ValueError('finite vertical proposed packet donor')
 pack=A[src]*(amount/mass[src]);delta=np.zeros_like(A);delta[src]=-pack;delta[dst]=pack
 # Fixed Ps, changing Pi, fixed donor composition n/m. For pressure entropy
 # -R Σ n_j <ln p>_mass, donor-proportional part integrates over complete
 # unchanged pressure column. Only receiver anomaly κ contributes dS_p/dλ.
 ml=mass[src];sigma=(L(A[src,0])+L(gam)*L(A[src,1]))/L(ml)
 kap=L(A[dst,0])+L(gam)*L(A[dst,1])-sigma*L(mass[dst]);dPi=L(G)*(L(amount) if dst==1 else -L(amount));Ps=L(G)*L(mass.sum())
 info=dict(proposed=float(d),actual=0.,fraction=0.,donor=src,receiver=dst,packet=np.zeros(4).tolist(),mode='zero_request',entropy0=0.,derivative0=0.,derivativeEnd=0.,certMin=0.,evals=0,certIntervals=0,rejectedIntervals=0,pressureAnomaly=float(kap),work=0.,massPhi=0.,interfaceError=0.,energyError=0.,speciesError=0.,packetPV=0.,packetInternal=0.,packetGasH=0.,packetSolidSensible=0.,packetSolidLatent=0.,proof=[],reason=None)
 if amount==0:return A0,info
 # A particle entering a layer outside 85..200K has an unsupported mixed
 # path at arbitrarily small λ. This vertical correction reuses NO hot-solid
 # EOS and performs no additional phase projection. Horizontal Q129 warm
 # receiver bridge remains the separate tested process. Hold unchanged.
 T0=z['t'];
 if pack[2]>0 and not 85-1e-10<=T0[dst]<=200+1e-10:
  info.update(mode='domain_blocked',reason='solid recipient outside 85..200K at opening');return A0,info
 # Derivative calculation for the affine path. Donor T constant; recipient
 # T is monotone between both donor temperatures while caloric branch valid.
 # No need to evaluate unsupported old endpoint to reject a finite prefix.
 cache={};evalCount=0
 def evaluate(t):
  nonlocal evalCount
  t=float(t)
  if t in cache:return cache[t]
  B=A0+t*delta
  try:
   zz=q.geom(B);T=zz['t'][dst];a=zz['t'][src];r=intensive(B[dst],T);s=intensive(B[src],a)
   ft=L(pack[3])*(r[0]-s[0])
   for k in (0,1):
    if pack[k]>0:ft+=L(pack[k])*(r[k+1]-s[k+1])
   if pack[2]>0:
    if not 85-1e-10<=T<=200+1e-10 or not 85-1e-10<=a<=200+1e-10:raise ValueError('solid caloric packet derivative support')
    # hs=hg-L, hence its chemical entropy contribution includes latent.
    ft+=L(pack[2])*(L(q.Ssolid(T))-L(q.hs(T))/L(T)-L(q.Ssolid(a))+L(q.hs(a))/L(a))
   # Use exact loaded mass pressure coordinate; composition anomaly constant.
   pp=L(G)*(L(mass[1])+L(t)*(L(amount)if dst==1 else -L(amount)));pt=-L(R)*kap*pressure_receiver_prime(Ps,pp,dst)*dPi
   rec=(B,ft,pt,None)
  except (ValueError,FloatingPointError) as e:rec=(None,L(0),L(0),str(e))
  evalCount+=1;cache[t]=rec;return rec
 start=evaluate(0.)
 if start[3] is not None:info.update(mode='domain_blocked',reason=start[3],evals=evalCount);return A0,info
 d0=start[1]+start[2];info['derivative0']=float(d0)if np.isfinite(d0)else None
 if d0<0 or np.isnan(d0):
  info.update(mode='entropy_blocked',reason='nonpositive admissible direction derivative at opening',evals=evalCount);return A0,info
 # For preserved donor composition, pressure derivative is monotonic (L''<0).
 # F' thermal+mix is non-increasing (positive heat capacities and concave gas
 # mixing). Thus for interval [a,b], F'(b)+min(P'(a),P'(b)) bounds derivative
 # from below, not merely checking two endpoints of total S. Require >=0.
 # We certify prefix left-to-right; no crossing disallowed/unsupported interval.
 proof=[];certified=0;rejected=0;mincert=L(np.inf);maxeval=256;maxdepth=18;terminalReason=None
 def prefix(a,b,depth=0):
  nonlocal certified,rejected,mincert,terminalReason
  aa=evaluate(a);bb=evaluate(b)
  if aa[3] is None and bb[3] is None:
   lo=bb[1]+min(aa[2],bb[2]);# Theoretical concavity; positive numeric guard.
   if np.isfinite(lo) and lo>=0:
    certified+=1;mincert=min(mincert,lo);proof.append([float(a),float(b),float(lo)]);return b
   # If derivative itself negative at the left endpoint, cannot advance.
   if aa[1]+aa[2]<0:rejected+=1;terminalReason='negative derivative at first unresolved interval';return a
  if depth>=maxdepth or evalCount>=maxeval:
   rejected+=1;terminalReason=bb[3] or 'last interval not certified within finite subdivision';return a
  mid=.5*(a+b);v=prefix(a,mid,depth+1)
  return prefix(mid,b,depth+1) if v==mid else v
 lam=prefix(0.,1.);info.update(evals=evalCount,certIntervals=certified,rejectedIntervals=rejected,certMin=float(mincert)if np.isfinite(mincert)else 0.,fraction=float(lam),proof=proof)
 if lam<=0:info.update(mode='entropy_blocked' if 'caloric'not in (terminalReason or '') else 'domain_blocked',reason=terminalReason);return A0,info
 B=evaluate(lam)[0]
 # Full endpoint bitwise Q129 if supplied; all physical audits applied below.
 if lam==1. and full is not None:B=np.asarray(full,float).copy()
 zz=q.geom(B);S0=x.entropy_air(A0);S1=x.entropy_air(B);ds=S1-S0;err=float(np.max(abs(B.sum(0)-A0.sum(0))));errSpec=float(np.max(abs(B[:,:3].sum(0)-A0[:,:3].sum(0))));piv=z['p'][1];piw=zz['p'][1];w=.5*(piv+piw)*(zz['z']-z['z']);phi=.5*(z['z']+zz['z'])*(piw-piv);de=zz['E']-z['E'];dh=B[:,3]-A0[:,3];er=float(np.max(abs(de-dh-np.array([-w-phi,w+phi]))))
 if ds<-1e-7 or errSpec>1e-9 or err>2e-6 or er>2e-6 or np.min(B[:,:3])<0:
  info.update(mode='fail closed',reason='final physical packet ledger or entropy guard',fraction=0.);return A0,info
 derEnd=evaluate(lam)[1]+evaluate(lam)[2];tr=pack*lam;Tsrc=float(T0[src]);gasH=(tr[0]+tr[1])*q.hg(Tsrc);solS=tr[2]*q.hg(Tsrc);latent=-tr[2]*q.latent(Tsrc)if tr[2]>0 else 0.;pv=R*(tr[0]+gam*tr[1])*Tsrc
 if abs(gasH+solS+latent-tr[3])>2e-6 or abs(phi-G*(zz['mass'][1]-z['mass'][1])*.5*(zz['z']+z['z']))>2e-6:info.update(mode='fail closed',reason='packet H/pV/pressure-mass book',fraction=0.);return A0,info
 info.update(mode='full'if lam==1. else 'limited',reason=terminalReason,actual=float(d*lam),packet=tr.tolist(),entropy0=float(ds),derivativeEnd=float(derEnd)if np.isfinite(derEnd)else None,work=float(w),massPhi=float(phi),interfaceError=er,energyError=err,speciesError=errSpec,packetPV=float(pv),packetInternal=float(tr[3]-pv),packetGasH=float(gasH),packetSolidSensible=float(solS),packetSolidLatent=float(latent))
 return B,info

CALLS=[]
def vertical(A,h):
 Bfull,_,_=OLD_VERTICAL(A,h);B=A.copy();infos=[];gross=0.
 for j in range(N):
  b,i=proposal(A[j],h,Bfull[j]);B[j]=b;infos.append(i);gross=max(gross,abs(i['actual'])/A[j,i['donor'],:3].sum())
  if i['mode']=='fail closed':raise ValueError(f'band{j} entropy vertical physical guard: '+str(i))
 e=float(np.max(abs(B.sum(1)-A.sum(1))/np.maximum(1.,abs(A).sum(1))))
 CALLS.append(infos)
 if np.any(B[:,:,:3]<0) or e>2e-13:raise ValueError('new vertical finite stock guard')
 return B,e,float(gross)

def step(*args,**kwargs):
 CALLS.clear();previous=q129.vertical;q129.vertical=vertical
 try:B,U,M,s,st,keys=q129.step(*args,**kwargs)
 finally:q129.vertical=previous
 assert len(CALLS)==2
 return B,U,M,s,st,keys,[list(i)for i in CALLS]

def pilot():
 r=json.loads((D/'Q-129/north337.json').read_text());v=np.load(D/'Q-129'/r['archive'])['states'][-1];A,U,M=q129.unpack(v);ii=r['trialFailures'][-1][1]
 for h in (75,600,1200):
  t=time.process_time()
  try:B,V,Z,s,st,keys,calls=step(A,U,M,h,q129.SOL[ii],strict=True);print(h,s['transportSmin'],s['densityPost'],[(c[-1]['mode'],c[-1]['proposed'],c[-1]['actual'],c[-1]['entropy0'],c[-1]['derivative0'])for c in calls],time.process_time()-t,flush=True)
  except ValueError as e:print(h,'FAIL',str(e),flush=True)
if __name__=='__main__':pilot()
