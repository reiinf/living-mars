"""Finite size cohorts from actual inherited I,N; Q137 shared phase,Q155 drag,Q143 finite columns."""
from pathlib import Path
import sys,importlib.util,math,json,hashlib
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,f):
 s=importlib.util.spec_from_file_location(name,f);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
Q155=load('q161_q155',D/'Q-155/model.py');Q=Q155.Q;micro=Q.micro;p=Q.p;rho=micro.RHO;r0=Q.r0;coef=4*math.pi/3*rho

def init(q,N,variance,bins):
 """Finite GH approximation to lognormal mantle-radius law; normalize exact total mantle volume."""
 I=Q.geometry(q)['I'];N=np.asarray(N,float)
 if np.any((I>0)&(N<=0)) or np.any((I<=0)&(N>0)):raise ValueError('exact inherited active population required')
 if variance==0:
  return I[:,None].copy(),N[:,None].copy()
 if not 0<variance<=.6 or bins not in (3,5,9):raise ValueError('conditional source variance grid')
 x,w=np.polynomial.hermite.hermgauss(bins);w=w/math.sqrt(math.pi);w/=sum(w);f=np.exp(math.sqrt(2*math.log1p(variance))*x);v=w*f**3;v/=sum(v)
 # Two origin blocks: do not artificially merge originally different upper/lower distributions.
 B=np.zeros((2,2*bins));M=B.copy()
 for j in range(2):
  B[j,j*bins:(j+1)*bins]=I[j]*v;M[j,j*bins:(j+1)*bins]=N[j]*w
 return B,M

def radius(I,N):
 return np.where(N>0,np.cbrt(r0**3+np.divide(I,coef*N,out=np.zeros_like(I),where=N>0)),0.)
def moments(I,N):
 r=radius(I,N);out=[]
 for j in range(2):
  mask=(I[j]>0)&(N[j]>0)
  if not np.any(mask):out.append([0.,0.,0.,0.,0.]);continue
  rr=r[j,mask];n=N[j,mask];m2=n@rr**2;m3=n@rr**3;m4=n@rr**4;out.append([m3/m2,m4*m2/m3**2-1,rr.min(),rr.max(),n@rr/sum(n)])
 return np.array(out)
def validate(q,I,N):
 m=Q.geometry(q);r=radius(I,N)
 if np.max(abs(m['I']-I.sum(axis=1)))>1e-12 or np.any((I<0)|(N<0)) or np.any((I>0)&(N<=0)):raise ArithmeticError('cohort mass ledger or missing N')
 for j,k in zip(*np.where((I>0)&(N>0))):Q155.drag(float(m['T'][j]),float(m['P'][j]),float(r[j,k]))
 return m,r

def phase(q,I,N,U,dt,alpha,reverse=False):
 q=q.copy();I=I.copy();N=N.copy();U=U.copy();dI=np.zeros_like(I);released=np.zeros_like(I);m=Q.geometry(q)
 for j in range(2):
  d,w,H,Pa=m['d'][j],q[j,5],m['H'][j],m['P'][j];ids=np.flatnonzero(N[j]>0)
  if reverse:ids=ids[::-1]
  # One common flat-equilibrium total bound at same H/P. Does not project phase.
  if len(ids):
   eq,_=micro.q108.project_layer(q[j:j+1],np.array([Pa/p.g]));eqI=w-eq[0,6]
  for k in ids:
   i=I[j,k];other=I[j].sum()-i;ne=N[j,k];we=w-other
   def rate(x):return micro.flux(micro.temp(H,d,w,other+x),Pa,d,we,x,ne,r0,alpha)
   f=rate(i);F=lambda x:x-i-dt*rate(x)
   if f>0 and i<we:
    b=max(i,min(we,eqI-other));new=brentq(F,i,b,xtol=1e-16) if b-i>1e-16 else i
   elif f<0 and i>0:new=0. if F(0)>=0 else brentq(F,0,i,xtol=1e-16)
   else:new=i
   if new<=1e-16 and f<0:new=0.;released[j,k]=N[j,k];U[j]+=N[j,k];N[j,k]=0.
   I[j,k]=new;dI[j,k]=new-i
  q[j,6]=w-I[j].sum()
 return q,I,N,U,dI,released

def settle(q,s,I,N,Ng,xyz,rad,dt,fall=True):
 q=q.copy();s=s.copy();I=I.copy();N=N.copy();Ng=Ng.copy();m,r=validate(q,I,N);M=I.copy();B=N.copy();F=np.zeros_like(I);Fn=F.copy();vel=F.copy();Re=F.copy()
 # Simultaneous donor fractions evaluated before any incoming particle packets.
 for j,k in zip(*np.where((I>0)&(N>0))):
  d=Q155.drag(float(m['T'][j]),float(m['P'][j]),float(r[j,k]));vel[j,k]=d['v'];Re[j,k]=d['Re'];frac=-math.expm1(-d['v']*m['fac'][j]*dt) if fall else 0.;F[j,k]=M[j,k]*frac;Fn[j,k]=B[j,k]*frac
 for j in (1,0):
  v=Q.packet(float(F[j].sum()),m,j);q[j]-=v;I[j]-=F[j];N[j]-=Fn[j]
  if j==1:q[0]+=v;I[0]+=F[1];N[0]+=Fn[1]
  else:s[0]+=v[0];s[1]+=v[4];s[3]+=rad*np.cross(xyz,v[1:4])[2];Ng+=Fn[0]
 return q,s,I,N,Ng,F,Fn,vel,Re

def run(q,s,N0,U0,Ng0,z,xyz,rad,alpha,seconds,dt,variance,bins,fall=True):
 q=q.copy();s=s.copy();U=U0.copy();I,N=init(q,N0,variance,bins);Ng=np.zeros(I.shape[1]);totalN=N.sum()+U.sum()+Ng0;B0=Q.book(q,s,z,xyz,rad);t=0.;hist=[];Qs=[];Ss=[];Is=[];Ns=[];Us=[];Gs=[];res=[];flows=[];reason=None
 def snap():
  m=Q.geometry(q);M=moments(I,N);hist.append([t,*m['T'],*m['P'],*M.ravel()]);Qs.append(q.copy());Ss.append(s.copy());Is.append(I.copy());Ns.append(N.copy());Us.append(U.copy());Gs.append(Ng.copy());res.append([*(Q.book(q,s,z,xyz,rad)-B0),N.sum()+U.sum()+Ng.sum()+Ng0-totalN])
 snap()
 while t<seconds-1e-10:
  ds=min(dt,seconds-t)
  try:
   validate(q,I,N);a,i,n,u,di,rel1=phase(q,I,N,U,ds/2,alpha);a,b,i,n,ng,F,Fn,vel,Re=settle(a,s,i,n,Ng,xyz,rad,ds,fall);a,b,ex=Q.exchange(a,b,xyz,rad,ds,3e-7);a,i,n,u,dj,rel2=phase(a,i,n,u,ds/2,alpha,True);validate(a,i,n)
  except (ValueError,ArithmeticError) as e:reason=str(e);break
  q,s,I,N,U,Ng=a,b,i,n,u,ng;t+=ds;flows.append([ds,*di.ravel(),*dj.ravel(),*rel1.ravel(),*rel2.ravel(),*F.ravel(),*Fn.ravel(),*vel.ravel(),*Re.ravel(),*ex]);snap()
 return dict(q=np.array(Qs),s=np.array(Ss),I=np.array(Is),N=np.array(Ns),U=np.array(Us),Ng=np.array(Gs),hist=np.array(hist),res=np.array(res),flow=np.array(flows).reshape(-1,3+16*I.shape[1])),reason

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
@__import__('functools').lru_cache(maxsize=1)
def optical_module():return load('q161_q144',D/'Q-144/model.py')
def optics(q,I,N):
 """Actual summed Q144 spectral moments, strict full-cohort support. No heat coupled."""
 m=Q.geometry(q);r=radius(I,N);C=optical_module();O=np.zeros((2,37,3));status=[]
 for j in range(2):
  try:
   for k in np.flatnonzero(I[j]>0):
    sw,b,tail=C.properties(float(m['T'][j]),float(r[j,k]*1e6));O[j]+=N[j,k]*math.pi*r[j,k]**2*np.vstack((sw,b,tail))
   status.append('clear' if I[j].sum()==0 else 'compiled conditional')
  except (ValueError,ArithmeticError) as e:O[j]=-1.;status.append(str(e))
 return O,status

def main():
 R=json.load(open(D/'Q-155/results.json'));A=np.load(D/'Q-155/states.npz');mesh,zs,*_=Q.q114.q101.inputs();records=[];arr={}
 # Two new lower-cloud Q145 actual openings + two upper-cloud Q137/Q143 actual finite states.
 cases=['heldfast','heldslow','case6_dynamic','q126_sol_cooled_n02']
 for name in cases:
  j=next(c for c in R['cases'] if c['name']==name);cell=j['cell'];q=A[name+'_opening'];s=A[name+'_groundOpening'];N=A[name+'_NOpening'];U=A[name+'_UOpening'];Ng0=j['initialNg'];alpha=j['alpha'];arr[name+'_opening']=q;arr[name+'_groundOpening']=s;arr[name+'_NOpening']=N;arr[name+'_UOpening']=U
  # Same finite openings, 1200s/50s Q155 matched local comparison. Width .6 is explicitly stress only.
  variants=[(0.,1,50,True),(.1,5,50,True),(.2,5,50,True)]
  if name=='heldfast':variants +=[(.1,9,50,True),(.1,5,25,True),(.1,5,50,False),(.6,5,50,True)]
  for ci,(variance,bins,dt,fall) in enumerate(variants):
   key=f'{name}_{ci}';a,reason=run(q,s,N,U,Ng0,zs[cell],mesh.xyz[cell],mesh.radius,alpha,1200.,dt,variance,bins,fall);n=a['I'].shape[-1];F=a['flow'];M0=moments(a['I'][0],a['N'][0]);M1=moments(a['I'][-1],a['N'][-1]);OI,st0=optics(a['q'][0],a['I'][0],a['N'][0]);OF,st1=optics(a['q'][-1],a['I'][-1],a['N'][-1]);arr[key+'_op0']=OI;arr[key+'_op1']=OF;arr[key+'_I0']=M0;arr[key+'_I1']=M1
   # 1+8n=settle ice F ; lower n then upper n. Phase halves 1+0n:1+4n.
   di=F[:,1:1+4*n];fallI=F[:,1+8*n+n:1+10*n].sum();groundI=F[:,1+8*n:1+9*n].sum()
   rec=dict(key=key,name=name,cell=cell,variance=variance,bins=bins,actualCohorts=n,dt=dt,fall=fall,alpha=alpha,initialNg=Ng0,accepted=float(a['hist'][-1,0]),reason=reason,initialI=a['I'][0].sum(axis=1).tolist(),finalI=a['I'][-1].sum(axis=1).tolist(),initialMom=M0.tolist(),finalMom=M1.tolist(),fallKgM2=float(fallI),settleKgM2=float(groundI),phaseSublimated=float(np.maximum(-di,0).sum()),phaseGrowth=float(np.maximum(di,0).sum()),groundVaporNet=float(F[:,-2].sum()),groundNAdded=float(a['Ng'][-1].sum()),opticalStatus0=st0,opticalStatus1=st1,SWtau0=OI[:,0,0].tolist(),SWtau1=OF[:,0,0].tolist(),maxResidual=np.max(abs(a['res']),axis=0).tolist());records.append(rec)
   for field,v in a.items():arr[key+'_'+field]=v
   print(key,rec,flush=True)
   # Durable local checkpoints per completed case; atomically replace final at end.
   (P/'partial.json').write_text(json.dumps(records,indent=2,allow_nan=False))
 # Split for size cap; group by source opening, no duplicate original raw files.
 packs=[]
 for name in cases:
  f=P/(name+'.npz');np.savez_compressed(f,**{k:v for k,v in arr.items() if k.startswith(name+'_')});assert f.stat().st_size<800000;packs.append(dict(path=f.name,sha=sha(f),bytes=f.stat().st_size))
 out=dict(scope='finite conditional ice mantle size distribution; no physical calibration',momentColumns=['r_eff_m','variance_eff','rMin_m','rMax_m','numberMeanR_m'],cases=records,packs=packs,sourceSHA={str(f.relative_to(D)):sha(f) for f in [D/'Q-155/states.npz',D/'Q-155/model.py',D/'Q-143/model.py',D/'Q-137/model.py',D/'Q-144/model.py',P/'model.py']});(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');(P/'partial.json').unlink(missing_ok=True)
if __name__=='__main__':main()
