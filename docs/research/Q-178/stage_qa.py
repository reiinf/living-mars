"""Independent actual global stage audit using archived preheat and stored applied moments."""
import numpy as np,math,json,hashlib,sys
from scan import K,preheat
import accelerator as A
P=A.P;D=A.D
import importlib.util
sp=importlib.util.spec_from_file_location('q178_compact',P/'compact.py');cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);load_chunks=cm.load
def main(mode):
 name='tailbroad';a=preheat(name);I,N=a['I'],a['N'];r=K.radius(I,N)*1e6;area=N*np.pi*(r*1e-6)**2;m,z,*_=K.C.q101.inputs();orig=dict(np.load(D/'Q-168/tailbroad-first.npz'));v=dict(np.load(P/f'{name}-{mode}-state.npz'));R=json.load(open(P/f'{name}-{mode}.json'));keys=sorted((hashlib.sha256(a['q'][c].tobytes()+I[c].tobytes()+N[c].tobytes()).hexdigest(),c)for c in np.flatnonzero(np.any(I>0,axis=(1,2))));chunks=load_chunks(mode);rows=np.concatenate([x['rows']for x in chunks]);M=np.concatenate([x['mom']for x in chunks]);cols=np.load(P/f'{name}-{mode}-columns.npz')['cols'];assert len(rows)==np.count_nonzero(I>0) and len(cols)==len(keys);T=a['T'];record=orig['record'];S=K.C.q101.q83.sun(m,record);Ts,*_=K.C.ground.surface_decode(a['s'],K.p,K.C.CS,K.C.CD);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 # Independent exact additive sums; compare original archived Q168 applied
 # correction, not just stand-alone properties. 
 _,g=K.K138.geom(a['q'],z,K.p);sr,ar,olr,pr=K.C.spectral(a['q'],g,Ts,K.p);ASR=(1-alb)*S;frac=a['q'][:,:,0]-a['q'][:,:,5];frac/=frac.sum(axis=1)[:,None]
 checks=0;maxcalc=maxdelta=maxenergy=maxsw=0.;big=[]
 for idx,(_,c)in enumerate(keys):
  ra=rows[rows[:,0]==idx];ma=M[rows[:,0]==idx];actual=np.argwhere(I[c]>0);assert np.array_equal(ra[:,4:6].astype(int),actual);total=np.zeros((2,37,3));used=0.
  for row,mm in zip(ra,ma):
   _,tt,rr,aa,j,k,kind,cost=row;j,k=int(j),int(k);assert np.allclose((tt,rr,aa),(T[c,j],r[c,j,k],area[c,j,k]),rtol=2e-14,atol=0.);assert A.old.passive(mm);total[j]+=aa*mm;used+=cost;checks+=115
   if rr>100:big.append(dict(cell=int(c),r=rr,kind=next(n for n,code in R['kinds'].items()if code==kind),area=aa))
  assert used<=A.BUDGET+1e-18;assert abs(A.BUDGET-used-cols[idx,-1])<1e-18
  flux=K.L.flux_moments(float(Ts[c]),T[c],a['q'][c],total,float(S[c]),float(S[c]/record[3]),float(alb[c]));maxcalc=max(maxcalc,float(np.max(abs(flux-cols[idx,:8]))));maxsw=max(maxsw,float(np.max(abs(total[:,0,0]-v['optTau'][c]))));maxenergy=max(maxenergy,abs(float(flux[:4].sum())),abs(float(flux[4:].sum()-S[c])))
  clear=np.r_[sr[c],ar[c],olr[c],.92*ASR[c],.08*ASR[c]*frac[c],S[c]-ASR[c]]
  maxdelta=max(maxdelta,float(np.max(abs(record[0]*(flux-clear)-v['optDelta'][c]))));checks+=16
 assert maxcalc<1e-9 and maxdelta<1e-6 and maxsw<1e-10 and maxenergy<1e-8
 Aarea=m.area.astype(np.longdouble)
 def book(q,s):
  return Aarea@np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0])),axis=1).astype(np.longdouble)
 def count(N,U,Ng):
  return Aarea@(N.reshape(m.n,2,2,3).sum(axis=(1,3))+U.sum(axis=(1,3))+Ng.reshape(m.n,2,3).sum(axis=2)).astype(np.longdouble)
 b0=book(orig['q0'],orig['s0']);b1=book(v['q'],v['s']);toa=Aarea@(v['ASR']-v['OLR']).astype(np.longdouble);err=(b1-b0-[0,0,toa])/np.maximum(1,abs(b0));n0=count(orig['N0'],orig['U0'],orig['Ng0']);n1=count(v['N'],v['U'],v['Ng']);nn=(n1-n0)/np.maximum(1,abs(n0));assert np.max(abs(err))<2e-10 and np.max(abs(nn))<2e-12
 assert all(np.all(v[k]>=0)for k in ('I','N','U','Ng'));assert np.max(abs(v['q'][:,:,5]-v['q'][:,:,6]-v['I'].sum(axis=2)))<1e-14
 out=dict(mode=mode,checks=checks,columns=len(keys),cohorts=len(rows),maxIndependentColumnFlux=maxcalc,maxIndependentAppliedDelta=maxdelta,maxIndependentSWDepth=maxsw,maxSWLWClosure=maxenergy,globalDryWaterEnergyResidual=np.asarray(err,float).tolist(),originNResidual=np.asarray(nn,float).tolist(),large=big,globalAxial='not independently re-evaluated: actual archived terrain ledger hash only; dynamics untouched')
 (P/f'{mode}-stage-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(out,flush=True)
if __name__=='__main__':main(sys.argv[1])
