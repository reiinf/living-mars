"""Fast independent actual accepted global tail audit without repeating 1808 Mie calculations."""
from pathlib import Path
import numpy as np,math,json,hashlib
import cohorts as K
P=K.P;m,z,*_=K.C.q101.inputs();A=m.area.astype(np.longdouble);check=0
def eq(a,b,label,atol=0.,rtol=0.):
 global check
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape;d=float(np.max(abs(a-b)));scale=max(1.,float(np.max(abs(b))));assert d<=atol+rtol*scale,(label,d);check+=a.size;return d
def book(q,s):
 B=np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(axis=1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3]),axis=1);return A@B.astype(np.longdouble)
def origins(v,opening):
 e='0' if opening else '';N,U,Ng=[v[k+e]for k in ('N','U','Ng')];return A@(N.reshape(m.n,2,2,3).sum(axis=(1,3))+U.sum(axis=(1,3))+Ng.reshape(m.n,2,3).sum(axis=2)).astype(np.longdouble)
data={};res={}
for name in ('tailclear','tailbroad'):
 r=json.load(open(P/(name+'.json')))
 for ma in r['archives']:
  pp=P/ma['name'];assert hashlib.sha256(pp.read_bytes()).hexdigest()==ma['sha256'];f=np.load(pp)
  for k,mm in ma['arrays'].items():assert hashlib.sha256(f[k].tobytes()).hexdigest()==mm['sha256'];check+=f[k].size
  if 'summary' not in pp.name:data[name]=f;continue
  if 'summary' in pp.name:
   v=f;B0=book(v['q0'],v['s0']);B1=book(v['q'],v['s']);error=(B1-B0-np.array([0,0,r['toa'],r['terrain']],np.longdouble))/np.maximum(1,abs(B0));assert np.max(abs(error))<2e-10
   no=(origins(v,False)-origins(v,True))/np.maximum(1,abs(origins(v,True)));assert np.max(abs(no))<2e-12
   for key in ('I','N','U','Ng'):assert np.min(v[key])>=0
   rep=eq(v['q'][:,:,5]-v['q'][:,:,6],v['I'].sum(axis=2),'terminal explicit ice vs q8',atol=1e-14)
   g=K.validate(v['q'],v['I'],v['N'],z,name=='tailbroad');assert np.max(g['Re'])<=10 and np.max(g['KnD'])<=1 and np.max(g['Ma'])<=.01
   res[name]=dict(globalBookResidual=np.asarray(error,float).tolist(),originResidual=np.asarray(no,float).tolist(),maxR=float(g['r'].max()),representation=rep)
a=data['tailclear'];b=data['tailbroad']
for k in ('q0','s0','I0','N0','U0','Ng0','mix_dq','fall_dq'):eq(a[k],b[k],'actual matched preheat '+k)
# Recompute clear background at exact frozen preheat; independent frozen row
# optical result from tail_row.py has all finite bins and Q167 >100 radius.
r=json.load(open(P/'tail-row.json'));c=r['cell'];q=b['q0']+b['mix_dq']+b['fall_dq'];s=b['s0'];_,g=K.K138.geom(q,z,K.p);Ts,_,_=K.C.ground.surface_decode(s,K.p,K.C.CS,K.C.CD);sr,ar,olr,pr=K.C.spectral(q,g,Ts,K.p);S=K.C.q101.q83.sun(m,b['record']);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);ASR=(1-alb)*S;frac=q[:,:,0]-q[:,:,5];frac/=frac.sum(axis=1)[:,None];clear=np.r_[sr[c],ar[c],olr[c],.92*ASR[c],.08*ASR[c]*frac[c],S[c]-ASR[c]]
delta=(np.array(r['flux'])-clear)*b['record'][0];err=eq(delta,b['optDelta'][c],'independent large-tail actual applied SW/LW feedback',atol=1e-8)
assert b['optActive'][c]==1 and abs(b['optTau'][c,0]-r['swTauLayer'])<1e-10
# Radiation q8 energy change agrees with actual optical delta on both layers;
# phase/transport identical entering radiation, not after.
err2=eq((b['rad_dq']-a['rad_dq'])[:,:,4],b['optDelta'][:,1:3]+b['optDelta'][:,5:7],'all columns cloud heat feedback actual q8',atol=1e-7)
out=dict(checks=check,globalEndpoint=res,exactLargeRowAppliedError=err,maxAllColumnHeatError=err2,largeCell=c,positiveCohorts=r['totalPositiveCohorts'],fullExactReplay='separate verifier.py; this quick QA does not claim replaying all Mie moments')
(P/'tail-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(out,flush=True)
