"""Independent audit of actual archived per-step heat, finite transfer and source states."""
from model import *
R=json.load(open(P/'results.json'));mesh,z,*_=C.q101.inputs();nchecks=0;counts={};maxE=0.;maxWater=0.;maxN=0.;maxAx=0.;maxOpt=0.;maxDry=0.;maxFlux=0.;rejected=[]
def ck(v,name):
 global nchecks
 if not np.all(v):raise AssertionError(name)
 nchecks+=np.size(v);counts[name]=counts.get(name,0)+np.size(v)
for path,h in R['sourceSHA'].items():ck(O.O.sha(D/path)==h,'pinned inputs')
for pack in R['packs']:
 ck(O.O.sha(P/pack['path'])==pack['sha'],'pack hash');ck((P/pack['path']).stat().st_size==pack['bytes'],'pack length')
for c in R['cases']:
 key=c['key'];name=c['name'];a=np.load(P/(name+'.npz'));get=lambda k:a[key+'_'+k];source=np.load(D/'Q-161'/(name+'.npz'));q=get('q');s=get('s');I=get('I');N=get('N');U=get('U');Ng=get('Ng');h=get('hist');F=get('flow');cell=c['cell'];xyz=mesh.xyz[cell];rad=mesh.radius;dt=c['dt'];nb=I.shape[-1]
 ck(q[0]==source[name+'_opening'],'actual q opening');ck(s[0]==source[name+'_groundOpening'],'actual ground opening');ck(abs(N[0].sum(axis=1)-source[name+'_NOpening'])<1e-7,'same nuclei');ck(abs(U[0]-source[name+'_UOpening'])<1e-7,'same unused bank')
 ck(abs(I[0].sum(axis=1)-(q[0,:,5]-q[0,:,6]-q[0,:,7]))<1e-12,'same initial ice')
 ck((I>=0)&(N>=0),'nonnegative stocks');ck((I<=0)|(N>0),'ice has nuclei');ck(abs(I.sum(axis=2)-(q[:,:,5]-q[:,:,6]-q[:,:,7]))<1e-12,'finite ice partition')
 if c['reason']:
  ck(c['accepted']==0 and len(F)==0,'atomic opening rejection')
  stage='opening';a,b,i,n,u,ng=q[0],s[0],I[0],N[0],U[0],Ng[0]
  try:
   B.validate(a,i,n);stage='after phase';a,i,n,u,*_=B.phase(a,i,n,u,dt/2,c['alpha']);B.validate(a,i,n)
   stage='after fall before heat';a,b,i,n,ng,*_=B.settle(a,b,i,n,ng,xyz,rad,dt,True);B.validate(a,i,n)
  except ValueError as ex:
   ck(str(ex)==c['reason'] and 'Q155' in c['reason'],'strict Q155 retained')
   geom=Q.geometry(a);rr=B.radius(i,n)
   bad=[]
   for j,k in zip(*np.where(i>0)):
    try:B.Q155.drag(float(geom['T'][j]),float(geom['P'][j]),float(rr[j,k]))
    except ValueError as e:bad.append(dict(layer=int(j),bin=int(k),r=float(rr[j,k]),T=float(geom['T'][j]),P=float(geom['P'][j]),I=float(i[j,k]),N=float(n[j,k]),reason=str(e)))
   ck(bool(bad),'actual rejected cohort located');rejected.append(dict(key=key,stage=stage,cohorts=bad))
  else:raise AssertionError('unsupported tail not reproduced')
  continue
 ck(c['accepted']==200,'full local horizon')
 book=np.array([Q.book(a,b,z[cell],xyz,rad) for a,b in zip(q,s)]);delta=book-book[0];delta[:,2]-=h[:,-1];maxE=max(maxE,float(abs(delta[:,2]).max()));maxWater=max(maxWater,float(abs(delta[:,1]).max()));maxAx=max(maxAx,float(abs(delta[:,3]).max()));ck(abs(delta[:,0])<1e-9,'dry conservation');ck(abs(delta[:,1])<1e-10,'water conservation');ck(abs(delta[:,2])<1e-5,'energy plus external radiation');ck(abs(delta[:,3])<.01,'axial absolute')
 count=N.sum(axis=(1,2))+U.sum(axis=1)+Ng.sum(axis=1)+c['initialNg'];maxN=max(maxN,float(abs(count-count[0]).max()));ck(abs(count-count[0])<2e-5,'number conserved')
 for t,row in enumerate(F):
  ds=row[0];di=row[1:1+2*nb].reshape(2,nb);dj=row[1+2*nb:1+4*nb].reshape(2,nb);l1=row[1+4*nb:1+6*nb].reshape(2,nb);l2=row[1+6*nb:1+8*nb].reshape(2,nb);fall=row[1+8*nb:1+10*nb].reshape(2,nb);fn=row[1+10*nb:1+12*nb].reshape(2,nb)
  d=I[t]+di+dj-fall;d[0]+=fall[1];ck(abs(d-I[t+1])<1e-12,'bin phase/fall ice ledger')
  pn=N[t]-l1-l2-fn;pn[0]+=fn[1];ck(abs(pn-N[t+1])<1e-6,'bin phase/fall N ledger');ck(abs(Ng[t+1]-Ng[t]-fn[0])<1e-7,'ground N packet');ck(abs(U[t+1]-U[t]-(l1+l2).sum(axis=1))<1e-6,'unused release ledger')
  ck(abs(s[t+1,0]-s[t,0]-fall[0].sum()-row[-2])<1e-10,'finite surface water')
  # Frozen preheat actual state and actual astronomical record.
  pre=get('preHeatQ')[t];gs=get('preHeatS')[t];pi=get('preHeatI')[t];pn=get('preHeatN')[t];M=get('M')[t];per=get('per')[t];f=get('flux')[t];src=get('forcing')[t];rec=get('record')[t];heat=get('heat')[t];S,mu,alb,Ts,Td,Tl,Tu,Pl,Pu=src
  actualS=float(C.q101.q83.sun(SimpleNamespace(xyz=xyz[None]),rec)[0]);ck(abs(actualS-S)<1e-12,'actual solar incidence');ck(abs(rec-forcing(200,dt,c['day'],c['t0'])[t])<1e-12,'absolute orbit record')
  geom=Q.geometry(pre);ck(abs(geom['T']-[Tl,Tu])<1e-12,'actual frozen heat temperature');ck(abs(geom['P']-[Pl,Pu])<1e-9,'actual column pressure')
  ck(abs(per.sum(axis=1)-M)<1e-12,'per-bin sum');ck(M[:,:,0]>=M[:,:,1],'passive E/S');ck(M[:,:,1]>=abs(M[:,:,2]),'passive g');ck(per[pi==0]==0,'zero-ice optics exact')
  r=B.radius(pi,pn)
  for j,k in zip(*np.where(pi>0)):
   d=B.Q155.drag(float(geom['T'][j]),float(geom['P'][j]),float(r[j,k]));ck(d['Re']<=10 and d['Mach']<=.01,'Q155 valid every cohort');ck(r[j,k]<=250e-6,'Q167 valid every cohort')
   if c['cloud']:ck(np.all(per[j,k,:,0]>0),'all positive bins optically included')
  if not c['cloud']:
   ck(M==0,'transparent control zero optical depth');sr,ar,olr,pr=C.q101.moist_lw(float(Ts),np.array([Tl,Tu]),pre);ASR=(1-alb)*S;frac=pre[:,0]-pre[:,5];frac/=sum(frac);ref=np.r_[sr,ar,olr,.92*ASR,.08*ASR*frac,S-ASR];er=np.max(abs(f-ref));maxDry=max(maxDry,float(er));ck(er<1e-10,'exact Q114 transparent parity')
  elif t==0:
   # independently recompute largest actual opening heat cohort once per case.
   j,k=np.unravel_index(np.argmax(np.where(pi>0,r,0)),r.shape);expect=O.allmom(float(geom['T'][j]),float(r[j,k]*1e6))*pn[j,k]*np.pi*r[j,k]**2;er=np.max(abs(expect-per[j,k]));maxOpt=max(maxOpt,float(er));ck(er<1e-12,'largest optical bin reproduction')
  # Independent heat partition from Q114 constants, SW/LW and external book.
  hs=C.q95.SENS*(Ts-Tl);cond=C.q95.COND*(Ts-Td);want=np.r_[ds*(f[1:3]+f[5:7])+[ds*hs,0],ds*(f[0]+f[4]-hs-cond),ds*cond,ds*hs,ds*cond,ds*(S-f[7]-f[3])]
  er=np.max(abs(heat[:-1]-want));maxFlux=max(maxFlux,float(er));ck(er<1e-8,'Q114 heat and conduction partition');ck(abs(heat[:4].sum()-heat[-2])<1e-8,'TOA energy book')
  ck(abs(f[:4].sum())<1e-8,'LW energy');ck(abs(f[4:].sum()-S)<1e-8,'SW energy')
out=dict(checks=int(nchecks),categories=counts,maxEnergy=maxE,maxWater=maxWater,maxN=maxN,maxAxial=maxAx,maxOptical=maxOpt,maxTransparent=maxDry,maxHeat=maxFlux,status='PASS',rejected=rejected)
(P/'verification.json').write_text(json.dumps(out,indent=2));print(out)
