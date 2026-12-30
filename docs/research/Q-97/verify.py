"""Archived endpoint and sampled macrostep independent longdouble verification."""
from pathlib import Path
import json
import numpy as np
import model as m
P=Path(__file__).parent;D=P.parent;LD=np.longdouble
R=json.loads((P/'results.json').read_text());assert m.sha((P/'model.py').read_bytes())==R['modelSha']
for name,h in R['sourceSha'].items():assert m.sha((D/name).read_bytes())==h
def load(a):
 path=P/a['file'];assert path.stat().st_size==a['size']<=800000 and m.sha(path.read_bytes())==a['sha256']
 with np.load(path,allow_pickle=False) as ff:
  assert set(ff.files)==set(a['arrays']);x={}
  for k,v in a['arrays'].items():arr=ff[k];assert arr.dtype.str=='<f8' and list(arr.shape)==v['shape'] and m.sha(arr.tobytes())==v['sha256'];x[k]=arr
 return x
def books(q,s,z,mesh,w):
 q=q.astype(LD);s=s.astype(LD);a=mesh.xyz.astype(LD);r=LD(mesh.radius);J=LD(m.p.rotation)*r*r*(a[:,0]*a[:,0]+a[:,1]*a[:,1])*(q[:,0]+s[:,0])+r*(a[:,0]*q[:,2]-a[:,1]*q[:,1])+s[:,3]+w.astype(LD)
 return np.column_stack((q[:,0]-q[:,5],q[:,5]+s[:,0],q[:,4]+s[:,1]+s[:,2]+LD(m.p.g)*z.astype(LD)*s[:,0],J))
def rel(x,y):return float(np.max(abs(x-y)/np.maximum(1,np.maximum(abs(x),abs(y)))))
rows=[];states={};files=arrays=0
for c in R['cases']:
 j=c['case'];cfg=c['config'];assert c['modelSha']==R['modelSha'];sp=load(c['archives'][0]);mesh,z,qi,si,support,*_=m.base.setup(cfg['scenario'],cfg['wfrac']);assert all(np.array_equal(a,b) for a,b in [(qi,sp['q0']),(si,sp['s0']),(z,sp['z']),(support,sp['support'])]);A=mesh.area.astype(LD);b=A@books(qi,si,z,mesh,np.zeros(mesh.n));b[2]+=A@(sp['ASR'].astype(LD)-sp['OLR'].astype(LD));end=A@books(sp['q'],sp['s'],z,mesh,sp['wall']);err=rel(b,end);assert err<1e-10
 files+=len(c['archives']);arrays+=sum(len(a['arrays']) for a in c['archives']);row=dict(case=j,globalRelative=err,SW=0.,source=0.,rad=0.,horizontal=0.,wall=0.,zeroGateCorrection=0,samples=0,finiteDonor=0.)
 # Independent source total bookkeeping: net signed source plus phase settling/deposition/evaporation.
 net=sp['ice_settled']+sp['liquid_settled']+sp['deposited']-sp['evaporated'];err=float(np.max(abs(net-sp['net'])));row['sourceNet']=err;assert err<1e-9 and float(np.max(abs(sp['s'][:,0]-si[:,0]-net)))<1e-9
 # Same sun geometry reconstructed from independently archived orbit records.
 lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23);total=np.zeros(mesh.n,LD);last=None;dawn=np.zeros(mesh.n);dusk=np.zeros(mesh.n)
 for h,tm,ls,S,ob in c['records']:
  dec=np.arcsin(np.sin(np.radians(ob))*np.sin(np.radians(ls)));lon=-2*np.pi*tm/88775.;normal=np.array([np.cos(dec)*np.cos(lon),np.cos(dec)*np.sin(lon),np.sin(dec)]);sun=S*np.maximum(0.,mesh.xyz@normal);light=sun>0;total+=h*(1-alb)*sun
  if last is not None:dawn+=~last&light;dusk+=last&~light
  else:assert np.array_equal(sp['lightStart'],light)
  last=light
 assert np.array_equal(dawn,sp['dawn']) and np.array_equal(dusk,sp['dusk']) and np.array_equal(last,sp['lightEnd'])
 row['SW']=float(np.max(abs(total-sp['ASR'])));assert row['SW']<1e-6
 for a in c['archives'][1:]:
  xx=load(a);prev=None;target=None;sumdur={op:0. for op in 'RSH'}
  for k,op in enumerate(cfg['order']):
   e={name.split('_',1)[1]:v for name,v in xx.items() if name.startswith(f'op{k}_')};q,s,w=e['q_start'],e['s_start'],e['wall_start'];q1,s1,w1=e['q_end'],e['s_end'],e['wall_end'];h=e['record'][0];assert int(e['operator'])=='RSH'.index(op) and int(e['slot'])==k;sumdur[op]+=h
   if prev is not None:assert all(np.array_equal(a,b) for a,b in zip(prev,(q,s,w)))
   b=books(q,s,z,mesh,w);b1=books(q1,s1,z,mesh,w1)
   if op=='R':
    b[:,2]+=e['rad_ASR'].astype(LD)-e['rad_OLR'].astype(LD);row['rad']=max(row['rad'],rel(b,b1));assert np.array_equal(w,w1)
   elif op=='S':
    row['source']=max(row['source'],rel(b,b1));available=s[:,0]+e['src_ice_settled']+e['src_liquid_settled'];excess=np.max(np.maximum(0.,e['src_evaporated']-available));row['finiteDonor']=max(row['finiteDonor'],float(excess));assert excess<1e-10 and np.array_equal(w,w1)
   else:
    F=e['horizontal_F'].astype(LD);J=e['horizontal_Jsource'].astype(LD);dp=e['horizontal_phase'].astype(LD);change=np.zeros((mesh.n,8),LD);np.add.at(change,mesh.l,-F);np.add.at(change,mesh.r,F);change/=A[:,None];change[:,4]+=J;change[:,3]+=dp[:,0];change[:,7]+=dp[:,1];change[:,6]-=dp.sum(axis=1);b=m.columns(q,mesh);b1=m.columns(q1,mesh);er=float(np.max(abs(b1-b-change)/np.maximum(1,np.maximum(abs(b),abs(b1)))));row['horizontal']=max(row['horizontal'],er);row['wall']=max(row['wall'],rel(w1.astype(LD),w.astype(LD)-J));bad=int(np.count_nonzero(e['horizontal_correction'][e['horizontal_gate_positive']==0]));row['zeroGateCorrection']+=bad;assert bad==0 and np.array_equal(s,s1)
   prev=(q1,s1,w1);row['samples']+=1
  assert all(t==c['records'][-1][0] for t in sumdur.values())
  assert all(np.array_equal(a,b) for a,b in zip(prev,(sp['q'],sp['s'],sp['wall'])))
 assert max(row[k] for k in ('globalRelative','source','rad','horizontal','wall'))<1e-10
 # Independent phase/stock endpoint and diagnostic history consistency.
 sig,u,T,_,W,V,dry,I,_,_,L=m.q66.quantities(sp['q'],m.p,z);Ts,*_=m.ground.surface_decode(sp['s'],m.p,m.base.CS,m.base.CD);states[j]=(mesh.area/mesh.area.sum(),dict(T=T,Ts=Ts,W=W,V=V,I=I,L=L,u=u));assert min(float(sp['s'][:,0].min()),float(W.min()),float(V.min()),float(I.min()),float(L.min()))>=-1e-10
 if j in (0,1,2):
  prior=json.loads((D/'Q-91/results.json').read_text());old=next(v for v in prior['cases'] if v['case']=={0:12,1:15,2:9}[j]);prefix=next(v for v in c['history'] if v['time']==3600.)
  row['exactOneHourPrefix']=all(prefix[k]==old['final'][k] for k in old['final']) and prefix['netTOAJ']==old['history'][-1]['netTOAJ'];assert row['exactOneHourPrefix']
 rows.append(row)
pairs=[]
for i,j in ((0,1),(2,0),(2,1)):
 if i in states and j in states:
  a,x=states[i];aa,y=states[j];assert np.array_equal(a,aa);delta={k:float(np.sqrt(a@((x[k]-y[k])**2).sum(axis=1))) if x[k].ndim==2 else float(np.sqrt(a@((x[k]-y[k])**2))) for k in x};pairs.append(dict(case=i,reference=j,areaRMS=delta))
result=dict(modelSha=R['modelSha'],resultsSha=m.sha((P/'results.json').read_bytes()),files=files,arrays=arrays,cases=rows,endpointPairs=pairs,maxima={k:max(r[k] for r in rows) for k in ('globalRelative','SW','sourceNet','source','rad','horizontal','wall','finiteDonor','zeroGateCorrection')});(P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps(result,indent=2))
