"""Verify compact publication archive: exact hash identities, all final
physical books, plus every retained complete/sampled outer-event ledger.
Full tape verification.json produced before compacting; omitted tapes regen.
"""
from pathlib import Path
import json,hashlib
import numpy as np
import model as m
P=Path(__file__).resolve().parent;D=P.parent;LD=np.longdouble
sha=lambda x:hashlib.sha256(x).hexdigest()
R=json.loads((P/'results.json').read_text());assert sha((P/'model.py').read_bytes())==R['modelSha']
for k,v in R['sourceSha'].items():assert sha((D/k).read_bytes())==v

def load(meta):
 f=P/meta['file'];assert sha(f.read_bytes())==meta['sha256'] and f.stat().st_size==meta['size']<=800000
 with np.load(f,allow_pickle=False) as ff:
  assert set(ff.files)==set(meta['arrays']);x={}
  for k,v in meta['arrays'].items():a=ff[k];assert a.dtype.str=='<f8' and list(a.shape)==v['shape'] and sha(a.tobytes())==v['sha256'];x[k]=a
 return x

def cols(q,mesh):
 q=q.astype(LD);xyz=mesh.xyz.astype(LD);r=LD(mesh.radius);J=r*(xyz[:,0]*q[:,2]-xyz[:,1]*q[:,1])+LD(m.p.rotation)*r*r*(xyz[:,0]**2+xyz[:,1]**2)*q[:,0];return np.column_stack((q[:,0],q[:,4],q[:,5],q[:,6],J,q[:,0]-q[:,5],(q[:,5]-q[:,6])-q[:,7],q[:,7]))
def book(q,s,z,mesh,wall):
 Q=q.astype(LD);S=s.astype(LD);xyz=mesh.xyz.astype(LD);r=LD(mesh.radius);z=z.astype(LD);spin=LD(m.p.rotation)*r*r*(xyz[:,0]**2+xyz[:,1]**2);J=cols(q,mesh)[:,4]+spin*S[:,0]+S[:,3]+wall.astype(LD);return np.column_stack((Q[:,0]-Q[:,5],Q[:,5]+S[:,0],Q[:,4]+S[:,1]+S[:,2]+LD(m.p.g)*z*S[:,0],J))
def rel(a,b):return float(np.max(abs(a-b)/np.maximum(1,np.maximum(abs(a),abs(b)))))
rows=[];files=arrays=events=0
for ix,c in enumerate(R['cases']):
 j=c.get('case',ix);cfg=c['config'];sp=load(c['archives'][0]);mesh,z,qi,si,support,*_=m.base.setup(cfg['scenario'],cfg['wfrac']);assert all(np.array_equal(a,b) for a,b in [(qi,sp['q0']),(si,sp['s0']),(z,sp['z']),(support,sp['support'])]);A=mesh.area.astype(LD);before=A@book(qi,si,z,mesh,np.zeros(mesh.n));after=A@book(sp['q'],sp['s'],z,mesh,sp['wall']);target=before.copy();target[2]+=A@(sp['ASR'].astype(LD)-sp['OLR'].astype(LD));global_rel=rel(after,target);assert global_rel<1e-10
 files+=len(c['archives']);arrays+=sum(len(a['arrays']) for a in c['archives']);row=dict(case=j,globalRelative=global_rel,radiationBook=0.,sourceBook=0.,horizontalIntegratedScatter=0.,wallScatter=0.,zeroGateCorrection=0,sampleEvents=0,radiationFormula=0.,solarFormula=0.,baseline=None)
 if j in (0,8,19):
  prior=np.load(D/('Q-89/spatial-case0.npz' if j==19 else f'Q-85/case-{1 if j==0 else 5:02d}-spatial.npz'),allow_pickle=False)
  row['baseline']={k:bool(np.array_equal(sp[k],prior[k])) for k in ('q0','s0','q','s','z','wall')};assert all(row['baseline'].values()),row
 # Independent cumulative SW: same macro midpoint even two half radiation calls.
 integ=np.zeros(mesh.n,LD);lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 def photons(record):
  h,tm,ls,S,ob=record;d=np.arcsin(np.sin(np.radians(ob))*np.sin(np.radians(ls)));lon=-2*np.pi*tm/88775.;normal=np.array([np.cos(d)*np.cos(lon),np.cos(d)*np.sin(lon),np.sin(d)]);return S*np.maximum(0.,mesh.xyz@normal)
 for r in c['records']:integ+=r[0]*photons(r)*(1-alb)
 row['solarFormula']=float(np.max(abs(integ-sp['ASR'])));assert row['solarFormula']<1e-6
 for a in c['archives'][1:]:
  xx=load(a);order=cfg['order'];prev=None;sumdur={op:0. for op in 'RSH'}
  for k,op in enumerate(order):
   e={name.split('_',1)[1]:v for name,v in xx.items() if name.startswith(f'op{k}_')};assert int(e['operator'])=='RSH'.index(op) and int(e['slot'])==k
   h=e['record'][0];sumdur[op]+=h;q,s,w=e['q_start'],e['s_start'],e['wall_start'];q1,s1,w1=e['q_end'],e['s_end'],e['wall_end'];assert np.array_equal(e['record'][1:],np.asarray(c['records'][-1][1:]))
   if prev is not None:assert all(np.array_equal(a,b) for a,b in zip(prev,(q,s,w)))
   b=book(q,s,z,mesh,w);b1=book(q1,s1,z,mesh,w1)
   if op=='R':
    target=b.copy();target[:,2]+=e['rad_ASR'].astype(LD)-e['rad_OLR'].astype(LD);err=rel(b1,target);row['radiationBook']=max(row['radiationBook'],err);assert err<1e-10
    sig,u,T,pressure,W,V,d,I,C,Rgas,L=m.q66.quantities(q,m.p,z);Ts,Td,Ls=m.ground.surface_decode(s,m.p,m.base.CS,m.base.CD);pdry=m.p.g*d;pc=m.q83.XCO2*pdry;asr=photons(e['record'])*(1-alb)
    if cfg['method']=='spectral':surf,air,olr,*_=m.q89.single_lw(Ts,T,pc,pdry)
    else:
     alpha=2*(1-1/(1+.75*.004*np.clip(pc,600,10000)**.4551));up=.96*m.q83.SIG*Ts**4;dn=alpha*m.q83.SIG*T**4;refl=.04*dn;olr=(1-alpha)*(up+refl)+dn;surf=.96*dn-up;air=alpha*(up+refl)-2*dn
    er=max(float(np.max(abs(h*val-e[key]))) for key,val in [('rad_ASR',asr),('rad_OLR',olr),('rad_surface',.92*asr+surf),('rad_air',.08*asr+air)]);row['radiationFormula']=max(row['radiationFormula'],er);assert er<1e-6 and np.array_equal(w,w1)
   elif op=='S':
    err=rel(b,b1);row['sourceBook']=max(row['sourceBook'],err);assert err<1e-10 and np.array_equal(w,w1)
   else:
    F=e['horizontal_F'].astype(LD);J=e['horizontal_Jsource'].astype(LD);dp=e['horizontal_phase'].astype(LD);change=np.zeros((mesh.n,8),LD);np.add.at(change,mesh.l,-F);np.add.at(change,mesh.r,F);change/=A[:,None];change[:,4]+=J;change[:,3]+=dp[:,0];change[:,7]+=dp[:,1];change[:,6]-=dp.sum(axis=1);b=cols(q,mesh);b1=cols(q1,mesh);er=float(np.max(abs(b1-b-change)/np.maximum(1,np.maximum(abs(b),abs(b1)))));row['horizontalIntegratedScatter']=max(row['horizontalIntegratedScatter'],er);assert er<1e-10 and np.array_equal(s,s1)
    wd=w1.astype(LD)-w.astype(LD)+J;er=float(np.max(abs(wd)/np.maximum(1,np.maximum(abs(w1),np.maximum(abs(w),abs(J))))));row['wallScatter']=max(row['wallScatter'],er);assert er<1e-12
    if cfg['high']:bad=int(np.count_nonzero(e['horizontal_correction'][e['horizontal_gate_positive']==0]));row['zeroGateCorrection']+=bad;assert bad==0
   prev=(q1,s1,w1);events+=1;row['sampleEvents']+=1
  assert all(t==c['records'][-1][0] for t in sumdur.values())
  assert all(np.array_equal(a,b) for a,b in zip(prev,(sp['q'],sp['s'],sp['wall'])))
 rows.append(row)
out=dict(modelSha=R['modelSha'],resultsSha=sha((P/'results.json').read_bytes()),files=files,arrays=arrays,events=events,cases=rows,maxima={k:max(float(r[k]) for r in rows) for k in ('globalRelative','radiationBook','sourceBook','horizontalIntegratedScatter','wallScatter','zeroGateCorrection','radiationFormula','solarFormula')});(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,indent=2))
