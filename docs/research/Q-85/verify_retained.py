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
R=json.loads((P/'results.json').read_text());assert sha((P/'model.py').read_bytes())==R['modelSha'];assert sha((P/'verification.json').read_bytes())==R['fullVerificationSha'];assert sha((P/'full-event-manifest.json').read_bytes())==R['fullEventManifestSha'];V=json.loads((P/'verification.json').read_text());M=json.loads((P/'full-event-manifest.json').read_text());assert V['source_sha']==R['modelSha'] and M['fullVerificationSha']==R['fullVerificationSha']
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
rows=[];files=arrays=events=0;maxsize=0
for j,c in enumerate(R['cases']):
 assert c['fullEventQA']==V['cases'][j] and c['config']==M['cases'][j]['config'];cfg=c['config'];sp=load(c['archives'][0]);mesh,z,qi,si,support,*_=m.base.setup(cfg['scenario'],cfg['wfrac']);assert all(np.array_equal(a,b) for a,b in [(qi,sp['q0']),(si,sp['s0']),(z,sp['z']),(support,sp['support'])]);A=mesh.area.astype(LD);before=A@book(qi,si,z,mesh,np.zeros(mesh.n));after=A@book(sp['q'],sp['s'],z,mesh,sp['wall']);target=before.copy();target[2]+=A@(sp['ASR'].astype(LD)-sp['OLR'].astype(LD));global_rel=rel(after,target);assert global_rel<1e-10
 files+=len(c['archives']);arrays+=sum(len(a['arrays']) for a in c['archives']);maxsize=max(maxsize,max(a['size'] for a in c['archives']));q=qi.copy();s=si.copy();wall=np.zeros(mesh.n);row=dict(case=j,scope=c['rawArchiveScope'],globalRelative=global_rel,retainedEvents=0,radiationBook=0.,sourceBook=0.,horizontalIntegratedScatter=0.,wallScatter=0.,eventGlobal=0.,zeroGateCorrection=0);sample='sampled' in c['rawArchiveScope'];full=c['rawArchiveScope']=='full_event_tape'
 for a in c['archives'][1:]:
  xx=load(a)
  for k in range(len(xx['record'])):
   e={name:v[k] for name,v in xx.items()};h=e['record'][0];ix=int(e['sample_outer_index']) if sample else row['retainedEvents'];assert np.array_equal(e['record'],np.asarray(c['records'][ix]));
   if sample:q=e['q_start'];s=e['s_start'];wall=e['wall_start']
   B0=A@book(q,s,z,mesh,wall)
   for op in cfg['order']:
    if op=='R':
     q1=e['q_rad'];s1=e['s_rad'];b=book(q,s,z,mesh,wall);b1=book(q1,s1,z,mesh,wall);target=b.copy();target[:,2]+=e['rad_ASR'].astype(LD)-e['rad_OLR'].astype(LD);error=rel(b1,target);row['radiationBook']=max(row['radiationBook'],error);assert error<1e-10;q,s=q1,s1
    elif op=='S':
     q1=e['q_src'];s1=e['s_src'];error=rel(book(q,s,z,mesh,wall),book(q1,s1,z,mesh,wall));row['sourceBook']=max(row['sourceBook'],error);assert error<1e-10;q,s=q1,s1
    else:
     q1=e['q_dyn'];w1=e['wall_dyn'];F=e['horizontal_F'].astype(LD);J=e['horizontal_Jsource'].astype(LD);dp=e['horizontal_phase'].astype(LD);change=np.zeros((mesh.n,8),LD);np.add.at(change,mesh.l,-F);np.add.at(change,mesh.r,F);change/=A[:,None];change[:,4]+=J;change[:,3]+=dp[:,0];change[:,7]+=dp[:,1];change[:,6]-=dp.sum(axis=1);b=cols(q,mesh);b1=cols(q1,mesh);er=float(np.max(abs(b1-b-change)/np.maximum(1,np.maximum(abs(b),abs(b1)))));row['horizontalIntegratedScatter']=max(row['horizontalIntegratedScatter'],er);assert er<1e-10
     wd=w1.astype(LD)-wall.astype(LD)+J;er=float(np.max(abs(wd)/np.maximum(1,np.maximum(abs(w1),np.maximum(abs(wall),abs(J))))));row['wallScatter']=max(row['wallScatter'],er);assert er<1e-12
     if cfg['high']:bad=int(np.count_nonzero(e['horizontal_correction'][e['horizontal_gate_positive']==0]));row['zeroGateCorrection']+=bad;assert bad==0
     q,wall=q1,w1
   target=B0.copy();target[2]+=A@(e['rad_ASR'].astype(LD)-e['rad_OLR'].astype(LD));er=rel(A@book(q,s,z,mesh,wall),target);row['eventGlobal']=max(row['eventGlobal'],er);assert er<1e-10;row['retainedEvents']+=1;events+=1
 if full:assert row['retainedEvents']==len(c['records']) and np.array_equal(q,sp['q']) and np.array_equal(s,sp['s']) and np.array_equal(wall,sp['wall'])
 if sample:assert row['retainedEvents']==2 and np.array_equal(q,sp['q']) and np.array_equal(s,sp['s']) and np.array_equal(wall,sp['wall'])
 rows.append(row)
out=dict(modelSha=R['modelSha'],resultsSha=sha((P/'results.json').read_bytes()),files=files,arrays=arrays,events=events,maxArchiveBytes=maxsize,cases=rows,maxima={k:max(float(r[k]) for r in rows) for k in ('globalRelative','radiationBook','sourceBook','horizontalIntegratedScatter','wallScatter','eventGlobal','zeroGateCorrection')});(P/'retained-verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out['maxima'],indent=2))
