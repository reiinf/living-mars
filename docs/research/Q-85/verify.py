"""Independent archived event QA: actual radiation/source/E/J and horizontal
integrated shared flux/phase ledger; no reusing the coupling update equation.
Actual stage-level low/high and phase guards in model callbacks; separate peer.
"""
from pathlib import Path
import hashlib,json,math,sys
import numpy as np
import model as m
P=Path(__file__).resolve().parent;D=P.parent;LD=np.longdouble
sha=lambda x:hashlib.sha256(x).hexdigest()
partial='--partial' in sys.argv
if partial:
 n=int(sys.argv[sys.argv.index('--partial')+1]);R=dict(modelSha=sha((P/'model.py').read_bytes()),sourceSha={},cases=[json.loads(x.read_text()) for x in sorted(P.glob('case-*.json'))[:n]])
else:R=json.loads((P/'results.json').read_text())
if not partial and 'archivePolicy' in R:raise SystemExit('Compact archive: run verify_retained.py, or regenerate full event tapes using model.py before full verify.py.')
assert sha((P/'model.py').read_bytes())==R['modelSha']
for k,v in R['sourceSha'].items():assert sha((D/k).read_bytes())==v

def load_archive(meta):
 f=P/meta['file'];assert f.stat().st_size==meta['size']<=800000 and sha(f.read_bytes())==meta['sha256'];x={}
 with np.load(f,allow_pickle=False) as ff:
  assert set(ff.files)==set(meta['arrays'])
  for k,v in meta['arrays'].items():
   a=ff[k];assert a.dtype.str=='<f8' and list(a.shape)==v['shape'] and sha(a.tobytes())==v['sha256'] and np.all(np.isfinite(a));x[k]=a
 return x

def axial(q,xyz,r):return r*(xyz[:,0]*q[:,2]-xyz[:,1]*q[:,1])+LD(m.p.rotation)*r*r*(xyz[:,0]**2+xyz[:,1]**2)*q[:,0]
def book(q,s,z,xyz,r,wall):
 spin=LD(m.p.rotation)*r*r*(xyz[:,0]**2+xyz[:,1]**2);return np.column_stack((q[:,0]-q[:,5],q[:,5]+s[:,0],q[:,4]+s[:,1]+s[:,2]+LD(m.p.g)*z*s[:,0],axial(q,xyz,r)+spin*s[:,0]+s[:,3]+wall))
def columns(q,xyz,r):return np.column_stack((q[:,0],q[:,4],q[:,5],q[:,6],axial(q,xyz,r),q[:,0]-q[:,5],(q[:,5]-q[:,6])-q[:,7],q[:,7]))
def err(a,b):return float(np.max(abs(a-b)))
def rel(a,b):return float(np.max(abs(a-b)/np.maximum(1,np.maximum(abs(a),abs(b)))))
def scatter(mesh,F):
 x=np.zeros((mesh.n,8),LD);np.add.at(x,mesh.l,-F);np.add.at(x,mesh.r,F);return x
rows=[];states=[];files=arrays=events=0;maxsize=0
for j,c in enumerate(R['cases']):
 cfg=c['config'];sp=load_archive(c['archives'][0]);mesh,z,qi,si,support,*_=m.base.setup(cfg['scenario'],cfg['wfrac']);assert np.array_equal(qi,sp['q0']) and np.array_equal(si,sp['s0']) and np.array_equal(z,sp['z']) and np.array_equal(support,sp['support']);A=mesh.area.astype(LD);xyz=mesh.xyz.astype(LD);rad=LD(mesh.radius);z=z.astype(LD)
 q=sp['q0'];s=sp['s0'];wall=np.zeros(mesh.n);b0=A@book(q.astype(LD),s.astype(LD),z,xyz,rad,wall.astype(LD));tot={k:np.zeros(mesh.n) for k in m.RAD+m.SRC};gatepos=gatezero=gatefade=0;hsteps=0;row=dict(case=j,config=cfg,globalRelative=0.,sourceLocalRelative=0.,sourceMassKgM2=0.,sourceThermalJm2=0.,sourceGroundJm2=0.,sourceRelativeJ=0.,radiationFormulaJm2=0.,radiationBookJm2=0.,horizontalIntegratedScatter=0.,wallScatter=0.,wallScatterAbsolute=0.,solarOrbitResidual=0.,zeroGateCorrection=0,gatePositive=0,gateZero=0,gateFade=0,events=0)
 files+=len(c['archives']);arrays+=sum(len(a['arrays']) for a in c['archives']);maxsize=max(maxsize,max(a['size'] for a in c['archives']))
 for meta in c['archives'][1:]:
  xx=load_archive(meta);n=len(xx['record'])
  for k in range(n):
   e={name:v[k] for name,v in xx.items()};h,tt,Ls,S,OB=e['record'];assert np.array_equal(e['record'],np.asarray(c['records'][row['events']]))
   for op in cfg['order']:
    if op=='R':
     q1=e['q_rad'];s1=e['s_rad'];assert np.array_equal(q[:,:4],q1[:,:4]) and np.array_equal(q[:,5],q1[:,5]) and np.array_equal(s[:,[0,2,3]],s1[:,[0,2,3]])
     # Independent Kepler bracket and local instantaneous solar projection.
     M=2*np.pi*((300+tt/86400)/686.98%1);ecc=.0934;lo=0.;hi=2*np.pi
     for _ in range(65):
      mid=.5*(lo+hi)
      if mid-ecc*np.sin(mid)<M:lo=mid
      else:hi=mid
     E=.5*(lo+hi);nu=np.arctan2(np.sqrt(1-ecc**2)*np.sin(E),np.cos(E)-ecc);ls=(np.rad2deg(nu)+251)%360;sn=586.2/(1-ecc*np.cos(E))**2;orb=max(abs(ls-Ls),abs(sn-S));row['solarOrbitResidual']=max(row['solarOrbitResidual'],orb);assert orb<1e-9 and OB==25.19
     dec=np.arcsin(np.sin(np.deg2rad(OB))*np.sin(np.deg2rad(Ls)));lat=np.arcsin(xyz[:,2]);lon=np.arctan2(xyz[:,1],xyz[:,0]);sun=LD(S)*np.maximum(0,np.sin(lat)*np.sin(dec)+np.cos(lat)*np.cos(dec)*np.cos(lon+2*np.pi*tt/m.q83.SOL));alb=np.where(abs(np.rad2deg(np.asarray(lat,float)))>=50,np.where(lat>0,.20,.30),.23)
     T=m.q66.quantities(q,m.p,np.asarray(z,float))[2].astype(LD);Ts=m.ground.surface_decode(s,m.p,m.base.CS,m.base.CD)[0].astype(LD);dry=q[:,0].astype(LD)-q[:,5].astype(LD);pc=np.clip(LD(m.q83.XCO2)*LD(m.p.g)*dry,600.,10000.);tau=LD(.004)*pc**LD(.4551);alpha=2*(1-1/(1+LD(.75)*tau))*cfg['alpha_scale'];eps=LD(.96);sigma=LD(m.q83.SIG);asr=(1-alb)*sun;up=eps*sigma*Ts**4;dn=alpha*sigma*T**4;refl=(1-eps)*dn;olr=(1-alpha)*(up+refl)+dn;sr=LD(.92)*asr+eps*dn-up;ar=LD(.08)*asr+alpha*(up+refl)-2*dn
     if not cfg['enabled']:asr*=0;olr*=0;sr*=0;ar*=0
     f=dict(ASR=h*asr,OLR=h*olr,surface=h*sr,air=h*ar,incident=h*sun)
     for name,v in f.items():
      er=err(v,e['rad_'+name]);row['radiationFormulaJm2']=max(row['radiationFormulaJm2'],er);assert er<1e-6;tot[name]+=e['rad_'+name]
     delta=book(q1.astype(LD),s1.astype(LD),z,xyz,rad,wall.astype(LD))-book(q.astype(LD),s.astype(LD),z,xyz,rad,wall.astype(LD));delta[:,2]-=e['rad_ASR'].astype(LD)-e['rad_OLR'].astype(LD);row['radiationBookJm2']=max(row['radiationBookJm2'],float(np.max(abs(delta[:,2]))));assert np.max(abs(delta[:,2]))<1e-5 and np.max(abs(delta[:,[0,1,3]]))<1e-5
     q,s=q1,s1
    elif op=='S':
     q1=e['q_src'];s1=e['s_src'];Q=q.astype(LD);Q1=q1.astype(LD);S0=s.astype(LD);S1=s1.astype(LD);B=book(Q,S0,z,xyz,rad,wall.astype(LD));B1=book(Q1,S1,z,xyz,rad,wall.astype(LD));er=rel(B1,B);row['sourceLocalRelative']=max(row['sourceLocalRelative'],er);assert er<1e-10
     net=e['src_net'].astype(LD);adv=e['src_adv'].astype(LD);H=e['src_H'].astype(LD);G=e['src_G'].astype(LD);dm=max(err(Q1[:,0]-Q[:,0],-net),err(Q1[:,5]-Q[:,5],-net),err(S1[:,0]-S0[:,0],net));row['sourceMassKgM2']=max(row['sourceMassKgM2'],dm);assert dm<1e-8
     en=err(Q1[:,4]-Q[:,4],-adv+H-LD(m.p.g)*z*net);gr=max(err(S1[:,1]-S0[:,1],adv-H-G),err(S1[:,2]-S0[:,2],G));row['sourceThermalJm2']=max(row['sourceThermalJm2'],en);row['sourceGroundJm2']=max(row['sourceGroundJm2'],gr);assert en<1e-5 and gr<1e-5
     relmom=rad*(xyz[:,0]*(Q[:,2]-Q1[:,2])-xyz[:,1]*(Q[:,1]-Q1[:,1]));jer=rel(S1[:,3]-S0[:,3],relmom);row['sourceRelativeJ']=max(row['sourceRelativeJ'],jer);assert jer<1e-6
     for name in m.SRC:tot[name]+=e['src_'+name]
     q,s=q1,s1
    else:
     q1=e['q_dyn'];w1=e['wall_dyn'];F=e['horizontal_F'].astype(LD);J=e['horizontal_Jsource'].astype(LD);dp=e['horizontal_phase'].astype(LD);change=scatter(mesh,F)/A[:,None];change[:,4]+=J;change[:,3]+=dp[:,0];change[:,7]+=dp[:,1];change[:,6]-=dp.sum(axis=1);B=columns(q.astype(LD),xyz,rad);B1=columns(q1.astype(LD),xyz,rad);er=float(np.max(abs(B1-B-change)/np.maximum(1,np.maximum(abs(B),abs(B1)))));row['horizontalIntegratedScatter']=max(row['horizontalIntegratedScatter'],er);assert er<1e-10
     wd=w1.astype(LD)-wall.astype(LD)+J;wa=float(np.max(abs(wd)));wr=float(np.max(abs(wd)/np.maximum(1,np.maximum(abs(w1),np.maximum(abs(wall),abs(J))))));row['wallScatter']=max(row['wallScatter'],wr);row['wallScatterAbsolute']=max(row['wallScatterAbsolute'],wa);assert wr<1e-12
     nstep=int(e['horizontal_steps']);hsteps+=nstep;gp=e['horizontal_gate_positive'];gz=e['horizontal_gate_zero'];gf=e['horizontal_gate_fade'];gfull=e['horizontal_gate_full'];gatepos+=int(gp.sum());gatezero+=int(gz.sum());gatefade+=int(gf.sum())
     if cfg['high']:
      assert np.all(gp+gz==nstep) and np.all(gf+gfull==gp) and np.all((e['horizontal_gate_time']>=0)&(e['horizontal_gate_time']<=h+1e-10)) and np.all((e['horizontal_alpha_time']>=0)&(e['horizontal_alpha_time']<=h+1e-10));bad=int(np.count_nonzero(e['horizontal_correction'][gp==0]));row['zeroGateCorrection']+=bad;assert bad==0
     else:assert np.count_nonzero(e['horizontal_correction'])==np.count_nonzero(gp)==np.count_nonzero(gz)==0
     q,wall=q1,w1
   target=b0.copy();target[2]+=A@(tot['ASR'].astype(LD)-tot['OLR'].astype(LD));now=A@book(q.astype(LD),s.astype(LD),z,xyz,rad,wall.astype(LD));er=rel(target,now);row['globalRelative']=max(row['globalRelative'],er);assert er<1e-10;row['events']+=1;events+=1
 assert row['events']==len(c['records']) and hsteps==c['stats']['stages'];assert (gatepos,gatezero,gatefade)==(c['stats']['highPositiveEdges'],c['stats']['highZeroEdges'],c['stats']['highFadeEdges'])
 assert np.array_equal(q,sp['q']) and np.array_equal(s,sp['s']) and np.array_equal(wall,sp['wall']) and all(np.array_equal(v,sp[k]) for k,v in tot.items())
 row.update(gatePositive=gatepos,gateZero=gatezero,gateFade=gatefade,netTOAJ=float(A@(tot['ASR'].astype(LD)-tot['OLR'].astype(LD))),horizontalStages=hsteps)
 if cfg['wfrac']==0:assert np.count_nonzero(q[:,5:8])==np.count_nonzero(s[:,0])==0
 if c['Q83BaselineCheck'] is not None:
  prior=np.load(D/'Q-83/spatial.npz');i=c['Q83BaselineCheck']['case'];assert all(np.array_equal(sp[k],prior[f'case{i}_{k}']) for k in ('q0','s0','q','s','z','wall'))
 rows.append(row);states.append(sp)
# All matched pairs exact same q0/s0/z/support; no alternate initial state.
for i,j in [(0,1),(2,3),(4,5),(6,7),(1,8),(5,9),(0,10)]:
 if j<len(states):assert all(np.array_equal(states[i][k],states[j][k]) for k in ('q0','s0','z','support'))
out=dict(source_sha=R['modelSha'],cases=rows,files=files,arrays=arrays,outer_events=events,max_archive_bytes=maxsize,maxima={k:max(float(r[k]) for r in rows) for k in ('globalRelative','sourceLocalRelative','sourceMassKgM2','sourceThermalJm2','sourceGroundJm2','sourceRelativeJ','radiationFormulaJm2','radiationBookJm2','horizontalIntegratedScatter','wallScatter','wallScatterAbsolute','solarOrbitResidual','zeroGateCorrection')})
if not partial:(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out['maxima'],indent=2))
