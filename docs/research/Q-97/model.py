"""Actual Q91 long rotating-solar coupled runs; no IX, forecast or climate claim."""
from pathlib import Path
import sys,importlib.util,json,hashlib,time,math
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q97_q91',D/'Q-91/model.py');q91=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q91;spec.loader.exec_module(q91)
p=q91.p;base=q91.base;q66=q91.q66;ground=q91.ground;LD=np.longdouble
sha=q91.sha
CONFIGS=[dict(scenario='cold_contact',seconds=10800.,dt=300.,order='RSHSR'),dict(scenario='cold_contact',seconds=10800.,dt=150.,order='RSHSR'),dict(scenario='cold_contact',seconds=10800.,dt=300.,order='RSH'),dict(scenario='warm',seconds=10800.,dt=300.,order='RSHSR')]
def columns(q,m):
 q=q.astype(LD);xyz=m.xyz.astype(LD);r=LD(m.radius);J=r*(xyz[:,0]*q[:,2]-xyz[:,1]*q[:,1])+LD(p.rotation)*r*r*(xyz[:,0]**2+xyz[:,1]**2)*q[:,0];return np.column_stack((q[:,0],q[:,4],q[:,5],q[:,6],J,q[:,0]-q[:,5],(q[:,5]-q[:,6])-q[:,7],q[:,7]))
def book(q,s,z,m,wall):
 Q=q.astype(LD);S=s.astype(LD);xyz=m.xyz.astype(LD);r=LD(m.radius);spin=LD(p.rotation)*r*r*(xyz[:,0]**2+xyz[:,1]**2);J=columns(q,m)[:,4]+spin*S[:,0]+S[:,3]+wall.astype(LD);return np.column_stack((Q[:,0]-Q[:,5],Q[:,5]+S[:,0],Q[:,4]+S[:,1]+S[:,2]+LD(p.g)*z.astype(LD)*S[:,0],J))
def rel(a,b):
 return float(np.max(abs(a-b)/np.maximum(1,np.maximum(abs(a),abs(b)))))
def photons(m,record):
 h,tm,ls,S,ob=record;d=np.arcsin(np.sin(np.radians(ob))*np.sin(np.radians(ls)));lon=-2*np.pi*tm/88775.;normal=np.array([np.cos(d)*np.cos(lon),np.cos(d)*np.sin(lon),np.sin(d)]);return S*np.maximum(0.,m.xyz@normal)
def audit(r,sp,events):
 cfg=r['config'];m,z,qi,si,support,*_=base.setup(cfg['scenario'],cfg['wfrac']);A=m.area.astype(LD);q=qi.copy();s=si.copy();wall=np.zeros(m.n);b0=A@book(q,s,z,m,wall);target=b0.copy();lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 stats=dict(events=0,rad=0,source=0,horizontal=0,globalRelative=0.,radiationBook=0.,radiationFormula=0.,sourceBook=0.,horizontalIntegratedScatter=0.,wallScatter=0.,zeroGateCorrection=0,phaseRawWaterError=0.,maxSourceWithdrawal=0.,minSurfaceWater=float(si[:,0].min()),minAtmWater=0.,minV=0.,minI=0.,minL=0.,sumCrossingsColdToWarm=0,sumCrossingsWarmToCold=0)
 cum={k:np.zeros(m.n,LD) for k in q91.RAD+q91.SRC};macro=[];slot=0;elapsed=0.;lastT=q66.quantities(q,p,z)[2];maxCloud=np.zeros(m.n);firstCloud=np.full(m.n,-1.);lastLight=None;light0=None;light_seen=np.zeros(m.n,bool);dark_seen=np.zeros(m.n,bool);dawn=np.zeros(m.n,int);dusk=np.zeros(m.n,int)
 for e in events:
  assert all(np.array_equal(a,b) for a,b in zip((q,s,wall),(e['q_start'],e['s_start'],e['wall_start'])))
  q1,s1,w1=e['q_end'],e['s_end'],e['wall_end'];h=e['record'][0];op='RSH'[int(e['operator'])];expected=cfg['order'][slot];assert op==expected and int(e['slot'])==slot
  macro_h,tm=e['macro'];assert h==macro_h*(.5 if cfg['order']=='RSHSR' and op!='H' else 1.)
  b=book(q,s,z,m,wall);b1=book(q1,s1,z,m,w1)
  if op=='R':
   stats['rad']+=1
   t=b.copy();t[:,2]+=e['rad_ASR'].astype(LD)-e['rad_OLR'].astype(LD);err=rel(b1,t);stats['radiationBook']=max(stats['radiationBook'],err);assert err<1e-10
   sig,u,T,P,W,V,d,I,C,Rgas,L=q66.quantities(q,p,z);Ts,Td,Ls=ground.surface_decode(s,p,base.CS,base.CD);pdry=p.g*d;pc=q91.q83.XCO2*pdry;asr=photons(m,e['record'])*(1-alb);surf,air,olr,*_=q91.q89.single_lw(Ts,T,pc,pdry)
   er=max(float(np.max(abs(h*val-e[key]))) for key,val in [('rad_ASR',asr),('rad_OLR',olr),('rad_surface',.92*asr+surf),('rad_air',.08*asr+air)]);stats['radiationFormula']=max(stats['radiationFormula'],er);assert er<1e-6 and np.array_equal(wall,w1)
   target[2]+=A@(e['rad_ASR'].astype(LD)-e['rad_OLR'].astype(LD))
   for k in q91.RAD:cum[k]+=e['rad_'+k]
  elif op=='S':
   stats['source']+=1;err=rel(b,b1);stats['sourceBook']=max(stats['sourceBook'],err);assert err<1e-10 and np.array_equal(wall,w1)
   # Net air-to-ground mass shared; positive source evaporation cannot exceed actual pre-source stock.
   net=e['src_net'];err=float(np.max(abs((s1[:,0]-s[:,0])-net)));stats['phaseRawWaterError']=max(stats['phaseRawWaterError'],err)
   grant=e['src_evaporated'];ratio=float(np.max(np.divide(grant,s[:,0],out=np.zeros(m.n),where=s[:,0]>0)));stats['maxSourceWithdrawal']=max(stats['maxSourceWithdrawal'],ratio)
   assert np.all(np.isfinite(grant)) and np.all(grant>=0) and np.all(s1[:,0]>=0) and err<1e-9
   for k in q91.SRC:cum[k]+=e['src_'+k]
  else:
   stats['horizontal']+=1;F=e['horizontal_F'].astype(LD);J=e['horizontal_Jsource'].astype(LD);dp=e['horizontal_phase'].astype(LD);change=np.zeros((m.n,8),LD);np.add.at(change,m.l,-F);np.add.at(change,m.r,F);change/=A[:,None];change[:,4]+=J;change[:,3]+=dp[:,0];change[:,7]+=dp[:,1];change[:,6]-=dp.sum(axis=1);b=columns(q,m);b1=columns(q1,m);er=float(np.max(abs(b1-b-change)/np.maximum(1,np.maximum(abs(b),abs(b1)))));stats['horizontalIntegratedScatter']=max(stats['horizontalIntegratedScatter'],er);assert er<1e-10 and np.array_equal(s,s1)
   wd=w1.astype(LD)-wall.astype(LD)+J;er=float(np.max(abs(wd)/np.maximum(1,np.maximum(abs(w1),np.maximum(abs(wall),abs(J))))));stats['wallScatter']=max(stats['wallScatter'],er);assert er<1e-12
   bad=int(np.count_nonzero(e['horizontal_correction'][e['horizontal_gate_positive']==0]));stats['zeroGateCorrection']+=bad;assert bad==0
  q,s,wall=q1,s1,w1;stats['events']+=1;err=rel(A@book(q,s,z,m,wall),target);stats['globalRelative']=max(stats['globalRelative'],err);assert err<1e-10
  _,u,T,_,W,V,D,I,_,_,L=q66.quantities(q,p,z);Ts,*_=ground.surface_decode(s,p,base.CS,base.CD);stats['minSurfaceWater']=min(stats['minSurfaceWater'],float(s[:,0].min()));stats['minAtmWater']=min(stats['minAtmWater'],float(W.min()));stats['minV']=min(stats['minV'],float(V.min()));stats['minI']=min(stats['minI'],float(I.min()));stats['minL']=min(stats['minL'],float(L.min()))
  stats['sumCrossingsColdToWarm']+=int(np.sum((lastT<273.16)&(T>=273.16)));stats['sumCrossingsWarmToCold']+=int(np.sum((lastT>=273.16)&(T<273.16)));lastT=T
  cloud=I+L;maxCloud=np.maximum(maxCloud,cloud);firstCloud[(firstCloud<0)&(cloud>1e-10)]=tm # macro midpoint label, not exact onset
  slot+=1
  if slot==len(cfg['order']):
   slot=0;elapsed+=macro_h;assert abs(elapsed-(tm+macro_h/2))<1e-9
   light=photons(m,[macro_h,*e['record'][1:]])>0
   if lastLight is not None:dawn+=~lastLight&light;dusk+=lastLight&~light
   else:light0=light.copy()
   lastLight=light.copy();light_seen|=light;dark_seen|=~light
   macro.append(dict(time=elapsed,sunlit=int(light.sum()),cloudCells=int((cloud>1e-10).sum()),vaporKg=float(A@V),iceKg=float(A@I),liquidKg=float(A@L),daySurfaceTK=float(A[light]@Ts[light]/A[light].sum()),nightSurfaceTK=float(A[~light]@Ts[~light]/A[~light].sum()),netTOAJ=float(target[2]-b0[2])))
 assert slot==0 and elapsed==cfg['seconds'] and all(np.array_equal(a,b) for a,b in zip((q,s,wall),(sp['q'],sp['s'],sp['wall'])))
 stats['cumMaxRelative']=max(rel(cum[k],sp[k].astype(LD)) for k in cum);assert stats['cumMaxRelative']<1e-10
 stats['solarCells']=dict(dawn=int(np.count_nonzero(dawn)),dusk=int(np.count_nonzero(dusk)),alwaysDay=int(np.count_nonzero(light_seen&~dark_seen)),alwaysNight=int(np.count_nonzero(dark_seen&~light_seen)),everCloud=int(np.count_nonzero(maxCloud>1e-10)),maxCloudKgM2=float(maxCloud.max()))
 extra=dict(maxCloud=maxCloud,firstCloudMacroMidpoint=firstCloud,dawn=dawn,dusk=dusk,lightStart=light0,lightEnd=lastLight)
 return stats,macro,extra

def run(**cfg):
 r,sp,events=q91.run(**cfg);r['audit'],r['solarHistory'],extra=audit(r,sp,events);sp.update(extra);return r,sp,events

def case(j):
 r,sp,events=run(**CONFIGS[j]);r['case']=j;r['archives']=[q91.archive(P/f'case-{j:02d}-spatial.npz',sp)]
 if j in (0,1):
  sample=[e for e in events if e['macro'][1]==events[-1]['macro'][1]];arr={f'op{k}_{key}':v for k,e in enumerate(sample) for key,v in e.items() if key not in ('q_rad','s_rad','q_src','s_src','q_dyn','s_dyn','wall_dyn')};r['archives'].append(q91.archive(P/f'case-{j:02d}-sample.npz',arr))
 r['modelSha']=sha(Path(__file__).read_bytes());(P/f'case-{j:02d}.json').write_text(json.dumps(r,separators=(',',':'),allow_nan=False));print(j,r['final'],r['audit'],r['cpu'],flush=True)
def assemble():
 cases=[json.loads((P/f'case-{j:02d}.json').read_text()) for j in range(len(CONFIGS)) if (P/f'case-{j:02d}.json').exists()];inputs=[D/x for x in ('Q-91/model.py','Q-91/results.json','Q-89/model.py','Q-83/model.py','Q-77/model.py','Q-79/sphere/core.py','Q-66/sphere/core.py','Q-45/warm-column/model.py','Q-59/snapshot.json','Q-59/results.json','Q-59/terrain-320.npz','Q-53/mesh-320.npz','Q-11/energy/thermal.mjs','Q-13/energy/opacity.json')];(P/'results.json').write_text(json.dumps(dict(scope='Q91 actual longer finite rotating solar; no IX',modelSha=sha(Path(__file__).read_bytes()),sourceSha={str(x.relative_to(D)):sha(x.read_bytes()) for x in inputs},cases=cases,notRun=[dict(case=j,config=c) for j,c in enumerate(CONFIGS) if not (P/f'case-{j:02d}.json').exists()]),separators=(',',':'),allow_nan=False))
if __name__=='__main__':
 for j in [int(x) for x in sys.argv[1:] if x!='--assemble']:case(j);assemble()
 if '--assemble' in sys.argv:assemble()
