"""Q91 actual Q89 spectral radiation + Q77 finite source + Q79 local high terrain.
Only horizontal method changes; alternate split order is explicit sensitivity.
No live IX, no calibrated moist radiation or weather prediction.
"""
from pathlib import Path
import sys,importlib.util,json,hashlib,time,math,io,zipfile
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q83=load('q85_q83',D/'Q-83/model.py');base=q83.base;q66=base.q66;ground=base.ground;p=base.p;q79=load('q85_q79',D/'Q-79/sphere/core.py')
q89=load('q91_q89',D/'Q-89/model.py')
RAD=('ASR','OLR','surface','air','incident');SRC=('evaporated','deposited','ice_settled','liquid_settled','H','G','net','adv','relJsource')

def sha(x):return hashlib.sha256(x).hexdigest()
def columns(q,m):
 # Independent direct axial J expression, no reliance on stored dynamics J.
 J=m.radius*(m.xyz[:,0]*q[:,2]-m.xyz[:,1]*q[:,1])+p.rotation*m.radius**2*(m.xyz[:,0]**2+m.xyz[:,1]**2)*q[:,0]
 return np.column_stack((q[:,0],q[:,4],q[:,5],q[:,6],J,q[:,0]-q[:,5],(q[:,5]-q[:,6])-q[:,7],q[:,7]))
def scatter(m,F):
 out=np.zeros((m.n,F.shape[1]));np.add.at(out,m.l,-F);np.add.at(out,m.r,F);return out

def run(scenario='warm',wfrac=.1,seconds=3600.,dt=300.,high=True,order='RSH',enabled=True,alpha_scale=1.,audit_phase=True,method='spectral'):
 if method not in ('spectral','gray') or order not in ('RSH','HRS','SRH','RSHSR') or not all(math.isfinite(x) for x in (seconds,dt,wfrac,alpha_scale)) or seconds<=0 or dt<=0:raise ValueError('finite split configuration')
 m,z,q,s,support,_,_=base.setup(scenario,wfrac);a=m.area;ne=len(m.l);wall=np.zeros(m.n);q0=q.copy();s0=s.copy();rec=q83.forcing(seconds,dt)
 b0=base.inventory(q,s,z,m,p,wall);scale=np.maximum(1.,abs(b0));acc={k:np.zeros(m.n) for k in RAD+SRC};hist=[];raw_records=[]
 stats=dict(radLocalMax=0.,sourceLocalMax=[0.]*4,globalMax=[0.]*4,stageScatter=0.,anchorScatter=0.,stageTorqueScatter=0.,stageBlend=0.,phaseConserved=True,sourceMomMax=0.,sourceMassMax=0.,sourceThermalMax=0.,horizontalEventScatter=0.,maxSolarClosure=0.,above100CellSteps=0,stages=0,retries=0,torque=0.,maxDonor=0.,entropyChecked=0,entropySkipped=0,entropyMin=None,entropySum=0.,entropyRepaired=0,entropyFallback=0,phaseAuditValid=0,phaseAuditUndefined=0,phaseAuditNegative=0,phaseEntropyMin=None,highPositiveEdges=0,highZeroEdges=0,highFadeEdges=0,highLocalStages=0,highEffectiveEdges=0,highGateViolations=0,highLowFluxViolations=0,actualCloudCellStages=0,strictGasCellStages=0)
 tstart=time.process_time()
 def snapshot(x):return x.copy()
 for record in rec:
  duration,tm,*_=record
  schedule=[(op,duration*(.5 if order=='RSHSR' and op!='H' else 1.)) for op in order]
  # For alternating split, all external radiation uses the same actual Q83
  # midpoint forcing over the same finite interval. Only operator order differs.
  for k_op,(op,h) in enumerate(schedule):
   event=dict(record=np.asarray([h,*record[1:]],float),macro=np.asarray([duration,tm],float),operator=np.asarray('RSH'.index(op),float),slot=np.asarray(k_op,float),q_start=q.copy(),s_start=s.copy(),wall_start=wall.copy())
   if op=='R':
    qb=q.copy();sb=s.copy();q,s,rad,diag=(q89.spectral_radiation if method=='spectral' else q83.radiation)(q,s,z,m,[h,*record[1:]],alpha_scale,enabled)
    for k,v in rad.items():acc[k]+=v;event['rad_'+k]=v.copy()
    err=float(np.max(abs((q[:,4]-qb[:,4])+(s[:,1]-sb[:,1])-(rad['ASR']-rad['OLR']))));assert np.array_equal(q[:,:4],qb[:,:4]) and np.array_equal(q[:,5],qb[:,5]) and np.array_equal(s[:,[0,2,3]],sb[:,[0,2,3]])
    stats['radLocalMax']=max(stats['radLocalMax'],diag['closure'],err);stats['maxSolarClosure']=max(stats['maxSolarClosure'],abs(diag['solarClosure']));stats['above100CellSteps']+=diag['above100'];event['q_rad']=q.copy();event['s_rad']=s.copy()
   elif op=='S':
    qb=q.copy();sb=s.copy();book0=base.local_book(qb,sb,z,m,p,wall);q,s,src=base.source(q,s,z,m,p,h)
    for k in SRC:acc[k]+=src[k];event['src_'+k]=src[k].copy()
    lr=np.max(abs(base.local_book(q,s,z,m,p,wall)-book0),axis=0);stats['sourceLocalMax']=np.maximum(stats['sourceLocalMax'],np.maximum(src['localResidual'],lr)).tolist()
    stats['sourceMomMax']=max(stats['sourceMomMax'],src['momRelError']);stats['sourceMassMax']=max(stats['sourceMassMax'],src['massError']);stats['sourceThermalMax']=max(stats['sourceThermalMax'],src['thermalError']);event['q_src']=q.copy();event['s_src']=s.copy()
   else:
    qb=q.copy();wb=wall.copy();Fsum=np.zeros((ne,8));dJsum=np.zeros(m.n);phase_sum=np.zeros((m.n,2));initial_phase=np.zeros((m.n,2));gate_pos=np.zeros(ne);gate_zero=np.zeros(ne);gate_fade=np.zeros(ne);gate_full=np.zeros(ne);gate_time=np.zeros(ne);alpha_time=np.zeros(ne);correction_sum=np.zeros((ne,8));called=0
    def cb(**r):
     nonlocal wall,called
     old,raw,F,dh=r['old'],r['raw'],r['flux'],r['dt'];l0,l1=columns(old,m),columns(raw,m);delta=scatter(m,F)*dh/a[:,None];delta[:,1]+=dh*r['heat'];delta[:,4]+=dh*r['j_source']
     e=float(np.max(abs(l1-l0-delta)/np.maximum(1,np.maximum(abs(l0),abs(l1)))));stats['stageScatter']=max(stats['stageScatter'],e);assert e<1e-10
     js=np.zeros(m.n);np.add.at(js,m.l,r['j_face_left']);np.add.at(js,m.r,-r['j_face_right']);jerr=float(np.max(abs(js/a-r['j_source'])/np.maximum(1,abs(r['j_source']))));stats['stageTorqueScatter']=max(stats['stageTorqueScatter'],jerr)
     assert np.array_equal(raw[:,:6],r['final'][:,:6]);stats['phaseConserved']&=bool(np.array_equal(raw[:,:6],r['final'][:,:6]))
     if called==0:initial_phase[:]=old[:,6:]-qb[:,6:]
     phase_sum[:]+=r['final'][:,6:]-raw[:,6:];Fsum[:]+=F*dh;dJsum[:]+=r['j_source']*dh;wall-=dh*r['j_source'];called+=1;stats['stages']+=1
     _,_,_,_,_,_,_,I,_,_,L=q66.quantities(old,p,z);stats['actualCloudCellStages']+=int(np.count_nonzero((I>1e-10)|(L>1e-10)))
     if high:
      low_raw=r['low_raw'];low_fin=r['low_final'];LF=r['low_flux'];HF=r['high_flux'];al=r['alpha'];ew=r['edge_weight'];sw=r['stencil_weight'];tl=r['trace_weight_left'];tr=r['trace_weight_right'];d0=scatter(m,LF)*dh/a[:,None];d0[:,1]+=dh*r['heat'];d0[:,4]+=dh*r['j_source'];l2=columns(low_raw,m)
      er=float(np.max(abs(l2-l0-d0)/np.maximum(1,np.maximum(abs(l0),abs(l2)))));stats['anchorScatter']=max(stats['anchorScatter'],er);assert er<1e-10 and np.array_equal(low_raw[:,:6],low_fin[:,:6]);q66.quantities(low_fin,p,z)
      blend=LF+al[:,None]*(HF-LF);be=float(np.max(abs(F-blend)/np.maximum(1,np.maximum(abs(LF),abs(HF)))));stats['stageBlend']=max(stats['stageBlend'],be);assert be<1e-10
      bad=int(np.count_nonzero((ew>sw)|(ew>tl)|(ew>tr)|(ew<0)|(ew>1)));badf=int(np.count_nonzero(np.any(F[ew==0]!=LF[ew==0],axis=1)));stats['highGateViolations']+=bad;stats['highLowFluxViolations']+=badf;assert bad==0 and badf==0
      pos=ew>0;zero=ew==0;fade=pos&(ew<1);full=ew==1;gate_pos[:]+=pos;gate_zero[:]+=zero;gate_fade[:]+=fade;gate_full[:]+=full;gate_time[:]+=ew*dh;alpha_time[:]+=al*dh;correction_sum[:]+=(F-LF)*dh
      stats['highPositiveEdges']+=int(pos.sum());stats['highZeroEdges']+=int(zero.sum());stats['highFadeEdges']+=int(fade.sum());stats['highLocalStages']+=int(pos.any() and zero.any());stats['highEffectiveEdges']+=int(np.count_nonzero(np.any(F!=LF,axis=1)))
      cw,gas,margin=q79.cell_weights(old,p,z);stats['strictGasCellStages']+=int(np.count_nonzero(cw>0))
    if high:q,log=q79.run(q,z,m,p,h,high=True,active=True,dtmax=h,on_flux=cb,entropy_guard=True,audit_phase=audit_phase)
    else:q,log=q66.run(q,z,m,p,h,active=True,dtmax=h,on_flux=cb,entropy_guard=True,audit_phase=audit_phase)
    stats['torque']+=log['terrain_torque_Nms'];stats['retries']+=log['retries'];stats['maxDonor']=max(stats['maxDonor'],max(log['gross_donor_max_total_dry_vapour_ice_liquid']));stats['entropyChecked']+=log['entropy_checked_steps'];stats['entropySkipped']+=log['entropy_skipped_active'];stats['entropySum']+=log['entropy_sum_steps'];stats['entropyRepaired']+=log.get('entropy_repaired_steps',0);stats['entropyFallback']+=log.get('entropy_fallback_steps',0)
    if log['entropy_step_min'] is not None:stats['entropyMin']=log['entropy_step_min'] if stats['entropyMin'] is None else min(stats['entropyMin'],log['entropy_step_min'])
    stats['phaseAuditValid']+=log['phase_entropy_audited'];stats['phaseAuditUndefined']+=log['phase_entropy_undefined'];stats['phaseAuditNegative']+=log['phase_entropy_negative']
    if log['phase_entropy_min'] is not None:stats['phaseEntropyMin']=log['phase_entropy_min'] if stats['phaseEntropyMin'] is None else min(stats['phaseEntropyMin'],log['phase_entropy_min'])
    # Independent outer-horizontal book incl initial phase (arithmetic) and
    # all accepted per-stage local phase changes, no hidden energy/source.
    before,after=columns(qb,m),columns(q,m);delta=scatter(m,Fsum)/a[:,None];delta[:,4]+=dJsum;dp=phase_sum+initial_phase;delta[:,3]+=dp[:,0];delta[:,7]+=dp[:,1];delta[:,6]-=dp.sum(axis=1)
    er=float(np.max(abs(after-before-delta)/np.maximum(1,np.maximum(abs(before),abs(after)))));stats['horizontalEventScatter']=max(stats['horizontalEventScatter'],er);assert er<1e-10
    event.update(q_dyn=q.copy(),s_dyn=s.copy(),wall_dyn=wall.copy(),horizontal_F=Fsum,horizontal_Jsource=dJsum,horizontal_phase=dp,horizontal_gate_positive=gate_pos,horizontal_gate_zero=gate_zero,horizontal_gate_fade=gate_fade,horizontal_gate_full=gate_full,horizontal_gate_time=gate_time,horizontal_alpha_time=alpha_time,horizontal_correction=correction_sum,horizontal_steps=np.asarray(called,float))
   event.update(q_end=q.copy(),s_end=s.copy(),wall_end=wall.copy());raw_records.append(event)
  energy=float(a@(acc['ASR']-acc['OLR']));target=b0.copy();target[2]+=energy;now=base.inventory(q,s,z,m,p,wall);stats['globalMax']=np.maximum(stats['globalMax'],abs(now-target)/scale).tolist();hist.append(dict(time=tm+duration/2,netTOAJ=energy,**base.summary(q,s,z,m,p,wall)))
 b=base.inventory(q,s,z,m,p,wall);target=b0.copy();target[2]+=float(a@(acc['ASR']-acc['OLR']));assert max(stats['globalMax'])<1e-10 and abs(stats['torque']+a@wall)/scale[3]<1e-10 and stats['radLocalMax']<1e-5
 result=dict(config=dict(scenario=scenario,wfrac=wfrac,seconds=seconds,dt=dt,high=high,order=order,method=method,enabled=enabled,alpha_scale=alpha_scale,audit_phase=audit_phase),cpu=time.process_time()-tstart,initialBook=b0.tolist(),finalBook=b.tolist(),targetBook=target.tolist(),stats=stats,flows={k:float(a@v) for k,v in acc.items()},history=hist,final=base.summary(q,s,z,m,p,wall),records=rec)
 spatial=dict(q0=q0,s0=s0,q=q,s=s,z=z,wall=wall,support=support,**acc)
 return result,spatial,raw_records

def archive(path,arrays):
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,x in sorted(arrays.items()):
   x=np.asarray(x,dtype='<f8');assert np.all(np.isfinite(x));b=io.BytesIO();np.save(b,x,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert path.stat().st_size<=800000,(path,path.stat().st_size)
 with np.load(path,allow_pickle=False) as ff:assert set(ff.files)==set(arrays) and all(ff[k].tobytes()==np.asarray(v,dtype='<f8').tobytes() for k,v in arrays.items())
 return dict(file=path.name,size=path.stat().st_size,sha256=sha(path.read_bytes()),arrays={k:dict(shape=list(np.asarray(x).shape),sha256=sha(np.asarray(x,dtype='<f8').tobytes())) for k,x in arrays.items()})

CONFIGS=[]
# Matched initial stock, same duration, common midpoint SW. 300/150/75
# sensitivity for actual cold mixed case; warm original Q85/Q89 controls.
for scenario in ('warm','cold_contact'):
 for method in ('gray','spectral'):
  CONFIGS.append(dict(scenario=scenario,method=method,order='RSH',dt=300.))
 for order in ('SRH','HRS','RSHSR'):
  CONFIGS.append(dict(scenario=scenario,order=order,dt=300.))
 for order in ('RSH','SRH','RSHSR'):
  CONFIGS.append(dict(scenario=scenario,order=order,dt=150.))
for order in ('RSH','SRH','RSHSR'):CONFIGS.append(dict(scenario='cold_contact',order=order,dt=75.))
CONFIGS.append(dict(scenario='warm',high=False,method='spectral',order='RSH',dt=300.))

def case(j):
 cfg=CONFIGS[j];r,sp,events=run(**cfg);r['archives']=[archive(P/f'case-{j:02d}-spatial.npz',sp)]
 # Representative final macrostep all suboperators of cold gray, spectral,
 # symmetric and warm original. Complete stage checks are performed online.
 if j in (0,8,9,12):
  selected=[e for e in events if e['macro'][1]==events[-1]['macro'][1]]
  arr={f'op{k}_{name}':v for k,e in enumerate(selected) for name,v in e.items()}
  r['archives'].append(archive(P/f'case-{j:02d}-sample.npz',arr))
 r['eventsCount']=len(events)
 (P/f'case-{j:02d}.json').write_text(json.dumps(r,separators=(',',':'),allow_nan=False));print(j,r['config'],r['final']['vaporKg'],r['final']['iceKg'],r['final']['rmsWind'],r['stats']['highPositiveEdges'],r['stats']['highZeroEdges'],r['cpu'],flush=True)

def main():
 ids=[int(x) for x in sys.argv[1:]] or list(range(len(CONFIGS)))
 for j in ids:case(j)
 if all((P/f'case-{j:02d}.json').exists() for j in range(len(CONFIGS))):
  cases=[json.loads((P/f'case-{j:02d}.json').read_text()) for j in range(len(CONFIGS))];inputs=[D/x for x in ('Q-85/model.py','Q-89/model.py','Q-89/results.json','Q-83/model.py','Q-77/model.py','Q-79/sphere/core.py','Q-66/sphere/core.py','Q-45/warm-column/model.py','Q-59/snapshot.json','Q-59/results.json','Q-59/terrain-320.npz','Q-53/mesh-320.npz','Q-11/energy/thermal.mjs','Q-13/energy/opacity.json','Q-13/energy/non-gray.mjs')]
  (P/'results.json').write_text(json.dumps(dict(scope='actual bounded Q89/Q83 + Q77 + Q79; no IX',modelSha=sha(Path(__file__).read_bytes()),sourceSha={str(x.relative_to(D)):sha(x.read_bytes()) for x in inputs},cases=cases),separators=(',',':'),allow_nan=False))
if __name__=='__main__':main()
