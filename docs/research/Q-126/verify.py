"""Independent Q114 cumulative/replay with actual Q125 local heat substitution."""
from pathlib import Path
import sys,json,hashlib,inspect,importlib.util,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q126driver',P/'experiment.py');drive=importlib.util.module_from_spec(spec);sys.modules[spec.name]=drive;spec.loader.exec_module(drive)
q114=drive.q114
from optics import q125,scoped,coupled
spec=importlib.util.spec_from_file_location('q126_priorVerifier',D/'Q-114/verify.py');pv=importlib.util.module_from_spec(spec);sys.modules[spec.name]=pv;spec.loader.exec_module(pv)
# Actual independent Q114 scalar/packet replay reused, exactly one change in the
# verifier's radiative branch: evaluate actual Q125 heat on archived moving
# pre-radiation scalar state for active cloud cells. Clear rows still Q114.
source=inspect.getsource(pv.replay);old="""        if cfg['radiation']:
            sf,af,olr,pr=q101.moist_lw(float(Ts[0]),Ti,fi);ASR=(1-alb[i])*solar[i];frac=(fi[:,0]-fi[:,5]);frac/=sum(frac);Hh=q95.SENS*(Ts[0]-Ti[0]);C=q95.COND*(Ts[0]-Td[0]);F=dt*(.08*ASR*frac+af);F[0]+=dt*Hh;Fs=dt*(.92*ASR+sf-Hh-C);Fd=dt*C
            check('Q101_heat_layers',F,local['layerHeat'][i],atol=1e-7);check('Q101_heat_ground',[Fs,Fd,dt*ASR,dt*olr],[local[k][i] for k in ('surfaceHeat','deepHeat','ASR','OLR')],atol=1e-7);check('Q101_optical_midpoint',pr,local['spectralPressure'][i],atol=1e-10)
"""
new="""        if cfg['radiation']:
            if np.any((fi[:,5]-fi[:,6])-fi[:,7]>0) and case.get('clouds',True):
                _,_,flux,diag=q125.heat(fi,s[i:i+1],z[i],float(solar[i]),float(solar[i]/rec[3]),float(alb[i]),dt,sw_active=True,lw_active=True,scattering=True)
                check('Q125_heat_layers',dt*flux['layerHeat'],local['layerHeat'][i],atol=1e-7);check('Q125_heat_ground',dt*np.array([flux['surfaceHeat'],flux['deepHeat'],flux['ASR'],flux['OLR']]),[local[k][i] for k in ('surfaceHeat','deepHeat','ASR','OLR')],atol=1e-7);check('Q125_optical_midpoint',diag['lwpr'],local['spectralPressure'][i],atol=1e-10)
                check('Q125_cloudTau',flux['tau'],local['cloudTau'][i],atol=1e-10);check('Q125_cloudSW',dt*flux['cloudSW'],local['cloudSW'][i],atol=1e-7)
                gs,aa,orr,_=q101.moist_lw(float(Ts[0]),Ti,fi);oldASR=(1-alb[i])*solar[i];frac=(fi[:,0]-fi[:,5]);frac/=sum(frac)
                check('Q125_cloudLWDelta',dt*np.r_[flux['groundLW']-gs,flux['airLW']-aa],local['cloudLWDelta'][i],atol=1e-7);check('Q125_cloudSWDelta',dt*np.r_[flux['groundSW']-.92*oldASR,flux['airSW']-.08*oldASR*frac],local['cloudSWDelta'][i],atol=1e-7);check('Q125_cloudReflection',dt*flux['reflection'],local['cloudReflection'][i],atol=1e-7)
            else:
                sf,af,olr,pr=q101.moist_lw(float(Ts[0]),Ti,fi);ASR=(1-alb[i])*solar[i];frac=(fi[:,0]-fi[:,5]);frac/=sum(frac);Hh=q95.SENS*(Ts[0]-Ti[0]);C=q95.COND*(Ts[0]-Td[0]);F=dt*(.08*ASR*frac+af);F[0]+=dt*Hh;Fs=dt*(.92*ASR+sf-Hh-C);Fd=dt*C
                check('Q101_heat_layers',F,local['layerHeat'][i],atol=1e-7);check('Q101_heat_ground',[Fs,Fd,dt*ASR,dt*olr],[local[k][i] for k in ('surfaceHeat','deepHeat','ASR','OLR')],atol=1e-7);check('Q101_optical_midpoint',pr,local['spectralPressure'][i],atol=1e-10)
"""
assert source.count(old)==1
# Include every active cloud cell at every sampled stage, not only first four.
source=source.replace(old,new).replace('active[:4],wet[:4],','active[:4],wet[:4],np.flatnonzero(local.get(\'cloudActive\',np.zeros(n))),')
pv.__dict__['q125']=q125;exec(compile(source,'<Q126 checked prior replay with independent Q125 actual column>','exec'),pv.__dict__)

def check(a,b,label,atol=0.,rtol=0.):
 a=np.asarray(a);b=np.asarray(b);err=float(np.max(abs(a-b)));scale=max(1.,np.max(abs(b)))
 if err>atol+rtol*scale:raise AssertionError((label,err,atol,rtol,scale))
 return err

r=json.loads((P/'results.json').read_text());count=0;data={};cases={c['name']:c for c in r['cases']};clear=json.loads((D/'Q-120/results.json').read_text());clearcase={c['name']:c for c in clear['cases']};comparisons={};acceptedDomain={};maxstats={};rejected=[]
for f,h in r['sourceSHA'].items():assert drive.sha(D/f)==h
m,z,dry,T,bank,support,ids=q114.q101.inputs();base=np.zeros(m.n);base[ids]=bank[ids]
for c in r['cases']:
 name=c['name'];packs={}
 for meta in r['archive'][name]:
  path=P/meta['name'];assert path.stat().st_size==meta['size'] and drive.sha(path)==meta['sha256'];f=np.load(path,allow_pickle=False);assert set(f.files)==set(meta['arrays']);count+=len(f.files)
  for key,mm in meta['arrays'].items():assert list(f[key].shape)==mm['shape'] and hashlib.sha256(f[key].tobytes()).hexdigest()==mm['sha256']
  packs[meta['name']]=f
 f=packs[name+'-cumulative.npz'];data[name]=f
 for k,v in [('xyz',m.xyz),('area',m.area),('z',z),('bank',base),('support',support)]:check(f[k],v,'actual '+k)
 pv.cumulative(f,f,m,c)
 q=f['initial_q'];s=f['initial_s'];q0,s0,*_=q114.init(c['scenario'])
 check(q,q0,'actual Q114 initial q');check(s,s0,'actual Q114 initial s')
 stats=f['stats'];col={key:i for i,key in enumerate(c['statColumns'])};assert len(stats)==c['steps']==len(c['acceptedDigests']);assert stats[-1,col['seconds']]==c['seconds'];assert np.all(np.diff(stats[:,col['seconds']])>0)
 check(stats[:,col['seconds']],np.cumsum(stats[:,col['dt']]),'time accumulation',atol=1e-10)
 for key in ('dryResidual','waterResidual','rotatingEnergyResidual','axialResidual','inertialResidual'):
  val=float(np.max(stats[:,col[key]]));assert val<2e-11;maxstats[key]=max(maxstats.get(key,0.),val)
 assert np.min(stats[:,col['minimumSpecies']])>=-1e-12
 tot=stats[:,col['groundWaterKg']]+stats[:,col['lowerVapourKg']:col['upperLiquidKg']+1].sum(axis=1)
 check(tot,np.full(len(tot),c['bankKg']),'all-stage water from stock sums',rtol=1e-12)
 for j,stepid in enumerate(c['sampledSteps']):
  st=packs[name+f'-stage{j}.npz'];assert int(st['index'])==stepid;pv.replay(st,st,st,m,c,z)
  h=hashlib.sha256(st['post_q'].astype('<f8',copy=False).tobytes()+st['post_s'].astype('<f8',copy=False).tobytes()).hexdigest();assert h==c['acceptedDigests'][stepid]
  # Independent actual unaccelerated full Q126 step against all archived array fields.
  cfg={key:v for key,v in c['config'].items() if key not in ('scenario','seed','eps','velocity')}
  with scoped(coupled.p,clouds=True,fast=False):q2,s2,led,di=drive.step(st['pre_q'],st['pre_s'],z,m,st['record'],c['omega'],**cfg)
  check(q2,st['post_q'],'actual baseline q');check(s2,st['post_s'],'actual baseline s');check(di['qlocal'],st['qlocal'],'actual baseline local handoff')
  for key,val in led.items():check(val,st[key],'actual baseline ledger '+key)
  # Cloud optical heat delta around same opening state, summed independently.
  cd=st['cloudLWDelta']+st['cloudSWDelta'];op=(st['cloudTau'].sum(axis=1)>0)
  assert np.all(st['cloudActive']==op);assert np.all(st['cloudTau']>=0)
  assert np.all(cd[~op]==0)
 # Assert actual opening/accepted final gas numerical domain for every cell.
 # If final state out of optical domain, report explicitly, never extrapolate.
 try:
  qq,geo=coupled.q108.geometry(f['final_q'],z);ts,td,_=coupled.ground.surface_decode(f['final_s'],coupled.p,coupled.CS,coupled.CD);sr,ar,olr,pr=coupled.spectral(qq,geo,ts)
  acceptedDomain[name]=dict(finalEligible=True,midpointPressureMbar=[float(pr.min()),float(pr.max())],temperatureK=[float(geo['T'].min()),float(geo['T'].max())])
 except (ValueError,RuntimeError,ArithmeticError) as e:acceptedDomain[name]=dict(finalEligible=False,guard=str(e))
 if c['status']=='rejected':
  cfg={key:v for key,v in c['config'].items() if key not in ('scenario','seed','eps','velocity')};q=f['final_q'];s=f['final_s'];bc=q.copy();bs=s.copy()
  try:
   with scoped(coupled.p,clouds=True,fast=False):drive.step(q,s,z,m,c['failure']['record'],c['omega'],**cfg)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert type(e).__name__==c['failure']['exceptionType'] and str(e)==c['failure']['message'];assert np.array_equal(q,bc) and np.array_equal(s,bs);rejected.append(dict(case=name,message=str(e),sameInput=True))
  else:raise AssertionError('archived rejected step accepted')
 print('verified',name,'accepted',c['seconds'],flush=True)
# Compare true feedback with original exact transparent archived trajectories, both
# same initial state and match t=1h and t=3h. No postprocessing of clear weather.
keys=('groundWaterKg','lowerVapourKg','upperVapourKg','upperIceKg','fallKg','settledKg','evaporationKg','depositionKg','TOAJ','windMax')
for name,baseprefix in [('seeded_cloud10800','seeded'),('unseeded_cloud10800','unseeded')]:
 c=cases[name];f=data[name];cols={key:i for i,key in enumerate(c['statColumns'])};A=f['area'];rms=lambda x:np.sqrt(np.tensordot(A,x*x,axes=(0,0))/A.sum())
 for seconds in (3600,10800):
  old=clearcase[f'{baseprefix}{seconds}_dt100'];g=np.load(D/'Q-120'/f'{old["name"]}-cumulative.npz');check(f['initial_q'],g['initial_q'],'same initial air');check(f['initial_s'],g['initial_s'],'same initial ground')
  idx=np.flatnonzero(f['stats'][:,cols['seconds']]==seconds)
  if len(idx)==0:comparisons[name+'_'+str(seconds)]={'matched':False};continue
  k=int(idx[0]);stagej=c['sampledSteps'].index(k);st=np.load(P/(name+f'-stage{stagej}.npz'));orig=g['stats'][-1];now=f['stats'][k];oldcols={key:i for i,key in enumerate(old['statColumns'])}
  table={key:{'transparent':float(orig[oldcols[key]]),'cloud':float(now[cols[key]]),'delta':float(now[cols[key]]-orig[oldcols[key]]),'deltaPct':float(100*(now[cols[key]]-orig[oldcols[key]])/abs(orig[oldcols[key]])) if orig[oldcols[key]]!=0 else None} for key in keys}
  u=lambda q:q[:,:,1:4]/q[:,:,0,None];ts=lambda s:coupled.ground.surface_decode(s,coupled.p,coupled.CS,coupled.CD)[0]
  eq=c['acceptedDigests'][:k+1]==old['acceptedDigests'][:k+1]
  if c['cloudHeatSteps']==0:assert eq and np.array_equal(st['post_q'],g['final_q']) and np.array_equal(st['post_s'],g['final_s'])
  comparisons[name+'_'+str(seconds)]=dict(matched=True,sameInitialExact=True,allAcceptedDigestsIdentical=eq,finalQExact=np.array_equal(st['post_q'],g['final_q']),finalSExact=np.array_equal(st['post_s'],g['final_s']),metrics=table,rmsAirT=rms(st['post_T']-g['final_T']).tolist(),rmsGroundT=float(rms(ts(st['post_s'])-ts(g['final_s']))),rmsWind=np.sqrt(A@np.sum((u(st['post_q'])-u(g['final_q']))**2,axis=2)/sum(A)).tolist())
# Distinct heldout three stages actual active optics, unoptimized vs optimized.
kw=dict(seed=(.13,.37),eps=-.0037,omega=-5.4e-5,K=321.5,r=2.2e-6)
a,A,aa=drive.run('baseline','cold_surface',211.,79.,fast=False,**kw);b,B,bb=drive.run('fast','cold_surface',211.,79.,fast=True,**kw)
assert a['acceptedDigests']==b['acceptedDigests'];assert all(np.array_equal(A[k],B[k])for k in A)
assert all(np.array_equal(x[k],y[k]) for x,y in zip(aa,bb) for k in x)
# Clear parity with actual original Q120 at a matched noncloud case.
# Full sol has 300s steps; compare independent 1200s dt200 branch and, if
# cloud-free during those six steps, require bitwise same baseline q/s.
a2,A2,_=drive.run('clear200','cold_unseeded',1200.,200.,clouds=False,fast=False);b2,B2,_=drive.run('cloud200','cold_unseeded',1200.,200.,clouds=True,fast=True)
assert b2['cloudHeatSteps']==0;assert a2['acceptedDigests']==b2['acceptedDigests']
# Independently reproduce initial inadmissible 300s proposal and exact split forcing.
q,s,z,m,p0,*_=q114.init('cold_unseeded');q0=q.copy();s0=s.copy();rec=r['preflightRejected']['record'];
try:
 with scoped(p0,fast=False):drive.step(q,s,z,m,rec,p0=p0)
except ValueError as ex:assert str(ex)==r['preflightRejected']['guard'] and np.array_equal(q,q0) and np.array_equal(s,s0)
else:raise AssertionError('preflight dt300 did not reject in original baseline')
sp=drive.split_record(rec);check(sp,q114.q101.q83.forcing(300.,150.),'exact halved forcing');
# Decode actual final Q45 ground phase, geographic spread and finite deposited
# water ledger outside original support. Ground frost is not atmospheric snow.
footprint={}
for name,f in data.items():
 A=f['area'];outside=f['bank']==0;W=f['final_s'][:,0];Tg,Td,L=coupled.ground.surface_decode(f['final_s'],coupled.p,coupled.CS,coupled.CD);I=W-L
 check(W[outside],(f['I_ice_settled']+f['I_liquid_settled']+f['I_grant'])[outside],'outside finite ground book',atol=1e-10)
 footprint[name]={'groundIceKg':float(A@I),'groundLiquidKg':float(A@L),'outsideGroundKg':float(A[outside]@W[outside]),'outsideGroundLiquidKg':float(A[outside]@L[outside]),'newGroundCells':[dict(id=int(i),temperatureK=float(Tg[i]),waterKgM2=float(W[i]),liquidKgM2=float(L[i]),initialBankKgM2=float(f['bank'][i]))for i in np.flatnonzero(outside&(W>0))]}
report={'cases':len(r['cases']),'archiveArrays':count,'independentQ114Q125ScalarAssertions':pv.checks,'sampledLocalColumnChecks':pv.scalarChecks,'independentExtrema':pv.maxima,'globalResidualMax':maxstats,'finalOpticalDomain':acceptedDomain,'rejectedReplays':rejected,'preflightAndSplitForcingChecked':True,'groundPhaseFootprints':footprint,'comparisons':comparisons,'activeAcceleratedParity':{'steps':a['steps'],'fullDigestExact':True,'allArraysExact':True,'heldout':a},'clearAcceleratedParity':{'steps':a2['steps'],'fullDigestExact':True},'sourceSHA':{str(x.relative_to(D)):drive.sha(x) for x in (P/'experiment.py',P/'optics.py',P/'verify.py',P/'results.json')}}
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('verified',len(r['cases']),count,pv.checks,pv.scalarChecks,flush=True)
