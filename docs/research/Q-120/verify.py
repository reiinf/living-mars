"""Independent endpoint and cumulative balances and sampled actual Q114 local/face replays."""
from pathlib import Path
import sys,json,hashlib,importlib.util,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q120driver',P/'experiment.py');drive=importlib.util.module_from_spec(spec);sys.modules[spec.name]=drive;spec.loader.exec_module(drive)
q114=drive.q114
spec=importlib.util.spec_from_file_location('q120_priorVerifier',D/'Q-114/verify.py');pv=importlib.util.module_from_spec(spec);sys.modules[spec.name]=pv;spec.loader.exec_module(pv)

def check(a,b,label,atol=0.,rtol=0.):
 a=np.asarray(a);b=np.asarray(b);err=float(np.max(abs(a-b)));scale=max(1.,np.max(abs(b)))
 if err>atol+rtol*scale:raise AssertionError((label,err,atol,rtol,scale))
 return err

r=json.loads((P/'results.json').read_text());count=0;prefix=[];rejected=[];maxstats={};cases={c['name']:c for c in r['cases']};data={}
for f,h in r['sourceSHA'].items():assert drive.sha(D/f)==h
for f,h in json.loads((D/'Q-114/results.json').read_text())['sourceSHA'].items():assert drive.sha(D/f)==h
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
 # These per-stage book extrema were recomputed each accepted step by actual driver.
 for key in ('dryResidual','waterResidual','rotatingEnergyResidual','axialResidual','inertialResidual'):
  val=float(np.max(stats[:,col[key]]));assert val<2e-11;maxstats[key]=max(maxstats.get(key,0.),val)
 assert np.min(stats[:,col['minimumSpecies']])>=-1e-12
 # Global finite stock at every step, independently sum raw ground + both layers.
 tot=stats[:,col['groundWaterKg']]+stats[:,col['lowerVapourKg']:col['upperLiquidKg']+1].sum(axis=1)
 check(tot,np.full(len(tot),c['bankKg']),'all-stage water from stock sums',rtol=1e-12)
 for j,stepid in enumerate(c['sampledSteps']):
  st=packs[name+f'-stage{j}.npz'];assert int(st['index'])==stepid;pv.replay(st,st,st,m,c,z)
  h=hashlib.sha256(st['post_q'].astype('<f8',copy=False).tobytes()+st['post_s'].astype('<f8',copy=False).tobytes()).hexdigest();assert h==c['acceptedDigests'][stepid]
  # Match actual original published Q114 endpoint at 1200s, not just totals.
  if stats[stepid,col['seconds']]==1200. and ((c['scenario']=='cold_seed') or (c['scenario']=='cold_unseeded' and c['dt']==100.)):
   oldname=('cold_seed_halfdt' if c['dt']==50. else c['scenario'])
   with np.load(D/'Q-114'/f'{oldname}-cumulative.npz',allow_pickle=False) as g:
    eq=(np.array_equal(g['final_q'],st['post_q']),np.array_equal(g['final_s'],st['post_s']))
    assert all(eq),('Q114 prefix mismatch',name,eq);prefix.append(dict(case=name,timeSeconds=1200.,qExact=True,groundExact=True,sourceArchive=oldname))
 if c['status']=='rejected':
  # Independently reproduce the first rejected step from its archived last accepted state.
  fcfg={k:v for k,v in c['config'].items() if k not in ('scenario','seed','eps','velocity')};q=f['final_q'];s=f['final_s'];bc=q.copy();bs=s.copy()
  try:drive.step(q,s,z,m,c['failure']['record'],c['omega'],**fcfg)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert type(e).__name__==c['failure']['exceptionType'] and str(e)==c['failure']['message'];assert np.array_equal(q,bc) and np.array_equal(s,bs);rejected.append(dict(case=name,message=str(e),sameInput=True))
  else:raise AssertionError('archived rejected step accepted')
 print('verified',name,'accepted',c['seconds'],flush=True)
# A one-hour prefix of longer runs must remain exact at every accepted step, not just totals.
for prefixname,longname in [('seeded3600_dt100','seeded10800_dt100'),('unseeded3600_dt100','unseeded10800_dt100')]:
 a=cases[prefixname];b=cases[longname];n=min(a['steps'],b['steps']);assert a['acceptedDigests'][:n]==b['acceptedDigests'][:n]
 assert np.array_equal(data[prefixname]['stats'][:n],data[longname]['stats'][:n]);prefix.append(dict(case=longname,prefixCase=prefixname,exactAcceptedSteps=n,statsExact=True))
# Distinct heldout actual nondivisible 3-step run, opposite rotation, altered bank split and K/r.
held,fields,stages=drive.run('heldout','cold_surface',211.,79.,omega=-5.4e-5,seed=(.13,.37),eps=-.0037,K=321.5,r=2.2e-6)
assert held['seconds']==211 and held['status']=='complete';pv.cumulative(fields,fields,m,held)
# Original independent replay assumes p.href=0, true here.
for st in stages:pv.replay(st,st,st,m,held,z)
# Independently compare matched endpoints and maps, including zero-stock control.
compare={}
keys=('groundWaterKg','lowerVapourKg','upperVapourKg','upperIceKg','fallKg','settledKg','evaporationKg','depositionKg','TOAJ','windMax')
for basecase,other,label in [('seeded3600_dt100','seeded3600_dt50','seeded_dt'),('unseeded3600_dt100','unseeded3600_dt50','unseeded_dt'),('seeded3600_dt100','unseeded3600_dt100','allocation_1h'),('seeded10800_dt100','unseeded10800_dt100','allocation_3h')]:
 a,b=cases[basecase],cases[other];fa,fb=data[basecase],data[other]
 if a['seconds']!=b['seconds']:
  compare[label]={'matched':False,'firstSeconds':a['seconds'],'secondSeconds':b['seconds']};continue
 A=fa['area'];rms=lambda x:np.sqrt(np.tensordot(A,x*x,axes=(0,0))/A.sum())
 u=lambda f:f['final_q'][:,:,1:4]/f['final_q'][:,:,0,None]
 ta,_,_=drive.ground.surface_decode(fa['final_s'],q114.p,drive.CS,drive.CD);tb,_,_=drive.ground.surface_decode(fb['final_s'],q114.p,drive.CS,drive.CD)
 values={key:{'first':a['finalStats'][key],'second':b['finalStats'][key],'delta':b['finalStats'][key]-a['finalStats'][key],'deltaPct':100*(b['finalStats'][key]-a['finalStats'][key])/abs(a['finalStats'][key]) if a['finalStats'][key]!=0 else None} for key in keys}
 compare[label]={'matched':True,'seconds':a['seconds'],'first':basecase,'second':other,'metrics':values,'rmsAirTemperatureK':rms(fb['final_T']-fa['final_T']).tolist(),'rmsGroundTemperatureK':float(rms(tb-ta)),'rmsWindVectorMS':np.sqrt(A@np.sum((u(fb)-u(fa))**2,axis=2)/sum(A)).tolist(),'rmsSpeciesKgM2':rms(fb['final_species']-fa['final_species']).tolist()}
# Q119 independent scope diagnostic: apply only its frozen 4μm/180K thin optical
# *gate* to the actual archived ice, never feed back in Q114 or clip cloud mass.
optpath=D/'Q-119/results.json';opt=json.loads(optpath.read_text())['optics'];Kext=3*opt['Qsw']/(4*opt['rho']*opt['radiusM']);optical={}
for name,f in data.items():
 row={}
 for tag in ('initial','final'):
  ice=f[tag+'_species'][:,:,2].sum(axis=1);tau=Kext*np.maximum(0.,ice);row[tag]={'positiveCells':int(np.count_nonzero(tau>0)),'aboveThinGuard':int(np.count_nonzero(tau>opt['guardTau'])),'maxTau':float(np.max(tau)),'maxIceKgM2':float(np.max(ice))}
 optical[name]=row
# Causal geographic spread outside the original positive bank support; no
# interpretation as global liquid coverage. Report tiny transported stocks too.
footprints={}
for name,f in data.items():
 A=f['area'];outside=f['bank']==0;air=f['final_q'][:,:,5].sum(axis=1);gr=f['final_s'][:,0];stock=np.sum(A[outside].astype(np.longdouble)*(air[outside]+gr[outside]).astype(np.longdouble),dtype=np.longdouble)
 footprints[name]={'positiveInitialBankCells':int(np.count_nonzero(~outside)),'outsideAirCellsAbove1eMinus12KgM2':int(np.count_nonzero(outside&(air>1e-12))),'outsideGroundCellsAbove1eMinus12KgM2':int(np.count_nonzero(outside&(gr>1e-12))),'outsideAirKg':float(A[outside]@air[outside]),'outsideGroundKg':float(A[outside]@gr[outside]),'outsideStockPctBank':float(100*stock/(A@f['bank']))}
report={'cases':len(r['cases']),'archiveArrays':count,'independentQ114ScalarAssertions':pv.checks,'sampledLocalColumnChecks':pv.scalarChecks,'independentExtrema':pv.maxima,'globalResidualMax':maxstats,'exactPrefixes':prefix,'rejectedReplays':rejected,'comparisons':compare,'waterFootprints':footprints,'opticalScopeDiagnostic':{'sourceSha':drive.sha(optpath),'radiusM':opt['radiusM'],'guardTau':opt['guardTau'],'extinctionM2Kg':Kext,'cases':optical},'heldout':held,'sourceSHA':{str(x.relative_to(D)):drive.sha(x) for x in (P/'experiment.py',P/'verify.py',P/'results.json')}}
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('verified',report['cases'],count,pv.checks,pv.scalarChecks,'heldout',held['maxGlobalResidual'],flush=True)
