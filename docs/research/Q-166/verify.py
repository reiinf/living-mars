"""Independent archived field and finite physical ledger audit of Q166 actual Q156 steps."""
from pathlib import Path
import numpy as np,math,hashlib,json,statistics,sys
import accel as a
P=a.P;D=a.D;E=a.E;C=a.C;Q=a.Q
count=0;worst={}
def ck(v,k):
 global count
 assert v,k;count+=1
def err(x,y,t,k):
 global count
 x,y=np.asarray(x),np.asarray(y);ck(x.shape==y.shape or y.ndim==0,k+' shape');d=float(np.max(abs(x-y),initial=0));worst[k]=max(worst.get(k,0.),d);ck(d<=t,(k,d,t));count+=x.size
def eq(x,y,k):
 global count
 ck(a.bits(x,y),k);count+=np.asarray(x).size
def read(meta):
 p=P/meta['file'];ck(a.sha(p)==meta['sha256'] and p.stat().st_size==meta['size']<800000,'archive identity')
 with np.load(p,allow_pickle=False)as f:
  ck(set(f.files)==set(meta['arrays']),'archive field set')
  out={}
  for k,v in meta['arrays'].items():
   x=f[k];ck(list(x.shape)==v['shape'] and hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()==v['sha256'],'archive raw hash');out[k]=x
 return out
def sp(q):return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],q[:,:,5]-q[:,:,6]-q[:,:,7],q[:,:,7]),axis=2)
def book(q,s,z,m):
 B=np.stack(((q[:,:,0]-q[:,:,5]).sum(1),q[:,:,5].sum(1)+s[:,0],q[:,:,4].sum(1)+s[:,1]+s[:,2]+E.p.g*z*(q[:,:,0].sum(1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(1)+C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(1)+s[:,0])+s[:,3]),axis=1)
 return m.area.astype(np.longdouble)@B.astype(np.longdouble)
def audit(case):
 path=case['source'].split('/')[-1];orig,m,z,alpha,meta=a.actual(path);ck(a.sha(D/case['source'])==case['sourceSHA'] and alpha==case['alpha'],'actual archive source identity')
 f=read(case['archive'])
 for k in ('record','q0','s0','N0','Ng0'):eq(f[k],orig[k],'same archived pre-step state')
 # Compare *independently* every output to original immutable Q156 saved or
 # omitted (native original writer represents dtype as binary64).
 for k,v in case['fullHashes'].items():
  x=f[k];ck(list(x.shape)==v['shape'] and hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()==v['sha256'],'actual complete native output digest')
  if k in orig:eq(np.asarray(x,dtype='<f8'),orig[k],'Q156 original stored field exact')
  else:
   v=meta['omitted'][k];ck(list(x.shape)==v['shape'] and hashlib.sha256(np.asarray(x,dtype='<f8').tobytes()).hexdigest()==v['sha256'],'Q156 original omitted field exact');global count;count+=x.size
 ck(len(case['fullHashes'])==case['matchedFields']==121,'all state/ledger/diagnostics exact')
 dt=float(f['record'][0]);A=m.area.astype(np.longdouble)
 B0=book(f['q0'],f['s0'],z,m);B1=book(f['q'],f['s'],z,m);toa=A@(f['ASR']-f['OLR']).astype(np.longdouble);terrain=dt*f['h_St'].sum(dtype=np.longdouble)
 d=(B1-B0-np.array([0.,0.,toa,terrain],np.longdouble))/np.maximum(1.,abs(B0));err(d,0.,2e-10,'independent global dry/water/energy/axial ledger')
 n0=A@(f['N0'].sum((1,2))+f['Ng0']).astype(np.longdouble);n1=A@(f['N'].sum((1,2))+f['Ng']).astype(np.longdouble);err((n1-n0)/max(1.,n0),0.,2e-12,'independent whole nuclei balance')
 qmix=f['q0']+f['mix_dq'];qfall=qmix+f['fall_dq'];qrad=qfall+f['rad_dq'];qground=qrad+f['ground_dq'];eq(f['rad_dq'][:,:,:4],np.zeros_like(f['rad_dq'][:,:,:4]),'radiation no air mass momentum');err(sp(qrad),sp(qfall),1e-10,'radiation no phase/species');err(f['rad_dq'][:,:,4],f['layerHeat'],1e-7,'radiative layer account')
 scatter=np.zeros_like(sp(qground));np.add.at(scatter,m.l,-f['h_Fspecies']);np.add.at(scatter,m.r,f['h_Fspecies']);err(sp(f['frozen']),sp(qground)+dt*scatter/m.area[:,None,None],1e-10,'independent shared horizontal finite species');err(f['h_phase_delta'],0.,1e-12,'no hidden horizontal phase')
 eq(f['q'][:,:,:6],f['frozen'][:,:,:6],'kinetics conservative mass/momentum/enthalpy/total water');eq(f['q'][:,:,7],f['frozen'][:,:,7],'kinetics no unsupported liquid change')
 ice=np.maximum(sp(qfall)[:,:,2],0);N=f['N_afterFall'][:,:,2];R=np.zeros_like(ice);mask=ice>0;ck(np.all(N[mask]>0),'positive cloud finite active count')
 R[mask]=(0.8**3+3*ice[mask]*1e18/(4*math.pi*917*N[mask]))**(1/3)*1e-6
 # qfall reconstructed via finite increment may be last-bit perturbed;
 # near-zero tails sensitive, use bounded relative/absolute geometry error.
 err(R,f['optRadius'],5e-10,'independent counted cloud radius')
 active=f['optActive']>0;ck(np.count_nonzero(active)==case['cloudCells'] and np.count_nonzero(f['optRadius'])==case['activeLayers'],'actual active cloud columns and layers')
 ck(float(f['optRadius'].max())<=100e-6 and float(f['end_radius'].max())<=100e-6,'unchanged <=100um optical domain')
 ne=f['end_radius']>0;nr=f['optRadius']>0
 ck(np.all(f['end_radius'][ne]>=.8e-6) and np.all(f['optRadius'][nr]>=.8e-6) and np.all((f['end_T'][ne]>=160)&(f['end_T'][ne]<=270)),'unchanged active optical radius and temperature domain')
 ck(np.all((f['end_pressure'][ne]>=20)&(f['end_pressure'][ne]<=20000)),'unchanged active drag pressure domain')
 dimensions=case['nativeDimensions'];sw,wt=a.ORIG_SOLAR(100.,1)
 ck(dimensions['gridMaxEntries']==16 and dimensions['gridRawUpperBoundBytes']==16*(sw.nbytes+wt.nbytes),'bounded source grid raw bytes')
 ck(dimensions['fixedQuadratureBytes']==sum(x.nbytes for b in a.X.fixed(1)for x in b),'actual fixed quadrature bytes')
 ck(dimensions['archiveRadiusProductUnique']==len(set(f['optRadius'][nr]*1e6)) and dimensions['activeLayers']==np.count_nonzero(nr),'actual unique radii')

 ck(np.max(f['end_Re'])<=10 and np.max(f['end_Kn'])/2<=1 and np.max(f['end_velocity']/np.sqrt(E.D155.GAMMA*E.D155.RCO2*f['end_T']))<=.01,'actual Q155 dimensionless guard')
 err(f['optActual'][active,:4].sum(1)/dt,0.,1e-9,'independent native LW closure W m-2');err(f['optActual'][active,4:].sum(1)/dt,f['incident'][active]/dt,1e-8,'independent native SW closure W m-2')
 err((f['layerHeat'].sum(1)+f['surfaceHeat']+f['deepHeat']-f['ASR']+f['OLR'])/dt,0.,1e-8,'independent full radiation TOA W m-2')
 err(f['optActual'][~active],0.,0.,'no arbitrary clear cloud correction');err(f['optRadius'][~active],0.,0.,'no fake clear particle')
 print('audited',path,flush=True)
 return orig,m,z,alpha,meta,f
R=json.loads((P/'results.json').read_text());ck(R['status']=='complete','complete paired benchmark')
for path,h in R['sourceSHA'].items():ck(a.sha(D/path)==h,'pinned actual source SHA')
for k,h in R['cacheSHA'].items():ck(a.sha(a.O.CACHE/k)==h,'canonical local Q144 source cache')
p=R['primary'];args=audit(p)
for row in R['holdout'].values():audit(row)
for mode,rows in p['times'].items():
 ck(len(rows)==3,'3 paired repetitions')
 for t in rows:
  ck(t['cpu']>0 and t['wall']>0 and t['rssSamples']>0,'measured CPU/wall/RSS');ck(t['rssSampleMax']>=max(t['rssInitial'],t['rssFinal']) and t['processMaxRSSKiB']>=t['processMaxRSSBeforeKiB'],'sampled/whole process memory')
  ck(t['cache']['properties']['misses']+t['cache']['properties']['hits']==p['activeLayers'],'cold exact coordinate cache accounting')
 for key in ('cpu','wall','rssSampleMax'):err(statistics.median(t[key]for t in rows),p['medians'][mode][key],1e-12,'paired median')
 err(p['medians'][mode]['wall']/p['medians']['direct3']['wall'],p['wallRatio'][mode],1e-15,'wall ratio')
 err(p['medians'][mode]['cpu']/p['medians']['direct3']['cpu'],p['cpuRatio'][mode],1e-15,'CPU ratio')
best=min((k for k in p['medians']if k.startswith('batch')),key=lambda k:p['medians'][k]['wall']);ck(best==p['bestMeasuredWall'],'selected measured wall method')
grid=p['gridDiagnostic']['cache']['solarGrid'];ck(grid['hits']+grid['misses']==p['gridDiagnostic']['cache']['properties']['misses'] and grid['currsize']<=16,'exact grid cache actual accounting')
row=R['holdout']['heldfastresume-last.npz']
for mode,rows in row['times'].items():
 ck(len(rows)==3,'3 paired grid repeats')
 for key in ('cpu','wall','rssSampleMax'):err(statistics.median(t[key]for t in rows),row['medians'][mode][key],1e-12,'grid median')
 for t in rows:
  c=t['cache']['solarGrid'];ck(c['currsize']<=16,'bounded exact-radius grid')
  if mode=='grid':ck(c['hits']+c['misses']==t['cache']['properties']['misses'],'heldout grid counts')
err(row['medians']['grid']['cpu']/row['medians']['plain']['cpu'],row['gridCPURatio'],1e-15,'grid CPU ratio')
err(row['medians']['grid']['wall']/row['medians']['plain']['wall'],row['gridWallRatio'],1e-15,'grid wall ratio')
# Cache exact key / no silent rounding, immutable cached raw arrays.
a.solar_grid_cached.cache_clear();r=97.72168174575094;r2=float(np.nextafter(r,np.inf));v=a.solar_grid_cached(r,1);u=a.solar_grid_cached(r2,1);w=a.solar_grid_cached(r,1);ck(a.solar_grid_cached.cache_info().misses==2 and a.solar_grid_cached.cache_info().hits==1,'adjacent radius binary key no rounding')
for x,y,z in zip(v,a.ORIG_SOLAR(r,1),w):eq(x,y,'exact cached original grid');eq(x,z,'same key exact grid');ck(not x.flags.writeable,'cached source grid immutable')
for x,y in zip(u,a.ORIG_SOLAR(r2,1)):eq(x,y,'adjacent radius exact grid')
guard=R['guard'];prior=json.loads((D/'Q-156/heldfastresume.json').read_text())['failure'];ck(guard['type']==prior['type']and guard['message']==prior['message']and guard['record']==prior['record']and guard['inputUnchanged'],'original optical guard unchanged')
# Independently re-run selected late actual full stage, check raw output.
if '--replay'in sys.argv:
 orig,m,z,al,meta,f=args;nthr=int(best[-1]);out,sc=a.evaluate(orig,m,z,al,'batch',nthr);a.prior(orig,meta,out)
 for k,v in a.flat(out).items():eq(v,f[k],'independent selected full step exact actual replay')
 # Separate actual next-step rejection independent of main timing code.
 orig,m,z,al,meta=a.actual('heldfastresume-last.npz');x=[orig[k].copy()for k in ('q','s','N','Ng')];old=[v.copy()for v in x]
 try:
  with a.scope('batch',nthr):a.E.run_step(*x,z,m,prior['record'],C.OMEGA,alpha=al,broadband=True)
 except (ValueError,RuntimeError,ArithmeticError)as ex:ck(str(ex)==prior['message']and type(ex).__name__==prior['type'],'actual independent next-step guard');ck(all(a.bits(v,w)for v,w in zip(x,old)),'atomic failure input')
 else:raise AssertionError('original guard accepted')
ck(a.K.broadband_heat is a.BASE and a.E.O.column_flux is a.E.oldflux and a.newglob['properties']is a.OLDPROP and a.X.solar_grid is a.ORIG_SOLAR,'scope restoration')
paired={}
for k,rows in p['times'].items():
 paired[k]={f:[t[f]/b[f]for t,b in zip(rows,p['times']['direct3'])]for f in ('cpu','wall')}
 paired[k].update({f+'Median':statistics.median(paired[k][f])for f in ('cpu','wall')})
report=dict(checks=count,pairedRatios=paired,maxResiduals=worst,fullIndependentReplay='--replay'in sys.argv,actualStages=1+len(R['holdout']),primaryFields=p['matchedFields'],scope='Actual Q156 raw archived stage outputs and omitted original field SHA, independent budgets, exact cache guards. Q155 and Q144 limits retained.')
(P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(count,worst)
