"""Independent Q280 conservation and prior join from raw accepted archives.
No imports of Q280/Q129 solvers or route reconstruction. Derive equal-angle
surface weights directly from analytic spherical area, use actual mass fields.
"""
import numpy as np,json,hashlib
from pathlib import Path
p=Path(__file__).resolve().parent
r=p.parent/'Q-280'
indexBytes=(r/'continue-index.json').read_bytes();d=json.loads(indexBytes)
q=p.parent/'Q-278'
prior=json.loads((q/'continue-index.json').read_text());prevCp=q/prior['chunks'][-1]['file']
G=np.longdouble(3.71);A=4*np.longdouble(np.pi)*np.longdouble(3389500.)**2
lat=np.linspace(-90.,90.,19,dtype=np.longdouble)*np.longdouble(np.pi)/180;w=np.diff(np.sin(lat))/2
assert abs(w.sum()-1)<1e-15
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
count=0
def ck(x,m):
 global count
 if not np.all(x):raise AssertionError(m)
 count+=np.size(x)
ck(sha(prevCp)==prior['chunks'][-1]['sha'],'prior checkpoint actual pin')
with np.load(prevCp) as f:prev=f['states'][-1].copy()
stock_idx=[0,1,2,4,5,6,9]; C0=None;N0=None;P0=None;E0=None;cumNet=np.longdouble(0);allP=[];zeroEvents=[];gainEvents=[];worst={'carbonKg':0.,'inertKg':0.,'groundKgM2':0.,'pressurePa':0.,'energyStepJm2':0.,'energyCumulativeJm2':0.,'radiationIdentityJm2':0.};rows=0
for c in d['chunks']:
 f=r/c['file'];rc=r/c['route']['file'];ck(sha(f)==c['sha'] and sha(rc)==c['route']['sha'],'actual file pins')
 with np.load(f) as z:
  prefix=c.get('entryPrefix','');S=z[prefix+'states'].copy();record=z[prefix+'records'].copy();stats=z[prefix+'stats'].copy().astype(np.longdouble)
 with np.load(rc) as z:rt=z[c['route'].get('key','route')].copy().astype(np.longdouble)
 ck(np.array_equal(prev,S[0]),'same prior byte state')
 ck(np.array_equal(record[:,4],np.arange(d['sourceSteps']+rows,d['sourceSteps']+rows+len(record))),'no skipped steps')
 rows+=len(record);prev=S[-1].copy();S=S.astype(np.longdouble)
 ck(S[:,:,stock_idx]>=0,'nonnegative physical stocks')
 C=S[:,:,[0,2,4,6,9]].sum(axis=2)@w*A;N=S[:,:,[1,5]].sum(axis=2)@w*A
 P=G*(S[:,:,[0,1,2,4,5,6]].sum(axis=2)@w)
 E=S[:,:,[3,7,8]].sum(axis=2)@w
 if C0 is None:C0=C[0];N0=N[0];P0=P[0];E0=E[0]
 net=stats[:,d['keys'].index('net')];lw=stats[:,d['keys'].index('lw')];sw=stats[:,d['keys'].index('sw')]
 radErr=net-(sw-lw);deltaE=np.diff(E)-net;cumErr=(E[1:]-E0)-cumNet-np.cumsum(net,dtype=np.longdouble);cumNet+=np.sum(net,dtype=np.longdouble)
 ck(abs(radErr)<1e-8,'radiation ledger');ck(abs(deltaE)<1e-7,'loaded energy per step');ck(abs(cumErr)<1e-6,'loaded cumulative energy')
 for k,v in [('radiationIdentityJm2',radErr),('energyStepJm2',deltaE),('energyCumulativeJm2',cumErr)]:worst[k]=max(worst[k],float(np.max(abs(v))))
 cerror=np.max(abs(C-C0));nerror=np.max(abs(N-N0));worst['carbonKg']=max(worst['carbonKg'],float(cerror));worst['inertKg']=max(worst['inertKg'],float(nerror))
 ck(cerror<1000 and nerror<100,'global finite atmosphere/ground stock')
 groundRoute=rt[:,:,:,1:].sum(axis=(1,3));massError=np.diff(S[:,:,9],axis=0)-groundRoute
 presError=np.diff(P)+G*(groundRoute@w)
 ck(abs(massError)<1e-9,'each local ground ledger');ck(abs(presError)<1e-9,'global pressure mass attribution')
 worst['groundKgM2']=max(worst['groundKgM2'],float(np.max(abs(massError))));worst['pressurePa']=max(worst['pressurePa'],float(np.max(abs(presError))))
 ck(abs(P[-1]-c['metrics']['P'])<1e-9,'reported pressure from actual stock')
 allP.extend(np.diff(P).astype(float).tolist())
 for k,j in np.argwhere((S[:-1,:,9]==0)&(S[1:,:,9]>0)):
  gainEvents.append({'sol':c['sol'],'localStep':int(k),'lat':int(-85+j*10),'afterKgM2':float(S[k+1,j,9])})
 for k,j in np.argwhere((S[:-1,:,9]>0)&(S[1:,:,9]==0)):
  zeroEvents.append({'sol':c['sol'],'localStep':int(k),'lat':int(-85+j*10),'priorKgM2':float(S[k,j,9]),'afterKgM2':float(S[k+1,j,9])})
ck(rows==d['steps']-d['sourceSteps'],'accepted step count')
output={'status':'PASS','sourceCheckpointSHA':sha(prevCp),'indexSHA':hashlib.sha256(indexBytes).hexdigest(),'indexStatus':d['status'],'sols':len(d['chunks']),'steps':rows,'checks':count,'worstResidual':worst,'pressureStartPa':float(P0),'pressureEndPa':float(P[-1]),'pressurePositiveSteps':int(np.count_nonzero(np.array(allP)>0)),'pressureNegativeSteps':int(np.count_nonzero(np.array(allP)<0)),'exactMacroExhaustionEvents':zeroEvents,'exactMacroNewStockEvents':gainEvents,'postExhaustionReappearance':[g for g in gainEvents if any(z['lat']==g['lat'] and (z['sol'],z['localStep'])<(g['sol'],g['localStep']) for z in zeroEvents)],'scope':'macro endpoints and direct finite routes only; not independent substep dynamics or half-step exhaustion proof'}
(p/'polar-results.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps(output,indent=2))
