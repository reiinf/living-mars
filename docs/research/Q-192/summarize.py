"""Matched full 200s actual endpoints, phase/arrival/lineage and ground phase diagnostics."""
import provider as V
import numpy as np,json,hashlib
P=V.P;K=V.K;m,z,*_=K.C.q101.inputs();A=m.area.astype(np.longdouble);src=np.load(V.D/'Q-186/event-state-00.npz')
def surface(f):
 Ts,Td,L=K.C.ground.surface_decode(f['s'],K.p,K.C.CS,K.C.CD);return dict(liquidKg=float(A@L.astype(np.longdouble)),liquidCells=int(np.count_nonzero(L>0)),wetCells=int(np.count_nonzero(f['s'][:,0]>0)),surfaceT=[float(Ts.min()),float(Ts.max())],wetSurfaceT=[float(Ts[f['s'][:,0]>0].min()),float(Ts[f['s'][:,0]>0].max())])
out=dict(openingSurface=surface(src),controls={})
for name in ('coarse','refined'):
 r=json.load(open(P/(name+'.json')));assert r['status']=='complete';s=r['steps'][-1];assert s['time']==24600.;f=np.load(P/s['state']['file']);lin=np.load(P/s['lineageArchive']['file'])['line'];L=lin[:,5:]
 out['controls'][name]=dict(time=s['time'],steps=len(r['steps']),externalTOA=s['toa'],terrainTorqueBook=s['terrain'],airIce=s['airIce'],groundWater=s['groundWater'],surface=surface(f),groundArrival=s['settled'],lineage=s['lineage'],cellsWithArrival=int(np.count_nonzero(L[:,0]>0)),cellsWithPositiveLower=int(np.count_nonzero(L[:,1]>0)),cellsWithPositiveUpper=int(np.count_nonzero(L[:,2]>0)),releasedCount=sum(x['phaseEvents']['releasedCount'] for x in r['steps']),releasedBinsStageSum=sum(x['phaseEvents']['events'] for x in r['steps']),grossPhaseGrowth=sum(x['phaseEvents']['grossGrowth'] for x in r['steps']),grossPhaseSublim=sum(x['phaseEvents']['grossSublim'] for x in r['steps']),activationCount=sum(x['lineage']['activatedCount']for x in r['steps']),maxGlobalResidual=max(max(x['bookResidual'])for x in r['steps']),maxOriginResidual=max(max(x['originResidual'])for x in r['steps']),cpu=sum(x['timing']['cpu']for x in r['steps']),wall=sum(x['timing']['wall']for x in r['steps']))
a,b=out['controls']['coarse'],out['controls']['refined'];out['refinedMinusCoarse']={k:b[k]-a[k]for k in ('airIce','groundArrival','groundWater','externalTOA','terrainTorqueBook','releasedCount','releasedBinsStageSum','grossPhaseGrowth','grossPhaseSublim')};out['relative']={k:b[k]/a[k]-1 for k in ('airIce','groundArrival','groundWater','externalTOA','releasedCount')}
(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2),flush=True)
