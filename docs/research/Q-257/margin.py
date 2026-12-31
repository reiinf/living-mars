"""Independent frost margin on actual accepted endpoints, not within-step causality.
Hydrostatic total loaded surface pressure times gas mole fraction. Ground
enthalpy inverted independently for finite CO2 frost or bare surface. No new
forcing, no extrapolated solid-vapor relation outside 85..200 K.
"""
from pathlib import Path
import sys,json,numpy as np,math
from scipy.optimize import brentq
from retention import read
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q
M=q.q

def diagnostic(st,b):
    g=float(st[b,9]);u=float(st[b,8]);a=st[b,:8].reshape(2,4);c=float(q.C[b])
    fn=lambda t:c*(t-M.TR)+(g*M.hs(t) if g>0 else 0)-u
    if g>0:
        t=brentq(fn,85,200,xtol=1e-12)
    else:t=M.TR+u/c
    assert abs(fn(t))<1e-5
    # Independent hydrostatic pressure formula includes atmospheric solid.
    pc=M.G*a[:,:3].sum()*a[0,0]/(a[0,0]+M.gam*a[0,1]);assert pc>0
    lnp=math.log(pc)
    if not (M.log_sat(85)<=lnp<=M.log_sat(200)) or not 85<=t<=200: return t,pc,None,None
    f=brentq(lambda x:M.log_sat(x)-lnp,85,200,xtol=1e-11)
    assert abs(M.log_sat(f)-lnp)<1e-10
    r=lnp-M.log_sat(t);d=t-f
    assert r*d<=1e-10
    return t,pc,r,d

def run():
    checks=0;prevPath=P.parent/'Q-251/frost-margin.json';past=json.loads(prevPath.read_text());from retention import sha
    previous=next(x for x in past['windows'] if x['version']==251);rows=[dict(previous,resumedFrom={'source':'Q251/frost-margin.json','sha256':sha(prevPath)})];bids=[int(np.flatnonzero(q.lat==x)[0]) for x in (-85,-75,-65,-55,-45,-35,85)];maxThermal=0.;peak={}
    for ver in (257,):
        path=P.parent/f'Q-{ver}';doc=json.loads((path/'continue-index.json').read_text());prev=None;acc={b:[] for b in bids};sols=[]
        for c in doc['chunks']:
            states,rec,route=read(path,c);assert prev is None or np.array_equal(states[0],prev);checks+=1;prev=states[-1].copy()
            report=[]
            for b in bids:
                sample=[]
                for i,st in enumerate(states[1:]):
                    t,pc,r,margin=diagnostic(st,b);checks+=2 if margin is None else 4
                    # Check actual q117 ground decoder for three selected
                    # indices per sol, independent inversion not altered.
                    if i in (0,len(states)//2-1,len(states)-2):
                        t0=M.soil(float(st[b,8]),float(st[b,9]),float(q.C[b]));err=abs(t-t0);maxThermal=max(maxThermal,err);assert err<1e-9;checks+=1
                    if margin is not None:sample.append((t,pc,r,margin,float(st[b,9])))
                a=np.array(sample).reshape(-1,5);notInDomain=len(states)-1-len(a);gross=route[:,:,b,1].sum();positive=np.maximum(route[:,:,b,2],0).sum();negative=np.minimum(route[:,:,b,2],0).sum()
                r=dict(latitude=float(q.lat[b]),valid=len(a),outsideDomain=notInDomain,grossSnowKgM2=float(gross),grossDepositionKgM2=float(positive),grossSublimationKgM2=float(negative),groundEndKgM2=float(states[-1,b,9]))
                if len(a):
                    r.update(surfaceKRange=[float(a[:,0].min()),float(a[:,0].max())],CO2PartialPaRange=[float(a[:,1].min()),float(a[:,1].max())],logSaturationRatioRange=[float(a[:,2].min()),float(a[:,2].max())],surfaceMinusFrostPointKRange=[float(a[:,3].min()),float(a[:,3].max())],medianSurfaceMinusFrostPointK=float(np.median(a[:,3])),positiveRatioEndpoints=int((a[:,2]>2e-10).sum()),negativeRatioEndpoints=int((a[:,2]<-2e-10).sum()))
                    acc[b].append(a)
                report.append(r)
            sols.append(dict(sol=c['sol'],bands=report))
        summaries=[]
        for b in bids:
            a=np.concatenate(acc[b],axis=0) if acc[b] else np.empty((0,5))
            x=dict(latitude=float(q.lat[b]),valid=len(a))
            if len(a):x.update(surfaceKRange=[float(a[:,0].min()),float(a[:,0].max())],logSaturationRatioRange=[float(a[:,2].min()),float(a[:,2].max())],surfaceMinusFrostPointKRange=[float(a[:,3].min()),float(a[:,3].max())],medianSurfaceMinusFrostPointK=float(np.median(a[:,3])),positiveRatioEndpoints=int((a[:,2]>2e-10).sum()),negativeRatioEndpoints=int((a[:,2]<-2e-10).sum()))
            summaries.append(x)
        rows.append(dict(version=ver,summary=summaries,sols=sols))
    out=dict(scope='only accepted endpoints after macro, not instantaneous pre-surface affinity or causal chronology. No saturation curve extrapolation. Actual archived finite states; selected uncached pre-surface replay independently in settling.py.',checks=checks,maxIndependentGroundTemperatureDifferenceK=maxThermal,windows=rows)
    (P/'frost-margin.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('frost margin',checks,maxThermal,rows[-1]['summary'])
if __name__=='__main__':run()
