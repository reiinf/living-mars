"""Sharp mass-only bounds for retained gross snow in a finite ground stock.
No tracer is invented. Every half deposits snow first, then signed gas exchange.
Conditional no ground transport; rounding reconciliation tracked and widened.
"""
from pathlib import Path
import sys,json,hashlib,numpy as np
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(path,c):
    p=path/c['file'];assert sha(p)==c['sha'];f=c.get('entryPrefix','')
    with np.load(p,allow_pickle=False) as a:states=a[f+'states'].copy();rec=a[f+'records'].copy()
    r=c['route'];rp=path/r['file'];assert sha(rp)==r['sha']
    with np.load(rp,allow_pickle=False) as a:rt=a[r.get('key','route')].copy()
    return states,rec,rt

def advance(G,L,U,s,d):
    # feasible attainable inventory extrema; loss can remove anything held
    # at that instant. Depositions are non-overlapping labels on ground.
    G1=G+s; L1=L+s; U1=U+s; loss=np.maximum(0,-d)
    G2=G1+d; L2=np.maximum(0,L1-loss);U2=np.minimum(np.maximum(0,G2),U1)
    return G2,L2,U2

def oracle():
    # Exhaustive integer inventory enumeration with all possible constituent
    # removals, not the same analytic recurrence. Includes zero ground,
    # both deposition modes, prior and new snow, partial or complete loss.
    checked=0;front={(0,frozenset({0})),(1,frozenset({0})),(2,frozenset({0})),(3,frozenset({0}))}
    for _ in range(5):
        nxt=set()
        for G,possible in front:
            for snow in range(3):
                for d in range(-(G+snow),3):
                    if G+snow+d>10:continue
                    result=set()
                    for L in possible:
                        if d>=0:result.add(L+snow)
                        else:
                            # explicitly enumerate removed counts from the two bins
                            for x in range(L+snow+1):
                                for y in range(G-L+1):
                                    if x+y==-d:result.add(L+snow-x)
                    assert result
                    g,l,u=advance(np.array([G]),np.array([min(possible)]),np.array([max(possible)]),np.array([snow]),np.array([d]))
                    assert g[0]==G+snow+d and l[0]==min(result) and u[0]==max(result)
                    assert result==set(range(int(l[0]),int(u[0])+1))
                    checked+=4;nxt.add((int(g[0]),frozenset(result)))
        front=nxt
    return checked

def run():
    W=q.W*q.AREA;checks=0;worst=0.;out={}
    priorPath=P.parent/'Q-280/retention.json';prior=json.loads(priorPath.read_text());priorSha=sha(priorPath)
    for scope,oldKey in [('Q289',None),('Q280_to_Q289','Q280'),('Q215_to_Q289','Q215_to_Q280')]:
        versions=(289,)
        g=None;l=np.zeros(q.N);u=l.copy();mix=l.copy();snow=l.copy();dep=l.copy();sub=l.copy();err=l.copy();records=[];last=None
        # Track two extremal removal policies independently, exact hypothetical
        # snow-first and snow-last; these attain bounds before roundoff.
        first=l.copy();lastPolicy=l.copy();resume=None
        if oldKey is not None:
            b=prior[oldKey]['bands'];assert list(q.lat)==[x['latitude'] for x in b];checks+=q.N
            g=np.array([x['groundKgM2']for x in b]);snow=np.array([x['snowGrossKgM2']for x in b]);dep=np.array([x['directDepositionKgM2']for x in b]);sub=np.array([x['grossSublimationKgM2']for x in b]);l=np.array([x['retainedLowerKgM2']for x in b]);u=np.array([x['retainedUpperKgM2']for x in b]);mix=np.array([x['hypotheticalPerfectMixKgM2']for x in b]);err=np.array([x['cumulativeRoundoffKgM2']for x in b]);opening=g-snow-dep+sub;first=l.copy();lastPolicy=u.copy()
            assert np.all(l<=u) and np.all(u<=g+1e-10) and np.all(mix>=l-1e-10) and np.all(mix<=u+1e-10);checks+=4*q.N
            resume=dict(prior='Q280/retention.json',priorScope=oldKey,sha256=priorSha,previousSols=len(prior[oldKey]['sols'])+int((prior[oldKey].get('resumedFrom')or {}).get('previousSols',0)),groundKg=float(W@g))
        for ver in versions:
            path=P.parent/f'Q-{ver}';d=json.loads((path/'continue-index.json').read_text())
            for c in d['chunks']:
                states,rec,rt=read(path,c);assert rt.shape==(len(rec),2,q.N,3);checks+=1
                if g is None:g=states[0,:,9].copy();opening=g.copy()
                else:assert np.array_equal(states[0,:,9],g);checks+=1
                for i in range(len(rec)):
                    assert np.array_equal(states[i,:,9],g);checks+=1
                    for h in range(2):
                        s=rt[i,h,:,1];d0=rt[i,h,:,2];loss=np.maximum(-d0,0.)
                        assert np.all(s>=0) and np.all(loss<=g+s+1.e-10);checks+=2*q.N
                        snow+=s;dep+=np.maximum(d0,0);sub+=loss
                        prev=g.copy();g,l,u=advance(g,l,u,s,d0)
                        # independent policy update: subtract tagged first, or
                        # consume untagged before tagged. This also handles a
                        # subsequent deposit after previous material is lost.
                        f=first+s;v=lastPolicy+s
                        first=f-np.minimum(f,loss)
                        lastPolicy=v-np.maximum(0,loss-np.maximum(0,prev+s-v))
                        assert np.max(abs(first-l))<max(1e-10,float(err.max())+1e-10)
                        assert np.max(abs(lastPolicy-u))<max(1e-10,float(err.max())+1e-10)
                        checks+=2*q.N
                        # illustrative uniform mixing, NOT an identified physical process.
                        mix=(mix+s)*np.divide(np.maximum(0,prev+s-loss),prev+s,out=np.zeros_like(prev),where=prev+s>0)
                        assert np.all(g>=-1.e-10) and np.all(l>=-1.e-10) and np.all(u>=l-1.e-10);checks+=3*q.N
                    true=states[i+1,:,9].copy();delta=true-g;err+=abs(delta);worst=max(worst,float(np.max(abs(delta))));assert np.max(abs(delta))<1e-9;checks+=q.N
                    # Explicit roundoff-safe enclosure; no arbitrary survival
                    # where actual ground is exactly bare. Do not accumulate a
                    # numerical label as physical stock.
                    l=np.minimum(true,np.maximum(0,l-np.maximum(-delta,0)))
                    u=np.minimum(true,np.maximum(0,u+np.maximum(delta,0)))
                    first=np.minimum(true,np.maximum(0,first-np.maximum(-delta,0)))
                    lastPolicy=np.minimum(true,np.maximum(0,lastPolicy+np.maximum(delta,0)))
                    mix=np.minimum(true,np.maximum(0,mix));g=true
                    assert np.all(l<=u+1e-10) and np.all(u<=g+1e-10) and np.all(mix>=l-1e-10) and np.all(mix<=u+1e-10);checks+=4*q.N
                    assert np.max(abs(g-(opening+snow+dep-sub)))<=max(1e-9,float(err.max())*3+1e-9);checks+=q.N
                records.append(dict(version=ver,sol=c['sol'],groundKg=float(W@g),newSnowGrossKg=float(W@snow),newSnowRetainedLowerKg=float(W@l),newSnowRetainedUpperKg=float(W@u),hypotheticalPerfectMixKg=float(W@mix)))
        def weighted(mask):
            w=W[mask];G=float(w@g[mask]);S=float(w@snow[mask]);L=float(w@l[mask]);U=float(w@u[mask]);D=float(w@dep[mask]);B=float(w@sub[mask]);E=float(w@err[mask]);return dict(groundKg=G,grossSnowKg=S,directDepositionKg=D,grossSublimationKg=B,retainedSnowLowerKg=L,retainedSnowUpperKg=U,retainedSnowLowerFractionGross=(L/S if S>0 else None),retainedSnowUpperFractionGross=(U/S if S>0 else None),hypotheticalPerfectMixKg=float(w@mix[mask]),cumulativeReconciliationKg=E)
        out[scope]=dict(resumedFrom=resume,north=weighted(q.lat>0),south=weighted(q.lat<0),global_=weighted(np.ones(q.N,bool)),bands=[dict(latitude=float(q.lat[i]),groundKgM2=float(g[i]),snowGrossKgM2=float(snow[i]),directDepositionKgM2=float(dep[i]),grossSublimationKgM2=float(sub[i]),retainedLowerKgM2=float(l[i]),retainedUpperKgM2=float(u[i]),hypotheticalPerfectMixKgM2=float(mix[i]),cumulativeRoundoffKgM2=float(err[i]))for i in range(q.N)],sols=records)
    analyticChecks=oracle();checks+=analyticChecks
    out.update(analyticIntegerEnumerationChecks=analyticChecks,scope='ground-only label of snow arriving within selected window, no recapture label after sublimation, no actual tracer, sharp chronological mass-only bounds in exact arithmetic widened by recorded endpoint roundoff; mixing diagnostic hypothetical',checks=checks,maxEndpointRouteRoundoffKgM2=worst)
    (P/'retention.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('retention',checks,worst,out['Q289']['south'],out['Q215_to_Q289']['south'])
if __name__=='__main__':run()
