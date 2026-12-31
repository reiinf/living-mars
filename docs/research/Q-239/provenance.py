"""Independent 3-source ground stock attribution by feasible mass bounds.
All opening material is class O; each subsequent solid snow entry is class S,
positive gas deposition class D. Gas exit erases ground label, no Lagrangian
molecule/atmosphere labels. Marginal bounds sharp, not simultaneous extrema.
"""
from pathlib import Path
import json,sys,numpy as np
from retention import read,sha,advance as snow_advance
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q

def box(G,L,U,s,d):
    gains=np.array([np.zeros_like(s),s,np.maximum(d,0)])
    loss=np.maximum(0,-d);nextG=G+s+d
    return nextG,np.maximum(0,L+gains-loss),np.minimum(np.maximum(0,nextG),U+gains)

def integer_oracle():
    # Enumerate reachable integer label triples without using bound recurrence.
    # Label extrema individually attainable; not arbitrary independent triples.
    n=0;front={(0,frozenset({(0,0,0)})),(1,frozenset({(1,0,0)})),(2,frozenset({(2,0,0)}))}
    for i in range(4):
        nxt=set()
        for G,possible in front:
            a=np.array(sorted(possible));L=a.min(0);U=a.max(0)
            for s in range(3):
                for d in range(-(G+s),3):
                    if G+s+d>6:continue
                    result=set()
                    for o,x,y in possible:
                        if d>=0:result.add((o,x+s,y+d));continue
                        for ro in range(o+1):
                            for rx in range(x+s+1):
                                ry=-d-ro-rx
                                if 0<=ry<=y:result.add((o-ro,x+s-rx,y-ry))
                    assert result
                    ng,nl,nu=box(np.array([G]),L[:,None],U[:,None],np.array([s]),np.array([d]));a=np.array(sorted(result));assert ng[0]==G+s+d and np.array_equal(nl[:,0],a.min(0)) and np.array_equal(nu[:,0],a.max(0));n+=7
                    nxt.add((int(ng[0]),frozenset(result)))
        front=nxt
    return n

def run():
    W=q.W*q.AREA;out={};checks=integer_oracle();oracle_checks=checks;max_res=0.
    priorPath=P.parent/'Q-233/provenance.json';prior=json.loads(priorPath.read_text());priorSha=sha(priorPath);priorRetention=json.loads((P.parent/'Q-233/retention.json').read_text())
    for label,oldKey in [('Q239',None),('Q233_to_Q239','Q233'),('Q215_to_Q239','Q215_to_Q233')]:
        versions=(239,)
        G=None;L=U=G;gross=None;recon=None;totals=[];observedSols=[];resume=None
        if oldKey is not None:
            b=prior[oldKey]['bands'];r=priorRetention[oldKey]['bands'];assert list(q.lat)==[x['latitude']for x in b]==[x['latitude']for x in r];checks+=2*q.N
            G=np.array([x['groundKgM2']for x in b]);L=np.array([x['lowerKgM2']for x in b]).T;U=np.array([x['upperKgM2']for x in b]).T;gross=np.array([x['sourceGrossKgM2']for x in b]).T;recon=np.array([x['cumulativeRoundoffKgM2']for x in r]);first=L.copy();last=U.copy();original=gross[0].copy()
            assert np.all(L<=U+1e-9) and np.all(L.sum(0)<=G+1e-9) and np.all(U.sum(0)>=G-1e-9);checks+=5*q.N
            assert np.allclose(L[1],[x['retainedLowerKgM2']for x in r],rtol=0,atol=1e-10) and np.allclose(U[1],[x['retainedUpperKgM2']for x in r],rtol=0,atol=1e-10);checks+=2*q.N
            resume=dict(prior='Q233/provenance.json',priorScope=oldKey,sha256=priorSha,previousSols=len(prior[oldKey]['sols'])+int((prior[oldKey].get('resumedFrom')or {}).get('previousSols',0)),groundKg=float(W@G))
        for ver in versions:
            p=P.parent/f'Q-{ver}';doc=json.loads((p/'continue-index.json').read_text());assert doc['status']=='complete'
            for c in doc['chunks']:
                states,rec,rt=read(p,c)
                if G is None:
                    G=states[0,:,9].copy();L=np.stack([G,np.zeros(q.N),np.zeros(q.N)]);U=L.copy();gross=L.copy();recon=np.zeros(q.N)
                    # Extremal realizations independently carry tagged stock for
                    # each label through real gains and finite loss. Six worlds,
                    # not a simultaneous composition at their marginal extrema.
                    first=L.copy();last=L.copy();original=G.copy()
                else:assert np.array_equal(G,states[0,:,9]);checks+=1
                for i in range(len(rec)):
                    for h in range(2):
                        s=rt[i,h,:,1];d=rt[i,h,:,2];loss=np.maximum(-d,0);new=np.stack([np.zeros(q.N),s,np.maximum(d,0)])
                        assert np.all(new>=0) and np.all(G+s+d>=-1e-10);checks+=4*q.N
                        gross+=new
                        nG,nL,nU=box(G,L,U,s,d)
                        # independent realization for each marginal bound
                        f=first+new;t=last+new
                        first=f-np.minimum(f,loss)
                        last=t-np.maximum(0,loss-np.maximum(0,G+s-t))
                        assert np.max(abs(first-nL))<1e-9 and np.max(abs(last-nU))<1e-9;checks+=6*q.N
                        G,L,U=nG,nL,nU
                    actual=states[i+1,:,9];r=actual-G;recon+=abs(r);max_res=max(max_res,float(abs(r).max()));assert abs(r).max()<1e-9;checks+=q.N
                    # Roundoff only, not a physical unlabeled mixture. Widen all
                    # feasible marginals conservatively and enforce actual stock.
                    L=np.minimum(actual,np.maximum(0,L-np.maximum(-r,0)))
                    U=np.minimum(actual,np.maximum(0,U+np.maximum(r,0)))
                    first=np.minimum(actual,np.maximum(0,first-np.maximum(-r,0)))
                    last=np.minimum(actual,np.maximum(0,last+np.maximum(r,0)))
                    G=actual.copy()
                    assert np.all(L<=U+1e-9) and np.all(L.sum(0)<=G+1e-9) and np.all(U.sum(0)>=G-1e-9);checks+=5*q.N
                observedSols.append(dict(version=ver,sol=c['sol'],groundKg=float(W@G),lowerKg=(L@W).tolist(),upperKg=(U@W).tolist()))
        def agg(mask):
            w=W[mask];lo=L[:,mask]@w;hi=U[:,mask]@w;source=gross[:,mask]@w;return dict(groundKg=float(G[mask]@w),sourceGrossKg=source.tolist(),lowerKg=lo.tolist(),upperKg=hi.tolist(),marginalWidthKg=(hi-lo).tolist(),grossMinusRetentionLowerKg=(source-hi).tolist(),grossMinusRetentionUpperKg=(source-lo).tolist(),reconciledRoundoffKg=float(recon[mask]@w))
        out[label]=dict(resumedFrom=resume,north=agg(q.lat>0),south=agg(q.lat<0),global_=agg(np.ones(q.N,bool)),bands=[dict(latitude=float(q.lat[i]),groundKgM2=float(G[i]),sourceGrossKgM2=gross[:,i].tolist(),lowerKgM2=L[:,i].tolist(),upperKgM2=U[:,i].tolist())for i in range(q.N)],sols=observedSols)
    old=json.loads((P/'retention.json').read_text())
    for k in ('Q239','Q233_to_Q239','Q215_to_Q239'):
        for mask in ('north','south','global_'):
            a=out[k][mask];b=old[k][mask]
            assert np.isclose(a['lowerKg'][1],b['retainedSnowLowerKg'],rtol=1e-12,atol=1e-5) and np.isclose(a['upperKg'][1],b['retainedSnowUpperKg'],rtol=1e-12,atol=1e-5);checks+=2
    out.update(scope='sharp marginal mass constraints in exact arithmetic widened by recorded endpoint roundoff; ground-only label last route since start; no molecule tracer, no jointly attainable independent extremes claimed',labels=['openingStock','solidSnow','directFrost'],integerOracleChecks=oracle_checks,checks=checks,maxEndpointRouteRoundoffKgM2=max_res)
    (P/'provenance.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('provenance',checks,max_res,out['Q239']['south'],out['Q215_to_Q239']['south'])
if __name__=='__main__':run()
