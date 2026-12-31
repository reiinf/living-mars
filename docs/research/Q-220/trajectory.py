"""New actual 4×50 s moving pooled transport (only carrier coefficients), Q192 baseline."""
from pathlib import Path
import sys, json, hashlib, time, importlib.util
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent
sys.path.insert(0,str(D/'Q-192'))
import provider as V
K=V.K
def h(a): return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p, data):
    tmp=p.with_suffix('.tmp.npz');np.savez_compressed(tmp,**data);assert tmp.stat().st_size<800000;tmp.replace(p)
    return dict(file=p.name,sha=sha(p),arrays={k:h(v)for k,v in data.items()})
KEEP=set('record q0 s0 I0 N0 U0 Ng0 q s I N U Ng frozen mix_dq fall_dq rad_dq ground_dq localQ h_F h_St phaseEventTime phaseRelease phaseBorn deposited evaporated groundCohortI fallCohortI'.split())
def main():
    src=D/'Q-186/event-state-00.npz';f=np.load(src);args=[f[k].copy()for k in V.KEYS]
    prev=np.load(D/'Q-186/event-first.npz');assert all(np.array_equal(a,prev[k])for a,k in zip(args,V.KEYS))
    t=float(prev['record'][1]+prev['record'][0]/2);assert t==24400.
    day=json.load(open(D/'Q-132/held.json'))['case']['day'];sp=importlib.util.spec_from_file_location('q220forcing',D/'Q-132/experiment.py');drive=importlib.util.module_from_spec(sp);sp.loader.exec_module(drive)
    records=drive.forcing_at(200,50.,day,t);m,z,*_=K.C.q101.inputs();A=m.area.astype(np.longdouble);table=V.Policy()
    def book(q,s):
        with K.X.K.K.scoped():return A@K.C.book(q,s,z,m,K.C.OMEGA)[2].astype(np.longdouble)
    def orig(a):
        n,u,g=a[3:];return A@(n.reshape(m.n,2,2,3).sum(axis=(1,3))+u.sum(axis=(1,3))+g.reshape(m.n,2,3).sum(axis=2)).astype(np.longdouble)
    B0=book(*args[:2]);N0=orig(args);toa=np.longdouble(0.);terrain=np.longdouble(0.);stats=dict(source='Q-186/event-state-00.npz',sourceSHA=sha(src),steps=[],status='running',requested=24600.,accepted=t,dt=50.)
    for j,rec in enumerate(records):
        old=[a.copy() for a in args]
        # Q192 alternating scalar phase-only sequence F,R,F,R at identical times.
        out,Q,T=V.run(args,z,m,rec,bool(j%2),'refined',table)
        args=list(out[:6]);q,s,I,N,U,Ng=args;led,fr=out[6:];toa+=A@(led['ASR']-led['OLR']).astype(np.longdouble);terrain+=rec[0]*np.sum(led['h_St'],dtype=np.longdouble)
        bb=book(q,s)-B0-np.array([0,0,toa,terrain],np.longdouble);br=np.asarray(abs(bb)/np.maximum(1,abs(B0)),float);nr=np.asarray(abs(orig(args)-N0)/np.maximum(1,abs(N0)),float);assert max(br)<2e-10 and max(nr)<2e-12
        qmeta,info=V.compact_records(Q);assert info['positiveCohorts']==len(qmeta['coords']);assert info['maxBudget']<=V.tab.BUDGET+1e-18
        # exact omitted array hashes support later independent replay, no duplicate full raw arrays.
        last=dict(record=np.asarray(rec),**{k+'0':a for k,a in zip(V.KEYS,old)},**dict(zip(V.KEYS,args)),frozen=fr,**led)
        sm=save(P/f'carrier-{j+1}.npz',{k:v for k,v in last.items()if k in KEEP});sm['omitted']={k:h(v)for k,v in last.items()if k not in KEEP}
        query=save(P/f'carrier-queries-{j+1}.npz',qmeta)
        stats['steps'].append(dict(step=j+1,record=rec,reverse=bool(j%2),sample=sm,queries=query,info=info,wall=T['wall'],CPU=T['cpu'],dragCalls=T['drag']['calls'],dragExtended=T['drag']['extended'],bookResidual=br.tolist(),originResidual=nr.tolist(),toa=float(toa),terrain=float(terrain),airIce=float(A@I.sum(axis=(1,2))),arrival=float(A@led['groundCohortI'].sum(axis=1)),release=float(A@led['phaseRelease'].sum(axis=(1,2))),activation=float(A@led['phaseBorn'].sum(axis=(1,2)))))
        stats['accepted']=float(rec[1]+rec[0]/2)
        (P/'carrier.json').write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n')
        print('actual carrier',j+1,'accepted',stats['accepted'],'wall',T['wall'],'release',stats['steps'][-1]['release'],flush=True)
    stats['status']='complete';(P/'carrier.json').write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
