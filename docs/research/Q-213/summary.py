"""Compare only actually archived paired runs; fail closed on missing controls."""
from pathlib import Path
import json,math,hashlib
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent

def load(m,c,h,s='DOP853'):
 f=P/f'm{m}-c{c}-h{h:g}-{s}.json';a=json.loads(f.read_text());x=np.load(f.with_suffix('.npz'));assert 'seeds' in x.files;return a,x

def diff(a,b):
 return abs(a-b)/abs(b) if b else 0. if a==0 else None

def gate(a,b):
 metrics={k:diff(a[k],b[k]) for k in ('arrivalKg','settledN','releasedPerM2')};pass_=all(v is not None and v<=t for v,t in zip(metrics.values(),(.02,.01,.01)))
 return dict(coarse=a['h'],fine=b['h'],metrics=metrics,passes=pass_)

def compare(m,c,hs):
 old=json.loads((D/'Q-207'/f'local-macro{m}.json').read_text());j=old['cells'].index(c);rows=[];cases=[]
 for h in hs:
  a,x=load(m,c,h);o=next(rr for rr in old['results'] if rr['h']==h);cases.append(a);rows.append(dict(h=h,arrivalKg=a['arrivalKg'],pooledKg=o['arrival'][j]*old['area'][j],release=a['releasedPerM2'],pooledRelease=sum(o['release'][j]),settledN=a['settledN'],residentRelease=a['residentReleasedPerM2'],residentRoot=a['residentRoot'],endPacketCount=len(x['pack']),releaseEvents=len(x['release']),cpu=a['cpu'],checks=a['checks'],maxPackets=a['maxPackets'],minPositiveEndpointIce=float(np.min(x['pack'][:,1])),freshMassBoundKg=[0.,a['arrivalKg']]))
 pairs=[gate(a,b) for a,b in zip(cases,cases[1:])];return dict(macro=m,cell=c,results=rows,pairs=pairs,selectedH=next((x['fine'] for x in pairs if x['passes']),None),scope='numerical diagnostic only; first passing local pair, not global validation')

def independent(m):
 a,x=load(m,257,.78125);b,y=load(m,257,.78125,'LSODA');ra={int(id):(n,t) for id,n,t in x['release']};rb={int(id):(n,t) for id,n,t in y['release']};pa={int(id):(i,n) for id,i,n in x['pack']};pb={int(id):(i,n) for id,i,n in y['pack']};e=set(ra)==set(rb);ep=set(pa)==set(pb);d=gate(a,b)['metrics'];maxdt=max(abs(ra[id][1]-rb[id][1]) for id in set(ra)&set(rb));maxdn=max(abs(ra[id][0]-rb[id][0])/rb[id][0] for id in set(ra)&set(rb));maxi=max(abs(pa[id][0]-pb[id][0])/x['seeds'][id,1] for id in set(pa)&set(pb));maxn=max(abs(pa[id][1]-pb[id][1])/x['seeds'][id,2] for id in set(pa)&set(pb));ok=e and ep and maxdt<1e-4 and maxi<1e-6 and maxn<1e-6 and all(v is not None and v<1e-5 for v in d.values());assert ok,(m,d,e,ep,maxdt,maxdn,maxi,maxn)
 return dict(macro=m,h=.78125,methods=['DOP853','LSODA'],metrics=d,identicalReleasedIDs=e,identicalSurvivingIDs=ep,maxRootSeconds=maxdt,maxReleaseCountRel=maxdn,maxMantleDiffOverSeed=maxi,maxActiveCountDiffOverSeed=maxn,cpu=[a['cpu'],b['cpu']],pass_=ok)

def main():
 results=[compare(m,c,([1.5625,.78125,.390625,.1953125] if c==257 else [1.5625,.78125])) for m in (1,2) for c in (114,120,163,257)];control=[independent(m) for m in (1,2)];files=sorted(P.glob('m*-c*-h*-*.npz'));meta=[dict(name=f.name,size=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in files];assert all(x['size']<800000 for x in meta)
 out=dict(results=results,independentSolver=control,files=meta,totalOperatorChecks=sum(r['checks'] for c in results for r in c['results']),totalCpu=sum(r['cpu'] for c in results for r in c['results']),selectedScope='No branch switched or global macro rerun. Two separate archived opening banks; no local result injected into macro2.');(P/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
