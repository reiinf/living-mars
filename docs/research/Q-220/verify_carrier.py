"""Independent actual pooled carrier checksum, finite stock, optical coordinate and budget audit."""
from pathlib import Path
import math,json,hashlib
import numpy as np
from carrier import K,m,z,A,load,T
P=Path(__file__).resolve().parent;D=P.parent;count=0
def ck(v,n=1):
    global count
    assert bool(v);count+=n
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def stock(q,s):
    b=np.stack(((q[:,:,0]-q[:,:,5]).sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(axis=1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3]),axis=1)
    return A.astype(np.longdouble)@b.astype(np.longdouble)
def origin(n,u,g):return A.astype(np.longdouble)@(n.reshape(m.n,2,2,3).sum(axis=(1,3))+u.sum(axis=(1,3))+g.reshape(m.n,2,3).sum(axis=2)).astype(np.longdouble)
def main():
    j=json.load(open(P/'carrier.json'));ck(j['status']=='complete' and len(j['steps'])==4 and j['accepted']==24600.)
    src=D/j['source'];ck(sha(src)==j['sourceSHA']);prev=np.load(src);keys=('q','s','I','N','U','Ng');b0=stock(prev['q'],prev['s']);n0=origin(*(prev[k]for k in keys[3:]));worst=0.;nerr=0.;queries=0;last=24400.
    for r in j['steps']:
        x,act,uf,ug,f=load(r['step'])
        for k in keys:ck(np.array_equal(f[k+'0'],prev[k]),f[k].size)
        ck(last==f['record'][1]-f['record'][0]/2 and f['record'][0]==50.);last+=50.
        b=stock(f['q'],f['s'])-b0-np.array([0,0,r['toa'],r['terrain']],np.longdouble);e=float(np.max(abs(b)/np.maximum(1,abs(b0))));worst=max(worst,e);ck(e<2e-10)
        ne=float(np.max(abs(origin(*(f[k]for k in keys[3:]))-n0)/np.maximum(1,abs(n0))));nerr=max(nerr,ne);ck(ne<2e-12)
        ck(np.all(f['phaseBorn']==0),f['phaseBorn'].size);ck(np.all((f['I']>0)==(f['N']>0)),f['I'].size)
        ck(np.allclose(f['s'][:,0],f['s0'][:,0]+f['groundCohortI'].sum(axis=1)+f['deposited']-f['evaporated'],rtol=0.,atol=1e-10),320)
        meta=r['queries'];p=P/meta['file'];ck(sha(p)==meta['sha']);q=np.load(p)
        for k,v in meta['arrays'].items():ck(hashlib.sha256(np.ascontiguousarray(q[k]).tobytes()).hexdigest()==v,q[k].size)
        coords=q['coords'];codes=r['info']['codes'];queries+=len(coords);ck(len(coords)==r['info']['positiveCohorts']);ck(len(set(q['colhash']))==r['info']['columns'])
        for col,t,rr,area,l,k,code,cost in coords:
            ck(160<=t<=270 and .8<=rr<=250 and area>0 and l in (0,1) and 0<=k<6 and 0<=code<len(codes) and cost>=0)
            if rr>100:ck(codes[int(code)]!='empirical')
        for col in range(len(q['colhash'])):
            v=coords[coords[:,0]==col];ck(len(v)>0 and len(set((a[4],a[5])for a in v))==len(v));ck(abs(math.fsum(v[:,7])-q['budget'][col])<1e-16);ck(q['budget'][col]<=T.V.tab.BUDGET+1e-18)
        prev=f
    out=dict(status='PASS',checks=count,carrierSteps=4,queryRows=queries,maximumStockResidual=worst,maximumOriginResidual=nerr,scope='hashes and ledger, not independent optical recalculation')
    (P/'carrier-verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
