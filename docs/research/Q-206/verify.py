"""Independent reverse donor projection, dual integrator, conservation and finite stage guard."""
from pathlib import Path
import sys,json,math,collections,copy
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-200'))
import packets as Q
sys.path.insert(0,str(P))
import run as R
A=Q.m.area
checks=0;worst=0.;event=0.;mantle=0.
def ck(a):
    global checks
    assert a;checks+=1

def close(a,b,tol=3e-12):
    global worst
    e=abs(a-b)/max(abs(a),abs(b),1e-250);worst=max(worst,e);ck(e<=tol)

def lookup(row):
    o={}
    for a in row['rows']:
        k=(a['seed'],a['branch'],a['bin']);ck(k not in o);o[k]=a
    return o

def orig(seed):return (seed//12,seed//6%2,seed%6)

def before0(x,c,l):
    return {((a*2+ll)*6+k,-1,k):(i,n) for a,ll,k,i,n in Q.packets(x,c,l)}

def assert_expected(row,expect):
    actual=lookup(row);ck(set(actual)==set(expect))
    for key,p in actual.items():
        i,n=expect[key];close(p['beforeI'],i);close(p['beforeN'],n);ck(p['beforeI']>0 and p['beforeN']>0)
        ck((p['afterI']>0)==(p['afterN']>0));ck(p['afterI']<=p['beforeI']);ck(p['afterN'] in (0,p['beforeN']));ck((p['afterN']==0)==(p['event']>=0))
    close(row['mantleInitial'],math.fsum(t['beforeI'] for t in actual.values()));close(row['mantleFinal'],math.fsum(t['afterI'] for t in actual.values()));close(row['released'],math.fsum(t['beforeN'] for t in actual.values() if t['afterN']==0));ck(row['Smax']<1)

def backtrace(x0,a0,x1,rows,c,l):
    # Independent backwards map matching Q200's original donor coefficients.
    # Build only the ancestors actually connected to this target's transport neighborhood.
    F=x1['faceF'][:,l];don=np.where(F>=0,Q.m.l,Q.m.r);rec=np.where(F>=0,Q.m.r,Q.m.l);coeff=x1['dt']*abs(F)/x1['localQ'][don,l,0]
    local={c:1.-float(np.sum(coeff[don==c]))/A[c]}
    for e in np.flatnonzero(rec==c):
        a=int(don[e]);local[a]=local.get(a,0.)+coeff[e]/A[c]
    target_first={(r['c'],r['l']):lookup(r) for r in rows};out={}
    for a,h in local.items():
        r0,r1=x1['mixMass'][a]/x1['q0'][a,:,0];ff=x1['fallFrac'][a];gf=x1['groundFrac'][a]
        if l==1:co=(r0*(1.-ff),(1.-r1)*(1.-ff))
        else:co=((1.-r0+r0*ff)*(1.-gf),(r1+(1.-r1)*ff)*(1.-gf))
        for ll in range(2):
            for key,(i,n) in before0(x0,a,ll).items():
                seed,_,k=key;w=h*co[ll][k]
                if w==0:continue
                if (a,ll) in target_first:
                    r=target_first[a,ll][key];i,n=r['afterI'],r['afterN']
                else:
                    if a0['endN'][a,ll,k]==0:continue
                    i*=a0['endI'][a,ll,k]/x0['preI'][a,ll,k]
                if n==0:continue
                ck(i>0);k1=(seed,a*2+ll,k);ck(k1 not in out);out[k1]=(i*w,n*w)
    return out

def main():
    global event,mantle
    r=json.load(open(P/'results.json'));xc=Q.detail('coarse-first');x0=Q.detail('refined-first');a0=Q.recover('refined-first');x1=Q.detail('refined-last')
    area={};pool={}
    for mode,s in [('coarse',[xc]),('refined',[x0,x1])]:
        rows=r[mode];other=r[mode+'Independent'];area[mode]=0.;pool[mode]=0.
        for j,(stage,s2,x) in enumerate(zip(rows,other,s)):
            ck(stage['freeTagCount']<=r['packetCap']);ck(stage['freeTagOrigins']>0);ck(stage['freeTagOriginResidual']<2e-12);ck(stage['transportedPackets']<=r['packetCap']);ck(stage['unmergedPaths']<=r['packetCap']);ck(stage['tracePacketCount']>0);ck(stage['originCountChecked']==2084);ck(stage['originCountResidual']<2e-12);ck(stage['globalNResidual']<2e-12);ck(abs(stage['globalIceResidualKg'])<.001)
            if stage['projectionError']:ck(max(stage['projectionError'].values())<1e-12)
            for a,b in zip(stage['targets'],s2['targets']):
                c,l=a['c'],a['l'];ex=before0(x,c,l) if j==0 else backtrace(x0,a0,x1,rows[0]['targets'],c,l);assert_expected(a,ex)
                aa=lookup(a);bb=lookup(b);ck(set(aa)==set(bb))
                for key,p in aa.items():
                    q=bb[key];ck((p['event']>=0)==(q['event']>=0));ck(p['afterN']==q['afterN']);ee=abs(p['event']-q['event']);event=max(event,ee);ck(ee<2e-5)
                    e=abs(p['afterI']-q['afterI'])/p['beforeI'];mantle=max(mantle,e);ck(e<3e-7)
                area[mode]+=A[c]*a['released'];pool[mode]+=A[c]*a['pooledArchiveRelease']
                if j==1:
                    first=collections.defaultdict(dict)
                    for row in rows[0]['targets']:first[row['c']*2+row['l']]=lookup(row)
                    for k,p in aa.items():
                        seed,branch,bin=k
                        if branch in first:ck(first[branch][seed,-1,bin]['afterN']>0)
                    # No survivor with a label of a depleted source packet is ever allowed to reappear.
                    for branch,prior in first.items():
                        for k,p in prior.items():
                            if p['afterN']==0:ck((k[0],branch,k[2]) not in aa)
    # Explicitly test rejection cap on untouched initial transport (reversible, no partial stage output).
    origP=R.seeds(x0);saved=copy.deepcopy(origP)
    try:R.move(origP,x0,cap=2);raise AssertionError('cap accepted')
    except ValueError as e:ck('reject entire stage' in str(e));ck(origP==saved)
    # Full result is bounded experiment, not full global solver replacement.
    ck(pool['refined']==0);ck(area['coarse']>0 and area['refined']>0);ck(abs(area['refined']/area['coarse']-1)<.01)
    out=dict(checks=checks,maxReversePacketRelative=worst,maxIndependentEventSeconds=event,maxIndependentMantleRelativeInitial=mantle,selectedSourceResolvedRelease=area,selectedArchivedPooledRelease=pool,refinedVsCoarsePercent=(area['refined']/area['coarse']-1)*100,packetCapRejectionNoStateMutation=True)
    (P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
