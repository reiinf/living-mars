"""Independent recipient-side ledger, immutable carrier replay, actual phase-bank controls."""
import sys,math,json,collections,hashlib,time
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
from carrier import T,K,m,z,A,load as load50
D=P.parent;C=640;counts=0;worst=collections.defaultdict(float)
def ck(x):
    global counts
    assert bool(x);counts+=1
def close(a,b,tag,tol=3e-12,scale=1e-250):
    err=abs(a-b)/max(abs(a),abs(b),scale);worst[tag]=max(worst[tag],float(err));ck(err<=tol)
def qa_row(row):
    c,l,s,br,k,i,n,fi,fn,t=row;ck(i>0 and n>0 and 0<=fi and 0<=fn and (fi>0)==(fn>0) and fn in (0.,n));ck((t>=0)==(fn==0.))
def read(tag):
    return json.load(open(P/f'{tag}.json'))
def hash(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def initial(x,target=False):
    d=collections.defaultdict(dict)
    for c,l,k in np.argwhere(x['openingN']>0):
        seed=(c*2+l)*6+k;d[c,l][(3834+k if target and seed!=895 else seed,seed if target else -1,k)]=(x['openingI'][c,l,k],x['openingN'][c,l,k])
    return d
def by_origin(prior):
    n=np.zeros(3840)
    for (c,l),ps in prior.items():
        for (s,br,k),(i,j) in ps.items():n[s]+=j*A[c]
    return n
def recipient(x,prior):
    expected=collections.defaultdict(dict);ground=np.zeros(3840);groundI=np.zeros((320,6));groundN=np.zeros((320,6));fallI=groundI.copy()
    # Independent receiver-side face donors; local vertical/fall/ground weights evaluated
    # directly from actual numeric rates, no Q206 forward route function.
    for l in (0,1):
        ff=x['faceF'][:,l];don=np.where(ff>=0,m.l,m.r);rec=np.where(ff>=0,m.r,m.l);co=x['dt']*abs(ff)/x['localQ'][don,l,0]
        for c in range(320):
            inc={c:1.-float(co[don==c].sum())/A[c]}
            for e in np.flatnonzero(rec==c):
                d=int(don[e]);inc[d]=inc.get(d,0.)+float(co[e]/A[c])
            for d,hh in inc.items():
                aa,bb=x['mixMass'][d]/x['q0'][d,:,0];ffra=x['fallFrac'][d];gfra=x['groundFrac'][d]
                v=(aa*(1-ffra),(1-bb)*(1-ffra)) if l==1 else ((1-aa+aa*ffra)*(1-gfra),(bb+(1-bb)*ffra)*(1-gfra))
                for ll in (0,1):
                    for key,(i,n) in prior.get((d,ll),{}).items():
                        k=key[2];w=hh*v[ll][k]
                        if w==0:continue
                        ck(w>0 and key not in expected[c,l]);expected[c,l][key]=(i*w,n*w)
    for (c,l),ps in prior.items():
        aa,bb=x['mixMass'][c]/x['q0'][c,:,0];f=x['fallFrac'][c];g=x['groundFrac'][c]
        for (s,br,k),(i,n) in ps.items():
            up=aa if l==0 else 1-bb;ff=up*f[k];gg=(1-up+ff)*g[k];ground[s]+=n*gg*A[c];groundI[c,k]+=i*gg;groundN[c,k]+=n*gg;fallI[c,k]+=i*ff
    return expected,ground,groundI,groundN,fallI
def groups(expected,target=False):
    # For exact bounded history grouping independently sort by specific mantle per origin;
    # anchor remains minimum, not a chained adjacent tolerance. Seed895 keeps every path.
    result=collections.defaultdict(list);ng=0
    for (c,l),ps in expected.items():
        buckets=collections.defaultdict(list)
        for (s,br,k),(i,n) in ps.items():buckets[s,k,br if s==895 else -1].append((i,n))
        for (s,k,br),a in buckets.items():
            a.sort(key=lambda t:t[0]/t[1]);b=[]
            while a:
                ratio=a[0][0]/a[0][1];j=0
                while j<len(a) and (target or a[j][0]/a[j][1]<=ratio*1.002):j+=1
                ck(j>=1);i,n=map(math.fsum,zip(*a[:j]));result[c,l,s,k].append((i,n));a=a[j:];ng+=1
    return result,ng
def audit_mode(mode,run,root=P,target=False):
    prior=None;orig=None;ground=np.zeros(3840);released=np.zeros(3840);total_release=0.;last_delta=None
    for j,row in enumerate(run):
        if mode=='fine':x,act,uf,ug,f=load50(row['name'])
        else:
            import importlib.util
            spec=importlib.util.spec_from_file_location('q220_cohort_control',P/'cohorts.py');H=importlib.util.module_from_spec(spec);spec.loader.exec_module(H)
            x,act,uf,ug,f=H.read(row['name'])
        if prior is None:prior=initial(x,target);orig=by_origin(prior)
        expected,gg,groundI,groundN,fallI=recipient(x,prior);ground+=gg
        exp,ng=groups(expected,target)
        rows=np.concatenate([np.load(root/n)['rows']for n in row['files']]);bk=np.load(root/row['bank'])
        ck(ng==len(rows)==row['compression']['count'])
        seen=collections.defaultdict(list);nxt=collections.defaultdict(dict);relmap=np.zeros((320,2));active=np.zeros(3840);phaseI=np.zeros((320,2));phaseF=phaseI.copy()
        for v in rows:
            qa_row(v);c,l,s,br,k=map(int,v[:5]);i,n,fi,fn,t=v[5:];seen[c,l,s,k].append((i,n))
            if fn>0:nxt[c,l][s,br,k]=(fi,fn);active[s]+=fn*A[c]
            else:ck(t<=x['dt'])
            released[s]+=(n-fn)*A[c];relmap[c,l]+=n-fn;phaseI[c,l]+=i;phaseF[c,l]+=fi
        ck(seen.keys()==exp.keys())
        for key,a in seen.items():
            e=exp[key];ck(len(a)==len(e))
            for (i,n),(ii,nn) in zip(sorted(a,key=lambda r:r[0]/r[1]),sorted(e,key=lambda r:r[0]/r[1])):
                close(i,ii,'receiver mantle',tol=3e-11);close(n,nn,'receiver count',tol=3e-11)
        for arr,b,tag in [(groundI,bk['groundI'],'ground I'),(groundN,bk['groundN'],'ground N'),(relmap,bk['releaseMap'],'release map'),(active,bk['active'],'active'),(orig,bk['initial'],'initial'),(ground,bk['ground'],'ground origin'),(released,bk['released'],'release origin')]:
            for a,c in zip(arr.ravel(),b.ravel()):close(a,c,tag,tol=3e-11)
        for n,a,g,r,fr in zip(orig,active,ground,released,bk['free']):close(n,a+g+r,'origin conservation',tol=3e-11);close(fr,r,'free release',tol=3e-11)
        q=bk['q'];ck(np.all(q[:,:,5]>=phaseI));ck(np.all(q[:,:,5]>=phaseF));ck(np.allclose(q[:,:,6],q[:,:,5]-phaseI,rtol=3e-12,atol=1e-15))
        # Verify corrected water/energy from independently reconstructed transfer differences.
        delta=np.zeros((320,2,8))if last_delta is None else last_delta.copy()
        a=x['mixMass']/x['q0'][:,0,0];b=x['mixMass']/x['q0'][:,1,0];dv=a[:,None]*delta[:,0]-b[:,None]*delta[:,1];delta[:,0]-=dv;delta[:,1]+=dv
        dp=uf*(fallI.sum(axis=1)-x['fallI'].sum(axis=1))[:,None];dg=ug*(groundI.sum(axis=1)-x['groundI'].sum(axis=1))[:,None];delta[:,0]+=dp-dg;delta[:,1]-=dp
        before=delta.copy()
        for l in (0,1):
            ff=x['faceF'][:,l];don=np.where(ff>=0,m.l,m.r);rec=np.where(ff>=0,m.r,m.l);co=x['dt']*abs(ff)/x['localQ'][don,l,0]
            for i,(dd,rr) in enumerate(zip(don,rec)):
                e=before[dd,l]*co[i];delta[dd,l]-=e/A[dd];delta[rr,l]+=e/A[rr]
        delta[:,:,6:]=0.
        # Rounding in tiny sediment corrections can rival the perturbation itself; use original
        # physical scale and absolute 2e−7 J/m² or 2e−14 kg/m² not relative to cancellation.
        for k in (0,1,2,3,4,5):
            err=float(np.max(abs(delta[:,:,k]-bk['bulkDelta'][:,:,k])));worst[f'bulk delta {k}']=max(worst[f'bulk delta {k}'],err);ck(err<(2e-7 if k==4 else 2e-12))
        for k in (0,1,2,3,4,5,7):ck(np.array_equal(q[:,:,k],act['q'][:,:,k]+bk['bulkDelta'][:,:,k]))
        total_release+=math.fsum((rows[:,6]-rows[:,8])*A[rows[:,0].astype(int)]);close(total_release,row['cumulativeRelease'],'global release')
        prior=nxt;last_delta=bk['bulkDelta']
        print('independent',mode,'target' if target else 'full',j+1,'checks',counts,flush=True)
    return dict(stages=len(run),release=total_release,dominant=float(released[895]))
def audit_banks():
    data=read('bank-control');z=np.load(P/'bank-control.npz')
    ix=0
    for i in range(3):
        for j in range(3):
            a=z[f'cross_{i}_{j}'];r=data[ix];ix+=1
            ck(np.all(a[:,0]>0) and np.all(a[:,1]>0));ck(np.all(a[:,2]>=0) and np.all(a[:,3]>=0))
            ck(np.all((a[:,3]==0)==(a[:,2]==0)) and np.all((a[:,3]==0)==(a[:,4]>=0)))
            close(r['root'],a[r['residentIndex'],4],'resident root');close(r['released'],sum(a[:,1]-a[:,3]),'cross releases')
        a=z[f'semigroup_{i}'];ck(np.array_equal(a[:,3],a[:,6]) and np.array_equal(a[:,3],a[:,9]));ck(max(abs(a[:,4]-a[:,7]))<2e-5);ck(max(abs(a[:,2]-a[:,5])/a[:,0])<2e-7)
        b=z[f'independent_{i}'];c=z[f'cross_{i}_{i}'];ck(np.array_equal(b[:,1],c[:,3]));ck(max(abs(b[:,2]-c[:,4]))<2e-5);ck(max(abs(b[:,0]-c[:,2])/c[:,0])<2e-7)
def compare_q212():
    q=D/'Q-212';top={}
    for mode,names in [('coarse',['coarse-first']),('refined',['refined-first','refined-last'])]:
        if not (P/f'{mode}.json').exists():continue
        model=read(mode);orig=np.zeros(3840);mapref=np.zeros((320,2));mapp=np.zeros_like(mapref)
        for i,n in enumerate(names[:len(model)]):
            r=json.load(open(q/f'lsoda-full-{n}.json'));a=np.concatenate([np.load(q/f)['rows']for f in r['files']]);np.add.at(orig,a[:,2].astype(int),(a[:,6]-a[:,8])*A[a[:,0].astype(int)]);np.add.at(mapref,(a[:,0].astype(int),a[:,1].astype(int)),a[:,6]-a[:,8])
            mapp+=np.load(P/model[i]['bank'])['releaseMap']
        b=np.load(P/model[-1]['bank']);tot=math.fsum(orig);obs=math.fsum(b['released']);target=b['released'][895];l1=math.fsum((np.abs(mapp-mapref)*A[:,None]).ravel());top[mode]=dict(reference=tot,candidate=obs,relative=(obs-tot)/tot,mapL1Relative=l1/tot,originL1Relative=float(sum(abs(orig-b['released']))/tot),referenceTarget=float(orig[895]),candidateTarget=float(target))
    return top
if __name__=='__main__':
    audit_banks();r={}
    for mode in ('coarse','refined','fine'):
        if (P/f'{mode}.json').exists():r[mode]=audit_mode(mode,read(mode))
    target={}
    for mode in ('coarse','refined','fine'):
        f=P/'target'/f'{mode}.json'
        if f.exists():target[mode]=audit_mode(mode,json.load(open(f)),P/'target',True)
    out=dict(checks=counts,worst=dict(worst),paths=r,targetPaths=target,compressionAgainstQ212=compare_q212(),scope='aggregate conditional frozen transport; no active physics/optical feedback')
    (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
