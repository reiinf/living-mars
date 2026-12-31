"""Q212 extends Q206 to all actual extant phase banks, preserving origins across the second transport."""
import sys,json,time,math,resource,collections
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-206'));import run as X
# import own phase via explicit path to avoid other paths added by upstream imports
import importlib.util
sp=importlib.util.spec_from_file_location('q212_phase',P/'phase.py');ph=importlib.util.module_from_spec(sp);sp.loader.exec_module(ph)
K=X.K;A=X.A;nc=X.nc
sp=importlib.util.spec_from_file_location('q212_phase_fast',P/'phase_fast.py');fast=importlib.util.module_from_spec(sp);sp.loader.exec_module(fast)
def allphase(Ps,q,pp,act,dt,stage,method,compress=0.,fastSecond=False):
    out=X.empty();freeTags=X.empty();release=np.zeros((nc,2,6));ri=np.zeros_like(release);originRelease=collections.defaultdict(float);rows=[];packrows=[]
    stats=dict(groups=0,maxRadiusSpread=0.,maxInitialAreaError=0.,maxInitialFluxErrorScaled=0.)
    for c,L in enumerate(Ps):
        for l,ps in enumerate(L):
            if not ps:continue
            I=np.array([p[3] for p in ps]);N=np.array([p[4] for p in ps]);bins=np.array([p[2] for p in ps]);groups=[]
            if compress:
                # only merge transient solver variables of same bin, never delete identities.
                # A group is fixed at entrance, radius ratio<=1+tol, no cumulative chaining.
                ratio=I/N
                for k in range(6):
                    ids=np.flatnonzero(bins==k);ids=ids[np.argsort(ratio[ids])]
                    while len(ids):
                        a=np.searchsorted(ratio[ids],ratio[ids[0]]*(1+compress),side='right')
                        groups.append(ids[:a]);ids=ids[a:]
            else:groups=[np.array([j]) for j in range(len(ps))]
            agI=np.array([math.fsum(I[g]) for g in groups]);agN=np.array([math.fsum(N[g]) for g in groups])
            stats['groups']+=len(groups)
            r=np.cbrt(K.R0**3+I/(K.CO*N));rr=np.cbrt(K.R0**3+agI/(K.CO*agN))
            for g,r0 in zip(groups,rr):
                stats['maxRadiusSpread']=max(stats['maxRadiusSpread'],float(np.max(abs(r[g]-r0)/r0)))
            aa=N@(r*r);bb=agN@(rr*rr);stats['maxInitialAreaError']=max(stats['maxInitialAreaError'],abs(aa-bb)/aa)
            b=q[c,l];W=b[5];d=b[0]-W;H=b[4]-.5*np.dot(b[1:4],b[1:4])/b[0];T=K.M.temp(H,d,W,I.sum());v=W-I.sum()
            f=np.array([K.M.flux(T,pp[c,l],d,v+i,i,n,K.R0,1.) for i,n in zip(I,N)]);ff=np.array([K.M.flux(T,pp[c,l],d,v+i,i,n,K.R0,1.) for i,n in zip(agI,agN)])
            stats['maxInitialFluxErrorScaled']=max(stats['maxInitialFluxErrorScaled'],abs(f.sum()-ff.sum())/max(abs(f).sum(),1e-300))
            try:bsol=(fast.bank if fastSecond else ph.bank)(K.M,K,b,pp[c,l],agI,agN,dt,method)
            except Exception as e:raise RuntimeError(('phase',c,l,len(ps),len(groups),stage,dt,str(e))) from e
            ni=np.empty_like(I);nn=np.empty_like(N);rlt=np.empty_like(N);tm=np.empty_like(N)
            for j,g in enumerate(groups):
                # distribute final condensed mass in proportion to N for representative radius.
                # This is explicitly approximation for compressed groups, not a phase history merge.
                if len(g)==1:ni[g]=bsol['I'][j];nn[g]=bsol['N'][j]
                else:ni[g]=bsol['I'][j]*(N[g]/agN[j]);nn[g]=N[g] if bsol['N'][j]>0 else 0
                rlt[g]=N[g]-nn[g];tm[g]=bsol['times'][j]
            assert np.array_equal(N,nn+rlt) and np.all((ni>0)==(nn>0));assert ni.sum()<=W*(1+1e-14)
            for j,(seed,branch,k,i,n) in enumerate(ps):
                release[c,l,k]+=rlt[j];ri[c,l,k]+=i-ni[j];originRelease[seed]+=rlt[j]*A[c]
                if rlt[j]>0:freeTags[c][l].append((seed,stage*nc*2+c*2+l,k,0.,float(rlt[j])))
                if nn[j]>0:out[c][l].append((seed,c*2+l if stage==0 else branch,k,float(ni[j]),float(nn[j])))
                packrows.append((c,l,seed,branch,k,i,n,ni[j],nn[j],tm[j]))
            rows.append(dict(c=c,l=l,packets=len(ps),groups=len(groups),Smax=bsol['Smax'],S0=bsol['S0'],released=float(rlt.sum()),mantleInitial=float(I.sum()),mantleFinal=float(ni.sum()),events=int((rlt>0).sum()),nfev=bsol['nfev'],pooledArchiveRelease=float(act['release'][c,l].sum()),W=float(W),H=float(H),pressure=float(pp[c,l]),vaporBefore=float(W-I.sum()),vaporAfter=float(W-ni.sum())))
            if len(rows)%25==0:print("bank",stage,method,compress,len(rows),c,l,"nfev",bsol["nfev"],flush=True)
    return out,release,ri,originRelease,rows,freeTags,np.asarray(packrows),stats

def run(names,method,compress,resume=False,fastSecond=False):
    P0=None;ground=collections.defaultdict(float);released=collections.defaultdict(float);Ps=None;u=None;Ng=None;freeTags=X.empty();hist=[]
    for step,name in enumerate(names):
        x=X.T.detail(name);act=X.T.recover(name);f=X.sample(name)
        if step==0:Ps=P0=X.seeds(x);u=f['U0'].copy();Ng=f['Ng0'].copy();init=X.total(f['N0'])+X.total(u)+X.total(Ng)
        incoming=Ps;Ps,led=X.move(Ps,x,cap=100000);preI,preN=X.project(Ps)
        if step==0:
            parity={key:X.close(a,b) for key,a,b in [('I',preI,x['preI']),('N',preN,x['preN']),('fallI',led['fallI'],x['fallI']),('fallN',led['fallN'],x['fallN']),('groundI',led['groundI'],x['groundI']),('groundN',led['groundN'],x['groundN'])]};q=act['q'];pp=X.pressure(q);correction=None
        else:q,pp,correction=X.corrected_bank(name,x,act,Ps,led);parity=None
        u=X.free_step(u,x);freeTags=X.free_tags_move(freeTags,x);Ng+=led['groundN']
        for k,v in led['originGround'].items():ground[k]+=v
        tag=f'{method.lower()}-{"merged" if compress else "full"}-{name}'
        if step==0 and resume:
            prev=json.load(open(P/f'{tag}.json'));packrows=np.concatenate([np.load(P/n)['rows'] for n in prev['files']])
            obs={tuple(row[:5]):tuple(row[5:7]) for row in packrows}
            for c,L in enumerate(Ps):
                for l,ps in enumerate(L):
                    for seed,branch,k,i,n in ps:assert obs[c,l,seed,branch,k]==(i,n)
            assert len(obs)==X.count(Ps)
            Ps=X.empty();tags=X.empty();r=np.zeros((nc,2,6));ri=np.zeros_like(r);orr=collections.defaultdict(float)
            for c,l,seed,branch,k,i,n,fi,fn,t in packrows:
                c,l,seed,branch,k=map(int,(c,l,seed,branch,k))
                r[c,l,k]+=n-fn;ri[c,l,k]+=i-fi;orr[seed]+=(n-fn)*A[c]
                if n>fn:tags[c][l].append((seed,c*2+l,k,0.,n-fn))
                if fn>0:Ps[c][l].append((seed,c*2+l,k,fi,fn))
            rows=prev['banks'];stats=prev['compression']
        else:Ps,r,ri,orr,rows,tags,packrows,stats=allphase(Ps,q,pp,act,x['dt'],step,method,compress,fastSecond and step>0)
        postI,postN=X.project(Ps)
        freeTags=X.append_tags(freeTags,tags);assert X.count(freeTags)<=100000
        u=X.add_release(u,r)
        vapor=q[:,:,5]-postI.sum(axis=2);assert np.all(vapor>=0)
        for k,v in orr.items():released[k]+=v
        residual=abs(X.total(postN)+X.total(u)+X.total(Ng)-init)/init;assert residual<2e-12
        originResidual,ns=X.check_origin(P0,Ps,ground,released);freeResidual,freeOrigins=X.check_free_tags(freeTags,released)
        inI,_=X.project(incoming);lhs=X.total(inI)-X.total(led['groundI'])-X.total(ri)-X.total(postI);assert abs(lhs)<2e-12*max(X.total(inI),1)
        if step==0 and resume:
            assert X.total(r)==prev['releasedAll'];assert X.count(Ps)==prev['outputPackets']
            hist.append(f'{tag}.json');print('exact replay opening',tag,flush=True);continue
        # small rowwise arrays split at 8000 rows per compressed NPZ.
        tag=f'{method.lower()}-{"merged" if compress else "full"}-{name}'
        files=[]
        for j in range(0,len(packrows),8000):
            p=P/f'{tag}-{j//8000}.npz';np.savez_compressed(p,rows=packrows[j:j+8000]);assert p.stat().st_size<800000;files.append(p.name)
        summary=dict(name=name,phaseAlgorithm=('dense-strict' if fastSecond and step>0 else 'terminal'),step=step,dt=float(x['dt']),inputPackets=X.count(incoming),transportedPackets=led['postMerge'],unmergedPaths=led['preMerge'],outputPackets=X.count(Ps),projectionError=parity,bankCorrection=correction,banks=rows,groundKg=X.total(led['groundI']),groundCounts=X.total(led['groundN']),releasedAll=X.total(r),originCountResidual=originResidual,originCountChecked=ns,globalNResidual=residual,freeTagCount=X.count(freeTags),freeTagOriginResidual=freeResidual,freeTagOrigins=freeOrigins,globalIceResidualKg=lhs,activeMantleKg=X.total(postI),activeCount=X.total(postN),freeCount=X.total(u),groundCount=X.total(Ng),tracePacketCount=sum(1 for c,L in enumerate(Ps) for ps in L for p in ps if p[4]*A[c]<1),files=files,compression=stats)
        p=P/f'{tag}.json';p.write_text(json.dumps(summary,separators=(',',':'),allow_nan=False)+'\n');assert p.stat().st_size<800000
        print(tag,'banks',len(rows),'groups',stats['groups'],'packets',X.count(Ps),'release',X.total(r),'ground',X.total(led['groundI']),'origin',originResidual,flush=True)
        hist.append(p.name)
    return hist

if __name__=='__main__':
    method=sys.argv[1] if len(sys.argv)>1 else 'LSODA';compress=float(sys.argv[2]) if len(sys.argv)>2 else 0.;start=time.monotonic()
    resume='--resume' in sys.argv;fastSecond='--fast-second' in sys.argv
    files=([f'{method.lower()}-{"merged" if compress else "full"}-coarse-first.json'] if resume else run(['coarse-first'],method,compress))+run(['refined-first','refined-last'],method,compress,resume,fastSecond)
    (P/f'{method.lower()}-{"merged" if compress else "full"}-index.json').write_text(json.dumps(dict(files=files,wall=time.monotonic()-start,maxRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,compress=compress,resumed=resume,fastSecond=fastSecond),indent=2)+'\n')
