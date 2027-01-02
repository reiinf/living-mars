"""Archived moving atmosphere -> ground water phase/retention. No new atmospheric carrier execution.
Exact finite chronology; separately reconstructed same-opening no-fall local diagnostic.
"""
from pathlib import Path
import numpy as np, json, hashlib, sys, importlib.util
from scipy.optimize import brentq
from dataclasses import replace
P=Path(__file__).resolve().parent; D=P.parent
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
th=load('q283_thermo',D/'Q-45/thermo/thermo.py')
p=replace(th.Parameters(Tmin=155,Tmax=310), R=json.load(open(D/'Q-59/results.json'))['dryR'])
CS=40000.;CD=200000.;K=3e-7;TM=273.16
A=np.load(D/'Q-53/mesh-320.npz')['meshArea']
XYZ=np.load(D/'Q-53/mesh-320.npz')['xyz']
SOURCE={'coarse':['Q-192/coarse-first.npz'],'refined':['Q-192/refined-first.npz','Q-192/refined-last.npz'],'carrier50':[f'Q-220/carrier-{x}.npz' for x in range(1,5)]}
ORIG='Q-186/event-state-00.npz'
def sha(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def area(v):return float(np.longdouble(A)@np.longdouble(v))
def hi(T):return th.phase_enthalpy(T,'ice',p)
def hv(T):return th.phase_enthalpy(T,'vapour',p)
def airtemp(q):
    s=q[:,0]; W=q[:,5]; V=q[:,6]; I=np.maximum(0.,W-V)
    assert np.min(W-V)>-1e-14 and np.all(abs(q[:,7])<1e-14)
    d=s-W;u=q[:,1:4]/s[:,None];ke=.5*np.sum(u*u,axis=1)
    H=q[:,4]-s*ke
    den=p.cp*d+p.cpv*W
    T=(H-W*(p.href+p.vapour_offset))/den
    active=I>0
    Ta=T[active]+I[active]*float(th.latent(210,'ice',p))/den[active]
    for _ in range(7):
        assert np.all((Ta>=155)&(Ta<=TM))
        Ta-=(p.cp*d[active]*Ta+V[active]*hv(Ta)+I[active]*hi(Ta)-H[active])/(p.cp*d[active]+V[active]*p.cpv+I[active]*th.phase_cp(Ta,'ice',p))
    T[active]=Ta
    assert np.all((T>=155)&(T<=310))
    return T,ke
def surf(tempMass,E):
    W=np.asarray(tempMass);E=np.asarray(E);T=np.zeros_like(W);L=T.copy()
    for c,(w,e) in enumerate(zip(W,E)):
        f=lambda t:CS*t+w*hi(t)
        em=f(TM);ep=CS*TM+w*th.phase_enthalpy(TM,'liquid',p)
        if e<em:T[c]=brentq(lambda t:f(t)-e,155.,TM,xtol=1.e-11)
        elif e>ep:T[c]=brentq(lambda t:CS*t+w*th.phase_enthalpy(t,'liquid',p)-e,TM,310.,xtol=1e-11);L[c]=w
        else:T[c]=TM;L[c]=w*(e-em)/(ep-em) if ep>em else 0
    return T,L
def p_v(q,over):
    rho=q[:,0];W=q[:,5];V=q[:,6]
    return p.g*over*p.Rv*V/(p.R*(rho-W)+p.Rv*V)
def drive(q,over,ts,w,dt):
    es=np.array([th.psat(t,'ice' if t<=TM else 'liquid') for t in ts]);P=p.g*over
    assert np.all((w<=0)|(es<P))
    want=dt*K*(p_v(q,over)-es)
    return np.where(want>=0,np.minimum(want,q[:,6]),np.maximum(want,-w))
def exchange(q,over,W,E,dt):
    """Same inherited Q45 mass/enthalpy/momentum formula, no second settling."""
    T,ke=airtemp(q);Ts,L=surf(W,E);x=drive(q,over,Ts,W,dt);pos=np.maximum(x,0.)
    adv=x*hv(np.where(x>=0,T,Ts))+pos*ke
    end=q.copy();end[:,0]-=x;end[:,5]-=x;end[:,6]-=x;end[:,4]-=adv;end[:,1:4]-=pos[:,None]*q[:,1:4]/q[:,0,None]
    We=W+x;Ee=E+adv;Te,Le=surf(We,Ee);Tair,_=airtemp(end)
    # Q45's effective-g is fixed at ground exchange opening (not new shared weight).
    overAfter=over*end[:,0]/q[:,0]
    es=np.array([th.psat(t,'ice' if t<=TM else 'liquid') for t in Ts])
    esEnd=np.array([th.psat(t,'ice' if t<=TM else 'liquid') for t in Te])
    d=p_v(q,over)-es; de=p_v(end,overAfter)-esEnd
    guard=(x!=0)&(d*de<0)&(abs(de)>1e-8)
    return dict(x=x,adv=adv,end=end,W=We,E=Ee,T=Te,L=Le,guard=guard,Ts=Ts,Tair=Tair)
def calc(f):
    a=f['groundCohortI'].sum(axis=1);x=f['deposited']-f['evaporated'];assert np.all(x*x>=0) and np.all(f['deposited']*f['evaporated']==0)
    # Independent archived pre-ground reverse; compare forward sum of actual local operator changes.
    pre=f['localQ']-f['ground_dq']
    forward=f['q0']+f['mix_dq']+f['fall_dq']+f['rad_dq']
    assert np.max(abs(pre-forward))<1e-6
    q=pre[:,0].copy();T,ke=airtemp(q);u=q[:,1:4]/q[:,0,None]
    energy=np.zeros(320);active=a>0
    energy[active]=a[active]*(hi(T[active])+ke[active])
    packet=np.zeros_like(q);packet[:,0]=packet[:,5]=a;packet[:,1:4]=a[:,None]*u;packet[:,4]=energy
    # Ground exchange conservation: actual postground E plus atmospheric delta, no deep change in this stage.
    W0=f['s0'][:,0];E0=f['s'][:,1]+f['ground_dq'][:,:,4].sum(axis=1)
    assert np.max(abs(f['s'][:,0]-W0-a-x))<1e-10
    qf=q-packet;wf=W0+a;ef=E0+energy
    actual=exchange(qf,pre[:,:,0].sum(axis=1)-a,wf,ef,float(f['record'][0]))
    assert np.max(abs(actual['x']-x))<1e-9, np.max(abs(actual['x']-x))
    assert np.max(abs(actual['E']-f['s'][:,1]))<1e-5
    assert np.max(abs(actual['end']-f['localQ'][:,0]))<1e-5
    assert not np.any(actual['guard'])
    # Matched same-opening intervention only; no rerunning atmosphere/radiation/horizontal model.
    off=exchange(q,pre[:,:,0].sum(axis=1),W0,E0,float(f['record'][0]))
    ta,la=surf(W0,E0)
    # Energy requirement to first melt the entire represented thermally equilibrated stock.
    meltgap=(CS*TM+actual['W']*hi(TM))-actual['E']
    return dict(a=a,x=x,arrivalBins=f['groundCohortI'],W0=W0,W1=f['s'][:,0],sBeforeE=E0,packetH=energy,
                beforeT=ta,beforeL=la,preVapT=actual['Ts'],endT=actual['T'],endL=actual['L'],meltGap=meltgap,
                offW=off['W'],offE=off['E'],offT=off['T'],offL=off['L'],offX=off['x'],offGuard=off['guard'],
                incremental=a+x-off['x'],actualX=actual['x'],actualEndE=actual['E'],
                xErr=actual['x']-x,eErr=actual['E']-f['s'][:,1],
                preDiff=np.max(abs(pre-forward),axis=(1,2)))
def envelopes(W0,arrivals,exchange,mask,ends):
    """Separate marginal sharp bounds for one selected group. All chronological
    lots share the finite surface; vapor deposition (if any) remains other.
    """
    s=W0.astype(np.longdouble).copy();lo=np.zeros_like(s);hi=lo.copy();mixed=lo.copy()
    out=[]
    for a,x,sel,w in zip(arrivals,exchange,mask,ends):
        g=np.sum(a*sel,axis=1,dtype=np.longdouble)
        tot=a.sum(axis=1,dtype=np.longdouble);lose=np.maximum(-x,0.);dep=np.maximum(x,0.)
        avail=s+tot;raw=avail-lose
        tol=2e-14 # local archived binary stock reconciliation guard
        remain=np.maximum(0.,w.astype(np.longdouble)-dep)
        if np.max(abs(raw-remain))>tol:raise ValueError('infeasible mass chronology')
        # Match represented end bank. Tiny positive unresolved representation residual
        # can belong only to bookkeeping (unlabelled), never new physical snowfall.
        eff=np.maximum(0.,avail-remain);lo=np.maximum(0.,lo+g-eff)
        hi=np.minimum(hi+g,remain)
        mixed=(mixed+g)*np.divide(np.minimum(remain,avail),avail,out=np.zeros_like(s),where=avail>0)
        s=w.astype(np.longdouble)
        # When a source bank reports exact zero, no diagnostic label may survive.
        assert np.all(hi<=s+tol)
        lo=np.minimum(lo,hi)
        assert np.all(lo<=hi+tol) and np.all(mixed>=lo-tol) and np.all(mixed<=hi+tol)
        out.append(np.asarray([lo,hi,mixed],float))
    return np.asarray(out)
def metadata(name):
    if name.startswith('Q-220'):
        j=int(name.split('-')[-1].split('.')[0]);return json.load(open(D/'Q-220/carrier.json'))['steps'][j-1]['sample']['sha']
    mode=Path(name).stem.split('-')[0];m=json.load(open(D/f'Q-192/{mode}.json'))
    return (m['steps'][0]['sample'] if 'first' in name else m['latestSample'])['sha256']
def main():
    report=dict(scope='Same accepted actual ground exchange and conditional local no-fall, no new weather carrier or IX',sources={},cases={})
    orig=np.load(D/ORIG);W0=orig['s'][:,0]
    for mode,names in SOURCE.items():
        prev=orig;rows=[]
        for path in names:
            report['sources'][path]=sha(D/path);assert report['sources'][path]==metadata(path)
            f=np.load(D/path)
            for k in ('q','s','I','N','U','Ng'):assert np.array_equal(f[k+'0'],prev[k])
            z=calc(f);rows.append(z);prev=f
        Z={k:np.asarray([r[k] for r in rows]) for k in rows[0]}
        arr=Z['arrivalBins'];x=Z['x'];n=len(rows)
        groups={'all':np.ones_like(arr),'early100':np.zeros_like(arr)}
        if n>1:groups['early100'][:n//2]=1.
        else:del groups['early100']
        for i in range(n):
            sel=np.zeros_like(arr);sel[i]=1;groups[f'step{i+1}']=sel
        for k in range(6):
            sel=np.zeros_like(arr);sel[:,:,k]=1;groups[f'bin{k}']=sel
        keys=list(groups);B=np.array([envelopes(W0,arr,x,groups[k],Z['W1']) for k in keys])
        Z.update(bounds=B,area=A,xyz=XYZ,labels=np.array(keys),arrivalGroups=np.array(list(groups.values())))
        file=P/f'{mode}.npz';np.savez_compressed(file,**Z)
        assert file.stat().st_size<800000
        def stats(i):
            mass=B[i,-1];before=np.sum(arr*groups[keys[i]],axis=(0,2));lo,hi,mix=mass
            summary=dict(arrivalKg=area(before),loKg=area(lo),hiKg=area(hi),mixedKg=area(mix),loCells=int(np.count_nonzero(lo>0)),hiCells=int(np.count_nonzero(hi>0)),possibleAreaFractionAboveUniformEquivalent1um=float(A[hi>=.000917].sum()/A.sum()),guaranteedAreaFractionAboveUniformEquivalent1um=float(A[lo>=.000917].sum()/A.sum()),maxEquivalentIceThicknessM=float(hi.max()/917.))
            return summary
        allLo,allHi,allMix=B[0,-1];wet=Z['W1'][-1]>0
        accepted=~Z['offGuard']
        report['cases'][mode]=dict(file=file.name,sha=sha(file),steps=n,arrivedKg=area(Z['a'].sum(axis=0)),netGroundKg=area(Z['W1'][-1]-W0),evaporatedKg=area(np.maximum(-x,0).sum(axis=0)),vaporDepositKg=area(np.maximum(x,0).sum(axis=0)),groups={k:stats(i) for i,k in enumerate(keys)},
            allPhasesLiquidKg=area(Z['endL'][-1]),wetTempK=[float(Z['endT'][-1,wet].min()),float(Z['endT'][-1,wet].max())],
            meltGapOnWetJm2=[float(Z['meltGap'][-1,wet].min()),float(Z['meltGap'][-1,wet].max())],
            stageLocalOffGuardCells=int(np.count_nonzero(~accepted)),incrementalLocalResponseAcceptedKg=area(np.where(accepted,Z['incremental'],0.).sum(axis=0)),
            extraSublimationLocalAcceptedKg=area(np.where(accepted,Z['offX']-x,0.).sum(axis=0)),
            controlNote='Separate same-opening one-stage no-fall sensitivity, summed accepted stage increments not counterfactual trajectory',
            stockRoundoffMaxKgM2=float(np.max(abs(Z['W0'].astype(np.longdouble)+arr.sum(axis=2,dtype=np.longdouble)+x.astype(np.longdouble)-Z['W1'].astype(np.longdouble)))),
            stageLocalResponseMinMaxKgM2=[float(Z['incremental'][accepted].min()),float(Z['incremental'][accepted].max())],
            stageActualXMaxErr=float(np.max(abs(Z['xErr']))),stageActualEMaxErr=float(np.max(abs(Z['eErr']))),preGroundComparisonMax=float(np.max(abs(Z['preDiff']))))
    report['sources'].update({x:sha(D/x) for x in [ORIG,'Q-53/mesh-320.npz','Q-45/thermo/thermo.py','Q-59/results.json','Q-45/warm-column/model.py','Q-168/cohorts.py','Q-138/kinetics.py','Q-137/model.py','Q-55/column.py']})
    (P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report['cases'],indent=2))
if __name__=='__main__':main()
