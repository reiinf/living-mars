"""One real Q207 local column: actual pooled trajectory, alternative frozen phase-only split by current half-fall.
No hypothetical later settling is performed with the alternative outcome."""
import math,json,sys,types
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-207'));import run as q
old=q.old;X=old.X;M=old.K.M;keys=('q','C','s','N','Ng','V','vl','I','Sl')
_,glob,z,opts,op=old.read('cloud');i=257
def replay_bank(b,layer,ps,dt,method):
    qq,C,s,N,Ng,V,vl,I,Sl=b
    _,a=X.geom(qq,C,z0,opts['Rs'],opts['Cps'],V,vl,I)
    j=0;k=layer;v,low,i=V[j,k],vl[j,k],I[j,k];R=a['r'][j,k];cap=a['cp'][j,k];H=a['H'][j,k];Pa=a['Pb'][j] if k==0 else a['Pi'][j]
    init=np.array([p[1] for p in ps]);ns=np.array([p[2] for p in ps]);out=init.copy();live=ns.copy();times=np.full_like(ns,-1.)
    assert np.all(init>0) and np.all(ns>0)
    assert abs(math.fsum(init)-i)<=max(i*1e-13,1e-300) and abs(math.fsum(ns)-N[j,k,2])<=N[j,k,2]*1e-13
    total=math.fsum(init);t=0.
    # Joint explicit high/low vapour, variable dry gas, original half-stage fixed pressure and H.
    T0=float(X.htemp(H,cap,v,low,i));vf,lf,_=X.exact_add(v,low,total);Smax=Pa*X.p.Rv*math.fsum((vf,lf))/(R+X.p.Rv*math.fsum((vf,lf)))/M.psat(float(X.htemp(H,cap,vf,lf,0)))
    if not Smax<1.:return None
    while t<dt and np.any(live>0):
        ids=np.flatnonzero(live>0);start=out[ids];nn=live[ids];coef=4*np.pi/3*917*nn;r=np.array([M.radius(x,n,old.RD) for x,n in zip(start,nn)]);x0=start/(coef*(r*r+r*old.RD+old.RD**2))
        def amount(y):
            x=x0*np.clip(y,0.,1.);r=old.RD+x;return coef*x*(r*r+r*old.RD+old.RD**2)
        def fun(t,y):
            aa=amount(y);vh,ll,_=X.exact_add(v,low,total-float(aa.sum()));T=float(X.htemp(H,cap,vh,ll,float(aa.sum())));vv=math.fsum((vh,ll));r=old.RD+x0*np.clip(y,0.,1.)
            delta=Pa*X.p.Rv*vv/(R+X.p.Rv*vv)-M.psat(T)*np.exp(2*M.SIGMA/(M.RHO*X.p.Rv*T*r));D=M.D0*(T/273.15)**1.5*M.PREF/Pa
            fx=nn*delta/(math.sqrt(2*math.pi*X.p.Rv*T)/(4*math.pi*r*r)+X.p.Rv*T/(4*math.pi*r*D))
            assert np.all(fx<0)
            return fx/(3*coef*r*r*x0)
        evs=[]
        for j in range(len(ids)):
            def event(t,y,j=j):return y[j]
            event.terminal=True;event.direction=-1;evs.append(event)
        sol=solve_ivp(fun,(t,dt),np.ones(len(ids)),events=evs,method=method,rtol=2e-10,atol=2e-12);assert sol.success
        end=sol.y[:,-1];new=amount(end);hits=set(j for j,e in enumerate(sol.t_events) if len(e))|set(np.flatnonzero(end<=0))
        for j,k in enumerate(ids):
            if j in hits:out[k]=0.;live[k]=0.;times[k]=sol.t[-1]
            else:out[k]=new[j];assert out[k]>0
        t=float(sol.t[-1])
    vh,ll,_=X.exact_add(v,low,total-float(out.sum()))
    assert np.all((out>0)==(live>0))
    return dict(Smax=Smax,T0=T0,Pa=float(Pa),ids=[p[0] for p in ps],openingIce=init.tolist(),openingN=ns.tolist(),remainingIce=out.tolist(),remainingN=live.tolist(),time=times.tolist(),released=float((ns-live).sum()),Vafter=[vh,ll])
def run(macro,h):
    global z0
    with np.load(D/'Q-207'/f'local-macro{macro}-opening.npz') as x:
        j=list(x['cells']).index(i);a0=tuple(x[k][j:j+1].copy() for k in keys);z0=x['z'][j:j+1];w=x['area'][j]
    m=types.SimpleNamespace(n=1,xyz=old.m.xyz[i:i+1],radius=old.m.radius,area=np.array([w]));a=a0
    rr=[];trace=[]
    for j in range(int(100/h)):
        pre=a;a,L1=old.settle(*a,z0,m,h/2,opts)
        qq,C,s,N,Ng,V,vl,I,Sl=a;qq2,V2,vl2,I2,N2,events=old.E.micro_event(qq,C,V,vl,I,N,z0,h,opts['Rs'],opts['Cps'],opts.get('alpha',1.))
        # Recover independently two provenance groups just before the real phase (same fraction of each after ground settlement).
        if I[0,0]>0:
            f=float(L1['fall'][0]);fn=float(L1['fallN'][0]);g=float(L1['ground']['ice_settled'][0]);gn=float(L1['settleN'][0]);lo=float(pre[7][0,0]);ln=float(pre[3][0,0,2]);sI=(lo+f-g)/(lo+f);sN=(ln+fn-gn)/(ln+fn)
            ps=[(label,ii*sI,nn*sN) for label,ii,nn in [('resident',lo,ln),('incoming_upper',f,fn)] if ii>0 and nn>0]
            assert abs(sum(p[1] for p in ps)-I[0,0])<=1e-13*I[0,0]
            # Test all lower banks around actual release, including cases with no pooled event.
            e0=next((e for e in events if int(e[1])==0),None)
            if len(ps)==2 and ((e0 is not None and e0[10]) or (60<(j+1)*h<=75)):
                pooled=replay_bank(a,0,[('pooled',float(I[0,0]),float(N[0,0,2]))],h,'DOP853')
                split=replay_bank(a,0,ps,h,'DOP853')
                if split is not None:
                    control=replay_bank(a,0,ps,h,'RK45');assert control['remainingN']==split['remainingN'];assert max(abs(x-y) for x,y in zip(control['time'],split['time']))<1e-5
                    assert abs(pooled['released']-(e0[8] if e0 is not None and e0[10] else 0))<=1e-10*max(1.,N[0,0,2])
                    rr.append(dict(macro=macro,h=h,step=j+1,operatorEnd=(j+1)*h,pooled=pooled,split=split,control=control,actualPooledReleased=float(e0[8] if e0 is not None and e0[10] else 0),actualPooledIceEnd=float(I2[0,0])))
        a,L2=old.settle(qq2,C,s,N2,Ng,V2,vl2,I2,Sl,z0,m,h/2,opts)
        trace.append((float(L1['ground']['ice_settled'][0]+L2['ground']['ice_settled'][0]),sum(float(e[8]) for e in events if e[10]>0)))
    # Exact archived endpoint of each macro/local bank selected. In h3.125 macro1 actual global archive.
    path=(D/'Q-201'/'cloud100h3p125-step1.npz') if h==3.125 else D/'Q-207'/f'local-macro{macro}-h{h:g}.npz'
    with np.load(path) as x:
        index=i if h==3.125 else list(x['cells']).index(i)
        for k,b in zip(keys,a):assert np.array_equal(x[k][index:index+1],b),k
    return dict(macro=macro,h=h,exactEndpoint=True,arrival=float(w*sum(t[0] for t in trace)),released=sum(t[1] for t in trace),banks=rr)
if __name__=='__main__':
    allruns=[run(1,3.125),run(1,1.5625),run(2,1.5625),run(2,.78125),run(2,.390625)]
    (P/'cell257.json').write_text(json.dumps(allruns,separators=(',',':'),allow_nan=False)+'\n')
    print([(a['macro'],a['h'],a['arrival'],len(a['banks']),sum(r['actualPooledReleased'] for r in a['banks']),sum(r['split']['released'] for r in a['banks'])) for a in allruns])
