"""Independent controls on primitive water/energy quantities and exact warm two-cell oracle."""
from model import *
from run import scenario,throat
import math,json,random
from pathlib import Path
ROOT=Path(__file__).parent
checks=0
def check(x):
    global checks
    assert x;checks+=1

def warm_pair(dt):
    # equal volumes, pure water, uniform temperature: d(Wl-Wr)/dt=−2G/(rho*V)*(Wl-Wr).
    v=.005;G=.001;T=2.;n=[make(2.,0,0,T,v,10000),make(.5,0,0,T,v,10000)]
    for _ in range(round(1800/dt)):n,_=step(n,[Edge(0,1,G,0.)],dt)
    observed=n[0].w-n[1].w;factor=2*G/(1000*v)
    exact_cont=1.5*math.exp(-factor*1800);exact_disc=1.5*(1-factor*dt)**round(1800/dt)
    check(abs(observed-exact_disc)<2e-14);check(abs(phase(n[0])['t']-T)<1e-12);check(abs(phase(n[1])['t']-T)<1e-12)
    return dict(observed=observed,exact_continuous=exact_cont,exact_discrete=exact_disc,error=abs(observed-exact_cont))

if __name__=='__main__':
    analytic={str(dt):warm_pair(dt) for dt in (60.,30.,15.,7.5)}
    errors=[v['error'] for v in analytic.values()]
    check(all(1.95<errors[i]/errors[i+1]<2.1 for i in range(3)))
    # Oversized dt would cause sign-changing mass oscillation despite global budget closure.
    big=[make(1.2,0,0,2,.003,10000),make(.6,0,0,2,.003,10000)]
    try:step(big,[Edge(0,1,.005,0)],1000)
    except ValueError as ex:check(str(ex)=='hydraulic timestep too large')
    else:check(False)
    prev=.6
    for _ in range(10):
        big,_=step(big,[Edge(0,1,.005,0)],100)
        delta=big[0].w-big[1].w;check(0<=delta<prev);prev=delta
    # Exact freshwater latent plateau, and composition/enthalpy reconstructed for salted ice.
    a=Node(1,0,0,-.25*334000,.002,10000);p=phase(a);check(abs(p['ice']-.25)<1e-14 and abs(p['t'])<1e-14)
    a=make(1,.01,.001,-5,.002,14000);p=phase(a);liq=p['liquid'];T=p['t'];x=-T
    wt=(1.78*x-.0442*x*x+.000557*x*x*x)/100
    check(abs(.01/(liq+.01)-wt)<1e-11)
    check(abs(a.E-((14000+4180*liq+2100*p['ice']+850*.01+29*.001)*T-334000*p['ice']-20))<1e-6)
    # Fixed positive heads make simultaneous withdrawals and combined receiver cap active.
    nodes=[make(1.2,.012,.001,3,.002,5000,100.),make(1.1,.011,.002,3,.002,5000,100.),make(.1,.001,0,3,.0005,5000,0.),make(0,0,0,3,.004,5000,0.)]
    b,d=step(nodes,[Edge(0,2,.5,0),Edge(1,2,.5,0),Edge(0,3,.5,0)],.1)
    check(b[2].w<=.0005*917);check(min(n.w for n in b)>=0);check(b[0].w>=0)
    rev,_=step(nodes,list(reversed([Edge(0,2,.5,0),Edge(1,2,.5,0),Edge(0,3,.5,0)])),.1)
    check(max(abs(getattr(x,k)-getattr(y,k)) for x,y in zip(b,rev) for k in ('w','s','D','E'))<1e-9)
    dry=make(0,.01,.001,2,.002,10000);p=phase(dry)
    check(p['residual_flag'] and p['mobile_D']==p['mobile_s']==0 and p['immobile_D']==dry.D and p['immobile_s']==dry.s)
    ice=make(1,0,.001,-4,.002,10000);p=phase(ice);check(p['residual_flag'] and p['immobile_D']==.001)
    dryb,_=step([replace(dry,z=1.),make(.5,0,0,2,.002,10000)],[Edge(0,1,.01,0)],10)
    check(dryb[0].s==dry.s and dryb[0].D==dry.D and dryb[0].w==0)
    try:step([dry,make(.5,0,0,2,.002,10000)],[Edge(0,1,.01,0)],10)
    except ValueError:check(True)
    else:check(False)
    try:make(.1,.04,0,2,.002,10000)
    except ValueError:check(True)
    else:check(False)
    before=totals(nodes);after=totals(b)
    check(max(abs(before[k]-after[k]) for k in ('w','s','D'))<1e-12);check(abs(before['E']-after['E'])<1e-8)
    # randomized deterministic admissible multi-edge cases, independent inventory and phase residual
    rng=random.Random(817);mx={k:0. for k in ('w','s','D','E','phase','reserve')}
    for trial in range(36):
        n=[make(w:=rng.uniform(.1,1.8),w*rng.uniform(.005,.04),rng.uniform(0,.001),rng.uniform(-7.,4.),.003,10000,rng.uniform(-.25,.25)) for _ in range(5)]
        e=[Edge(i,j,rng.uniform(0,.005),rng.uniform(0,.7),rng.uniform(.03,.3)) for i in range(5) for j in range(i+1,5)]
        ini=totals(n)
        for _ in range(30):
            n,d=step(n,e,15);end=totals(n)
            for k in ('w','s','D','E'):mx[k]=max(mx[k],abs(ini[k]-end[k]));check(abs(ini[k]-end[k])<(1e-7 if k=='E' else 1e-11))
            for a in n:
                p=phase(a);mx['phase']=max(mx['phase'],abs(p['Echeck']-a.E));mx['reserve']=max(mx['reserve'],a.w/917+a.s/2160-a.V)
                check(a.w>=0 and a.s>=0 and a.D>=0 and 0<=p['ice']<=a.w and p['void']>=0)
                check(abs(p['Echeck']-a.E)<1e-5);check(a.w/917+a.s/2160<=a.V+1e-12)
    saved=json.loads((ROOT/'results.json').read_text());m=saved['mirror'];l=saved['scenario']['line']
    mirror=0.
    for h,v in l['curve'].items():
        for k in ('water','salt','D','ice','T'):
            mirror=max(mirror,*[abs(a-b) for a,b in zip(v[k],reversed(m['curve'][h][k]))])
    check(mirror<1e-10)
    for k in ('cut','none'):
        check(all(x['receiver_water']==x['receiver_D']==0 for x in saved['scenario'][k]['curve'].values()))
    check(saved['scenario']['line']['initial']==saved['scenario']['bypass']['initial'])
    check(sum(e['G'] for e in l['edges'])==sum(e['G'] for e in saved['scenario']['bypass']['edges']))
    check(saved['thaw']['first_open_s']>0 and saved['thaw']['curve']['0.25']['aperture']==0 and saved['thaw']['curve']['0.25']['receiver_water']==0)
    check(saved['thaw']['curve']['4.0']['aperture']==1 and saved['thaw']['curve']['4.0']['receiver_water']>0)
    refinement={**{k:v['curve']['4']['receiver_water'] for k,v in saved['refinement'].items()},'15.0':l['curve']['4']['receiver_water']}
    check(abs(refinement['7.5']-refinement['15.0'])<.001)
    output=dict(analytic=analytic,checks=checks,random_max=mx,mirror_max=mirror,refinement=refinement)
    (ROOT/'verification.json').write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')
    print(output)
