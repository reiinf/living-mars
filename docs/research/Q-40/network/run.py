"""Deterministic conditional experiments. Output by running python run.py."""
from model import *
import json
from pathlib import Path
HERE=Path(__file__).parent
LINE=[(0,1),(1,2),(2,3),(3,4),(4,5)]
BYPASS=[(0,2),(0,3),(2,5),(3,5),(1,4)]
THERM=sorted(set(LINE+BYPASS))

def scenario(kind='line',freeze=True,dt=15.,hours=4.,reverse=False,vulnerable=.1):
    # All volumes and material values hypothetical. Fixed initial stock, geometry and thermal graph.
    nodes=[make(3.2,.032,.0012,3,.005,10000),make(0,0,0,-8,.005,10000),
           make(0,0,0,-8,.005,10000),make(0,0,0,-8,.005,10000),
           make(0,0,0,-8,.005,10000),make(2.8,.028,.0008,3,.005,10000)]
    hyd=LINE if kind=='line' else BYPASS if kind=='bypass' else [(0,1),(2,3),(4,5)] if kind=='cut' else []
    edges=[Edge(a,b,.006 if (a,b) in hyd else 0.,.35,vulnerable) for a,b in THERM]
    if reverse:
        nodes=list(reversed(nodes));edges=[replace(e,a=5-e.a,b=5-e.b) for e in reversed(edges)]
    initial=totals(nodes); maxima={k:0. for k in initial};max_phase_root=0.;peakice=[0.]*6;ming=[1.]*len(edges);gross=0.;curve={}
    for i in range(round(hours*3600/dt)):
        nodes,diag=step(nodes,edges,dt,freeze);gross+=diag['gross_water']; ts=totals(nodes)
        for k in maxima:maxima[k]=max(maxima[k],abs(ts[k]-initial[k]))
        sp=[phase(n,freeze) for n in nodes];max_phase_root=max(max_phase_root,max(abs(p['Echeck']-n.E) for n,p in zip(nodes,sp)))
        peakice=[max(a,b['ice']) for a,b in zip(peakice,sp)];ming=[min(a,b) for a,b in zip(ming,diag['apertures'])]
        if abs((i+1)*dt/3600-round((i+1)*dt/3600))<1e-10:
            curve[str(round((i+1)*dt/3600))]={'water':[n.w for n in nodes],'salt':[n.s for n in nodes],'D':[n.D for n in nodes],
                'ice':[p['ice'] for p in sp],'T':[p['t'] for p in sp],'gross_water':gross,
                'receiver_water':nodes[2].w+nodes[3].w,'receiver_D':nodes[2].D+nodes[3].D}
    return dict(initial=initial,max_balance=maxima,max_phase_root_J=max_phase_root,peak_ice=peakice,minimum_apertures=ming,edges=[e.__dict__ for e in edges],curve=curve)

def throat(dt=15.,hours=4.):
    # initially frozen choke; finite warm solid plus brine donors act through explicit thermal edges.
    nodes=[make(1.5,.015,.001,4,.004,10000),make(.45,.0045,.0001,-5,.005,5000),make(0,0,0,4,.004,150000)]
    edges=[Edge(0,1,.003,1.5,.05),Edge(1,2,.003,8,.05)]
    start=totals(nodes);curves={};min_g=1.;peak=0.;max_bal={k:0. for k in start};t_open=None
    for i in range(round(hours*3600/dt)):
        nodes,d=step(nodes,edges,dt);p=phase(nodes[1]);min_g=min(min_g,*d['apertures']);peak=max(peak,p['ice']);now=totals(nodes)
        for k in start:max_bal[k]=max(max_bal[k],abs(now[k]-start[k]))
        if t_open is None and d['apertures'][0]>1e-6:t_open=i*dt
        if (i+1)*dt%900==0:
            curves[str((i+1)*dt/3600)]=dict(t=p['t'],ice=p['ice'],aperture=d['apertures'][0],receiver_water=nodes[2].w,receiver_D=nodes[2].D)
    return dict(initial=start,max_balance=max_bal,peak_ice=peak,min_aperture=min_g,first_open_s=t_open,curve=curves)
if __name__=='__main__':
    result={'scenario':{c:scenario(c) for c in ('line','bypass','cut','none')},'no_freeze':scenario('line',False),'mirror':scenario('line',reverse=True),
       'refinement':{str(d):scenario('line',dt=d) for d in (60.,30.,7.5)},'thaw':throat()}
    (HERE/'results.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    for k,v in result['scenario'].items():print(k,v['curve']['4']['receiver_water'],v['curve']['4']['ice'],v['max_balance'])
    print('thaw',result['thaw']['first_open_s'],result['thaw']['curve']['4.0'])
