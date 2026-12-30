import model as m, json,math
from dataclasses import asdict
from pathlib import Path
q=m.q
def frame(ns,gs):
    return [dict(pore=asdict(n),gas=asdict(g),phase=n.state(),P_Pa=g.pressure(n.state()['void']),Pv_Pa=g.pv(n.state()['void'])) for n,g in zip(ns,gs)]
def local(w,s,t,pi,pv,V=.005,C=10000,access=True):
    n=q.make(w,s,t,V=V,C=C);g=m.gas(n,pi,pv)
    a,b,r=m.exchange(n,g,access)
    return dict(initial=frame([n],[g]),final=frame([a],[b]),exchange=r,budget={k:v-m.total([n],[g])[k] for k,v in m.total([a],[b]).items()})
def network(access,count=1,dt=15.,seconds=900.,reverse=False,pi=10000.,humidity=(0.,0.),vulnerable=.1,K=0.):
    ns=[q.make(1.,.04,-2),q.make(.5,.025,-7)]
    gs=[m.gas(n,pi,pv) for n,pv in zip(ns,humidity)]
    if reverse:ns.reverse();gs.reverse();access=list(reversed(access))
    e=q.Tube(0,1,.0004,.1,.004,count=count,vulnerable=vulnerable,K=K)
    base=m.total(ns,gs);initial=frame(ns,gs);history=[];net=0.;absw=0.;maxerr={k:0. for k in base}
    for i in range(round(seconds/dt)):
        ns,gs,info=m.step(ns,[e],gs,dt,access)
        for z in info['hydraulic']['moves']:
            net+=z['water_kg']*(1 if z['src']==0 else -1);absw+=z['water_kg']
        for k,v in m.total(ns,gs).items():maxerr[k]=max(maxerr[k],abs(v-base[k]))
        if i in (0,1,2,round(seconds/dt)-1) or (i+1)*dt%150==0:history.append(dict(seconds=(i+1)*dt,frame=frame(ns,gs),info=info,net_kg=net))
    return dict(initial=initial,final=frame(ns,gs),net_kg=net,gross_kg=absw,max_error=maxerr,history=history,scenario=dict(access=access,dt=dt,count=count,seconds=seconds,pi=pi,humidity=humidity,vulnerable=vulnerable,K=K))
def main():
    loc={k:local(*args) for k,args in {
      'evaporation':(1.,.04,-2.,10000.,0.),'condensation':(1.,.08,-5.,10000.,800.),'sublimation':(1.,0.,-15.,3000.,0.),
      'frost':(0.,0.,-15.,3000.,500.),'dry_limited':(1e-7,0.,-8.,3000.,0.),'dry_no_water':(0.,0.,-8.,3000.,0.)
    }.items()}
    nets={k:network(**args) for k,args in {
      'coupled':dict(access=[True,True]),'disabled':dict(access=[False,False]),
      'isolated_receiver':dict(access=[True,False]),'cut_path':dict(access=[True,True],count=0),'ice_blocked':dict(access=[True,True],vulnerable=.04),
      'refined':dict(access=[True,True],dt=7.5),'reverse':dict(access=[True,True],reverse=True),
      'low_pressure':dict(access=[True,True],pi=3000.),'conductive':dict(access=[True,True],K=5.),
      'initial_humid':dict(access=[True,True],humidity=(0.,700.))
    }.items()}
    data=dict(local=loc,network=nets)
    Path('results.json').write_text(json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+'\n')
    for k,v in loc.items():print(k,v['exchange'])
    for k,v in nets.items():print(k,v['net_kg'],v['max_error'],[(f['phase']['t'],f['P_Pa'],f['Pv_Pa']) for f in v['final']])
if __name__=='__main__':main()
