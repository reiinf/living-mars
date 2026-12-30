import model as m,json,math
from pathlib import Path
from dataclasses import asdict
q=m.q;v=m.v
def frame(ns,gs):
 return [dict(pore=asdict(n),phase=n.state(),gas=asdict(g),P=g.pressure(n.state()['void']),Pv=g.pv(n.state()['void']),U=g.U()) for n,g in zip(ns,gs)]
def network(path='closed',dt=15.,duration=900.,rev=False,pi=(10000.,9500.),pv=(0.,0.),K=0.):
 ns=[q.make(1,.04,-2),q.make(.5,.025,-7)]
 gs=[v.gas(n,p,pp) for n,p,pp in zip(ns,pi,pv)]
 tubes=[q.Tube(0,1,.0004,.1,.004,K=K)]
 paths=[]
 if path in ('open','advection','diffusion','cut'):
  paths=[m.Path(0,1,count=0 if path=='cut' else 1,adv=path!='diffusion',diff=path!='advection')]
 if path.startswith('receiver'):
  ns.append(q.make(0.,0.,-4,V=.03,C=10000.))
  gs.append(v.gas(ns[-1],9200.,0.))
  paths=[m.Path(0,2,count=0 if path=='receiver-cut' else 1)]
 if rev:
  ns.reverse();gs.reverse();N=len(ns);paths=[m.replace(e,a=N-1-e.a,b=N-1-e.b) for e in paths];tubes=[m.replace(e,a=N-1-e.a,b=N-1-e.b) for e in tubes]
  # preserve directed orientation for ledger, actual physical sign flip in frame.
 access=[True]*len(ns)
 base=v.total(ns,gs);ini=frame(ns,gs);mx={k:0. for k in base};net=0.;ga=dict(adv_i=0.,adv_v=0.,diff_v=0.,H_adv=0.,H_diff=0.)
 history=[]
 for j in range(round(duration/dt)):
  ns,gs,rr=m.step(ns,tubes,gs,paths,dt,access)
  for z in rr['hydraulic']['moves']:
   net+=z['water_kg']*(1 if z['src']==(len(ns)-1 if rev else 0) else -1)
  for z in rr['gas']:
   for k in ga:ga[k]+=z[k]
  cur=v.total(ns,gs)
  for k in mx:mx[k]=max(mx[k],abs(cur[k]-base[k]))
  if j in (0,1,2,round(duration/dt)-1) or (j+1)*dt%150==0:history.append(dict(seconds=(j+1)*dt,frame=frame(ns,gs),info=rr,net_liquid=net,cumulative_gas=ga.copy()))
 return dict(initial=ini,final=frame(ns,gs),net_liquid_kg=net,cumulative_gas=ga,max_error=mx,history=history,scenario=dict(path=path,dt=dt,duration=duration,rev=rev,pi=pi,pv=pv,K=K))
def gas_only(case):
 # Equal P same T composition contrast, equimolar counterflow; or dry pressure relaxation.
 T=268.15;Va=.004;Vb=.006;Pa,Pb=10000.,10000. if case=='diff' else 9500.
 xa,xb=(.04,.01) if case=='diff' else (0.,0.)
 a=v.Mix((1-xa)*Pa*Va/(m.R*T),xa*Pa*Va/(m.R*T),T);b=v.Mix((1-xb)*Pb*Vb/(m.R*T),xb*Pb*Vb/(m.R*T),T)
 e=m.Path(0,1,adv=case!='diff',diff=case=='diff');ini=[asdict(a),asdict(b)];flows=[]
 # Dry isothermal geometry is only closure for conduit; tanks have finite adiabatic energy.
 for i in range(120):
  a,b,r=m.transfer(a,b,Va,Vb,e,5.);flows.append(r)
 return dict(initial=ini,final=[asdict(a),asdict(b)],V=[Va,Vb],steps=120,dt=5.,flows=flows)
def main():
 data={'network':{},'gas_only':{k:gas_only(k) for k in ('diff','pressure')}}
 for key,kw in {'closed':{},'open':{'path':'open'},'cut':{'path':'cut'},'advection':{'path':'advection'},'diffusion':{'path':'diffusion'},'refined':{'path':'open','dt':7.5},'reverse':{'path':'open','rev':True},'equal_dry_closed':{'pi':(10000.,10000.)},'equal_dry_open':{'path':'open','pi':(10000.,10000.)},'receiver':{'path':'receiver'},'receiver-cut':{'path':'receiver-cut'}}.items():
  z=network(**kw);data['network'][key]=z;print(key,z['net_liquid_kg'],z['cumulative_gas'],z['max_error'],[(f['P'],f['Pv']) for f in z['final']],flush=True)
 Path('results.json').write_text(json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
