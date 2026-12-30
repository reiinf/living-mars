import model as m,json,hashlib
from pathlib import Path
from dataclasses import asdict
q=m.q;b=m.b;P=m.P
ctx=json.loads((P/'Q-59/snapshot.json').read_text());old=json.loads((P/'Q-49/context/snapshot.json').read_text())
def frame(ns,G):
 return [dict(box=asdict(a),state=m.check_label(a,g),gas_C=g,pC=g*m.R*(a.state()['t']+b.T0)/a.state()['Vg'],aq_mol=a.D) for a,g in zip(ns,G)]
def case(site='valles',gas=True,liq=True,carbon=.89,enable=True,dt=15.,duration=600.,reverse=False,Hsol=-20000.,head=800.,initial_equilibrium=True,frozen_pool=False):
 c=next(x for x in ctx['sites'] if x['id']==site);r=next(x for x in old['rows'] if x['siteId']==site)
 T=c['modelGroundC'];p=c['modelLocalAirPa'];ratio=r['saltDissolvedKgM2']/r['waterLiquidKgM2'];tr=T-1
 a,ga=m.make(.005,10000.,1.,ratio,T,p-b.psat(T)*b.aw(T,ratio/b.MS),0.,carbon,Hsol)
 z,gz=m.make(.005,10000.,.5,.5*ratio,tr,p-head-b.psat(tr)*b.aw(tr,ratio/b.MS),0.,carbon,Hsol)
 ns=[a,z];G=[ga,gz];initial_raw=frame(ns,G);base=m.totals(ns,G)
 if initial_equilibrium:
  pairs=[m.equilibrium(x,g,enable or frozen_pool) for x,g in zip(ns,G)];ns=[a[0] for a in pairs];G=[a[1] for a in pairs]
 ge=[b.PathEdge(0,1,count=int(gas))];le=[q.Liquid(0,1,count=int(liq))]
 if reverse:ns.reverse();G.reverse();ge=[m.replace(e,a=1-e.a,b=1-e.b) for e in ge];le=[m.replace(e,a=1-e.a,b=1-e.b) for e in le]
 ini=frame(ns,G);mx={k:0. for k in base};gflux={k:0. for k in ('adv_i','adv_v','diff_v','carbon_adv_mol','carbon_counter_mol')};lflux={k:0. for k in ('water_kg','salt_kg','aq_C_mol','aq_H_J','total_E_A_to_B')};ex=[0.]*2;hist=[]
 for j in range(round(duration/dt)):
  ns,G,rr=m.step(ns,G,ge,le,dt,enable)
  for z in rr['gas']:
   for k in gflux:gflux[k]+=z[k]
  for z in rr['liquid']:
   for k in lflux:lflux[k]+=z[k]
  for z in rr['equilibria']:ex[z['cell']]+=z['dD']
  cur=m.totals(ns,G)
  for k in mx:mx[k]=max(mx[k],abs(cur[k]-base[k]))
  if j in (0,1,2,round(duration/dt)-1) or (j+1)*dt%150==0:hist.append(dict(seconds=(j+1)*dt,frame=frame(ns,G),info=rr,cumulative_gas=gflux.copy(),cumulative_liquid=lflux.copy()))
 return dict(site=site,gas=gas,liquid=liq,carbon=carbon,enable=enable,dt=dt,duration=duration,reverse=reverse,Hsol=Hsol,head=head,initial_equilibrium=initial_equilibrium,frozen_pool=frozen_pool,context=dict(T=T,p=p,salt_ratio=ratio),initial_raw=initial_raw,initial=ini,final=frame(ns,G),max_error=mx,gas_flux=gflux,liquid_flux=lflux,net_dissolution=ex,history=hist)
def main():
 d={}
 for k,kw in {'cut':dict(gas=False,liq=False),'liq_only':dict(gas=False),'gas_only':dict(liq=False),'coupled':{},'refined':dict(dt=7.5),'fine':dict(dt=3.75),'reverse':dict(reverse=True),'zero_C':dict(carbon=0.),'no_dissolution':dict(enable=False),'frozen_pool':dict(enable=False,frozen_pool=True),'Hellas':dict(site='hellas'),'Hsol_sensitivity':dict(Hsol=-17500.),'initial_gas_only':dict(initial_equilibrium=False),'weak_C':dict(carbon=.1)}.items():
  a=case(**kw);d[k]=a;print(k,a['liquid_flux'],a['gas_flux'],a['max_error'],[(x['state']['p'],x['aq_mol'],x['gas_C']) for x in a['final']],flush=True)
 def sha(f):return hashlib.sha256((P/f).read_bytes()).hexdigest()
 Path('results.json').write_text(json.dumps(dict(inputs={f:sha(f) for f in ('Q-59/snapshot.json','Q-49/context/snapshot.json','Q-68/warm-coupled/model.py','Q-63/warm-residue-path/model.py','Q-32/dissolution/model.py','Q-24/solver/empirical.mjs','Q-25/README.md','Q-34/evidence/README.md')},cases=d),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
