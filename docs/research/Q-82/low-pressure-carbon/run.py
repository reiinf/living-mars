import json,math,hashlib,statistics
from pathlib import Path
from dataclasses import asdict
from scipy.optimize import brentq
import model as m
q=m.q;b=m.b;P=m.P
base=json.loads((P/'Q-76/carbon-warm/results.json').read_text())['cases']
def raw(site,carbon):
 c=base['coupled' if site=='valles' else 'Hellas']['initial_raw']
 ns=[q.Box(**z['box']) for z in c];G=[a.I*carbon for a in ns];return ns,G
def start(site,carbon,K):
 ns,G=raw(site,carbon);pairs=[m.equilibrium(a,g,K) for a,g in zip(ns,G)];return [a for a,g in pairs],[g for a,g in pairs]
def head(site,carbon,K):
 ns,G=start(site,carbon,K);return ns[0].state()['p']-ns[1].state()['p']
def frame(ns,G):return [dict(box=asdict(a),state=q.check_label(a,g),gas_C=g,pC=g*m.R*(a.state()['t']+b.T0)/a.state()['Vg']) for a,g in zip(ns,G)]
def case(site,name,carbon=.89,dt=15.,duration=600.,reverse=False,gas=True,liq=True,scale=1.):
 K=m.law(name,scale);ns,G=raw(site,carbon);tot=q.totals(ns,G);rawframe=frame(ns,G);ns,G=start(site,carbon,K);initial=frame(ns,G)
 if reverse:ns.reverse();G.reverse()
 ge=b.PathEdge(0,1,count=int(gas));le=q.q.Liquid(0,1,count=int(liq))
 flux={k:0. for k in ('water_kg','salt_kg','aq_C_mol','total_E_A_to_B','carbon_adv_mol','carbon_counter_mol')};mx={k:0. for k in tot};pc=[];h=[]
 for j in range(round(duration/dt)):
  ns,G,r,l=m.step(ns,G,ge,le,dt,K)
  for k in flux:flux[k]+=l[k] if k in l else r[k]
  for k,v in q.totals(ns,G).items():mx[k]=max(mx[k],abs(v-tot[k]))
  f=frame(ns,G);pc.extend(x['pC'] for x in f);h.append(f[0]['state']['p']-f[1]['state']['p'])
 if reverse:rawframe.reverse();initial.reverse()
 return dict(site=site,law=name,scale=scale,carbon=carbon,dt=dt,duration=duration,reverse=reverse,gas=gas,liquid=liq,initial_raw=rawframe,initial=initial,final=frame(ns,G),max_error=mx,flux=flux,pc_bounds=[min(pc),max(pc)],head_bounds=[min(h),max(h)])
def evidence():
 # 5/35 node means train; genuine within-paper pure-water 30C holdout,
 # higher temperature 60/65 outside this fit. Independent He–Morse (all four at 25C in m domain).
 h=[];z=[]
 for x,T,p,xC,H in m.ROWS:
  if 278.19<=T<=308.08 and x==0 and 302<T<304:
   h.append(dict(T=T,H=H,predH=1/(m.zheng(T,0)*m.MW*1e6)))
 for T,p,rho,c,s,g in json.loads((P/'Q-24/sources/observations.json').read_text())['he_morse1993_rows']:
  if T==298.15 and s<=3:
   obs=c/1000/(p/100*101325);z.append(dict(T=T,m=s,pCO2_Pa=p/100*101325,observed_K=obs,HD_K=m.HD(T,s),Zheng_K=m.zheng(T,s),HD_to_observation=m.HD(T,s)/obs,Zheng_to_observation=m.zheng(T,s)/obs))
 return dict(heldout_zheng_pure30=h,external_HeMorse25=z)
def main():
 thresholds={};cases={};specs=[]
 for site in ('valles','hellas'):
  roots={n:brentq(lambda f:head(site,f,m.law(n)),0.,.99,xtol=1e-10) for n in ('HD','Zheng')};thresholds[site]=roots;mid=sum(roots.values())/2
  for n in roots:
   specs.extend([(f'{site}_{n}_nominal',dict(site=site,name=n)),(f'{site}_{n}_near',dict(site=site,name=n,carbon=mid)),(f'{site}_{n}_near_fine',dict(site=site,name=n,carbon=mid,dt=7.5))])
 # same initial stock in these scale sensitivities, no independent geometry change
 for name,args in {'Valles_Zheng_cut':dict(site='valles',name='Zheng',gas=False,liq=False),'Valles_Zheng_mirror':dict(site='valles',name='Zheng',reverse=True),'Valles_HD_weak':dict(site='valles',name='HD',carbon=.1),'Valles_Zheng_weak':dict(site='valles',name='Zheng',carbon=.1)}.items():specs.append((name,args))
 for k,args in specs:
  d=case(**args);cases[k]=d;print(k,(d['initial'][0]['state']['p']-d['initial'][1]['state']['p']),d['flux']['water_kg']*1e6,flush=True)
 inputs={f:hashlib.sha256((P/f).read_bytes()).hexdigest() for f in ('Q-24/sources/observations.json','Q-76/carbon-warm/model.py','Q-76/carbon-warm/results.json','Q-82/low-pressure-carbon/zheng-table3.csv')}
 Path('results.json').write_text(json.dumps(dict(inputs=inputs,evidence=evidence(),initial_head_reversal_fraction=thresholds,cases=cases),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
