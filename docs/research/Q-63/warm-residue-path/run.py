import model as m,json,hashlib
from pathlib import Path
from dataclasses import asdict
P=Path(__file__).resolve().parents[2]
ctx=json.loads((P/'Q-59/snapshot.json').read_text());older=json.loads((P/'Q-49/context/snapshot.json').read_text())
def frame(b):return dict(box=asdict(b),state=b.state())
def bench(site='valles',mode='open',dt=15.,duration=900.,Hs=0.,reverse=False,wet=False):
 c=next(x for x in ctx['sites'] if x['id']==site);r=next(x for x in older['rows'] if x['siteId']==site)
 T=c['modelGroundC'];p=c['modelLocalAirPa'];ratio=r['saltDissolvedKgM2']/r['waterLiquidKgM2']
 # Initial source wet; initial dry inert pressure chosen so post-evap total approximately site air pressure.
 a=m.make(.005,10000.,1.,ratio,T,p-m.psat(T)*m.aw(T,ratio/m.MS),0.,Hs)
 # Finite recipient salt residue: vapor initially just below saturated-solution threshold.
 tr=T-1.;sr=4e-6;vg=.005-sr/2160;eq=m.aw(tr,m.msat(tr))*m.psat(tr)
 if wet:
  b=m.make(.005,10000.,.02,.0003,tr,p-800-eq,eq,Hs)
 else:
  b=m.make(.005,10000.,0.,sr,tr,p-800-eq,.999*eq,Hs)
 boxes=[a,b];N=len(boxes);edges=[] if mode=='closed' else [m.PathEdge(0,1,count=0 if mode=='cut' else 1,adv=mode!='diffusion',diff=mode!='advection')]
 if reverse:boxes.reverse();edges=[m.replace(e,a=1-e.a,b=1-e.b) for e in edges]
 initial=[frame(b) for b in boxes];t0=m.totals(boxes);maxerr={k:0. for k in t0};flows=dict(adv_i=0.,adv_v=0.,diff_v=0.,energy_q44_A_to_B=0.);hist=[]
 for i in range(round(duration/dt)):
  boxes,rr=m.step(boxes,edges,dt)
  for z in rr:
   for k in flows:flows[k]+=z[k]
  cur=m.totals(boxes)
  for k in maxerr:maxerr[k]=max(maxerr[k],abs(cur[k]-t0[k]))
  if i in (0,1,2,round(duration/dt)-1) or (i+1)*dt%150==0:hist.append(dict(seconds=(i+1)*dt,frame=[frame(b) for b in boxes],flows=rr,cumulative=flows.copy()))
 return dict(site=site,mode=mode,dt=dt,duration=duration,Hs=Hs,reverse=reverse,wet=wet,context=dict(T=T,p=p,salt_water_ratio=ratio),initial=initial,final=[frame(b) for b in boxes],max_error=maxerr,flows=flows,history=hist)
def main():
 d={}
 for k,kw in {'valles_open':{},'valles_closed':{'mode':'closed'},'valles_cut':{'mode':'cut'},'valles_adv':{'mode':'advection'},'valles_diff':{'mode':'diffusion'},'valles_refine':{'dt':7.5},'valles_reverse':{'reverse':True},'hellas_open':{'site':'hellas'},'hellas_closed':{'site':'hellas','mode':'closed'},'valles_wet':{'wet':True},'valles_Hs_plus':{'Hs':70000.},'valles_Hs_minus':{'Hs':-70000.}}.items():
  a=bench(**kw);d[k]=a;print(k,[(f['state']['w'],f['state']['ss'],f['state']['t'],f['state']['p'],f['state']['drive']) for f in a['final']],a['flows'],a['max_error'],flush=True)
 def sha(p):return hashlib.sha256((P/p).read_bytes()).hexdigest()
 Path('results.json').write_text(json.dumps(dict(context=dict(temperature_pressure_utc=ctx['utc'],composition_utc=older['utc'],note='conditional finite packets; pressure is not measured pore pressure'),inputs={k:sha(k) for k in ('Q-59/snapshot.json','Q-49/context/snapshot.json','Q-44/residue/model.py','Q-57/gas-path/model.py','Q-40/coupling/model.py')},cases=d),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
