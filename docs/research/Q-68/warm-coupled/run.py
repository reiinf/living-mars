import model as m,json,hashlib
from pathlib import Path
from dataclasses import asdict
b=m.b;P=Path(__file__).resolve().parents[2]
ctx=json.loads((P/'Q-59/snapshot.json').read_text());older=json.loads((P/'Q-49/context/snapshot.json').read_text())
def frame(ns):return [dict(box=asdict(n),state=n.state()) for n in ns]
def case(site='valles',wet=False,gas=True,liq=True,dt=15.,duration=900.,reverse=False,head=800.,wet_min=1e-7,vulnerable=.1,mu_factor=1.,Tshift=-1.,solid=False):
 c=next(x for x in ctx['sites'] if x['id']==site);r=next(x for x in older['rows'] if x['siteId']==site)
 T=c['modelGroundC'];p=c['modelLocalAirPa'];ratio=r['saltDissolvedKgM2']/r['waterLiquidKgM2'];tr=T+Tshift
 a=b.make(.005,10000.,1.,ratio,T,p-b.psat(T)*b.aw(T,ratio/b.MS),0.)
 if wet:
  w=.02;S=w*ratio;pv=b.aw(tr,ratio/b.MS)*b.psat(tr)
  z=b.make(.005,10000.,w,S,tr,p-head-pv,pv)
 else:
  sr=4e-6;eq=b.aw(tr,b.msat(tr))*b.psat(tr)
  z=b.make(.005,10000.,0.,sr,tr,p-head-eq,.999*eq)
 boxes=[a,z];ge=[b.PathEdge(0,1,count=int(gas))];le=[m.Liquid(0,1,count=int(liq),wet_min=wet_min,vulnerable=vulnerable,factor=mu_factor)]
 if reverse:boxes.reverse();ge=[m.replace(e,a=1-e.a,b=1-e.b) for e in ge];le=[m.replace(e,a=1-e.a,b=1-e.b) for e in le]
 ini=frame(boxes);base=b.totals(boxes);maxerr={k:0. for k in base};g={k:0. for k in ('adv_i','adv_v','diff_v','energy_q44_A_to_B')};l={k:0. for k in ('water_kg','salt_kg','volume_m3','E_A_to_B','dissipation_J')};hist=[];first=None;blocked={}
 for j in range(round(duration/dt)):
  boxes,rr=m.step(boxes,ge,le,dt)
  for z in rr['gas']:
   for k in g:g[k]+=z[k]
  for z in rr['liquid']:
   for k in l:l[k]+=z[k]
   blocked[z['status']]=blocked.get(z['status'],0)+1
   if z['water_kg'] and first is None:first=(j+1)*dt
  cur=b.totals(boxes)
  for k in maxerr:maxerr[k]=max(maxerr[k],abs(cur[k]-base[k]))
  if j in (0,1,2,round(duration/dt)-1) or (j+1)*dt%150==0:hist.append(dict(seconds=(j+1)*dt,frame=frame(boxes),info=rr,cumulative_gas=g.copy(),cumulative_liquid=l.copy()))
 return dict(site=site,wet=wet,gas=gas,liquid=liq,dt=dt,duration=duration,reverse=reverse,head=head,wet_min=wet_min,vulnerable=vulnerable,mu_factor=mu_factor,Tshift=Tshift,context=dict(T=T,p=p,salt_ratio=ratio),initial=ini,final=frame(boxes),max_error=maxerr,gas_flux=g,liquid_flux=l,first_liquid_s=first,status_counts=blocked,history=hist)
def main():
 d={}
 for wet in (False,True):
  for gas,liq in [(False,False),(True,False),(False,True),(True,True)]:
   k=f'{"wet" if wet else "dry"}_g{int(gas)}l{int(liq)}';x=case(wet=wet,gas=gas,liq=liq);d[k]=x;print(k,x['liquid_flux'],x['first_liquid_s'],x['status_counts'],flush=True)
 for k,kw in {'dry_refined':dict(dt=7.5),'dry_fine':dict(dt=3.75),'dry_finest':dict(dt=1.875),'dry_reverse':dict(reverse=True),'wet_refined':dict(wet=True,dt=7.5),'wet_fine':dict(wet=True,dt=3.75),'wet_finest':dict(wet=True,dt=1.875),'wet_head0':dict(wet=True,head=0.,Tshift=0.),'dry_Hellas':dict(site='hellas'),'dry_solid_neck':dict(vulnerable=1e-7),'dry_wet_threshold':dict(wet_min=1e-5),'wet_viscosity_plus':dict(wet=True,mu_factor=1.05),'wet_no_temp_diff':dict(wet=True,Tshift=0.)}.items():
  x=case(**kw);d[k]=x;print(k,x['liquid_flux'],x['first_liquid_s'],x['status_counts'],flush=True)
 def sha(f):return hashlib.sha256((P/f).read_bytes()).hexdigest()
 Path('results.json').write_text(json.dumps(dict(inputs={f:sha(f) for f in ('Q-59/snapshot.json','Q-49/context/snapshot.json','Q-63/warm-residue-path/model.py','Q-42/hydraulic/model.py','Q-46/warm-brine/run.py','Q-46/warm-brine/observations.json')},cases=d),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
