import json,math,random,hashlib
from pathlib import Path
import numpy as np
import model as m
q=m.q;P=m.P;rng=random.Random(88);checks=0;worst={}
def ck(x):
 global checks
 assert x;checks+=1
def eq(k,a,b,tol):
 e=abs(a-b);worst[k]=max(worst.get(k,0.),e);ck(e<=tol)
# Independent constituent energy from Q80 exact Q51 for ice/warm water, Q46 cold liquid cp;
# test actual Q46 phase inventories plus independently derived latent reference shift.
def independent(c,t,p):
 H=lambda temp,k:float(q.q51.th.phase_enthalpy(temp,k,q.q51.par))
 hW=m.HL+m.CW*t if t<0 else H(m.TM+t,'liquid');hI=H(m.TM+t,'ice') if p.ice else 0.
 M=p.liquid_water+p.dissolved_salt
 return p.liquid_water*hW+p.ice*hI+p.dissolved_salt*m.CS*t+p.halite*(m.CS*t-c.Hs)+p.hh_water*m.HI+(p.hh_salt/m.MW)*(c.Hh+c.Cph*t-c.Hs*m.MW)+c.C*t+.5*m.g*M*M/(m.rho*c.A)
for i in range(160):
 W=rng.uniform(.02,5.);S=W*rng.uniform(.0,.5);C=10**rng.uniform(1,5);A=10**rng.uniform(-2,3);t=rng.uniform(-34,0) if i%3 else rng.uniform(.01,30)
 if t>0:S=min(S,.18*W)
 c=m.Cell(W,S,C,A,Hs=rng.uniform(-20000,20000),Hh=rng.uniform(-1800,-660),Cph=rng.uniform(109,137));p=c.assemblage(t);s=c.solve(c.energy(t,p));eq('T inversion',s['t'],t,1e-8)
 for k,v in vars(p).items():eq('phase amount',s[k],v,1e-8)
 eq('raw caloric',independent(c,t,p),c.energy(t,p),.01);eq('water',p.totals()[0],W,1e-10);eq('salt',p.totals()[1],S,1e-10);eq('hydrate stoichiometry',p.hh_water,p.hh_salt*m.salt.hydrate_water,1e-10)
# Explicit eutectic plateau, both dilute and salt-rich stock, and exact pure-water limit.
for W,S in [(1.,.02),(1.,.3),(1.,.5),(.1,1.)]:
 c=m.Cell(W,S,1000.,.01);st=c.stem();lo,hi=st.solid(),st.high(m.TE);e0,e1=c.energy(m.TE,lo),c.energy(m.TE,hi)
 for f in (0.,.1,.5,.9,1.):
  p=lo.blend(hi,f);x=c.solve(c.energy(m.TE,p));eq('eutectic T',x['t'],m.TE,1e-8)
  for k,v in vars(p).items():eq('eutectic amount',x[k],v,1e-9)
# exact common gauge continuity dilute near triple point; no warm concentrated invented branch.
for W,S in [(1.,.01),(2.,.2),(1.,0.)]:
 c=m.Cell(W,S,1000.,1.);p=c.stem().high(0.);eq('triple gauge continuity',c.energy(0.,p),c.energy(1e-8,c.assemblage(1e-8)),1e-3)
for f in (lambda:m.Cell(1,.5,1000,1).assemblage(.5),lambda:m.Cell(1,.01,1000,1).solve(-1e10),lambda:m.Cell(-1,0,1,1).solve(0)):
 try:f();raise AssertionError('guard accepted')
 except ValueError:checks+=1
D=json.load(open('results.json'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for f,h in D['inputs'].items():ck(sha(P/f)==h)
for site,v in D['sites'].items():
 p=Path(site+'-reference.npz');ck(sha(p)==v['checkpoint_SHA']);src=v['source'];A=np.load(p)['area']
 if site!='synthetic':ck(sha(P/'Q-52'/f'{site}-reference.npz')==v['source_input_SHA'])
 with np.load(p) as a:
  for k,c in v['cases'].items():
   f={n:a[k+'_'+n]for n in c['field_sha']};C=np.array(c['capacity']);W=f['W'];S=f['S'];t=f['t'];E=f['E'];end=c['rows'][-1]
   for name,h in c['field_sha'].items():ck(hashlib.sha256(f[name].astype('<f8').tobytes()).hexdigest()==h)
   for idx in np.ndindex(W.shape):
    p=m.salt.Phases(*(f[x][idx]for x in ('liquid_water','dissolved_salt','ice','hh_salt','hh_water','halite')));b=m.Cell(W[idx],S[idx],C[idx],A[idx],Hs=c['Hs']);eq('archive W component',W[idx],p.totals()[0],1e-10);eq('archive S component',S[idx],p.totals()[1],1e-10);eq('archive exact energy',E[idx],b.energy(t[idx],p),1e-6);eq('archive raw energy',E[idx],independent(b,t[idx],p),.02)
   eq('global W',float(W.sum())+end['source']['water_kg'],c['initial']['W'],1e-9);eq('global S',float(S.sum()),c['initial']['S'],1e-10)
   mech=m.g*(src['bed_m']*end['source']['water_kg']+float(np.sum(a['z']*(W+S))))+end['source']['hydro_J'];final=float(E.sum())+end['source']['thermal_J']+mech+end['Dsrc']+end['Dface']+end['bank'];eq('independent total energy',final,c['initial']['E'],2e-6)
   for row in c['rows']:
    eq('native face work',row['Dface'],row['Dnative'],1e-8);eq('bank',row['bank']+row['delivered'],v['bank'],1e-6);ck(min(row['phases'].values())>=0.)
   for n,e in c['max_error'].items():eq(n,e,0.,1e-8 if n in ('W_error','S_error') else 2e-6)
   if k.startswith('pure'):
    ck(c['Q80_reference_liquid_L1_kg']==0.);ck(c['Q80_reference_ice_L1_kg']==0.)
   if k=='salted_below_eutectic':ck(end['phases']['hh_salt']>0 and end['phases']['liquid_water']==0 and end['gross_S']==0)
   if k=='salted_cut':ck(end['source_debit']==0.)
  ck(v['cases']['pure_cold']['outside_source_W']==0.);ck(v['cases']['salted_cold']['outside_source_S']>0.)
  if site=='synthetic':ck(v['cases']['salted_thaw']['rows'][-1]['gross_S']>0.);ck(v['cases']['salted_thaw']['rows'][0]['phases']['hh_salt']>0.)
Path('verification.json').write_text(json.dumps(dict(checks=checks,worst=worst),indent=2,sort_keys=True)+'\n');print(checks,worst)
