"""Independent Q63 phase/dry complementarity, gas reference, finite material/energy audit."""
import model as m,json,hashlib,math
from pathlib import Path
import numpy as np
n=0;worst={}
def check(a,k):
 global n
 n+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 err=abs(x-y);worst[k]=max(worst.get(k,0.),err);check(err<=t,(k,x,y,t))
d=json.loads(Path('results.json').read_text())
for rel,h in d['inputs'].items():check(hashlib.sha256((m.P/rel).read_bytes()).hexdigest()==h,'input hash')
# Table10 unused as fit; compare published rounded phi at source nodes.
tables={.2:[.921,.922,.923,.924,.924,.924],.3:[.916,.918,.919,.920,.921,.922],1:[.917,.923,.928,.933,.937,.940],3:[.999,1.011,1.022,1.031,1.039,1.047],6:[1.258,1.261,1.263,1.265,1.267,1.268]}
for mol,values in tables.items():
 for t,y in zip([0.,5.,10.,15.,20.,25.],values):
  if t: eq(m.phi(t,mol),y,.00055,'source table rounded phi')
# Direct Q44 actual primitive overlap and independent algebra, arbitrary wet/dry cases.
for t in (1.,5.,10.):
 for w in (0.,.001,.01,.04):
  b=m.Box(.005,10000.,.05,.004,.03,0.,20000.);a=b.phase(t,w)
  old=m.old.Box(b.V,b.cap,b.W,b.S,0.,b.I,Hs=b.Hs).phase(t,w)
  eq(a['Vg'],old['Vg'],1e-14,'actual Q44 volume')
  eq(a['pv'],old['pv'],1e-10,'actual Q44 Pv')
  eq(a['E']+b.Hs*(a['ss']-old['ss']),old['E'],1e-8,'actual Q44 energy overlap')
# 10°C overlap join: compare actual archived Q44 primitive to extended
# branch at numerical epsilon, across dry/partial/fully dissolved salt.
for w in (0.,.001,.01,.04):
 b=m.Box(.005,10000.,.05,.004,.03,0.,20000.)
 a=b.phase(10.,w);c=b.phase(10.+1e-8,w)
 eq(a['Vg'],c['Vg'],1e-14,'10C join void')
 eq(a['sd'],c['sd'],1e-10,'10C join salt')
 eq(a['pv']/(m.T0+10.),c['pv']/(m.T0+10.+1e-8),1e-9,'10C join vapor pressure slope')
 eq(a['E'],c['E'],.0003,'10C join energy')
 try:m.step([b],[m.PathEdge(0,1)],1.);ok=False
 except ValueError:ok=True
 check(ok,'invalid endpoint guard')
# All archives independent primitive energy, pressure, saturation and mass.
def state(fr):
 b,a=fr['box'],fr['state'];t=a['t'];w=a['w'];vv=b['W']-w
 Vg=b['V']-w/1000-b['S']/2160
 E=(b['cap']+4180*w+850*b['S']+m.CV*b['I']+1410*vv)*t+m.UV0*vv-b['Hs']*a['ss']
 eq(a['Vg'],Vg,1e-14,'void')
 eq(a['v'],vv,1e-14,'vapor mass')
 eq(a['sd']+a['ss'],b['S'],1e-14,'salt')
 eq(a['sd'],min(b['S'],w*m.MS*m.msat(t)),1e-14,'solid partition')
 eq(a['pv'],vv*m.RV*(t+273.15)/Vg,1e-8,'vapor pressure')
 eq(a['pi'],b['I']*m.R*(t+273.15)/Vg,1e-8,'inert pressure')
 eq(a['E'],E,1e-7,'raw energy')
 eq(b['E'],E,1e-6,'energy inverse')
 if w>0:eq(a['pv'],a['peq'],1e-6,'wet saturation')
 else:check(a['pv']<=a['peq'] and a['sd']==0,'dry complementarity')
 check(min(w,a['v'],a['ss'],a['sd'],b['I'])>=0,'nonnegative stocks')
 return [b['W'],b['S'],b['I'],b['E']]
def total(f):return [math.fsum(x) for x in zip(*(state(r) for r in f))]
for k,o in d['cases'].items():
 i=total(o['initial'])
 for fr in [o['final'],*(h['frame'] for h in o['history'])]:
  for a,b,t,k2 in zip(i,total(fr),[1e-12,1e-14,1e-14,1e-6],['total W','total S','total I','total E']):eq(a,b,t,k2)
 for h in o['history']:
  for r in h['flows']:
   expected=r['H_adv']+r['H_diff']-m.CV*m.T0*(r['adv_i']-r['diff_v'])
   eq(r['energy_q44_A_to_B'],expected,1e-9,'Q44 reference conversion')
   if r['status']=='open':check(r['kn']<=.01 and r['Re']<=1000 and r['Mach']<=.1,'Q57 guards')
a=d['cases']
check(a['valles_closed']['final']==a['valles_cut']['final'],'cut exact closed')
check(a['valles_reverse']['final']==list(reversed(a['valles_open']['final'])),'mirror exact')
for k in ('valles','hellas'):
 x=a[k+'_open'];y=a[k+'_closed']
 check(x['initial'][1]['state']['w']==0 and x['final'][1]['state']['w']>0 and x['final'][1]['state']['ss']<x['initial'][1]['state']['ss'],'finite rewet')
 check(y['final'][1]['state']['w']==0 and y['final'][1]['state']['ss']==y['initial'][1]['state']['ss'],'closed dries')
check(a['valles_diff']['final'][1]['state']['w']==0,'diff-only finite result')
check(abs(a['valles_refine']['final'][1]['state']['w']/a['valles_open']['final'][1]['state']['w']-1)<.01,'refinement')
# Test actual Q57 gas-only use with source swapped, independently exact Q44 enthalpy flux.
b1=m.make(.005,10000.,1,.015,13,15000,0.);b2=m.make(.005,10000.,0.,4e-6,12,14000,1000.)
g1=m.gas(b1.state(),b1);g2=m.gas(b2.state(),b2);e=m.PathEdge(0,1)
x,y,r=m.path.transfer(g1,g2,b1.state()['Vg'],b2.state()['Vg'],e,1.)
eq(m.Ug(x)+m.Ug(y),m.Ug(g1)+m.Ug(g2),1e-10,'gas energy reference')
t=g1.T-m.T0;di=r['adv_i'];dv=r['adv_v']
eq(r['H_adv']-m.CV*m.T0*di,di*m.old.q42.q40.hc(t)+dv*m.MW*m.old.q42.q40.hv(t),1e-10,'actual Q40 advective enthalpy')
# Domain and finite gas capacity rejections (no extrapolated cold/boil/unsupported tube).
for fn in [lambda:m.phi(-1,.1),lambda:m.phi(26,.1),lambda:m.phi(10,6.2),lambda:m.Box(.00001,10000.,1.,.04,.01,1.).state(),lambda:m.make(.005,10000.,1,.01,-1.,10000.,0.)]:
 try:fn();ok=False
 except ValueError:ok=True
 check(ok,'domain rejection')
Path('verification.json').write_text(json.dumps(dict(checks=n,worst_absolute=worst),indent=2,sort_keys=True)+'\n');print(n,worst)
