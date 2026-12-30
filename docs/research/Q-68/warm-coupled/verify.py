"""Independent Q68 finite ledgers, actual Q42 mechanical/flux overlap and guard tests."""
import json,math,hashlib
from pathlib import Path
import model as m
b=m.b;h=m.h
n=0;worst={}
def check(a,k):
 global n
 n+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 err=abs(x-y);worst[k]=max(worst.get(k,0.),err);check(err<=t,(k,x,y,t))
d=json.loads(Path('results.json').read_text())
for rel,x in d['inputs'].items():check(hashlib.sha256((m.P/rel).read_bytes()).hexdigest()==x,'input hash')
def state(f):
 a,s=f['box'],f['state'];t=s['t'];W=a['W'];S=a['S'];I=a['I'];w=s['w'];v=W-w
 vg=a['V']-w/1000-S/2160
 E=(a['cap']+4180*w+850*S+b.CV*I+1410*v)*t+b.UV0*v-a['Hs']*s['ss']
 eq(v,s['v'],1e-14,'vapor mass');eq(s['sd']+s['ss'],S,1e-14,'salt')
 eq(s['pv'],v*b.RV*(t+273.15)/vg,1e-8,'vapor partial')
 eq(s['pi'],I*b.R*(t+273.15)/vg,1e-8,'inert partial')
 eq(vg,s['Vg'],1e-14,'void')
 eq(s['E'],E,1e-7,'raw energy');eq(a['E'],E,1e-6,'energy inverse')
 if w>0:eq(s['pv'],s['peq'],1e-6,'wet eq')
 else:check(s['pv']<=s['peq'] and s['ss']==S,'dry guard')
 check(min(s['w'],s['v'],s['sd'],s['ss'],I)>=0,'finite stocks')
 return W,S,I,a['E']
def tot(fr):return [math.fsum(x) for x in zip(*(state(f) for f in fr))]
C=d['cases']
for k,o in C.items():
 initial=tot(o['initial'])
 for fr in [o['final'],*(r['frame'] for r in o['history'])]:
  for x,y,t,k2 in zip(initial,tot(fr),[1e-12,1e-14,1e-14,1e-6],['total W','total S','total I','total E']):eq(x,y,t,k2)
 for rec in o['history']:
  for r in rec['info']['liquid']:
   if r['status']=='flow':
    sign=1 if r['water_kg']>0 else -1
    eq(r['dissipation_J'],-(r['source_gas_work_J']+r['receiver_gas_work_J']),1e-9,'work diss')
    eq(r['E_A_to_B'],r['advective_energy_J']-sign*(r['source_gas_work_J']+r['dissipation_J']*.5),1e-9,'paired transfer')
    check(r['dissipation_J']>=0 and r['Re']<=2000 and r['entry']<=1,'liquid support')
    check(r['water_kg']*r['dp']>0,'pressure sign')
   else:check(r['water_kg']==r['salt_kg']==r['E_A_to_B']==0,'blocked no transfer')
  for r in rec['info']['gas']:
   eq(r['energy_q44_A_to_B'],r['H_adv']+r['H_diff']-b.CV*b.T0*(r['adv_i']-r['diff_v']),1e-8,'gas common gauge')
   check(r['kn']<=.01 and r['Re']<=1000 and r['Mach']<=.1,'gas support')
check(C['dry_g1l1']['final']==list(reversed(C['dry_reverse']['final'])),'mirror exact')
check(C['dry_g0l1']['final']==C['dry_g0l0']['final'],'unprimed exact no path')
check(C['dry_solid_neck']['final']==C['dry_g1l0']['final'],'solid path blocked exact')
check(C['dry_wet_threshold']['final']==C['dry_g1l0']['final'],'wet threshold blocked exact')
check(C['dry_g1l1']['final'][1]['state']['ss']==0 and C['dry_g1l0']['final'][1]['state']['ss']>0,'gas+liquid dissolves residue')
check(C['dry_g1l1']['liquid_flux']['water_kg']>0 and C['dry_g1l0']['liquid_flux']['water_kg']==0,'coupled gate')
check(C['wet_g0l1']['liquid_flux']['water_kg']>C['wet_g1l1']['liquid_flux']['water_kg']>0,'gas relaxes pressure head')
for mark in ('dry','wet'):
 a0=C[mark+'_g1l1']['liquid_flux']['water_kg'];a1=C[mark+'_refined']['liquid_flux']['water_kg'];a2=C[mark+'_fine']['liquid_flux']['water_kg'];a3=C[mark+'_finest']['liquid_flux']['water_kg']
 check(abs(a3-a2)<abs(a2-a1)<abs(a1-a0),'successive dt differences decrease')
# Actual Q42 positive head proposal gauge overlap in uncapped all-liquid low-m.
src=b.make(.005,10000.,1,.015,13,15000,0.);dst=b.make(.005,10000.,.02,.0003,12,14000,1000.)
A,B,r=m.liquid_pair(src,dst,m.Liquid(0,1),15.)
s=[src.state(),dst.state()]
nodes=[h.make(st['w'],st['sd'],0.,st['t'],bb.V,bb.cap,freeze=False) for st,bb in zip(s,(src,dst))]
tube=h.Tube(0,1,.00016,.1,r['mu']);x=h.liquid_proposals(nodes,[tube],[f['p'] for f in s],[0.,0.],15.,freeze=False)[0]
for k1,k2 in [('water_kg','water_kg'),('salt_kg','salt_kg'),('volume_m3','volume_m3'),('advective_energy_J','energy_J')]:eq(r[k1],x[k2],1e-10,'actual Q42 proposal')
for g,st,sign,key in [(b.gas(s[0],src),s[0],1,'source_gas_work_J'),(b.gas(s[1],dst),s[1],-1,'receiver_gas_work_J')]:
 old=h.Gas(g.n,g.T,g.Cv);new=old.update(st['Vg'],st['Vg']+sign*x['volume_m3'])
 eq(r[key],new.U()-old.U(),1e-10,'actual Q42 gas work')
# Opposite orientation same donor, exact state. Equal head true symmetry.
aa,bb,rr=m.liquid_pair(dst,src,m.Liquid(0,1),15.);check(aa==B and bb==A,'liquid mirror exact')
eq(rr['water_kg'],-r['water_kg'],0,'signed mirror')
aa,bb,rr=m.liquid_pair(src,src,m.Liquid(0,1),15.);check(aa==src and bb==src and rr['status']=='equal head','exact equal head')
# High m donor viscosity rejected, not a predicted zero.
bad=b.make(.005,10000.,.01,.003,13,16000,0.)
try:m.liquid_pair(bad,dst,m.Liquid(0,1),15.);ok=False
except ValueError:ok=True
check(ok,'unsupported concentrated donor guard')
# No liquid path: actual Q63 step exactly unchanged.
y,r=b.step([src,dst],[b.PathEdge(0,1)],15);z,rr=m.step([src,dst],[b.PathEdge(0,1)],[],15)
check(y==z and r==rr['gas'],'actual Q63 no-liquid identity')
Path('verification.json').write_text(json.dumps(dict(checks=n,worst_absolute=worst),indent=2,sort_keys=True)+'\n');print(n,worst)
