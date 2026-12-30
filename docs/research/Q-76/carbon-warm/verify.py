"""Independent Q76 molecular carbon/water/energy audit and exact original pathway overlap."""
import math,json,hashlib,subprocess
from pathlib import Path
import model as m
q=m.q;b=m.b
n=0;worst={}
def check(a,k):
 global n
 n+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 err=abs(x-y);worst[k]=max(worst.get(k,0.),err);check(err<=t,(k,x,y,t))
d=json.loads(Path('results.json').read_text())
for rel,h in d['inputs'].items():check(hashlib.sha256((m.P/rel).read_bytes()).hexdigest()==h,'input hash')
# Actual Q24 JavaScript coefficients/implementation cross-check, not refit.
qs=[(t,x) for t in (0,10,12.5,15,20,25,50) for x in (0,.05,.2,.26,.5,1.3,3)]
uri=(m.P/'Q-24/solver/empirical.mjs').as_uri()
out=json.loads(subprocess.check_output(['node','--input-type=module','-e',f'import {{warmK0}} from {json.dumps(uri)}; console.log(JSON.stringify({json.dumps(qs)}.map(([t,m])=>warmK0(t,m)/101325)))'],text=True))
for (t,c),K in zip(qs,out):eq(m.henry(t+273.15,c),K,2e-20,'actual Q24 Henry')
def frame(f,eq_enabled):
 a=f['box'];s=f['state'];t=s['t'];W=a['W'];S=a['S'];I=a['I'];D=a['D'];G=f['gas_C'];w=s['w'];v=W-w
 vg=a['V']-w/1000-S/2160
 # independent exact energy and partial pressure, total dry gas I includes G.
 E=(a['cap']+4180*w+850*S+b.CV*I+1410*v)*t+b.UV0*v-a['Hs']*s['ss']+D*(b.CV*t+a['Hsol'])
 pC=G*b.R*(273.15+t)/vg;pi=(I-G)*b.R*(273.15+t)/vg
 eq(s['pv'],v*b.RV*(273.15+t)/vg,1e-8,'vapor pressure')
 eq(s['pi'],pC+pi,1e-8,'dry pressure no double count')
 eq(f['pC'],pC,1e-8,'molecular partial')
 eq(s['p'],pC+pi+s['pv'],1e-8,'total pressure')
 eq(a['E'],E,1e-6,'energy inverse')
 eq(s['sd']+s['ss'],S,1e-14,'salt')
 eq(s['v'],v,1e-14,'vapor stock')
 eq(f['aq_mol'],D,0,'aqueous label')
 check(w>0 and 0<=s['m']<=3 and D/w<=.02 and 0<=G<=I,'warm molecular domain')
 eq(s['pv'],s['peq'],1e-6,'H2O equilibrium')
 if eq_enabled: eq(D,m.henry(t+273.15,s['m'])*pC*w,1e-12,'molecular Henry equilibrium')
 return W,S,D+G,I-G,a['E']
def tot(f,ee):return [math.fsum(x) for x in zip(*(frame(z,ee) for z in f))]
C=d['cases']
for k,o in C.items():
 initial=tot(o['initial_raw'],False)
 for fr,ee in [(o['initial'],o['initial_equilibrium'] and (o['enable'] or o['frozen_pool'])),(o['final'],o['enable']),*[(r['frame'],o['enable']) for r in o['history']]]:
  cur=tot(fr,ee)
  for a,b0,t,k2 in zip(initial,cur,[1e-12,1e-14,1e-13,1e-13,1e-6],['total W','total S','total C','background inert','total E']):eq(a,b0,t,k2)
  # No carbon is secretly hidden in retained solids/hydrate nor counted in both phases.
  check(all(f['state']['ss']==0 for f in fr),'dilute all-dissolved salt only')
 src=1 if o['reverse'] else 0
 Ninit=o['initial'][src]['gas_C']+o['initial'][src]['aq_mol'];Nend=o['final'][src]['gas_C']+o['final'][src]['aq_mol']
 eq(Ninit-Nend,o['gas_flux']['carbon_adv_mol']+o['gas_flux']['carbon_counter_mol']+o['liquid_flux']['aq_C_mol'],1e-12,'source C transport ledger')
 for rec in o['history']:
  for r in rec['info']['gas']:
   check(abs(r['carbon_adv_mol'])<=abs(r['adv_i'])+1e-15 and abs(r['carbon_counter_mol'])<=abs(r['diff_v'])+1e-15,'carrier finite labels')
   check(r['carbon_adv_mol']*r['adv_i']>=0 and r['carbon_counter_mol']*r['diff_v']<=0,'carrier directions')
  for r in rec['info']['liquid']:
   eq(r['total_E_A_to_B'],r['E_A_to_B']+r['aq_H_J'],1e-12,'aqueous enthalpy single debit')
   check(r['water_kg']*r['aq_C_mol']>=0,'aqueous signed transport')
  for r in rec['info']['equilibria']:
   if r['residual_mol'] is not None:eq(r['residual_mol'],0.,1e-12,'partition root')
check(C['cut']['initial']==C['cut']['final'],'cut exact stable equilibrium')
check(C['coupled']['final']==list(reversed(C['reverse']['final'])),'mirror exact')
check(C['liq_only']['gas_flux']['carbon_adv_mol']==0 and C['gas_only']['liquid_flux']['aq_C_mol']==0,'path cuts')
check(C['coupled']['liquid_flux']['water_kg']<0<C['no_dissolution']['liquid_flux']['water_kg'],'direction feedback')
for a,b0 in zip(C['zero_C']['final'],C['no_dissolution']['final']):
 check(a['box']==b0['box'] and a['state']==b0['state'],'inert label no feedback without dissolution')
check(C['frozen_pool']['initial']==C['coupled']['initial'],'matched initial dissolved pool')
# held-out actual Q68 nonzero gas/liquid zero-carbon trajectory: exactly compare box raw fields.
a,ga=m.make(.005,10000.,.7,.010,15.,15000.,0.,0.);c,gc=m.make(.005,10000.,.4,.006,14.,14500.,0.,0.)
ge=[b.PathEdge(0,1)];le=[q.Liquid(0,1)]
plain=[b.Box(**{k:v for k,v in vars(x).items() if k not in ('D','Hsol')}) for x in (a,c)]
orig,r=q.step(plain,ge,le,15.);ns,G,rr=m.step([a,c],[ga,gc],ge,le,15.)
for x,y in zip(orig,ns):check(vars(x)=={k:v for k,v in vars(y).items() if k not in ('D','Hsol')},'actual Q68 zero-carbon box')
check(G==[0.,0.],'no carbon stock')
# matched finite gas/aq equilibrium inverse from two distinct initial partitions at fixed E/N.
a,G=m.make(.005,10000.,1,.015,13.,15000.,0.,.89)
x,g,r=m.equilibrium(a,G);a2=m.replace(a,D=.001,I=a.I-.001);x2,g2,r2=m.equilibrium(a2,G-.001)
eq(x.D,x2.D,1e-13,'history-independent finite eq');eq(g,g2,1e-13,'history-independent Cgas')
eq(x.E,a.E,0,'solution internal E held')
# Source bounds explicit, dry/high molality and trace rejection.
for a,g in [m.make(.005,10000.,0.,0.,13.,15000.,0.,.8),m.make(.005,10000.,.5,.2,13.,15000.,0.,.8),(m.replace(x,D=.05),g)]:
 try:m.check_label(a,g);ok=False
 except ValueError:ok=True
 check(ok,'unsupported carbon branch')
if 'fine' in C:
 a=abs(C['coupled']['liquid_flux']['water_kg']);b0=abs(C['refined']['liquid_flux']['water_kg']);c=abs(C['fine']['liquid_flux']['water_kg'])
 check(abs(c-b0)<abs(b0-a),'dt refinement')
Path('verification.json').write_text(json.dumps(dict(checks=n,worst_absolute=worst),indent=2,sort_keys=True)+'\n');print(n,worst)
