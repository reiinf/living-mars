"""Independent archived energy/inventory, analytical binary diffusion, dry gas and Q50 checks."""
import math,json
from pathlib import Path
import model as m
q=m.q;v=m.v;R=8.31446261815324;MW=.01801528;CVV=3*R;U0=2.5008e6*MW-R*273.15
checks=0;worst={}
def check(ok,k):
 global checks
 checks+=1
 if not ok:raise AssertionError(k)
def eq(a,b,t,k):
 worst[k]=max(abs(a-b),worst.get(k,0.));check(abs(a-b)<=t,(k,a,b,t))
def U(g):return g['inert']*g['Cvi']*g['T']+g['vapor']*(U0+CVV*(g['T']-273.15))
def packet(fr):
 p,s,g=fr['pore'],fr['phase'],fr['gas']
 void=p['V']-s['liquid_water']/1000-s['dissolved_salt']/2160-s['ice']/917-(s['hh_salt']+s['hh_water'])/p['rho_hh']-s['halite']/2160
 eq(void,s['void'],1e-15,'void')
 eq(s['liquid_water']+s['ice']+s['hh_water'],p['W'],2e-12,'phase W')
 eq(s['dissolved_salt']+s['hh_salt']+s['halite'],p['S'],1e-12,'phase S')
 eq(p['E'],s['E'],1e-7,'phase E')
 eq(fr['P'],(g['inert']+g['vapor'])*R*g['T']/void,1e-8,'gas P')
 eq(fr['Pv'],g['vapor']*R*g['T']/void,1e-9,'gas Pv')
 eq(U(g),fr['U'],1e-8,'gas U')
 check(min(p['W'],p['S'],g['inert'],g['vapor'])>=0,'positive stocks')
 return [p['W']+MW*g['vapor'],p['S'],g['inert'],p['E']+U(g)-p['Pc']*s['liquid_volume']]
def totals(frame):return [math.fsum(x) for x in zip(*(packet(f) for f in frame))]
def same(a,b):
 for x,y,t,k in zip(a,b,[2e-12,2e-12,1e-14,2e-7],['total W','total S','total inert','total energy']):eq(x,y,t,k)
D=json.loads(Path('results.json').read_text())
for name,o in D['network'].items():
 base=totals(o['initial'])
 for fr in [o['final'],*(h['frame'] for h in o['history'])]:same(base,totals(fr))
 for h in o['history']:
  for r in h['info']['gas']:
   check(r['kn']<=.01 and r['Re']<=1000 and r['Mach']<=.1,'flow domain')
   if r['status']=='open':check(r['adv_i']*(r['P_before'][0]-r['P_before'][1])>=0,'pressure-driven sign')
   if r['status']=='disconnected':eq(sum(abs(r[k]) for k in ['adv_i','adv_v','diff_v','H_adv','H_diff']),0,0,'cut flux')
  for r in h['info']['exchange']:
   if 'residual_Pa' in r and r['status']!='dry':eq(r['residual_Pa'],0.,1e-6,'Q50 saturation')
n=D['network']
check(n['closed']['final']==n['cut']['final'],'cut exact Q50')
check(n['reverse']['final']==list(reversed(n['open']['final'])),'full mirror exact')
eq(n['open']['net_liquid_kg'],n['reverse']['net_liquid_kg'],0,'mirror flow')
check(abs(n['refined']['net_liquid_kg']/n['open']['net_liquid_kg']-1)<.01,'dt refinement')
check(n['receiver']['net_liquid_kg']<0<n['receiver-cut']['net_liquid_kg'],'finite receiver changes direction')
# Exact actual original Q50 two-pocket trajectory for a nonzero head and finite thermal/phase state.
nodes=[q.make(1,.04,-2),q.make(.5,.025,-7)];gs=[v.gas(a,p,0) for a,p in zip(nodes,[10000,9500])]
e=q.Tube(0,1,.0004,.1,.004,K=2.)
x,y,r=m.step(nodes,[e],gs,[],15.,[True,True]);a,b,z=v.step(nodes,[e],gs,15.,[True,True])
check(x==a and y==b and r['hydraulic']==z['hydraulic'] and r['exchange']==z['exchange'],'exact Q50 step')
# Pure binary equimolar diffusion at equal P/T: moles constant, mole fraction
# contrast discrete factor (1-dt*K*(1/na+1/nb))^N.
o=D['gas_only']['diff'];a,b=o['initial'];na=a['inert']+a['vapor'];nb=b['inert']+b['vapor'];T=a['T'];P=10000.
coef=math.pi*(.00025)**2/.1*1.654e-5*(T/273.15)**1.5*101300/(R*T)
dy=(a['vapor']/na-b['vapor']/nb)*(1-o['dt']*coef*(1/na+1/nb))**o['steps']
aa,bb=o['final']
eq(aa['T'],T,1e-10,'isothermal diffusion')
eq(bb['T'],T,1e-10,'isothermal diffusion')
eq(aa['inert']+aa['vapor'],na,1e-14,'equimolar')
eq(bb['inert']+bb['vapor'],nb,1e-14,'equimolar')
eq(aa['vapor']/na-bb['vapor']/nb,dy,1e-13,'analytic discrete diffusion')
eq(aa['vapor']+bb['vapor'],a['vapor']+b['vapor'],1e-14,'diff vapor conservation')
# Dry pressure flow: independently reconstruct 120 steps from recorded advection enthalpy,
# exact two rigid-tank energy pressure relation and pressure p^2 law.
o=D['gas_only']['pressure'];a,b=o['initial'];g0,g1=dict(a),dict(b);Va,Vb=o['V'];dt=o['dt']
for r in o['flows']:
 Pa=g0['inert']*R*g0['T']/Va;Pb=g1['inert']*R*g1['T']/Vb;T=.5*(g0['T']+g1['T'])
 flux=math.pi*.00025**4*(Pa**2-Pb**2)/(16*1.4e-5*.1*R*T)*dt
 eq(r['adv_i'],flux,1e-13,'Poiseuille molar')
 donor=g0 if flux>=0 else g1;H=flux*(donor['Cvi']+R)*donor['T']
 eq(H,r['H_adv'],1e-9,'flow enthalpy')
 u0=U(g0)-H;u1=U(g1)+H;g0['inert']-=flux;g1['inert']+=flux
 g0['T']=u0/(g0['Cvi']*g0['inert']);g1['T']=u1/(g1['Cvi']*g1['inert'])
for a,b in zip([g0,g1],o['final']):
 eq(a['T'],b['T'],1e-10,'rigid flow T')
 eq(a['inert'],b['inert'],1e-14,'rigid flow n')
eq(sum(U(g) for g in o['initial']),sum(U(g) for g in o['final']),1e-10,'rigid flow U')
# Reverse-direction single pair (not just reversed array with same directed edge).
a=v.Mix(.02,.001,268.);b=v.Mix(.019,.0002,268.);e=m.Path(0,1)
x,y,r=m.transfer(a,b,.005,.005,e,2.);c,d,s=m.transfer(b,a,.005,.005,e,2.)
check(x==d and y==c,'swapped pair')
for k in ('adv_i','adv_v','diff_v','H_adv','H_diff'):eq(r[k],-s[k],1e-12,'swapped signed exchange')
# Invalid flow guard and unchanged Q50 high-m/Pc branch.
for a,b,V,e,dt in [(v.Mix(.001,0,260),v.Mix(.001,0,260),.004,m.Path(0,1),2.),(v.Mix(.02,0,260),v.Mix(.005,0,260),.004,m.Path(0,1),2.),(v.Mix(.02,0,260),v.Mix(.019,0,260),.004,m.Path(0,1),100000.)]:
 try:m.transfer(a,b,V,V,e,dt);ok=False
 except ValueError:ok=True
 check(ok,'unsupported flow rejected')
for n in (q.make(1,.22,-10),q.make(1,.04,-2,Pc=1.),q.make(1,.04,-12)):
 try:m.step([n],[],[v.gas(n,10000.,0.)],[],1.,[True]);ok=False
 except ValueError:ok=True
 check(ok,'Q50 guard retained')
out=dict(checks=checks,worst_absolute=worst)
Path('verification.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');print(out)
