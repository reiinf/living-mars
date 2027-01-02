#!/usr/bin/env python3
"""Independent Q334 unit/analytic checks: cold-path image/Fourier, sensible stock, mass-port gauge.
No calibration, integration of IX or real geometry inference. Stdlib only.
"""
import math,sys,json,hashlib,argparse
from pathlib import Path
Q=Path(__file__).resolve().parent
cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('--q331',type=Path,default=Q.parent/'Q-331');args=cli.parse_args()
sys.path.insert(0,str(Q));import bounds as B
assert hashlib.sha256((Q/'PROTOCOL.md').read_bytes()).hexdigest()=='c5bd016dc8e1b4d9ac18dd891a4592f5c4c5bf0305a60b308e69aa3973b04c94'
q331=args.q331
for f,h in ((Q/'SOURCE-NOTE.md','a5ad65999df2348d871fa977c422bd661fdf6df8366c14cd41fa447fb1b120be'),(q331/'results.json','e39839ea42048f935f2c74a04063d9f61e0969cd1b2a8fdb0f627474c63e749a'),(q331/'sources/SOURCES.json','50ee9603a703c4c67452e6b11151f8d1155812531909ff53dbb193d74f9a3202')):
 assert hashlib.sha256(f.read_bytes()).hexdigest()==h
print('bounds.py SHA',hashlib.sha256((Q/'bounds.py').read_bytes()).hexdigest())
p=json.loads((q331/'results.json').read_text())
m0={r['openingAge']:r for r in p['historicalWholeStepProjections']}
Eeq=p['reservoirProjection']['conditionalSumOfVaryingEndMassAtmosphereOnly_J_m2']
F0=m0[0]['fixedMassProjection']['heatSupply']['cp_W_m2']
F233=m0[233]['fixedMassProjection']['heatSupply']['cp_W_m2']
def close(x,y,a=1e-10,r=1e-10):assert math.isclose(x,y,abs_tol=a,rel_tol=r),(x,y)
def throws(f):
 try:f()
 except (ValueError,TypeError):return
 raise AssertionError('expected fail-closed')
def log_bound(Fo):
 # Independent base-10 image upper; sum geometric ratio ≤ exp(-2/Fo).
 return math.log10(4*math.sqrt(Fo/math.pi))-.25/Fo/math.log(10)-math.log10(-math.expm1(-2/Fo))
def exact(Fo):
 if Fo<=.2:
  vals=[]
  for j in range(-15,15):
   a=abs(j+.5);u=a/math.sqrt(Fo)
   vals.append(2*math.sqrt(Fo/math.pi)*math.exp(-u*u)-2*a*math.erfc(u))
  return math.fsum(vals)
 return Fo-1/6-(2/math.pi**2)*math.fsum((-1)**n*math.exp(-n*n*math.pi**2*Fo)/(n*n) for n in range(1,151))
# Independent formula agrees with candidate analytical region and proves strict positive image ceiling for small Fo.
last=0.
for Fo in [.001,.005,.01,.015,.02,.024,.025,.03,.05,.1,.25,.5,1,3,10,100]:
 x=exact(Fo);l,method=B.path_factor(Fo)
 assert x>=last and x<=Fo
 if Fo<.025:
  close(l/math.log(10),min(log_bound(Fo),math.log10(Fo)))
  assert l>=math.log(x) if x>0 else True
 else:close(math.exp(l),x,a=1e-12,r=1e-9)
 last=x
# Two scenario screen bounds independently constructed without using any geometry result as input.
times=[3600,86400,30*86400,233*86400];Cmin=2500*800;Cmax=3100*1100;kmax=2.8
print('Eq history J/m²',Eeq,'day0 and day233 W/m²',F0,F233,'average history equivalent',Eeq/(233*86400))
for nm,f,H,L in [('localized',.001,1000,10),('distributed',.1,10,.1)]:
 g=B.Geometry(f,H,L);lower=B.Material(2500,800,1.7);upper=B.Material(3100,1100,2.8)
 stock=f*H*Cmax*50;steady=f*kmax*50/L
 for t in times:
  Fo=kmax*t/(Cmin*L*L);logEscale=math.log10(f*Cmin*L*50);actual=exact(Fo)
  logPath=logEscale+(min(log_bound(Fo),math.log10(Fo)) if Fo<.025 else math.log10(actual))
  logJoint=min(math.log10(stock),logPath)
  z=B.rectangle_upper(g,lower,upper,t)
  close(z['max_possible_stock_J_m2'],stock);close(z['max_steady_average_W_m2'],steady)
  close(z['Fo_at_fast_path_corner'],Fo);close(z['log10_path_upper_J_m2'],logPath);close(z['log10_joint_upper_J_m2'],logJoint)
  print(nm,'day',t/86400,'Fo',Fo,'stock MJ',stock/1e6,'steady',steady,'log10 path bound J/m²',logPath,'combined MJ/m²',10**logJoint/1e6 if logJoint>-300 else 'underflow retained as log')
 print(nm,'steady to demand0 ratio',steady/F0,'steady to demand233 ratio',steady/F233,'stock / history equivalent',stock/Eeq)
 print(nm,'necessary fH optimistic metres',Eeq/(Cmax*50),'necessary f/L optimistic opening0/233 m^-1',F0/(kmax*50),F233/(kmax*50))
# Independently integrate piecewise linear JANAF and use signed net mass ports and arbitrary gauge.
source=json.loads((q331/'sources/SOURCES.json').read_text())['gas_thermochemistry']['entries']
labels=dict(co2='CO2',n2='N2',ar='Ar',o2='O2',co='CO')
knots={k:[(t,source[v][s]/(source[v]['molar_mass_g_mol']/1000))for t,s in ((200,'cp_200'),(250,'cp_250'),(298.15,'cp_29815'),(300,'cp_300')) if s in source[v]]for k,v in labels.items()}
def cp(k,T):
 y=knots[k]
 for (a,x),(b,z) in zip(y,y[1:]):
  if a<=T<=b:return x+(T-a)*(z-x)/(b-a)
 raise ValueError(T)
def ih(k,t0,t1):
 if t1<t0:return -ih(k,t1,t0)
 ts=[t0]+[t for t,_ in knots[k] if t0<t<t1]+[t1]
 return math.fsum((b-a)*cp(k,(a+b)/2) for a,b in zip(ts,ts[1:]))
dm=m0[233]['perSpeciesAirMassChange_kg_m2'];T0=m0[233]['sourceOpeningTempK']
H200=math.fsum(v*ih(k,200,290 if v>0 else T0)for k,v in dm.items())
H250=math.fsum(v*ih(k,250,290 if v>0 else T0)for k,v in dm.items())
sensible=math.fsum(v*ih(k,T0,290)for k,v in dm.items() if v>0)
gauge=-math.fsum(v*ih(k,200,250)for k,v in dm.items())
close(H250-H200,gauge,a=1e-8)
print('net species mass kg/m²',sum(dm.values()),'opening K',T0,'advected ref200/250 kJ/m²',H200/1000,H250/1000,'warm excess kJ/m²',sensible/1000)
for f in (
 lambda:B.Geometry(0,1,1),lambda:B.Geometry(1.1,1,1),lambda:B.Geometry(.1,0,1),lambda:B.Geometry(.1,1,-1),lambda:B.Geometry(.1,1,1,300,250),
 lambda:B.Material(0,1000,1),lambda:B.Material(2000,float('nan'),1),lambda:B.path_factor(0),lambda:B.screen(B.Geometry(.1,1,1),B.Material(2000,1000,1),-10),
):throws(f)
print('independent QA passed')
