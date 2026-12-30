"""Independent archived spatial/physical ledger and orbital quadrature, no model.run."""
import json,math,hashlib,importlib.util,sys
from pathlib import Path
import numpy as np
P=Path(__file__).parent
def load(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
th=load('q56verify_thermo',P.parent/'Q-45/thermo/thermo.py')
pw=json.loads((P.parent/'Q-48/planet-water/snapshot.json').read_text());RD=8.31446261815324/(pw['atmosphere']['diagnostics']['meanMolarMass']/1000);RV=461.5;par=th.Parameters(R=RD,cp=735.,Tmax=310.)
R=json.loads((P/'results.json').read_text());forcing=json.loads((P/'forcing.json').read_text());worst={};count=0
def check(name,err,tol):
 global count
 count+=1;err=float(err);worst[name]=max(err,worst.get(name,0.));assert err<=tol,(name,err,tol)
def rel(x,y):return abs(x-y)/max(abs(y),1.)
for f,h in R['inputs'].items():check('input hash',int(hashlib.sha256((P.parent/f).read_bytes()).hexdigest()!=h),0)
for c in R['cases']:
 with np.load(P.parent/f"Q-53/mesh-{c['n']}.npz") as src:
  a=src['meshArea'];z=src['xyz'][:,2];support=src['validSupportFraction'];W0=src['coefficientPerExactCellArea']*c['rho']*c['depth']*c['frac']
  M=float(np.sum(a*W0,dtype=np.longdouble));check('stock',rel(c['stockKg'],M),1e-14)
  check('native known support',rel(c['knownAreaM2'],float(src['sampledArea']@support)),1e-14)
  for p in c['history']:
   check('history total water',rel(p['vaporKg']+p['iceKg']+p['liquidKg'],M),1e-13)
   check('history nonnegative',max(0.,-min(p['vaporKg'],p['iceKg'],p['liquidKg'],p['unknownSupportWaterKg'])),0)
  if c['mix']==0:check('disabled transport',max(abs(c['peakRedistributedKg']),abs(c['grossMovedVaporKg'])),0)
  if c['frac']==0:check('zero stock',max(abs(c['stockKg']),abs(c['peakVaporKg']),abs(c['peakLiquidKg'])),0)
  if c['spatialFinal'] is None:continue
  t={k:np.asarray(v) for k,v in c['spatialFinal'].items()};T,V,I,L=(t[k] for k in ('T','V','I','L'))
  D=c['D'];E=735*D*T+V*th.phase_enthalpy(T,'vapour',par)+I*th.phase_enthalpy(np.minimum(T,th.TM),'ice',par)+L*th.phase_enthalpy(np.maximum(T,th.TM),'liquid',par)
  check('exact phase E J/m2',np.max(abs(E-t['E'])),.1)
  check('local water closure kg/m2',np.max(abs(I+L+V-t['W'])),1e-12)
  check('W0 match kg/m2',np.max(abs(W0-t['W0'])),1e-14)
  check('support match',np.max(abs(support-t['support'])),0)
  check('spatial total water',rel(a@t['W'],M),1e-13)
  check('finite total energy',rel(a@(t['E']+t['Eg']),c['initialEnergyJ']+c['energyInputJ']),1e-13)
  check('unknown support mass',rel(a[support==0]@t['W'][support==0],c['final']['unknownSupportWaterKg']),1e-13)
  check('actual moved net',rel(.5*a@abs(t['W']-W0),c['final']['redistributedKg']),1e-13)
  Vp=3.71*(D+V)*RV*V/(RD*D+RV*V)
  es=np.where(T<=th.TM,th.psat(np.minimum(T,th.TM),'ice'),th.psat(np.maximum(T,th.TM),'liquid'))
  check('upper saturation Pa',max(0.,np.max(Vp-es)),.01)
  check('condensed equality Pa',np.max(abs(Vp[I+L>1e-9]-es[I+L>1e-9])) if np.any(I+L>1e-9) else 0.,.01)
  # Independent daily hour-angle midpoint numerical integration of TOA on this actual mesh.
  # 2048 hours quadrature for 15 fixed dates, compare analytic expression used in model;
  # no coupling or solar forcing calibration.
  h=(np.arange(2048)+.5)*2*np.pi/2048-np.pi
  for d in np.linspace(0,c['days']-1,15).astype(int):
   g=forcing['rows'][d];x=z*math.sin(g['decl']);y=np.sqrt(1-z*z)*math.cos(g['decl']);q=np.maximum(0.,x[:,None]+y[:,None]*np.cos(h)).mean(axis=1)*g['S']
   h0=np.arccos(np.clip(-x/y,-1,1));analytic=g['S']/np.pi*(h0*x+y*np.sin(h0))
   check('TOA numerical quadrature W/m2',np.max(abs(q-analytic)),.001)
pc=R['plateauControl'];check('finite warm plateau',abs(pc['ice']-pc['liquid']),1e-8);check('warm plateau total kg/m2',abs(pc['ice']+pc['liquid']+pc['vapor']-pc['W']),1e-9)
print(json.dumps(dict(assertions=count,maxErrors=worst),indent=2))
