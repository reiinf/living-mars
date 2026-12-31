"""Reproduce Q218 and controlled Q219 inputs; finite tag alternatives only."""
import model as m
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.optimize import brentq
P=m.P;D=m.D;q=m.q
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def main():
 j=json.load(open(D/'Q-218/results.json'));d,w,V,U=[j['stock'][k] for k in ('dry','water','V','U')]
 controls=[];cold=[];contacts=[];sens=[];direct=[]
 for label in ('HD','Zheng'):
  for f in (0.,.5,.89):
   for t in (280.,290.,300.,308.):
    base=q.at_equil(t,d,w,V);z=m.decode([d,w,base['U']],V,f,label)
    # Same finite U as untagged all-gas Q218 control, then equilibration.
    # Initial hypothetical carbon tag all in gas; no carbon is added.
    isotherm=m.warm(t,d,w,V,f,label)
    controls.append(dict(law=label,tag=f,requestedUnlabeledT=t,E=base['U'],base=base,closed=z,isothermal=isotherm,
      deltaP=z['P']-base['P'],deltaT=z['T']-base['T'],deltaS=z['S']-base['S'],
      dissolvedFraction=z['D']/z['N']if z['N'] else None))
   if f:
    for t in (280.,300.,308.):
     base=q.at_equil(t,d,w,V)
     for va,ph in [(32.2e-6,101325.),(36.2e-6,101325.),(34.2e-6,50000.),(34.2e-6,0.)]:
      z=m.decode([d,w,base['U']],V,f,label,va,ph)
      sens.append(dict(law=label,tag=f,T=t,V=V,E=base['U'],Va=va,PH=ph,closed=z))
 # Cold parity on 604 exact cold archive outputs, Q218 new EOS (not
 # old Q182 dilute guard; its earlier exact archive check lives in Q218).
 for a in j['archiveColdParity']:
  path=D/a['file'];ar=np.load(path);mn=float('inf');mx=0.;count=0;worst=0.
  for y in ar['steps_y']:
   base=q.decode(y,V)
   for label in ('HD','Zheng'):
    z=m.decode(y,V,.89,label)
    assert all(z[k]==base[k]for k in ('T','v','i','l','void','pd','pv','P','U','S','F'))
    assert z['D']==0. and z['gasC']==z['N'];count+=1
   mn=min(mn,base['T']);mx=max(mx,base['T'])
  cold.append(dict(file=a['file'],sha=sha(path),states=len(ar['steps_y']),exactLabelChecks=count,Tbounds=[mn,mx]))
 # Q219's actual finite sealed surface operator, with candidate tag closing
 # pore equilibrium; no atmospheric transport or new surface mass.
 q219=m.load('q224_q219','Q-219/model.py')
 for label in ('q214-opening','q208-none-final'):
  for case in ('cold_opening_overlap','both_warm'):
   file=D/'Q-219'/f'seal-{label}-{case}.json';a=json.load(open(file))
   for law,f in [('HD',0.),('HD',.89),('Zheng',.89)]:
    y=np.array(a['openingY']);yv=y.copy();F=a['F'];E=a['openingE'];V0=a['V']
    start=m.decode(y,V0,f,law)
    en,yn,meta=q219.sealed_micro(F,E,y,V0,a['pressure'],a['K'],a['seconds'],a['micro'],
     pore_phase=lambda y,V:m.phase(y,V,f,law)[:7],pore_entropy=lambda y,V:m.decode(y,V,f,law)['S'])
    assert np.array_equal(y,yv)
    z=m.decode(yn,V0,f,law)
    contacts.append(dict(file=str(file.relative_to(D)),sha=sha(file),label=label,case=case,law=law,tag=f,F=F,V=V0,E=E,
      y=y.tolist(),starting=start,ending=z,endingE=en,endingY=yn.tolist(),meta=meta,
      originalEndingQ219=a['endingY'],originalSurfaceEndingQ219=a['endingE'],
      deltaStockU=yn[2]+en-y[2]-E))
 # Exact same-time finite source/pore alternative Q218 bound. No actual
 # new path, no heat added from outside.
 a=np.load(D/'Q-208/mineral.npz');y=a['steps_y'][-1];C=a['cap'];Ts=a['steps_T'][-1];Etotal=float(y[2]+C@Ts)
 for law in ('HD','Zheng'):
  for f in (0.,.5,.89):
   d,w,U=map(float,y);lo,hi=m.LIMITS[law]
   t=brentq(lambda t:m.warm(t,d,w,V,f,law)['U']+C.sum()*t-Etotal,max(280.,lo),hi,xtol=1e-12)
   z=m.warm(t,d,w,V,f,law);s0=m.decode(y,V,f,law)
   direct.append(dict(law=law,tag=f,sourceSHA=sha(D/'Q-208/mineral.npz'),openingY=y.tolist(),V=V,
    cap=C.tolist(),sourceT=Ts.tolist(),totalBefore=Etotal,totalAfter=float(z['U']+C.sum()*t),closing=z,
    heatToPore=z['U']-U,heatFromSource=float(C@(Ts-t)),entropyGain=float(z['S']-s0['S']+C@np.log(t/Ts))))
 sources={x:sha(D/x)for x in ('Q-218/model.py','Q-218/results.json','Q-219/model.py','Q-82/low-pressure-carbon/model.py','Q-82/low-pressure-carbon/zheng-table3.csv','Q-32/dissolution/model.py')}
 ans=dict(scope='Conditional finite closed pore, no actual carbon fraction inferred, no live IX',sources=sources,
  stock=j['stock'],controls=controls,cold=cold,volumeAndReferenceSensitivity=sens,contacts=contacts,directContact=direct)
 (P/'results.json').write_text(json.dumps(ans,indent=2,allow_nan=False)+'\n')
 print([(a['law'],a['tag'],a['requestedUnlabeledT'],a['deltaP'],a['deltaT'],a['dissolvedFraction'])for a in controls])
 print('cold',cold,'contacts',len(contacts),'direct',[(a['law'],a['tag'],a['closing']['T'],a['closing']['P'],a['entropyGain'])for a in direct])
if __name__=='__main__':main()
