"""Actual archived opening/accepted cold states; controlled calorimetry, no field source."""
from pathlib import Path
import math,json,hashlib,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
import model as m
P=m.P;D=m.D
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);x=importlib.util.module_from_spec(s);sys.modules[n]=x;s.loader.exec_module(x);return x
def fixed_stock():
 j=json.loads((D/'Q-214/domain.json').read_text())
 a=np.load(D/'Q-182/sealed.npz')
 d,w,U=map(float,a['y']);V=j['voidM3M2']
 assert (d,w)==(j['initialDryKgM2'],j['initialTotalWaterKgM2'])
 b=np.load(D/'Q-188/large_hot.npz')
 assert np.array_equal(a['y'],b['y'])
 return d,w,U,V
def archive_cases():
 out=[]
 for label,fn in [('Q182 sealed','Q-182/sealed.npz'),('Q188 high','Q-188/large_hot.npz'),('Q208 high','Q-208/mineral.npz')]:
  f=D/fn;a=np.load(f);x=a['steps_y'];phase=a['steps_phase' if 'steps_phase' in a else 'steps_pore']
  out.append((label,fn,sha(f),x,phase))
 return out
def iapws_melt(T):
 theta=T/m.TM
 return m.PR*(1+sum(a*(-math.expm1(b*math.log(theta))) for a,b in [(1195393.37,3),(80818.3159,25.75),(3338.26860,103.75)]))
def main():
 d,w,U,V=fixed_stock();opening=m.decode([d,w,U],V)
 controls=[]
 # User's existing energy stock is immutable; each trial is independent
 # equilibrium with an explicitly stated conditional transfer from outside.
 # No claim that Q214 deep source actually transfers this energy.
 for t in (155,180,215,269,270,270.4262872478461,271,273.15,273.16,275,280,290,300,308,310):
  s=m.at_equil(t,d,w,V);z=m.decode([d,w,s['U']],V)
  try:prev=m.phase_compat([d,w,s['U']],V).tolist();err=None
  except ValueError as ex:prev=None;err=str(ex)
  controls.append(dict(kind='temperature',requestT=t,heatFromActualOpeningJm2=s['U']-U,state=z,legacy=prev,legacyError=err))
 for f in (0.,.01,.1,.25,.5,.75,.9,.99,1.):
  s=m.melt(d,w,V,f);z=m.decode([d,w,s['U']],V)
  ref=brentq(lambda t:iapws_melt(t)-z['P'],m.TM-.02,m.TM,xtol=1e-12)
  try:prev=m.phase_compat([d,w,s['U']],V).tolist();err=None
  except ValueError as ex:prev=None;err=str(ex)
  controls.append(dict(kind='coexistence',requestedLiquidFraction=f,heatFromActualOpeningJm2=s['U']-U,state=z,legacy=prev,legacyError=err,IAPWSNearTripleT=ref,TdifferenceK=z['T']-ref))
 rows=[]
 for label,fn,hashv,x,oldphase in archive_cases():
  mx=np.zeros(7);mx_rel=np.zeros(7);compat=0;worst=0.;cold=[]
  for y,b in zip(x,oldphase):
   a=m.phase_compat(y,V);compat+=int(np.array_equal(a,b))
   np.testing.assert_array_equal(a,b)
   z=m.phase(y,V);delta=abs(z-a);mx=np.maximum(mx,delta)
   mx_rel=np.maximum(mx_rel,delta/np.maximum(abs(a),1e-30))
   worst=max(worst,abs(m.decode(y,V)['U']-y[2]))
   cold.append([*map(float,y),*map(float,z)])
  rows.append(dict(label=label,file=fn,sha=hashv,n=len(x),legacyBitwise=compat,maxAbs=mx.tolist(),maxRel=mx_rel.tolist(),maxEnergyResidualJm2=worst,TlegacyRange=[float(oldphase[:,0].min()),float(oldphase[:,0].max())]))
 # Illustrative finite dissolved carbon at isothermal fixed liquid state.
 # Uses prior lab-law interpolation, not coupled to new state U or actual dry
 # species: dry carrier has no explicit carbon tracer. No extrapolation in T.
 q82=load('q218_q82',D/'Q-82/low-pressure-carbon/model.py');Ru=8.31446261815324
 nd=d*m.R/Ru;sol=[]
 for t in (280.,290.,300.,308.):
  s=m.at_equil(t,d,w,V)
  for label,K in [('HD',q82.HD(t,0.)),('Zheng',q82.zheng(t,0.))]:
   for fraction in (0.,.5,.89,1.):
    N=nd*fraction;loading=K*s['l']*Ru*t/s['void'];ng=N/(1+loading);aq=N-ng
    sol.append(dict(T=t,law=label,CO2MoleFractionInInitialDryCarrier=fraction,HenryK_mol_kg_Pa=K,initialCO2Moles=N,gasCO2Moles=ng,aqueousCO2Moles=aq,dissolvedFraction=aq/N if N else None,partialCO2BeforePa=N*Ru*t/s['void'],partialAfterPa=ng*Ru*t/s['void'],conditionalPressureDifferencePa=-aq*Ru*t/s['void'],dryStockMolPerM2=nd))
 # Counterfactual adiabatic direct-contact bound: actual same-time Q208
 # final pore and finite four-node source (not its real transport path).
 # Share U and sensible C*T, no added energy, no soil/air/TOA radiation.
 # Tests whether energy stock is sufficient *if* thermal path is removed.
 f=D/'Q-208/mineral.npz';a=np.load(f);yd=a['steps_y'][-1];Ts=a['steps_T'][-1];C=a['cap']
 assert np.array_equal(yd[:2],[d,w])
 Etotal=float(yd[2]+C@Ts)
 t=brentq(lambda t:m.at_equil(t,d,w,V)['U']+C.sum()*t-Etotal,280.,310.,xtol=1e-12)
 sp=m.at_equil(t,d,w,V);s0=m.decode(yd,V)
 direct=dict(scope='Counterfactual isolated direct thermal contact; actual Q208 final U and inert source sensible capacities, bypasses soil and convection/radiation, no actual delivery prediction',archiveSHA=sha(f),opening=yd.tolist(),sourceT=Ts.tolist(),sourceC_J_m2_K=C.tolist(),closing=sp,sourceClosingT=t,totalEnergyBefore=Etotal,totalEnergyAfter=float(sp['U']+C.sum()*t),heatToPoreJm2=float(sp['U']-yd[2]),heatFromSourceJm2=float(C@(Ts-t)),entropyChangeJm2K=float(sp['S']-s0['S']+C@np.log(t/Ts)))
 # Independent NIST B12 data estimate ONE term of nonideal correction, not
 # gas EOS or proof of error bound. At T=300 actual gas composition.
 z=m.at_equil(300,d,w,V);B=-179.8e-6;B_unc=31.9e-6;density=z['P']/(Ru*300)
 virial=dict(T=300.,B12_m3_mol=B,expandedUncertainty=B_unc,CO2WaterCrossTermIfAllDryCO2=2*(1-z['xv'])*z['xv']*B*density,CO2WaterCrossTermUncertainty=2*(1-z['xv'])*z['xv']*B_unc*density,scope='cross term only, pure-component terms not evaluated')
 result=dict(scope='Finite conditional rigid pure-water + nonreactive ideal dry pseudo-component. No heat/flow scenario, no IX change.',stock=dict(dry=d,water=w,U=U,V=V,opening=opening),archiveColdParity=rows,calorimetryControls=controls,dissolutionSensitivity=sol,virialDiagnostic=virial,isolatedDirectContact=direct,sources={k:sha(D/k) for k in ('Q-182/model.py','Q-214/domain.json','Q-176/model.py','Q-82/low-pressure-carbon/model.py','Q-82/low-pressure-carbon/zheng-table3.csv')})
 (P/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print([(x['label'],x['n'],x['legacyBitwise'],x['maxAbs']) for x in rows]);print('mixed',[(x['requestedLiquidFraction'],x['state']['T'],x['state']['U'],x['TdifferenceK']) for x in controls if x['kind']=='coexistence']);print('virial',virial)
if __name__=='__main__':main()
