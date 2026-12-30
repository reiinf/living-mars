"""Independent Q74 finite bank/phase/mechanical source ledger, no full replay."""
import math,sys,hashlib,json
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P));import model as m
q=m.q48;n=0;worst={}
def check(a,k):
 global n
 n+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 err=abs(x-y);worst[k]=max(worst.get(k,0.),err);check(err<=t,(k,x,y,t))
def H(T,kind):return float(m.q51.th.phase_enthalpy(T,kind,m.q51.par))
def therm(r,C):
 T=r['T_K'];I=r['ice_kg'];L=r['liquid_kg']
 return (I*H(T,'ice') if I else 0)+(L*H(T,'liquid') if L else 0)+C*(T-m.TM)
# Exact independent positive latent+hydro melt quadratic at prescribed plateau
# mass, finite substrate and varied narrow source footprint; cap heat bank.
for M,A,C in [(5.,.01,1000.),(50.,1.,1e4),(2.,1e-4,500.)]:
 ice=m.Ice(0,0.,A,M,C,265.,0.);p=m.Packet(ice);E0=p.E
 for frac in [0.,.01,.5,.95,1.]:
  L=M*frac;E=M*H(m.TM,'ice')+L*(H(m.TM,'liquid')-H(m.TM,'ice'))+.5*m.G*L*L/(m.RHO*A)
  p.E=E;state=p.state()
  eq(state['liquid_kg'],L,1e-10,'independent plateau mass')
  eq(state['hydro_J'],.5*m.G*L*L/(m.RHO*A),1e-9,'hydro storage')
  eq(state['T_K'],m.TM,1e-10,'plateau T')
 p.E=E0;got,dh=p.heat(1e9,100.);eq(got,100.,1e-8,'bank limit')
# Actual source inject partial due head equalization, parcel thermal+hydro
# bookkeeping with cold residual ice and true finite grid recipient.
g=q.Grid.rectangular(np.array([[0.]]),.5,.5);v=np.array([.002]);ice=m.Ice(0,0.,.01,20.,1000.,265.,0.);p=m.Packet(ice)
L=10.;p.E=20*H(m.TM,'ice')+L*m.LAT+.5*m.G*L*L/(m.RHO*.01);s=p.state()
sourcevol=L/m.RHO;head=sourcevol/ice.area_m2-v[0]/g.area[0];cap=min(sourcevol,head/(1/ice.area_m2+1/g.area[0]));oldE=p.E
r=p.release(g,v,True);eq(r['debit_kg'],cap*m.RHO,1e-10,'actual source debit')
eq(r['carried_J'],r['debit_kg']*H(m.TM,'liquid'),1e-8,'carried enthalpy')
eq(oldE-p.E-r['carried_J'],s['hydro_J']-p.state()['hydro_J'],1e-8,'release hydro charge')
# Small different geometry and finite schedule, exact dynamic/full; power overlap and bank limits.
g=q.Grid.rectangular(np.array([[0.,2.,1.,0.]]),1.,1.);ice=m.Ice(1,3.,.02,4.,1000.,270.,0.)
s=m.MeltRouting(g,np.zeros(g.shape),ice);powers=[m.Power(.13,.96,2e6),m.Power(1.11,1.39,3e6)]
a=s.simulate(powers,2e6,duration_s=1.5,thermal_dt_s=.17,route_dt_s=.03,record=3,mode='dynamic');b=s.simulate(powers,2e6,duration_s=1.5,thermal_dt_s=.17,route_dt_s=.03,record=3,mode='full')
check(np.array_equal(a['final'],b['final']) and a['events']==b['events'],'actual dynamic exact')
for t in [.13,.96,1.11,1.39]:check(any(r['time_s']==t for r in a['events']),'power exact boundary')
check(a['rows'][-1]['heat_delivered_J']<=2e6,'finite bank')
eq(a['max_total_residual_J'],0.,1e-7,'heldout total energy')
eq(a['max_water_residual_kg'],0.,1e-10,'heldout water')
# Archive checks: independent exact caloric functions (not interpolated Q51)
# and source hydro/phase mass, bank and separate ledgers every stored row.
d=json.loads((P/'results.json').read_text());actual={}
for site,o in d.items():
 ref=P.parent/'Q-52'/f'{site}-reference.npz';cp=P/f'{site}-melt-reference.npz';ice=o['ice'];C=ice['capacity_JK'];M0=ice['mass_kg'];z0=ice['bed_m'];A=ice['area_m2'];initT=ice['initial_K']
 check(hashlib.sha256(ref.read_bytes()).hexdigest()==o['input_npz_sha256'],'source SHA')
 check(hashlib.sha256(cp.read_bytes()).hexdigest()==o['checkpoint_sha256'],'checkpoint SHA')
 with np.load(ref) as x,np.load(cp) as y:
  z=x['z'];area=x['area'];check(np.array_equal(y['excess'],y['excess_full']),'actual full/dynamic')
  for name,k in o['cases'].items():
   f=y[name];check(hashlib.sha256(f.astype('<f8').tobytes()).hexdigest()==k['final_sha256'],'actual result SHA')
   ini=k['rows'][0];bank0=ini['remaining_heat_bank_J'];T0=therm(ini,C);Mec0=m.G*z0*M0+ini['hydro_J']
   for row in k['rows']:
    T=row['T_K'];I=row['ice_kg'];L=row['liquid_kg'];M=row['water_kg'];check(min(I,L,M,row['grid_water_kg'])>=0,'phase stock')
    eq(I+L,M,1e-10,'phase closure');eq(M+row['grid_water_kg'],M0,1e-8,'global material')
    eq(row['heat_delivered_J']+row['remaining_heat_bank_J'],bank0,1e-6,'finite bank ledger')
    eq(row['hydro_J'],.5*m.G*L*L/(m.RHO*A),1e-9,'exact hydro')
    eq(therm(row,C),row['thermal_J'],.01,'independent source caloric')
    eq(therm(row,C)+row['carried_liquid_enthalpy_J']+row['heat_to_source_hydro_J']-T0-row['heat_delivered_J'],row['thermal_residual_J'],.01,'separate thermal')
   frow=k['rows'][-1];Egrid=m.G*m.RHO*float(np.sum(z*f+.5*f*f/area));Mec=m.G*z0*frow['water_kg']+frow['hydro_J']+Egrid
   residual=Mec+frow['source_release_diss_J']+frow['face_diss_J']-Mec0-frow['heat_to_source_hydro_J']
   eq(residual,frow['mechanical_residual_J'],1e-6,'mechanical ledger')
   full=Mec+therm(frow,C)+frow['carried_liquid_enthalpy_J']+frow['source_release_diss_J']+frow['face_diss_J']+frow['remaining_heat_bank_J']-Mec0-T0-bank0
   eq(full,frow['total_with_bank_residual_J'],.01,'total energy independent')
   eq(float(f.sum())*m.RHO,frow['grid_water_kg'],1e-8,'actual grid stock')
   eq(sum(r['debit_kg'] for r in k['release_events']),frow['debit_kg'],1e-8,'release finite debit')
  actual[site]=dict(excess_melted_routed_kg=o['cases']['excess']['rows'][-1]['debit_kg'],static_difference_kg=o['static_difference_L1_kg'])
out=dict(checks=n,worst=worst,actual=actual,model_sha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest())
(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
