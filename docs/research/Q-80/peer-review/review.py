"""Independent Q80 finite receiving phase and routed energy from raw Q45 caloric functions."""
from pathlib import Path
import sys,json,hashlib,math,random
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P));import model as m
n=0;worst={};H=lambda T,k:float(m.q51.th.phase_enthalpy(T,k,m.q51.par));g=m.G;rho=m.RHO;tm=m.TM

def check(x,k):
 global n
 assert x,k;n+=1
def eq(a,b,t,k):
 d=abs(a-b);worst[k]=max(worst.get(k,0.),d);check(d<=t,(k,a,b,t))
def hp(L,A):return .5*g*L*L/(rho*A)
def raw(T,I,L,C):return (I*H(T,'ice') if I else 0)+(L*H(T,'liquid') if L else 0)+C*(T-tm)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
# Independent analytical phase tests against true Q45 caloric functions, not Q51 arrays.
rng=random.Random(801)
for i in range(120):
 W=rng.uniform(.01,5.);C=10**rng.uniform(2,5);A=10**rng.uniform(-3,1)
 if i%3==0:T=rng.uniform(160,272);L=0.
 elif i%3==1:T=tm;L=W*rng.random()
 else:T=rng.uniform(274,309);L=W
 E=raw(T,W-L,L,C)+hp(L,A);s=m.phase(W,E,C,A)
 eq(s[0],T,1e-5,'raw caloric T K');eq(s[1],L,1e-8,'plateau mass kg');eq(s[3],hp(L,A),1e-7,'hydro storage J');eq(s[4]+s[3],E,1e-6,'finite E J')
# Direct independent BE face flow root with unequal areas and receiver freeze.
def root(W,A,B,d,w,z,dt,p):
 h=W/rho/A;D=z+h;inv=1/A+1/B
 def q(h,D):
  if h<=0 or D<=0:return 0.
  aa=3*p.nu;bb=p.g*h*h*D/d;cc=p.g*p.n*p.n*h**(2/3)
  return w*h*(2*bb/(aa+math.sqrt(aa*aa+4*cc*bb)))
 upper=min(W/rho,D/inv,h*A,dt*q(h,D));return brentq(lambda x:x-dt*q(max(0,h-x/A),max(0,D-x*inv)),0,upper,xtol=1e-16)*rho
for i in range(36):
 A,B=rng.uniform(.2,2),rng.uniform(.2,2);z=rng.uniform(.1,.8);d,w=rng.uniform(.8,2),rng.uniform(.8,2);W=rng.uniform(.3,4);dt=.17;C1=1000.;C2=10**rng.uniform(2,5);T1=280.;T2=260 if i%2 else 280.;p=m.q48.Friction();grid=m.q48.Grid(np.array([[z,0.]]),np.array([[A,B]]),d,w);src=m.q74.Ice(0,z+2,1.,0.,100.,270.)
 S=m.ThermalRouting(grid,src,np.array([[T1,T2]]),np.array([[C1,C2]]),initial_liquid=np.array([[W,0.]]));r=S.simulate([],0.,duration_s=dt,thermal_dt_s=dt,route_dt_s=dt,record=1)
 expected=root(W,A,B,d,w,z,dt,p);dm=float(r['ice'][0,1]+r['liquid'][0,1]);eq(dm,expected,1e-9,'independent face transfer kg')
 hs=hp(W,A)-hp(W-dm,A);hr=hp(dm,B);q=dm*H(T1,'liquid');s0=raw(T1,0,W,C1)+hp(W,A);r0=raw(T2,0,0,C2)
 eq(float(r['energy'][0,0]),s0-q-hs,.002,'independent source E J');eq(float(r['energy'][0,1]),r0+q+hr,.002,'independent recipient E J');row=r['rows'][-1]
 eq(row['face_dissipated_J'],g*z*dm+hs-hr,1e-9,'independent mechanical diss J')
 eq(row['phase_hydro_change_J'],hp(float(r['liquid'][0,0]),A)-hp(W-dm,A)+hp(float(r['liquid'][0,1]),B)-hr,1e-9,'phase hydro conversion J')
 eq(row['total_with_bank_residual_J'],0.,1e-6,'heldout total E J');check(r['ice'][0,0]==0.,'no donor freeze in warm control')
 if T2==280:check(r['ice'][0,1]==0.,'no receiver freeze warm')
# Held-out finite heating schedule has nondivisible start/end boundaries and dry cold receiver.
grid=m.q48.Grid.rectangular(np.array([[0.]]),.4,.4);src=m.q74.Ice(0,2.,.01,3.,500.,266.,.01)
powers=[m.q74.Power(.13,.53,2e6),m.q74.Power(.61,.91,1e6)]
a=m.ThermalRouting(grid,src,245.,1e5).simulate(powers,7e5,duration_s=1.,thermal_dt_s=.17,route_dt_s=.071,record=4)
for t in (.13,.53,.61,.91):check(any(e['time_s']==t for e in a['events']),'exact thermal boundary')
eq(sum(e['heat_requested_J'] for e in a['events']),sum(f.watts*(f.end_s-f.start_s)for f in powers),1e-8,'finite request schedule J')
eq(a['rows'][-1]['heat_delivered_J'],7e5,1e-8,'finite bank heldout J');check(a['rows'][-1]['remaining_heat_bank_J']==0 and a['ice'].sum()>0 and a['liquid'].sum()==0,'cold finite receiving phase')
eq(a['rows'][-1]['source_debit_kg'],float(a['ice'].sum()),1e-10,'finite source/receiving mass kg');eq(a['max_total_residual_J'],0.,1e-6,'heldout source combined J')
# Actual stored geometry / per-cell raw caloric reconstruction; independent finite total, separated mechanical and thermal.
d=json.loads((P/'results.json').read_text());actual={}
for site,x in d.items():
 f=P/f'{site}-phase-reference.npz';check(sha(f)==x['checkpoint_sha256'],'checkpoint SHA');ice=x['ice'];M0=ice['mass_kg'];C0=ice['capacity_JK'];z0=ice['bed_m'];A0=ice['area_m2'];T0=ice['initial_K'];srcE0=raw(T0,M0,0,C0)
 with np.load(f) as ar:
  z=ar['z'];A=ar['area'] if site!='synthetic' else np.ones(z.shape);zz=z-z.min()
  if site!='synthetic':
   orig=P.parent/'Q-52'/f'{site}-reference.npz';check(sha(orig)==x['input_npz_sha256'],'input SHA');rr,rr1,cc,cc1=x['crop_original_rows_cols']
   with np.load(orig) as o:check(np.array_equal(z,o['z'][rr:rr1,cc:cc1]) and np.array_equal(A,o['area'][rr:rr1,cc:cc1]),'exact inherited crop')
  for name,k in x['cases'].items():
   L=ar[name+'_liquid'];I=ar[name+'_ice'];T=ar[name+'_temperature'];E=ar[name+'_energy'];C=np.asarray(k['recipient_capacity_JK']);Ti=np.asarray(k['initial_recipient_T_K']);bank=k['rows'][0]['remaining_heat_bank_J'];startThermal=srcE0+float(np.sum(C*(Ti-tm)));startMech=g*z0*M0
   for field,h in k['field_sha256'].items():check(hashlib.sha256(ar[name+'_'+field].astype('<f8').tobytes()).hexdigest()==h,'field SHA')
   therm=np.empty(T.shape);hyd=.5*g*L*L/(rho*A)
   for idx in np.ndindex(T.shape):therm[idx]=raw(T[idx],I[idx],L[idx],C[idx]);eq(therm[idx]+hyd[idx],E[idx],.02,'raw cell caloric J')
   r=k['rows'][-1];s=r['source'];srcTherm=raw(s['T_K'],s['ice_kg'],s['liquid_kg'],C0);eq(srcTherm,s['thermal_J'],.02,'raw source caloric J')
   endMech=g*(z0*s['water_kg']+float(np.sum(zz*(L+I))))+hp(s['liquid_kg'],A0)+float(hyd.sum());endTherm=srcTherm+float(therm.sum());D=r['source_dissipated_J']+r['face_dissipated_J'];trans=r['source_heat_to_hydro_J']+r['phase_hydro_change_J']
   eq(endMech+D-startMech-trans,r['mechanical_residual_J'],1e-6,'independent mechanical J');eq(endTherm+trans-startThermal-r['heat_delivered_J'],r['thermal_residual_J'],.05,'independent thermal J');eq(endMech+endTherm+D+r['remaining_heat_bank_J']-startMech-startThermal-bank,r['total_with_bank_residual_J'],.05,'independent combined J')
   eq(float((L+I).sum())+s['water_kg'],M0,1e-9,'global finite water kg');eq(sum(e['debit_kg'] for e in k['release_events']),r['source_debit_kg'],1e-9,'actual release kg')
   for row in k['rows']:
    eq(row['remaining_heat_bank_J']+row['heat_delivered_J'],bank,1e-7,'finite delivered heat bank');eq(row['source']['water_kg']+row['grid_total_kg'],M0,1e-9,'row finite water');eq(row['actual_Q58_face_dissipated_J'],row['face_dissipated_J'],1e-8,'native face work J');check(min(row['grid_liquid_kg'],row['grid_ice_kg'],row['remaining_heat_bank_J'])>=0.,'finite nonnegative')
  actual[site]={k:dict(ice_kg=float(ar[k+'_ice'].sum()),liquid_kg=float(ar[k+'_liquid'].sum())) for k in ('mixed','cold_high','warm')}
out=dict(checks=n,worst=worst,actual=actual,model_sha=sha(P/'model.py'),results_sha=sha(P/'results.json'));(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
