"""Independent Q86 local finite gas U/phase/pressure and actual archived energy."""
from pathlib import Path
import sys,math,json,hashlib,random
import numpy as np
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P));import model as m
n=0;worst={};rng=random.Random(8686);tm=m.TM

def ck(ok,k):
 global n
 assert ok,k;n+=1
def eq(k,a,b,t):
 e=abs(a-b);worst[k]=max(worst.get(k,0.),e);ck(e<=t,(k,a,b,t))
def h(T,k):return float(m.q51.th.phase_enthalpy(T,k,m.PAR))
def uv(T):return h(T,'vapour')-m.RV*T
def sat(T,V):return V*float(m.q51.th.psat(T,'ice' if T<=tm else 'liquid'))/(m.RV*T)
def hydro(L,A):return .5*m.G*L*L/(m.RHO*A)
def thermal(T,I,L,V,C,Md):return (I*h(T,'ice') if I else 0)+(L*h(T,'liquid') if L else 0)+(C+Md*(m.PAR.cp-m.PAR.R))*(T-tm)+V*uv(T)
# Independently construct finite equilibrium states from raw Q45 rather than Q86 functions.
for k in range(160):
 T=rng.uniform(156.,tm-.01) if k%4==0 else rng.uniform(tm+.01,309.) if k%4==1 else tm if k%4==2 else rng.uniform(156.,309.)
 C=10**rng.uniform(1,5);A=10**rng.uniform(-1,2);Vg=10**rng.uniform(-2,2);Md=Vg*rng.uniform(1e3,2e4)/(m.PAR.R*T);v=sat(T,Vg);I=L=0.
 if k%4==0:I=rng.uniform(.01,2.)
 elif k%4==1:L=rng.uniform(.01,2.)
 elif k%4==2:I=rng.uniform(.01,2.);L=rng.uniform(.01,2.)
 else:v*=rng.uniform(.01,.95)
 W=I+L+v;E=thermal(T,I,L,v,C,Md)+hydro(L,A);s=m.phase(W,E,C,A,Vg,Md,v,True)
 eq('raw Q45 vapor U',m.uv(T),uv(T),1e-8);eq('Q45 saturation',m.satmass(T,Vg),sat(T,Vg),1e-12);eq('raw caloric T K',s[0],T,1e-5);eq('phase W kg',sum(s[1:4]),W,1e-10)
 for i,x in [(1,v),(2,I),(3,L)]:eq('independent phase kg',s[i],x,1e-6)
 eq('local E J',s[5]+s[6],E,1e-6)
 # Fixed-vapour branch retains exact grams and heat capacity; no saturation imposition.
 if T!=tm:
  old=v*.65;W2=I+L+old;E2=thermal(T,I,L,old,C,Md)+hydro(L,A);z=m.phase(W2,E2,C,A,Vg,Md,old,False);eq('sealed vapor kg',z[1],old,0.);eq('sealed raw T K',z[0],T,1e-5)
# Held-out mixed 2x2 exact initial finite gas stock; different dry P, volume, RH and one source.
grid=m.q48.Grid(np.array([[.4,.15],[.3,0.]]),np.array([[.12,.2],[.4,.3]]),[.3,.5],.4);src=m.q74.Ice(0,2.4,.2,.9,500.,270.,.01)
T=np.array([[280.,260.],[270.,285.]]);C=np.array([[1200.,5000.],[3500.,1000.]]);vg=np.array([[12.,20.],[7.,5.]]);pd=np.array([[12000.,14000.],[18000.,20000.]]);RH=np.array([[.1,.95],[1.1,.2]])
II=np.array([[0.,.1],[.2,0.]]);LL=np.array([[.2,0.],[0.,.05]]);md=pd*vg/(m.RD*T);vv=np.vectorize(sat)(T,vg)*RH;W0=float((II+LL+vv).sum())+src.mass_kg
r=m.AirRouting(grid,src,T,C,vg,pd,RH,initial_ice=II,initial_liquid=LL).simulate([m.q74.Power(.13,.53,5e5),m.q74.Power(.61,.91,4e5)],3e5,duration_s=1.,thermal_dt_s=.17,route_dt_s=.071,record=4)
for x in (.13,.53,.61,.91):ck(any(e['time_s']==x for e in r['events']),'exact heat boundary')
end=r['rows'][-1];eq('heldout total W kg',float((r['ice']+r['liquid']+r['vapor']).sum())+end['source']['water_kg'],W0,1e-10);eq('heldout vapor ledger kg',end['vaporized_kg']-end['deposited_kg'],float(r['vapor'].sum()-vv.sum()),1e-10);eq('heldout total E J',end['total_with_bank_residual_J'],0.,1e-6)
for idx in np.ndindex(T.shape):
 t=r['temperature'][idx];I=r['ice'][idx];L=r['liquid'][idx];v=r['vapor'][idx];eq('heldout raw caloric J',thermal(t,I,L,v,C[idx],md[idx])+hydro(L,grid.area.reshape(T.shape)[idx]),r['energy'][idx],.01)
 if I+L>1e-10:eq('heldout saturated vapor kg',v,sat(t,vg[idx]),1e-10)
# Archive all actual and synthetic main cases + special one-cell controls.
d=json.load(open(P/'results.json'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();actual={}
for site,x in d.items():
 p=P/f'{site}-air-reference.npz';ck(sha(p)==x['checkpoint_sha256'],'archive SHA')
 with np.load(p) as a:
  for name,k in x['cases'].items():
   L=a[name+'_liquid'];I=a[name+'_ice'];V=a[name+'_vapor'];T=a[name+'_temperature'];E=a[name+'_energy'];shape=L.shape;W=I+L+V
   for field,sh in k['field_sha256'].items():ck(hashlib.sha256(a[name+'_'+field].astype('<f8').tobytes()).hexdigest()==sh,'field SHA')
   if 'initial_T_K' in k:
    Ti=np.array(k['initial_T_K']);C=np.array(k['capacity_JK']);vg=np.array(k['gas_volume_m3']);RH=np.array(k['initial_RH']);Pd=k['initial_dry_pressure_Pa'];src=x['ice'];bank=k['bank_J'];A=a['area'] if site!='synthetic' else np.ones(shape);z=a['z']-a['z'].min();I0=np.zeros(shape);L0=np.zeros(shape)
   else:
    # actual one-cell controls, distinct source mass/geometry explicitly in run.py
    Ti=np.full(shape,280. if name=='warm_supersaturated' else 260.);C=np.full(shape,10000.);vg=np.full(shape,50.);RH=np.full(shape,.05 if 'sublimation' in name else 1.1);Pd=15000.;src=dict(mass_kg=0.,bed_m=0.,area_m2=1.,capacity_JK=100.,initial_K=260.);bank=0.;I0=np.full(shape,2. if 'sublimation' in name else 0.);L0=np.zeros(shape);A=np.ones(shape);z=np.zeros(shape)
   Md=Pd*vg/(m.RD*Ti);V0=np.array([sat(t,v)*rh for t,v,rh in zip(Ti.ravel(),vg.ravel(),RH.ravel())]).reshape(shape);end=k['rows'][-1];s=end['source'];therm0=thermal(src['initial_K'],src['mass_kg'],0,0,src['capacity_JK'],0.);therm1=thermal(s['T_K'],s['ice_kg'],s['liquid_kg'],0,src['capacity_JK'],0.);M0=m.G*(src['bed_m']*src['mass_kg']+float(np.sum(z*(I0+L0+V0))));M1=m.G*(src['bed_m']*s['water_kg']+float(np.sum(z*W)))+hydro(s['liquid_kg'],src['area_m2'])
   for idx in np.ndindex(shape):
    th0=thermal(Ti[idx],I0[idx],L0[idx],V0[idx],C[idx],Md[idx]);th1=thermal(T[idx],I[idx],L[idx],V[idx],C[idx],Md[idx]);therm0+=th0;therm1+=th1;M0+=hydro(L0[idx],A[idx]);M1+=hydro(L[idx],A[idx]);eq('archive raw cell E J',E[idx],th1+hydro(L[idx],A[idx]),.02)
   D=end['source_dissipated_J']+end['face_dissipated_J'];H=end['source_heat_to_hydro_J']+end['phase_hydro_change_J'];eq('raw archive mechanical J',M1+D-M0-H,end['mechanical_residual_J'],1e-6);eq('raw archive thermal J',therm1+H-therm0-end['heat_delivered_J'],end['thermal_residual_J'],.1);eq('raw archive combined E J',M1+therm1+D+end['remaining_heat_bank_J']-M0-therm0-bank,end['total_with_bank_residual_J'],.1);eq('raw archive W kg',float(W.sum())+s['water_kg'],float((I0+L0+V0).sum())+src['mass_kg'],1e-9);eq('archive vapor net kg',end['vaporized_kg']-end['deposited_kg'],float(V.sum()-V0.sum()),1e-9)
   for row in k['rows']:
    eq('finite bank J',row['remaining_heat_bank_J']+row['heat_delivered_J'],bank,1e-6);eq('native face work J',row['actual_Q58_face_dissipated_J'],row['face_dissipated_J'],1e-7)
  actual[site]={k:dict(vapor_net=x['cases'][k]['rows'][-1]['vapor_net_kg'],ice=x['cases'][k]['rows'][-1]['grid_ice_kg'])for k in ('warm_dry','near_sat','cold_dry')}
out=dict(checks=n,worst=worst,actual=actual,model_sha=sha(P/'model.py'),results_sha=sha(P/'results.json'));(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
