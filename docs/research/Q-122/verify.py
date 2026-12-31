"""Independent archived-state reconstruction and actual Q108 replay."""
from model import *
import math
checks=0;worst={}
def ck(k,a,b,atol=1e-8,rtol=0):
 global checks
 a,b=np.asarray(a),np.asarray(b);d=np.abs(a-b);tol=atol+rtol*np.maximum(abs(a),abs(b));n=np.broadcast(a,b).size
 if np.any(~np.isfinite(d))or np.any(d>tol):raise AssertionError((k,d.max(),np.max(d/np.maximum(tol,np.finfo(float).tiny))))
 checks+=n;worst[k]=max(worst.get(k,0.),float(d.max(initial=0.)))
def truth(k,v):
 global checks
 if not v:raise AssertionError(k)
 checks+=1

def energy_ground(T,ii,ll,C,A):
 # Alternate scalar reconstruction from tabulated liquid/ice enthalpies, hydro depth.
 arr=[]
 for t,i,l,c,a in zip(T.flat,ii.flat,ll.flat,C.flat,A.flat):
  e=i*np.interp(t,q86.q51.TICE,q86.q51.HICE)+l*np.interp(t,q86.q51.TLIQ,q86.q51.HLIQ)+c*(t-TM)+G*l*(l/(1000*a))/2;arr.append(e)
 return np.array(arr).reshape(A.shape)
def E_geom(q,z):
 qp,a=atm.geometry(q,z);sig=qp[:,:,0];w=qp[:,:,5];v=qp[:,:,6];T=a['T'];pb=G*sig.sum(1);pi=G*sig[:,1]
 h=(R*(sig[:,0]-w[:,0])+RV*v[:,0])*T[:,0]/(G*sig[:,0])*np.log(pb/pi)
 E=qp[:,:,4]+G*z[:,None]*sig+np.column_stack((-pi*h,pi*h));return E,pb,pi,h,T

def check_case(c):
 file=P/c['archive']['name'];truth('archive SHA',sha(file)==c['archive']['sha256']);truth('archive max size',file.stat().st_size<800000)
 Z=np.load(file,allow_pickle=False);src=D/'Q-116'/f"{c['case']}.npz";truth('Q116 source SHA',sha(src)==c['sourceSHA']);prev=np.load(src,allow_pickle=False);q_0=Z['openingParentQ'];bank=Z['bank'];orig=Z['bank0'];j=c['series'][0]['parent'];m=q116.footprint('valles',group=c['group'])['m'];A=m.area
 opening=Z['openingGroundI']+Z['openingGroundL'];closing=Z['closingGroundI']+Z['closingGroundL'];inactive=c['sourcePoreFixedKg']
 def stock(q,gr):return np.longdouble(bank[j])+np.sum(A[:,None].astype(np.longdouble)*q[:,:,5],dtype=np.longdouble)+gr.astype(np.longdouble).sum()+np.longdouble(inactive)-np.longdouble(orig[j])
 ck('single lineage opening',stock(q_0,opening),c['openingStockResidualKg'],1e-6);ck('single lineage closing',stock(Z['closingParentQ'],closing),c['closingStockResidualKg'],1e-6);ck('single lineage change',c['closingStockResidualKg'],c['openingStockResidualKg'],2e-6)
 ck('initial ground unchanged water',opening,prev['remainingSurfaceL']+prev['I'],0);ck('split one bank',(np.longdouble(bank[j])-np.longdouble(prev['parentGroundBankRemaining'][j]))+np.longdouble(c['openingVaporSeedKg']),c['openingMassRoundingKg'],1e-10);truth('other parent banks exact',np.array_equal(bank[np.arange(len(bank))!=j],prev['parentGroundBankRemaining'][np.arange(len(bank))!=j]))
 ag=np.zeros(4,dtype=np.longdouble)
 for i,r in enumerate(c['series']):
  X={k[3:]:v for k,v in Z.items()if k.startswith(f's{i}_')};z=X['parent_z'];q0,q1,q2=(X['parent_q0'],X['parent_q1'],X['parent_q2']);fa=X['A'];zf=X['zfine'];Ti=X['groundT0'];Tf=X['T'];md=X['Md'];v0=X['v0'];vf=X['V'];vi=X['Vg0'];vx=X['VgFinal'];I0=X['groundI0'];L0=X['groundL0'];I=X['I'];L=X['L'];cap=X['groundCapacity'];P0=r['pressurePa'];dm=vf-v0
  E0,p0,pi0,h0,Ta=E_geom(q0,z);E1,p1,pi1,h1,T1=E_geom(q1,z);u=q0[j,0,1:4]/q0[j,0,0];ke=np.dot(u,u)/2;neg=np.minimum(dm,0.);rr=m.radius
  ck('region stored water',I+L+vf,I0+L0+v0,5e-8);ck('region vapor delta',dm,X['dm'],0)
  ck('opening common gas pressure',(md*R+v0*RV)*Ta[j,0]/vi,P0,5e-12);ck('final common gas pressure',(md*R+vf*RV)*(Tf if r['contact_on'] else Ta[j,0])/vx,P0,1e-8)
  ck('pressure work',P0*(vx-vi),X['pWork'],1e-7)
  gg0=energy_ground(Ti,I0,L0,cap,fa);gg1=energy_ground(Tf,I,L,cap,fa)
  ck('fine initial energy',gg0,X['ground0'],1e-4);ck('fine final energy',gg1,X['ground1'],1e-4)
  if r['contact_on']:
   # Independent ideal-gas U/H from reference at TM and pV; actual Q86 original
   # rigid states used below, never call new contact() to verify itself.
   U0=md*CV*(Ta[j,0]-TM)+v0*(q86.UVTM+q86.CVV*(Ta[j,0]-TM));U1=md*CV*(Tf-TM)+vf*(q86.UVTM+q86.CVV*(Tf-TM));dU=U1-U0;dH=dU+P0*(vx-vi)
   ck('independent dU',dU,X['dUg'],1e-4);ck('independent dH',dH,X['dHg'],1e-4)
   ck('local finite contact energy',(gg1-gg0)+dU+P0*(vx-vi),X['energyResidual'],1e-4)
   for idx in np.ndindex(fa.shape):
    xx=q86.phase(float(I0[idx]+L0[idx]+v0[idx]),float(gg0[idx]+U0[idx]-P0*(vx[idx]-vi[idx])),float(cap[idx]),float(fa[idx]),float(vx[idx]),float(md[idx]),float(v0[idx]),bool(r['access']),G)
    ck('actual Q86 replay temperature',xx[0],Tf[idx],1e-11);ck('actual Q86 replay phases',xx[1:4],[vf[idx],I[idx],L[idx]],1e-8)
    if r['access'] and I[idx]+L[idx]>1e-10:ck('actual pure saturation',vf[idx]*RV*Tf[idx]/vx[idx],q86.psat(Tf[idx]),2e-8)
  else:
   truth('closed initial parent exact',np.array_equal(q0,q1));truth('closed fine exact',np.array_equal(Tf,Ti) and np.array_equal(I,I0) and np.array_equal(L,L0))
  jdair=rr*np.cross(m.xyz[j],u)[2]*neg+c['omega']*rr**2*np.sum(m.xyz[j,:2]**2)*dm
  # Fine spherical geometry derived independently from actual footprint bounds.
  fp=q116.footprint('valles',group=c['group']);bb=fp['bounds'];w=fa.shape[0];lat=bb['north']-(np.arange(w)+.5)*(bb['north']-bb['south'])/w;rf2=rr**2*np.cos(lat[:,None]*math.pi/180)**2
  jdgmass=-c['omega']*rf2*dm;jdg=-jdair-jdgmass
  ck('actual signed air J packet',jdair,X['Jair'],.003);ck('fine ground orbital J',jdgmass,X['JgroundMass'],.003);ck('angular remap residual',jdg,X['JgroundRelative'],.003);ck('relative momentum',neg[...,None]*u,X['relativeMomentum'],1e-13);ck('relative KE reception',-neg*ke,X['dissipation'],1e-12)
  air=np.sum(X['dHg']+G*zf*dm+neg*ke,dtype=np.longdouble);gr=np.sum(gg1-gg0-G*zf*dm-neg*ke,dtype=np.longdouble)
  ck('combined analytic energy',air+gr,r['analyticEnergyResidualJ'],.001);ck('analytic air energy',air,r['analyticAirEnergyDeltaJ'],1e-5);ck('analytic ground energy',gr,r['groundEnergyDeltaJ'],1e-5)
  # Direct independent coarse reconstructed differences; ULP bound, no correction.
  ck('reconstructed coarse E0',E0,X['parent_E0'],1e-6);ck('reconstructed coarse E1',E1,X['parent_E1'],1e-6);actualIndependent=float(np.sum((E1[j]-E0[j]).astype(np.longdouble))*A[j]);actual=float(np.sum((X['parent_E1'][j]-X['parent_E0'][j]).astype(np.longdouble))*A[j]);ck('independent coarse E difference',actualIndependent,actual,r['representedEnergyULPboundJ']);ck('represented parent energy residual',actual+float(gr),r['representedEnergyResidualJ'],.001);truth('represented parent energy within bound',abs(r['representedEnergyResidualJ'])<=r['representedEnergyULPboundJ']);truth('represented angular within bound',abs(r['representedJResidual'])<=r['representedJULPbound'])
  ck('pressure increment',p1[j]-p0[j],G*dm.sum(dtype=np.longdouble)/A[j],5e-12);ck('paired Pi work',.5*(pi1[j]+pi0[j])*(h1[j]-h0[j])*A[j],r['workJ'],1e-5)
  ck('fine equal pressure boundary feedback',(p1[j]-p0[j]),r['parentPressureShiftPa'],1e-12);truth('constant p small relative mismatch',abs(p1[j]-p0[j])/P0<1e-9)
  qtest,h=atm.step(q1,z,m,c['dt'],c['omega']);qtest,_=atm.geometry(qtest,z);truth('actual horizontal exact q2',np.array_equal(q2,qtest));ck('actual face flux',h['Fspecies'],X['horizontalFlux'],0)
  # Independent positive signed parent exterior flux sum, which cancels globally.
  df=q2[:,:,5]-q1[:,:,5];F=X['horizontalFlux'][:,:,1:].sum(axis=-1);manual=np.zeros((len(A),2));np.add.at(manual,m.l,-c['dt']*F);np.add.at(manual,m.r,c['dt']*F)
  ck('actual horizontal water flow',df*A[:,None],manual,1e-5,1e-10);truth('dry no water',np.all(q2[:,:,5]==0)) if c['label']=='dry' else None
  if i:
   ck('next parent from previous',q0,Z[f's{i-1}_parent_q2'],1e-12);ck('next local T',Ti,Z[f's{i-1}_T'],0);ck('next local I',I0,Z[f's{i-1}_I'],0);ck('next local L',L0,Z[f's{i-1}_L'],0)
  if c['label'] in ('closed','sealed','dry'):ck('no exchange W',dm,0,0)
 print('verified',c['label'],flush=True)

r=json.load(open(P/'results.json'));truth('model SHA',sha(P/'model.py')==r['modelSha']);
for src,h in r['inputs'].items():truth('input SHA',sha(D/src)==h)
for case in r['cases']:check_case(case)
cc={c['label']:c for c in r['cases']};truth('actual warm evaporation',sum(x['netVaporKg']for x in cc['warm']['series'])>0);truth('cold deposition',sum(x['netVaporKg']for x in cc['cold_conditioned']['series'])<0);truth('unseeded cold reverses',sum(x['netVaporKg']for x in cc['cold_unseeded']['series'])>0);truth('heldout reverse rotation',sum(x['netVaporKg']for x in cc['heldout_reverse_rotation']['series'])<0)
# Independent equilibrium controls: known saturated state, no contact water,
# phase change near melting and heldout temperatures etc. Real Q86 solver is
# invoked only by contact, while test equilibrium is calculated externally.
rng=np.random.default_rng(122);holding=[]
for j in range(24):
 t=float(rng.uniform(180.,300.));p0=float(rng.uniform(5000,18000));md=float(rng.uniform(30,80));ps=q86.psat(t);v=md*R/RV*ps/(p0-ps);vol=(md*R+v*RV)*t/p0;A=float(rng.uniform(10,30));C=float(rng.uniform(1e6,6e6));water=float(rng.uniform(.5,2));i=water if t<TM else 0.;l=water-i;x=contact(t,i,l,C,A,t,md,v,vol,p0,True);ck('heldout equilibrium T',x['T'],t,1e-10);ck('heldout equilibrium vapor',x['V'],v,1e-10);ck('heldout equilibrium p',x['pressureFinal'],p0,1e-9);ck('heldout no piston',x['pWork'],0.,1e-6)
for args in ((150.,1.,0.,1e6,1.,200.,1.,0.,.01,10000.,True),(200.,1.,0.,1e6,1.,200.,0.,0.,.01,10000.,True)):
 try:contact(*args)
 except ValueError:checks+=1
 else:raise AssertionError('guard failed')
result=dict(checks=checks,heldoutIndependentEquilibria=24,actualArchives=len(r['cases']),replayedSteps=sum(c['steps']for c in r['cases']),maxAbsolute=worst,modelSha=sha(P/'model.py'))
(P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result)
