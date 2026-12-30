"""Independent Q98 finite cold ice+brine chemical-potential and actual route/archive audit."""
from pathlib import Path
import sys,math,json,random,hashlib
import numpy as np
import mpmath as mp
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P));import model as m
q=m.q86;b=m.b;rng=random.Random(9898);mp.mp.dps=45;n=0;worst={}
def ck(x,k):
 global n
 assert x,k;n+=1
def eq(k,a,b,tol):
 d=abs(a-b);worst[k]=max(worst.get(k,0.),d);ck(d<=tol,(k,a,b,tol))
def H(T,k):return float(q.q51.th.phase_enthalpy(T,k,q.PAR))
def pi(T):return float(q.q51.th.psat(T,'ice'))
def pl(T):
 T=mp.mpf(str(T));return float(mp.exp(mp.mpf('54.842763')-mp.mpf('6763.22')/T-mp.mpf('4.210')*mp.log(T)+mp.mpf('.000367')*T+mp.tanh(mp.mpf('.0415')*(T-mp.mpf('218.8')))*(mp.mpf('53.878')-mp.mpf('1331.22')/T-mp.mpf('9.44523')*mp.log(T)+mp.mpf('.014025')*T)+mp.mpf(str(q.q51.th.LIQUID_LOG_OFFSET))))
def raw(T,I,L,Sd,Hw,Hs,Sh,V,C,Md,A,Hsalt=0,Hh=-1800,Cph=130):
 t=T-m.TM;hW=q.q51.HL+m.q88.CW*t if t<0 else H(T,'liquid');th=(I*H(T,'ice')if I else 0)+L*hW+m.q88.CS*t*Sd+Sh*(m.q88.CS*t-Hsalt)+Hw*q.q51.HI-Hs*Hsalt+Hs/m.MW*(Hh+Cph*t)+(C+Md*(q.PAR.cp-q.PAR.R))*t+V*(H(T,'vapour')-q.RV*T)
 return th+.5*m.g*(L+Sd)**2/(m.rho*A)
# Actual Q46 primary piecewise curve and raw Murphy–Koop expressions, trace and moderate overlap.
for i in range(160):
 d=rng.uniform(.01,21.19)if i%3 else 10**rng.uniform(-7,-2);T=m.TM-d;L=rng.uniform(.03,2.);I=rng.uniform(.01,1.);x=m.q88.salt.ice_x(T-m.TM);S=L*x/(1-x);C=10**rng.uniform(2,5);A=10**rng.uniform(-2,1);Vg=10**rng.uniform(-2,1);Md=Vg*rng.uniform(1e3,2e4)/(q.RD*T);V=Vg*pi(T)/(q.RV*T);W=L+I+V
 p=m.q88.salt.Phases(L,S,I,0.,0.,0.);E=m.q88.Cell(L+I,S,C,A).energy(T-m.TM,p)+Md*q.CVD*(T-m.TM)+V*q.uv(T);a=pi(T)/pl(T)
 eq('actual raw supercool reference Pa',m.supercooled(T),pl(T),1e-8);eq('coexistence aw',m.coexist_aw(T,p),a,1e-12);s=m.phase(W,S,E,C,A,Vg,Md,V,True);ck(s['branch']=='cold_ice_brine_equilibrium','strict branch');eq('cold T K',s['T_K'],T,1e-7);eq('cold L kg',s['liquid_water'],L,1e-9);eq('cold I kg',s['ice'],I,1e-9);eq('cold V kg',s['vapor'],V,1e-10);eq('cold S kg',s['dissolved_salt'],S,1e-12);eq('cold E J',s['total_E'],E,1e-6);eq('cold raw caloric J',E,raw(T,I,L,S,0,0,0,V,C,Md,A),.01);eq('cold p gas vs ice Pa',s['pv_Pa'],pi(s['T_K']),1e-7);eq('cold chemical activity',s['aw']*pl(s['T_K']),pi(s['T_K']),1e-7)
# Independent cold unsupported states and restoration even when Q92 wrapper throws.
for T,p in [(245.,m.q88.salt.Phases(0,0,.1,.02,.02*m.q88.salt.hydrate_water,0)),(270.,m.q88.salt.Phases(.1,.05,0,0,0,0))]:
 try:m.coexist_aw(T,p);raise AssertionError('unsupported accepted')
 except m.Unsupported:n+=1
prior=m.q92.phase;grid=q.q48.Grid.rectangular(np.array([[0.]]));src=b.Ice(0,1.5,.1,.1,100.,270.,.01)
try:m.Routing(grid,src,.1,.005,245.,1e5,.1,15000.,.05,True).simulate([],0.,1.,.5,.2);raise AssertionError('hydrate access unexpectedly supported')
except m.Unsupported:ck(m.q92.phase is prior,'dispatcher restored')
# Actual cold finite saline route, initially two salty cells and nondivisible source schedule.
grid=q.q48.Grid(np.array([[.25,.04],[.18,0.]]),np.array([[.09,.12],[.2,.15]]),[.3,.4],.4);source=b.Ice(0,.25+1.5,.1,.3,100.,270.,.01);W=np.full(grid.shape,.5);S=np.array([[.008,0.],[.001,0.]]);T=np.full(grid.shape,260.);C=np.full(grid.shape,100000.);Vg=np.full(grid.shape,.5)
r=m.Routing(grid,source,W,S,T,C,Vg,12000.,.6,True).simulate([b.Power(.13,.73,3e5),b.Power(.91,1.31,2e5)],2e5,2.,.17,.071);end=r['rows'][-1];ck(r['phase_calls']['cold_ice_brine_equilibrium']>0 and end['gross_S']>0,'actual cold salt transport');eq('heldout total energy',end['total_error'],0.,1e-6);eq('heldout W',end['W_error'],0.,1e-10);eq('heldout S',end['S_error'],0.,1e-10);ck(m.q92.phase is prior,'dispatcher restored accepted')
# All accepted raw archive phase maps, source plus finite local gas energy.
D=json.load(open(P/'results.json'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for f,h in D['inputs'].items():ck(sha(P.parent/f)==h,'dependency')
actual={}
for site,v in D['sites'].items():
 p=P/f'{site}-reference.npz';ck(sha(p)==v['checkpoint_SHA'],'archive SHA');src=v['source']
 with np.load(p) as a:
  A=a['area'];z=a['z']
  for name,k in v['cases'].items():
   if k['status']!='accepted':ck(bool(k['reason']),'explicit refusal');continue
   f={x:a[name+'_'+x]for x in k['field_sha']};T=f['t']+m.TM;W=f['W'];S=f['S'];V=f['vapor'];C=k['C_JK'];Vg=k['gas_volume_m3'];Md=15000.*Vg/(q.RD*k['T_K']);end=k['rows'][-1];s=end['source']
   for field,h in k['field_sha'].items():ck(hashlib.sha256(f[field].astype('<f8').tobytes()).hexdigest()==h,'field SHA')
   for idx in np.ndindex(W.shape):
    p=raw(T[idx],f['ice'][idx],f['liquid_water'][idx],f['dissolved_salt'][idx],f['hh_water'][idx],f['hh_salt'][idx],f['halite'][idx],V[idx],C,Md,A[idx]);eq('archive raw cell E',p,f['E'][idx],.015);eq('archive water component',W[idx],f['ice'][idx]+f['liquid_water'][idx]+f['hh_water'][idx]+V[idx],1e-10);eq('archive salt component',S[idx],f['dissolved_salt'][idx]+f['hh_salt'][idx]+f['halite'][idx],1e-10)
    if k['access'] and S[idx]>0 and T[idx]<m.TM:
     ck(f['ice'][idx]>0 and f['liquid_water'][idx]>0 and f['hh_salt'][idx]==f['halite'][idx]==0,'actual cold coexistence');eq('archive liquidus mass fraction',S[idx]/(f['liquid_water'][idx]+S[idx]),m.q88.salt.ice_x(T[idx]-m.TM),1e-10);eq('archive cold saturation',V[idx]*q.RV*T[idx]/Vg,pi(T[idx]),1e-7)
   E=float(f['E'].sum())+s['thermal_J']+s['hydro_J']+m.g*(src['bed_m']*s['water_kg']+float(np.sum(z*(W+S))))+end['Dsrc']+end['Dface']+end['bank'];eq('archive independent combined E',E,k['initial']['E'],1e-6);eq('archive global W',float(W.sum())+s['water_kg'],k['initial']['W'],1e-9);eq('archive global S',float(S.sum()),k['initial']['S'],1e-10);eq('archive integrated vapor',end['vaporize']-end['deposit'],end['vapor_net'],1e-10)
   for row in k['rows']:eq('bank',row['delivered']+row['bank'],v['bank'],1e-6);eq('native dissipative work',row['Dface'],row['Dnative'],1e-8)
  actual[site]={k:dict(status=c['status'],vapor_net=c['rows'][-1]['vapor_net']if c['status']=='accepted'else None)for k,c in v['cases'].items()}
out=dict(checks=n,worst=worst,actual=actual,model_sha=sha(P/'model.py'),results_sha=sha(P/'results.json'));(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
