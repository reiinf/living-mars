"""Independent Q92 water-activity/saline-vapor root and actual finite archive QA."""
from pathlib import Path
import sys,math,json,random,hashlib
import numpy as np
import mpmath as mp
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P));import model as m
q=m.q86;b=m.b;rng=random.Random(920);mp.mp.dps=45;n=0;worst={}
def ck(x,k):
 global n
 assert x,k;n+=1
def eq(k,a,b,tol):
 d=abs(a-b);worst[k]=max(worst.get(k,0.),d);ck(d<=tol,(k,a,b,tol))
def aw(T,W,S):
 t=mp.mpf(str(T))-mp.mpf('273.15');mm=mp.mpf(str(S))/mp.mpf(str(W))/mp.mpf(str(m.MW));a=float(np.interp(float(t),[0,5,10,15,20,25],[1.1293,1.1376,1.1462,1.1552,1.1646,1.1744]));a=mp.mpf(str(a));B=mp.mpf('1.4');y=B*mp.sqrt(mm);f=1+y-2*mp.log1p(y)-1/(1+y);b1=mp.mpf('.0077')+mp.mpf('.0031853')*t-mp.mpf('.00002517')*t*t;b2=mp.mpf('.01328')-mp.mpf('.0003647')*t+mp.mpf('.0000027')*t*t;phi=1-a*f/(B**3*mm)+b1*mm/2+2*b2*mm**2/3
 return float(mp.exp(-2*mp.mpf('.018015')*mm*phi))
def H(T,k):return float(q.q51.th.phase_enthalpy(T,k,q.PAR))
def ps(T):return float(q.q51.th.psat(T,'ice' if T<=m.TM else 'liquid'))
def h2o(T):return q.q51.HL+m.q88.CW*(T-m.TM) if T<m.TM else H(T,'liquid')
def raw(T,I,L,Sd,Hw,Hs,Sh,V,C,Md,A,Hsalt=0,Hh=-1800,Cph=130):
 t=T-m.TM;ht=(I*H(T,'ice') if I else 0)+(L*h2o(T) if L else 0)+m.q88.CS*t*Sd+Sh*(m.q88.CS*t-Hsalt)+Hw*q.q51.HI-Hs*Hsalt+Hs/m.MW*(Hh+Cph*t)+(C+Md*(q.PAR.cp-q.PAR.R))*t+V*(H(T,'vapour')-q.RV*T)
 return ht+.5*m.g*(L+Sd)**2/(m.rho*A)
# Actual activity independent high precision, and local analytic finite vapor stock at prescribed warm T.
for i in range(120):
 T=rng.uniform(m.TMIN+.01,m.TMAX-.01);W=rng.uniform(.02,2.);S=W*(.25 if i%10==0 else 10**rng.uniform(-14,-.7));C=10**rng.uniform(2,5);A=10**rng.uniform(-2,2);Vg=10**rng.uniform(-2,1);Md=Vg*rng.uniform(1e3,2e4)/(q.RD*T);a=aw(T,W,S);eq('independent osmotic activity',m.warm_aw(T,W,S),a,1e-12);vap=Vg*a*ps(T)/(q.RV*T);E=m.q88.Cell(W,S,C,A).energy(T-m.TM,m.q88.salt.Phases(W,S,0,0,0,0))+Md*q.CVD*(T-m.TM)+vap*q.uv(T)
 s=m.phase(W+vap,S,E,C,A,Vg,Md,vap,True);eq('warm T',T,s['T_K'],1e-7);eq('vapor W',vap,s['vapor'],1e-9);eq('solvent W',W,s['liquid_water'],1e-9);eq('solute S',S,s['dissolved_salt'],1e-12);eq('warm energy',E,s['total_E'],1e-6);eq('raw caloric energy',E,raw(T,0,W,S,0,0,0,vap,C,Md,A),.01);eq('true saturation',s['pv_Pa'],aw(s['T_K'],s['liquid_water'],S)*ps(s['T_K']),1e-6)
# Sealed cold/hydrate no aw or vapor change; Q88 phase and common gas gauge.
for i in range(36):
 T=rng.uniform(239.,272.);W=rng.uniform(.1,2.);S=W*rng.uniform(.01,.15);C=1000.;A=.2;Vg=.8;Md=.05;vap=.0002
 c=m.q88.Cell(W,S,C,A);p=c.assemblage(T-m.TM);E=c.energy(T-m.TM,p)+Md*q.CVD*(T-m.TM)+vap*q.uv(T);s=m.phase(W+vap,S,E,C,A,Vg,Md,vap,False)
 ck(s['aw'] is None,'no unsupported cold aw');eq('sealed vapor',s['vapor'],vap,0.);eq('sealed cold T',s['T_K'],T,1e-8)
 for k,v in vars(p).items():eq('sealed phase '+k,s[k],v,1e-9)
# Heldout 2x2 warm finite prewet salt route with unequal areas and nondivisible source schedule.
grid=q.q48.Grid(np.array([[.25,.04],[.18,0.]]),np.array([[.09,.12],[.2,.15]]),[.3,.4],.4);source=b.Ice(0,.25+1.5,.1,.3,100.,270.,.01);W=np.full(grid.shape,.5);S=np.array([[.008,0.],[.001,0.]]);T=np.full(grid.shape,286.);C=np.full(grid.shape,20000.);Vg=np.full(grid.shape,.5)
r=m.Routing(grid,source,W,S,T,C,Vg,12000.,.6,True).simulate([b.Power(.13,.73,3e5),b.Power(.91,1.31,2e5)],2e5,2.,.17,.071)
end=r['rows'][-1];ck(end['gross_S']>0,'selective salt transfer');eq('heldout total energy',end['total_error'],0.,1e-6);eq('heldout W',end['W_error'],0.,1e-10);eq('heldout S',end['S_error'],0.,1e-10)
for t in (.13,.73,.91,1.31):ck(any(x['t']==t for x in r['events']),'exact boundaries')
# All accepted raw archive phase maps, source and finite gas energy reconstructed.
D=json.load(open(P/'results.json'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for f,h in D['inputs'].items():ck(sha(P.parent/f)==h,'dependency')
actual={}
for site,v in D['sites'].items():
 p=P/f'{site}-reference.npz';ck(sha(p)==v['checkpoint_SHA'],'archive SHA');src=v['source']
 with np.load(p) as a:
  A=a['area'];z=a['z'];
  for name,k in v['cases'].items():
   if k['status']!='accepted':ck(bool(k['reason']),'explicit refusal');continue
   f={x:a[name+'_'+x]for x in k['field_sha']};T=f['t']+m.TM;W=f['W'];S=f['S'];V=f['vapor'];C=k['C_JK'];Vg=k['gas_volume_m3'];Md=15000.*Vg/(q.RD*k['T_K']);end=k['rows'][-1];s=end['source']
   for field,h in k['field_sha'].items():ck(hashlib.sha256(f[field].astype('<f8').tobytes()).hexdigest()==h,'field SHA')
   for idx in np.ndindex(W.shape):
    p=raw(T[idx],f['ice'][idx],f['liquid_water'][idx],f['dissolved_salt'][idx],f['hh_water'][idx],f['hh_salt'][idx],f['halite'][idx],V[idx],C,Md,A[idx]);eq('archive raw cell E',p,f['E'][idx],.015);eq('archive water component',W[idx],f['ice'][idx]+f['liquid_water'][idx]+f['hh_water'][idx]+V[idx],1e-10);eq('archive salt component',S[idx],f['dissolved_salt'][idx]+f['hh_salt'][idx]+f['halite'][idx],1e-10)
    if k['access'] and S[idx]>0:ck(m.TMIN<=T[idx]<=m.TMAX and f['liquid_water'][idx]>0,'actual warm saline region');eq('archive independent aw saturation',V[idx]*q.RV*T[idx]/Vg,aw(T[idx],f['liquid_water'][idx],S[idx])*ps(T[idx]),1e-6)
   E=float(f['E'].sum())+s['thermal_J']+s['hydro_J']+m.g*(src['bed_m']*s['water_kg']+float(np.sum(z*(W+S))))+end['Dsrc']+end['Dface']+end['bank'];eq('archive independent combined E',E,k['initial']['E'],1e-6);eq('archive global W',float(W.sum())+s['water_kg'],k['initial']['W'],1e-9);eq('archive global S',float(S.sum()),k['initial']['S'],1e-10);eq('archive integrated vapor',end['vaporize']-end['deposit'],end['vapor_net'],1e-10)
   for row in k['rows']:eq('bank',row['delivered']+row['bank'],v['bank'],1e-6);eq('native dissipative work',row['Dface'],row['Dnative'],1e-8)
  actual[site]={k:dict(status=c['status'],vapor_net=c['rows'][-1]['vapor_net'] if c['status']=='accepted'else None)for k,c in v['cases'].items()}
out=dict(checks=n,worst=worst,actual=actual,model_sha=sha(P/'model.py'),results_sha=sha(P/'results.json'));(Path(__file__).parent/'review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
