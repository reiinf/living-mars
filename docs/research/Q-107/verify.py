"""Independent algebraic checks, actual Q101 archive parity and heldout control.
No reliance on model's conservation helper for archive budgets.
"""
from pathlib import Path
import json,math,hashlib,sys
import numpy as np
import model as m
P=Path(__file__).resolve().parent
N=0
def check(a,msg):
 global N;N+=1
 if not a:raise AssertionError(msg)

def budget(q,s,z):
 # layer ±Pi*h cancels when summed; no extra m*g*dz injection.
 dry=np.sum(q[...,0]-q[...,5],axis=-1,dtype=np.longdouble)
 water=np.sum(q[...,5],axis=-1,dtype=np.longdouble)+s[...,0]
 energy=np.sum(q[...,4],axis=-1,dtype=np.longdouble)+s[...,1]+s[...,2]+(dry+water)*m.g*z
 return np.stack((dry,water,energy),axis=-1)

def test():
 x=json.loads((P/'results.json').read_text());errs={'archiveMass':0.,'archiveEnergyRelative':0.,'archiveVerticalInternalH':0.,'mixClosedForm':0.,'viscosityCheckRelative':0.};
 for T,ref in [(100,.0053757),(240,.01209),(300,.01499),(2000,.066079)]:
  err=abs(1000*m.viscosity(T)/ref-1);errs['viscosityCheckRelative']=max(errs['viscosityCheckRelative'],err);check(err<4e-4,'NIST published check values; rounded table')
 # independent terminal vector formula using dimensions and separately recomputed Kn, drag balance.
 for r in [1e-6,1.5e-6,3e-6,35e-6]:
  previous=None
  for T in (170,210,270):
   prev=None
   for P0 in (100,522,1000,10000):
    z=m.drag(T,P0,r);mass=4*math.pi*r**3/3*(917-z['rho']);drag_force=6*math.pi*z['mu']*r*z['v']/z['slip'];check(abs(drag_force/mass/m.g-1)<1e-12,'force balance');check(z['v']>=z['vStokes'] and z['Kn']>0,'positive slip');check(z['Re']<=.3 and z['Mach']<.01,'accepted flow domain');check(prev is None or z['v']<prev,'inverse pressure at fixed r,T');prev=z['v']
 # Fail closed (outside explicit model domain; not a claim about physics outside it).
 for args in [(200,0,1e-6),(200,1e5,1e-6),(100,522,1e-6),(200,522,50e-6),(200,522,float('nan'))]:
  try:m.drag(*args)
  except ValueError:check(True,'guard')
  else:raise AssertionError('guard failed')
 # Every archive actual integrated mass and TOA energy, same Q101 initial archival raw arrays.
 for c in x['cases']:
  path=P/c['archive']['name'];check(hashlib.sha256(path.read_bytes()).hexdigest()==c['archive']['sha256'],'archive hash');check(path.stat().st_size<=800000,'archive bound')
  with np.load(path,allow_pickle=False) as f:
   for k in f.files:check(np.all(np.isfinite(f[k])),k)
   q0,s0,q,s,z,a,ids,rates=[f[k] for k in ('q0','s0','q','s','z','a','ids','rates')];b0=budget(q0,s0,z);b1=budget(q,s,z);d=b1-b0;d[:,2]-=f['ASR']-f['OLR'];err=float(np.max(abs(d[:,:2])));errs['archiveMass']=max(err,errs['archiveMass']);check(err<1e-8,'local independent mass');err=float(np.max(abs(a@d)/np.maximum(1,abs(a@b0))));errs['archiveEnergyRelative']=max(err,errs['archiveEnergyRelative']);check(err<1e-12,'independent global mass+TOA');check(np.all(q[...,5]>=q[...,6]+q[...,7]-1e-12) and np.all(s[:,0]>=0),'nonnegative phases');check(np.all(q[...,7]==0),'ice-only scope')
   h=float(np.max(abs(np.sum(f['vertH'],axis=1))));errs['archiveVerticalInternalH']=max(h,errs['archiveVerticalInternalH']);check(h<1e-4,'vertical enthalpy sum no extra fall heating');check(np.all(rates[...,0:8]>=0),'positive rates');check(np.all(rates[...,6:8]<=.3),'Re guard');check(np.all(f['ice_fall']>=0) and np.all(f['ice_settled']>=0),'finite forward flux')
   if c['config']['pressure_scale']==1:
    with np.load(P.parent/'Q-101/spatial-case2.npz',allow_pickle=False) as b:check(np.array_equal(q0,b['q0']) and np.array_equal(s0,b['s0']),'actual Q101 same initial bytes')
   for i in range(len(ids)):
    u=q0[i];a0=u[:,0];G=m.col.geometry(u,m.p);H=G['scale'];pi=G['Pb'][1];rho=pi/(m.g*H);distance=np.array([G['z_interface']-G['z_mean'][0],G['z_mean'][1]-G['z_interface']]);conductance=123.456/sum(distance/rho)
    t=987.65;expected=math.exp(-conductance*t*(1/a0[0]+1/a0[1]));old=u[1,5]/a0[1]-u[0,5]/a0[0];v,F,led=m.equal_packet(u,t,123.456);new=v[1,5]/a0[1]-v[0,5]/a0[0];err=abs(new-expected*old);errs['mixClosedForm']=max(errs['mixClosedForm'],err);check(err<1e-12,'exact difference relaxation');check(F['swap']<=a0.prod()/a0.sum()+1e-12,'two-way donor bound');check(abs(np.sum(v[:,4])-np.sum(u[:,4]))<1e-5,'mix no energy source')
 # Same initial archive, radius and mix comparisons. Not a forecast: tests discriminate controls.
 cs={c['name']:c for c in x['cases']};check(cs['coarse_quiescent']['flows']['ice_fall']>cs['small_quiescent']['flows']['ice_fall'],'r^2 + slip higher falls');check(cs['large_Phoenix_analogue']['flows']['ice_fall']>cs['coarse_quiescent']['flows']['ice_fall'],'large sphere distinct');check(cs['no_transfers']['flows']['ice_fall']==0 and cs['no_transfers']['flows']['ice_settled']==0 and cs['no_transfers']['flows']['swap']==0,'zero controls')
 # Heldout nondivisible duration, actual Q101 cell not used in 17-cell suite (283).
 c,ar=m.run(K=321.5,r=2.2e-6,dt=71.,seconds=237.,ids_override=[283],seed=.31,upperT=209.)
 b0=budget(ar['q0'],ar['s0'],ar['z']);b1=budget(ar['q'],ar['s'],ar['z']);d=b1-b0;d[:,2]-=ar['ASR']-ar['OLR'];check(np.max(abs(d[:,:2]))<1e-8 and np.max(abs(d[:,2]))<1e-3,'heldout ledger');check(ar['rates'].shape==(1,4,11),'nondivisible steps');
 # High-K analytic saturation: no swap oscillations even as dt tends to infinity.
 mesh,z,dry,T,bank,support,ids=m.q101.inputs();q,s=m.q101.init(dry[120],np.array([T[120,0],210.]),bank[120],.5);v,F,led=m.equal_packet(q,60000.,1e10);check(abs(v[0,5]/v[0,0]-v[1,5]/v[1,0])<1e-14,'asymptotic mixing without overshoot');check(F['swap']<=np.prod(q[:,0])/q[:,0].sum()+1e-12,'finite max swap')
 out=dict(checks=N,errors=errs,heldout=dict(case=c,localBudgetResidual=d.astype(float).tolist()),sourceSha={str(f.relative_to(P)):hashlib.sha256(f.read_bytes()).hexdigest() for f in (P/'model.py',P/'results.json',Path(__file__))});(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('checked',N,errs,'heldout',d,flush=True)
if __name__=='__main__':test()
