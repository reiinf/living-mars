"""Exact continuum balanced rotating active all-vapour contact (Q54 QA case)."""
from test import *
p=Parameters(Tmin=155,Tmax=310);U=12.;T0=225.;f0=.0002;ampl=.00012
for lev,sec in [(2,88775.),(3,88775./4)]:
 m=Mesh(lev);x,y,z=m.xyz.T;c2=1-z*z;re=p.R*(1-f0)+p.Rv*f0;A=(.5*U*U+p.rotation*m.radius*U)/(re*T0)
 s=170*np.exp(A*c2);P=s*re*T0;u=U*np.cross([0.,0.,1.],m.xyz);fstart=f0+ampl*x;w=s*fstart;T=P/(p.R*(s-w)+p.Rv*w);q=state(s,T,w,w,0,m,p,u)
 a=U*sec/m.radius;exact=f0+ampl*(x*np.cos(a)+y*np.sin(a))
 def avg(v):return float(m.area@v/m.area.sum())
 for high,guard in [(False,True),(True,False),(True,True)]:
  # Actual active entry: known undersaturated reversible transport, S_A
  # checking preprojection should remain enabled at every stage.
  r,d=run_test('exact_balanced_contact',q,m,p,sec,high=high,active=True,entropy_guard=guard)
  ss,uu,TT,PI,*_=quantities(r,p);d.update(exact_L1=avg(abs(r[:,5]/r[:,0]-exact)),rms_wind_error=avg(np.sum((uu-u)**2,axis=1))**.5,pressure_L1_relative=avg(abs(PI-P))/avg(P))
  if high and guard:assert d['ledger']['entropy_checked_steps']==d['ledger']['steps']
  emit(d)
