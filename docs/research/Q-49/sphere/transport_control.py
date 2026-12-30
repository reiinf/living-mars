from test import *
# Dilute all-vapour smooth pattern, same Q43/Q45 rotation test and horizon.
p=Parameters(Tmin=155,Tmax=310);m=Mesh(2);x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz);T=np.full(m.n,210.);wc=2e-6*(1+.85*x)
A=(.5*12**2+p.rotation*m.radius*12)/((p.R*(1-wc)+p.Rv*wc)*T);s=170*np.exp(A*(1-z*z));q=state(s,T,s*wc,s*wc,0,m,p,u);sec=88775.
def var(q):
 f=q[:,5]/q[:,0];M=m.area*q[:,0];return float(M@((f-M@f/M.sum())**2)/M.sum())
ang=12*sec/m.radius;exact=2e-6*(1+.85*(x*np.cos(ang)+y*np.sin(ang)))
t=time.perf_counter();r,l=run(q,m,p,sec);cpu=time.perf_counter()-t
record(dict(test='Q49_dilute_smooth_rotation',cells=m.n,seconds=sec,variance_ratio=var(r)/var(q),approx_L1=float(m.area@abs(r[:,5]/r[:,0]-exact)/m.area.sum()),cpu=cpu,ledger=l))
# Exact enthalpy-reference shift to previous Q43 all-vapour branch.
base=load('q49_q43_control',root/'Q-43'/'active'/'core.py');pp=base.Parameters(href=float(p.vapour_offset+p.href-base.Parameters().Lv0))
t=time.perf_counter();rr,ll=base.run(q[:,:7].copy(),m,pp,sec,high=True,active=False);c=time.perf_counter()-t
record(dict(test='Q43_high_dilute_overlap',cells=m.n,seconds=sec,variance_ratio=var(rr)/var(q),approx_L1=float(m.area@abs(rr[:,5]/rr[:,0]-exact)/m.area.sum()),cpu=c,ledger=ll))
