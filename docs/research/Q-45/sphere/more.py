from test import *
p=replace(Parameters(),rotation=0.)
for lv in [1,2,3]:
 m=Mesh(lv);x=m.xyz[:,0];s0=636/p.g;T0=210.;ep=1e-5;fw=2e-4;fv=fw
 RR=p.R*(1-fw)+p.Rv*fv;CC=p.cp*(1-fw)+p.cpv*fv;gamma=1+RR/CC
 c2=gamma*RR*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
 grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
 sex=s0*(1+ep*x*np.cos(omega*seconds));uex=-c2*ep*np.sin(omega*seconds)/(m.radius*omega)*grad
 Tex=T0*(1+(gamma-1)*ep*x*np.cos(omega*seconds));s=s0*(1+ep*x);q=state(s,T0*(s/s0)**(gamma-1),s*fw,s*fv,m,p)
 for method,high in [('Q45',False),('Q45',True),('Q43',True)]:
   t=time.perf_counter();r,l=(run if method=='Q45' else base.run)(q,m,p,seconds,high=high,active=False);elapsed=time.perf_counter()-t
   ss,u,TT,*_=quantities(r,p)
   record(dict(kind='acoustic',cells=m.n,method=method,high=high,cpu=elapsed,steps=l['steps'],sigma_L1=float(m.area@abs(ss-sex)/(m.area@abs(sex-s0))),wind_L1=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),temperature_L1=float(m.area@abs(TT-Tex)/(m.area@abs(Tex-T0)))))
p=Parameters()
for lv,sec in [(2,3*88775),(3,88775/4)]:
 m=Mesh(lv);x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz);T=np.full(m.n,210.);wc=2e-6*(1+.85*x)
 A=(.5*12**2+p.rotation*m.radius*12)/((p.R*(1-wc)+p.Rv*wc)*T);s=170*np.exp(A*(1-z*z));q=state(s,T,s*wc,s*wc,m,p,u)
 def var(q):
    f=q[:,5]/q[:,0];M=m.area*q[:,0];return float(M@((f-M@f/M.sum())**2)/M.sum())
 ang=12*sec/m.radius;exact=2e-6*(1+.85*(x*np.cos(ang)+y*np.sin(ang)))
 for method in ('Q45','Q43'):
   if method=='Q45': r,l=test_run(q,m,p,sec,True,True)
   else:
    t=time.perf_counter();r,ii=base.run(q,m,p,sec);l=dict(cpu=time.perf_counter()-t,ledger=ii,cells=m.n,seconds=sec)
   l.update(kind='long_rotation',method=method,variance_ratio=var(r)/var(q),approx_L1=float(m.area@abs(r[:,5]/r[:,0]-exact)/m.area.sum()))
   record(l)
