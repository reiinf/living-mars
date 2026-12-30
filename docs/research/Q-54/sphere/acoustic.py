from test import *
p=replace(Parameters(Tmin=155,Tmax=310),rotation=0.)
for kind in ('cold_vapour','warm_liquid'):
 for lv in (1,2,3):
  m=Mesh(lv);x=m.xyz[:,0];s0=636/p.g if kind=='cold_vapour' else 16000/p.g;T0=210. if kind=='cold_vapour' else 285.
  fw=fv=2e-4 if kind=='cold_vapour' else .04
  if kind=='warm_liquid':fw=.08
  fc=fw-fv;RR=p.R*(1-fw)+p.Rv*fv;CC=p.cp*(1-fw)+p.cpv*fv+float(thermo.phase_cp(T0,'ice' if kind=='cold_vapour' else 'liquid',p))*fc
  gamma=1+RR/CC;ep=1e-5;c2=gamma*RR*T0;omega=np.sqrt(2*c2)/m.radius;seconds=.25*np.pi/omega
  grad=np.array([1.,0.,0.])-x[:,None]*m.xyz
  sex=s0*(1+ep*x*np.cos(omega*seconds));uex=-c2*ep*np.sin(omega*seconds)/(m.radius*omega)*grad
  Tex=T0*(1+(gamma-1)*ep*x*np.cos(omega*seconds));sig=s0*(1+ep*x)
  q=state(sig,T0*(sig/s0)**(gamma-1),sig*fw,sig*fv,sig*fc if kind=='warm_liquid' else 0,m,p)
  for high in (False,True):
   t=time.perf_counter();r,l=run(q,m,p,seconds,high=high,active=False);elapsed=time.perf_counter()-t
   ss,u,TT,*_=quantities(r,p)
   record(dict(test='acoustic',kind=kind,cells=m.n,high=high,cpu=elapsed,steps=l['steps'],sigma_L1=float(m.area@abs(ss-sex)/(m.area@abs(sex-s0))),wind_L1=float(m.area@np.linalg.norm(u-uex,axis=1)/(m.area@np.linalg.norm(uex,axis=1))),temperature_L1=float(m.area@abs(TT-Tex)/(m.area@abs(Tex-T0))),mean_alpha=l['mean_alpha'],invalid_high_faces=l['invalid_high_faces']))
