from test import *
p=Parameters();m=Mesh(1);x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz)
for kind,T0,floor,peak in [('unsaturated',210.,1e-10,4e-6),('cloudy',188.,1e-8,5e-5)]:
 T=np.full(m.n,T0);wc=np.where(x>.1,peak,floor);A=(.5*12**2+p.rotation*m.radius*12)/((p.R*(1-wc)+p.Rv*wc)*T);s=170*np.exp(A*(1-z*z));q=state(s,T,s*wc,s*wc,m,p,u)
 for high in (False,True):
  try:
   r,l=test_run(q,m,p,7200,high,True);l.update(kind=kind,minimum_vapour=float(r[:,6].min()),maximum_vapour=float(r[:,6].max()),status='pass');record(l)
  except (RuntimeError,ValueError) as e:record(dict(kind=kind,high=high,status='rejected',reason=str(e)))
