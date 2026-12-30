import json
from model import *
from dataclasses import replace
rng=np.random.default_rng(20261230);p=Parameters(rotation=0);m=Mesh(2)
q=state(636/p.g,210,m,p)
r,l=run(q,m,p,88775)
assert np.array_equal(q,r)
# linear isentropic l=1 acoustic mode
rows=[]
for lv in [1,2,3,4]:
 m=Mesh(lv);s0=636/p.g;T0=210.;ep=1e-5;x=m.xyz[:,0]
 c2=p.gamma*p.R*T0;omega=np.sqrt(2*c2)/m.radius
 seconds=0.25*np.pi/omega
 grad=np.array([1.,0,0])-x[:,None]*m.xyz
 sex=s0*(1+ep*x*np.cos(omega*seconds))
 uex=-c2*ep*np.sin(omega*seconds)/(m.radius*omega)*grad
 Tex=T0*(1+(p.gamma-1)*ep*x*np.cos(omega*seconds))
 vals=[]
 for work in [True,False]:
  si=s0*(1+ep*x);Ti=T0*(si/s0)**(p.gamma-1)
  q,l=run(state(si,Ti,m,p),m,p,seconds,work=work)
  s,u,T,_=vars(q,p)
  err=lambda a,b:float(np.sum(m.area*abs(a-b))/np.sum(m.area*abs(b)))
  vals.append(dict(work=work,sigma_L1_normalized=float(np.sum(m.area*abs(s-sex))/np.sum(m.area*abs(sex-s0))),velocity_L1_normalized=float(np.sum(m.area*np.linalg.norm(u-uex,axis=1))/np.sum(m.area*np.linalg.norm(uex,axis=1))),temperature_L1_normalized=float(np.sum(m.area*abs(T-Tex))/np.sum(m.area*abs(Tex-T0))),**l))
 rows.append(dict(cells=m.n,values=vals))
assert rows[-1]['values'][0]['sigma_L1_normalized']<rows[0]['values'][0]['sigma_L1_normalized']
# exact heat integral + positive states in random runs; dry mass closed.
errors=np.zeros(3);m=Mesh(2)
for i in range(24):
 p=Parameters(rotation=7.088e-5 if i%2 else 0,drag=2e-5 if i%3 else 0)
 s=rng.uniform(100,300,m.n); T=rng.uniform(170,250,m.n)
 u=rng.normal(0,8,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
 Q=rng.uniform(-30,70,m.n)
 q,l=run(state(s,T,m,p,u),m,p,1800,heat=lambda t:Q)
 errors=np.maximum(errors,[abs(l['mass_relative']),abs(l['energy_relative_residual']),abs(l['heat_J']-(m.area@Q)*1800)/max(1,abs((m.area@Q)*1800))])
 assert l['minT']>0 and l['min_sigma']>0
assert max(errors)<1e-12
print(json.dumps(dict(rest_bitwise=True,acoustic=rows,random_cases=24,max_relative_mass_energy_heat=errors.tolist()),indent=2))
