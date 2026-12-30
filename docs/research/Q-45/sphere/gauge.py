from core import *
import json
rng=np.random.default_rng(2026123045);p=Parameters();g=replace(p,href=7e6)
for case in range(10):
 m=Mesh(1 if case<6 else 2);s=170*(1+rng.uniform(-.1,.1,m.n));w=rng.uniform(.0001,.15,m.n);v=w*rng.uniform(.01,1,m.n);T=rng.uniform(180,230,m.n);u=rng.normal(0,20,(m.n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz;q=state(s,T,w,v,m,p,u);qq=q.copy();qq[:,4]+=g.href*qq[:,5]
 a,b=Reconstruction(m),Reconstruction(m);r,f,_=a.calc(q,p);rr,ff,_=b.calc(qq,g);rr[:,4]-=g.href*rr[:,5];ff[:,1]-=g.href*ff[:,2]
 print(json.dumps(dict(case=case,corrections=[a.last['max_ec_correction_relative'],b.last['max_ec_correction_relative']],rhs_relative=float(np.max(abs(r-rr)/np.maximum(1,abs(r)))),flux_relative=float(np.max(abs(f-ff)/np.maximum(1,abs(f)))),water_rhs_abs=float(np.max(abs(r[:,5]-rr[:,5]))),energy_rhs_abs=float(np.max(abs(r[:,4]-rr[:,4]))))),flush=True)
