"""Single-cell saturation boundary changes only local donor stencils."""
from test import *
m,z,dry,_,_,_=setup(2);T=T0;idx=13;s=dry.copy();w=s*.001
for ratio in (1-1e-5,1-5e-6,1-1e-6,1-.5e-6):
 pv=thermo.psat(np.asarray(T),'ice')*ratio;W=w.copy();W[idx]=pv*p.R*s[idx]/(p.Rv*p.g*s[idx]-pv*(p.Rv-p.R));q=state(s,T,W,W,0.,m,p,z);rec=Reconstruction(m);dw,cw,sw=stencil_weights(q,p,z,m,rec.nb);a,ai=run(q,z,m,p,300.,active=False);row=dict(test='single_cell_saturation_local_fade',ratio=ratio,cell_weight=float(cw[idx]),initial_affected_edges=int(np.count_nonzero(dw<1)),initial_zero_edges=int(np.count_nonzero(dw==0)),ledger=ai,gauges=[])
 for dz,href in [(1e5,1e8),(-1e5,-1e8)]:
  pg=replace(p,href=href);b=q.copy();b[:,4]+=p.g*dz*b[:,0]+href*b[:,5];rr,li=run(b,z+dz,m,pg,300.,active=False);rr[:,4]-=href*rr[:,5]+p.g*dz*rr[:,0];row['gauges'].append(dict(dz=dz,href=href,max_water=float(np.max(abs(rr[:,5]-a[:,5]))),max_wind=float(np.max(np.linalg.norm(quantities(rr,p,z)[1]-quantities(a,p,z)[1],axis=1))),max_T=float(np.max(abs(quantities(rr,p,z)[2]-quantities(a,p,z)[2]))),positive_edges=[ai['high_positive_edges'],li['high_positive_edges']],full_edges=[ai['high_full_edges'],li['high_full_edges']]))
 emit(row)
