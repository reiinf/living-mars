"""Actual warm/ice projections: area entropy is not a phase Lyapunov function."""
import numpy as np,json
from guard import module,ROOT,thermo,global_bilinear
import independent
sp=module('q47_sphere_cross_phase',ROOT/'Q-47'/'sphere'/'core.py');p=sp.Parameters(Tmin=155.,Tmax=310.)
m=sp.Mesh(1);x=m.xyz[:,0];y=m.xyz[:,1]
rows=[]
for k in ('ice','liquid'):
 for sign in (-1,1):
    if k=='ice':s=170*(1+.003*x);T=190+.1*y;w=s*.0002
    else:s=2200*(1+.003*x);T=285+.15*y;w=s*.1
    v=thermo.sat_v(T,s,w,p,k)*(1.+sign*.005)
    v=np.minimum(w,v);l=(w-v if k=='liquid' else np.zeros_like(w));q=sp.state(s,T,w,v,l,m,p)
    r=sp.phase(q,p,k);M=global_bilinear(m.area,q[:,0])
    dsA=float(global_bilinear(m.area,independent.ent(r,p,k)-independent.ent(q,p,k))/M)
    dsP=float(global_bilinear(m.area,independent.ent(r,p,k,True)-independent.ent(q,p,k,True))/M)
    rows.append(dict(kind=k,initial_vapour_relative_to_saturation=1+sign*.005,area_entropy_delta=dsA,pressure_entropy_delta=dsP,fixed_conserved=bool(np.array_equal(q[:,:6],r[:,:6]))))
assert any(x['area_entropy_delta']<0<x['pressure_entropy_delta'] for x in rows)
print(json.dumps(rows,indent=2))
