import numpy as np,json
from dataclasses import replace
from model import *
m=Mesh(3);p=Parameters();flat=np.zeros(m.n);x=m.xyz[:,0];s=636/p.g
direction=np.array([1.,0,0])-x[:,None]*m.xyz
cases=[]
for name,base,terrain,par in (
 ('gradient',state(s*(1+.025*x)),flat,p),
 ('reverse',state(s*(1-.025*x)),flat,p),
 ('no_rotation',state(s*(1+.025*x)),flat,replace(p,rotation=0)),
 ('no_drag',state(s*(1+.025*x)),flat,replace(p,drag=0)),
 ('hydrostatic_terrain_rest',state(equilibrium(2000*x,m,p,s)),2000*x,p),
 ('uniform_mass_uneven_terrain',state(np.full(m.n,s)),2000*x,p),
 ('dense_same_relative_gradient',state(13000/p.g*(1+.025*x)),flat,p)):
 out,d=run(base,terrain,m,par,88775/8)
 vel=out[:,1:]/out[:,0,None];mass0=np.sum(base[:,0]*m.area);mass1=np.sum(out[:,0]*m.area)
 cases.append({'case':name,'mass0_kg':float(mass0),'mass_relative_error':float(abs(mass1-mass0)/mass0),'final_max_speed':float(np.max(np.linalg.norm(vel,axis=1))),
 'directed_gradient_component_m_s':float(np.sum(m.area*np.sum(vel*direction,axis=1))/np.sum(m.area*np.sum(direction**2,axis=1))),
 'transverse_rms':float(np.sqrt(np.sum(m.area*np.sum(vel*np.cross(m.xyz,direction),axis=1)**2)/m.area.sum())),
 'relative_horizontal_free_energy_change':(d['energy1']-d['energy0'])/d['energy0'],**d})
print(json.dumps({'cells':m.n,'duration_s':88775/8,'cases':cases},indent=2))
