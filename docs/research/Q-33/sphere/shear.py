"""Experimental alternative momentum dissipation, no default change."""
import numpy as np,json
from model import *
rows=[]
for lev in (1,2,3,4):
 m=Mesh(lev);z=np.zeros(m.n);x=m.xyz;U=20
 for opt in (False,True):
    p=Parameters(drag=0,shear_aware=opt)
    sig=170*np.exp(-(U**2+2*p.rotation*m.radius*U)*x[:,2]**2/(2*p.cs2))
    velocity=U*np.cross(np.array([0.,0.,1.]),x)
    q=state(sig,velocity)
    out,d=run(q,z,m,p,88775)
    diff=out[:,1:]/out[:,0,None]-velocity
    rms=lambda a:float(np.sqrt(np.sum(a*m.area)/m.area.sum()))
    angular=lambda s:float(np.sum(m.area*(m.radius*np.cross(x,s[:,1:])[:,2]+s[:,0]*p.rotation*m.radius**2*(1-x[:,2]**2))))
    rows.append({'cells':m.n,'shear_aware':opt,'wind_rms_error_m_s':rms(np.sum(diff**2,axis=1)),
                 'density_rms_relative':rms((out[:,0]/sig-1)**2),'axial_momentum_relative_error':(angular(out)-angular(q))/angular(q),
                 'energy_relative_change':(d['energy1']-d['energy0'])/d['energy0'],'mass_error':float(abs(np.sum((out[:,0]-q[:,0])*m.area))/np.sum(q[:,0]*m.area))})
print(json.dumps(rows,indent=2))
