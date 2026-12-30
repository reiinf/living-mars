"""Research FV axial angular momentum: same Q33 grid, conservative axial flux.
No global rescaling; terrain torque accounted explicitly. Meridional momentum
uses baseline Q33 approximation. Axial component is recovered locally.
"""
import sys
from pathlib import Path
import numpy as np
B=Path(__file__).resolve().parent
sys.path.insert(0,str(B.parents[1]/'Q-33'/'sphere'))
from model import Mesh,Parameters,state,dt_bound,transport,energy,equilibrium

def basis(m):
    r=m.xyz; k=np.cross([0.,0.,1.],r); c=np.linalg.norm(k,axis=1)
    if np.min(c)<1e-8: raise ValueError('pole-centered cell unsupported')
    east=k/c[:,None]; north=np.cross(r,east)
    return c,east,north

def axial(q,m,p):
    c,east,_=basis(m); R=m.radius
    return R*c*np.einsum('ij,ij->i',q[:,1:],east)+p.rotation*R*R*c*c*q[:,0]

def flux(q,z,m,p):
    l,r=m.l,m.r; sl,sr=q[l,0],q[r,0]
    ul=transport(q[l,1:]/sl[:,None],m.xyz[l],m.mid);ur=transport(q[r,1:]/sr[:,None],m.xyz[r],m.mid)
    h=np.maximum(z[l],z[r]);a=sl*np.exp(-p.g*(h-z[l])/p.cs2);b=sr*np.exp(-p.g*(h-z[r])/p.cs2)
    n=m.normal; un=np.sum(ul*n,axis=1);vn=np.sum(ur*n,axis=1)
    lam=np.maximum(abs(un),abs(vn))+np.sqrt(p.cs2)
    F=.5*(a*un+b*vn-lam*(b-a))
    jump=b[:,None]*ur-a[:,None]*ul
    d=lam[:,None]*jump
    if p.shear_aware:
        nn=np.sum(jump*n,axis=1)[:,None]*n
        d=lam[:,None]*nn+np.maximum(abs(un),abs(vn))[:,None]*(jump-nn)
    M=.5*((a*un)[:,None]*ul+(b*vn)[:,None]*ur-d)
    P=.5*p.cs2*(a+b)
    Ml=transport(M+(P-p.cs2*a)[:,None]*n,m.mid,m.xyz[l]);Mr=transport(M+(P-p.cs2*b)[:,None]*n,m.mid,m.xyz[r])
    # pressure torque is common across a face and the integral of a Killing
    # vector along that great-circle edge is exact for constant face pressure.
    K=m.radius*np.cross([0.,0.,1.],m.mid)
    scale=np.sinc(m.length/(2*np.pi*m.radius))
    torque=scale*np.sum(K*n,axis=1)
    JF=np.sum(K*M,axis=1)+p.rotation*m.radius**2*(1-m.mid[:,2]**2)*F+P*torque
    # subtract local hydrostatic pressure as the Q33 terrain source. For flat
    # terrain local pressure is constant on each cell's edges and the exact
    # Killing-vector circulation sums to zero.
    return F,Ml,Mr,JF,p.cs2*a*torque,p.cs2*b*torque

def step(q,z,m,p,dt,ledger=None):
    F,Ml,Mr,JF,Pl,Pr=flux(q,z,m,p)
    L=m.length; A=m.area; c,east,north=basis(m); R=m.radius
    J=axial(q,m,p)
    qn=q+dt/A[:,None]*m.accumulate(np.column_stack((-F,-Ml))*L[:,None],np.column_stack((F,Mr))*L[:,None])
    terrain=dt/A*m.accumulate(Pl*L,-Pr*L)
    jnew=J+dt/A*m.accumulate(-JF*L,JF*L)+terrain
    if np.min(qn[:,0])<=0 or not np.isfinite(qn).all():raise ValueError('nonpositive/nonfinite')
    # Meridional part of inertial rotation via exact Q33 local solve; do not
    # apply an independent east Coriolis source in addition to absolute J.
    mom=qn[:,1:]; angle=2*p.rotation*m.xyz[:,2]*dt
    rotated=np.cos(angle)[:,None]*mom-np.sin(angle)[:,None]*np.cross(m.xyz,mom)
    mn=np.sum(rotated*north,axis=1)
    me=(jnew-p.rotation*R*R*c*c*qn[:,0])/(R*c)
    d=np.exp(-p.drag*dt)
    qn[:,1:]=d*(mn[:,None]*north+me[:,None]*east)
    drag=(d-1)*(jnew-p.rotation*R*R*c*c*qn[:,0])
    if ledger is not None:
        ledger['terrain_torque']+=float(np.sum(A*terrain))
        ledger['drag_torque']+=float(np.sum(A*drag))
    return qn,F

def run(q,z,m,p,seconds,callback=None):
    q=q.copy();t=0.;steps=0;ledger={'terrain_torque':0.,'drag_torque':0.};J0=float(np.sum(m.area*axial(q,m,p)));E0=energy(q,z,m,p)
    while t<seconds:
        dt=min(dt_bound(q,m,p),seconds-t)
        nxt,F=step(q,z,m,p,dt,ledger)
        if callback:callback(q,nxt,F*m.length,dt,m)
        q=nxt;t+=dt;steps+=1
        if steps>1_000_000:raise ValueError('guard')
    J1=float(np.sum(m.area*axial(q,m,p)))
    return q,dict(steps=steps,J0=J0,J1=J1,**ledger,angular_residual=(J1-J0)-ledger['terrain_torque']-ledger['drag_torque'],energy_relative_change=(energy(q,z,m,p)-E0)/E0)
