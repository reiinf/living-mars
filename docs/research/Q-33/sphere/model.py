"""Research isothermal barotropic mass/momentum on an icospherical grid.
Cell state N×4: dry column density kg/m², Cartesian tangent momentum kg/(m s).
No prognostic temperature, radiation, evaporation or pressure work; not IX.
"""
import numpy as np
from scipy.spatial import ConvexHull
from dataclasses import dataclass

def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)
def transport(v,a,b):
    # parallel transport along the unique shorter great circle
    return v-(np.sum(v*b,axis=-1)/(1+np.sum(a*b,axis=-1)))[:,None]*(a+b)
def area_triangle(a,b,c):
    return 2*np.arctan2(np.abs(np.sum(a*np.cross(b,c),axis=-1)),1+np.sum(a*b+b*c+c*a,axis=-1))

class Mesh:
    def __init__(self,level=2,radius=3389500.):
        if not isinstance(level,int) or not 0<=level<=5 or radius<=0:raise ValueError("mesh input")
        self.radius=radius; t=(1+np.sqrt(5))/2
        v=unit(np.array([(0,a,b*t) for a in [-1,1] for b in [-1,1]]+
               [(a,b*t,0) for a in [-1,1] for b in [-1,1]]+
               [(b*t,0,a) for a in [-1,1] for b in [-1,1]],float))
        tri=ConvexHull(v).simplices
        v=list(v);tri=[tuple(x) for x in tri]
        for _ in range(level):
            mids={};nexttri=[]
            def mid(a,b):
                k=tuple(sorted((a,b)))
                if k not in mids:
                    mids[k]=len(v);v.append(unit(v[a]+v[b]))
                return mids[k]
            for a,b,c in tri:
                ab,bc,ca=mid(a,b),mid(b,c),mid(c,a)
                nexttri.extend([(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)])
            tri=nexttri
        v=np.asarray(v);tri=np.asarray(tri)
        a,b,c=v[tri[:,0]],v[tri[:,1]],v[tri[:,2]]
        self.xyz=unit(a+b+c)
        self.area=radius**2*area_triangle(a,b,c)
        edges={}
        for i,(a,b,c) in enumerate(tri):
            for x,y in [(a,b),(b,c),(c,a)]:
                edges.setdefault(tuple(sorted((x,y))),[]).append(i)
        assert all(len(e)==2 for e in edges.values())
        uv=np.array(list(edges)); cells=np.array(list(edges.values()))
        self.l=cells[:,0]; self.r=cells[:,1]
        a,b=v[uv[:,0]],v[uv[:,1]]
        self.mid=unit(a+b)
        self.length=radius*np.arctan2(np.linalg.norm(np.cross(a,b),axis=-1),np.sum(a*b,axis=-1))
        n=unit(np.cross(a,b))
        n*=np.where(np.sum(n*(self.xyz[self.r]-self.xyz[self.l]),axis=-1)>0,1,-1)[:,None]
        self.normal=n
        self.n=len(self.area)
    def accumulate(self,l,r):
        l=np.asarray(l); r=np.asarray(r)
        if l.ndim==1:return np.bincount(self.l,l,minlength=self.n)+np.bincount(self.r,r,minlength=self.n)
        return np.column_stack([self.accumulate(l[:,i],r[:,i]) for i in range(l.shape[1])])

@dataclass(frozen=True)
class Parameters:
    temperature: float=210.
    Rgas: float=188.92
    g: float=3.71
    rotation: float=7.088e-5
    drag: float=2e-5
    cfl: float=.35
    shear_aware: bool=False
    @property
    def cs2(self):return self.Rgas*self.temperature

def state(sigma,velocity=None):
    s=np.asarray(sigma,float)
    if velocity is None:velocity=np.zeros((len(s),3))
    return np.column_stack((s,s[:,None]*velocity))

def equilibrium(z,mesh,p,mean_sigma):
    d=np.exp(-p.g*(z-z.min())/p.cs2)
    return d*mean_sigma*mesh.area.sum()/np.sum(d*mesh.area)

def dt_bound(q,mesh,p):
    u=q[:,1:]/q[:,0,None]
    speed=np.linalg.norm(u,axis=-1)+np.sqrt(p.cs2)
    s=np.maximum(speed[mesh.l],speed[mesh.r])*mesh.length
    return p.cfl*np.min(mesh.area/mesh.accumulate(s,s))

def face_flux(q,z,mesh,p):
    l,r=mesh.l,mesh.r
    sl,sr=q[l,0],q[r,0]; ul,ur=q[l,1:]/sl[:,None],q[r,1:]/sr[:,None]
    ul=transport(ul,mesh.xyz[l],mesh.mid);ur=transport(ur,mesh.xyz[r],mesh.mid)
    zl,zr=z[l],z[r]; h=np.maximum(zl,zr)
    a=sl*np.exp(-p.g*(h-zl)/p.cs2);b=sr*np.exp(-p.g*(h-zr)/p.cs2)
    n=mesh.normal
    un,vn=np.sum(ul*n,axis=-1),np.sum(ur*n,axis=-1)
    lam=np.maximum(np.abs(un),np.abs(vn))+np.sqrt(p.cs2)
    F=.5*(a*un+b*vn-lam*(b-a))
    # common geodesic momentum flux; pressure correction uses local reconstructed
    # pressure as reference so uniform or hydrostatic rest is preserved exactly.
    jump=b[:,None]*ur-a[:,None]*ul
    diff=lam[:,None]*jump
    if p.shear_aware:
        normal_jump=np.sum(jump*n,axis=1)[:,None]*n
        diff=lam[:,None]*normal_jump+np.maximum(np.abs(un),np.abs(vn))[:,None]*(jump-normal_jump)
    M=.5*((a*un)[:,None]*ul+(b*vn)[:,None]*ur-diff)
    P=.5*p.cs2*(a+b)
    Ml=M+(P-p.cs2*a)[:,None]*n
    Mr=M+(P-p.cs2*b)[:,None]*n
    return F,transport(Ml,mesh.mid,mesh.xyz[l]),transport(Mr,mesh.mid,mesh.xyz[r])

def energy(q,z,mesh,p):
    s=q[:,0]; ke=np.sum(q[:,1:]**2,axis=-1)/(2*s)
    return float(np.sum(mesh.area*(ke+p.cs2*s*np.log(s)+p.g*z*s)))

def step(q,z,mesh,p,dt,ledger=None):
    if dt<=0 or p.temperature<=0 or p.drag<0 or not 0<p.cfl<=.45:raise ValueError("step input")
    F,Ml,Mr=face_flux(q,z,mesh,p)
    L=mesh.length
    nxt=q+dt/mesh.area[:,None]*mesh.accumulate(np.column_stack((-F,-Ml))*L[:,None],np.column_stack((F,Mr))*L[:,None])
    if not np.all(np.isfinite(nxt)) or np.min(nxt[:,0])<=0:raise ValueError("nonfinite/nonpositive")
    # tiny roundoff in tangent projection; exact local inertial rotation then drag
    mom=nxt[:,1:];mom=mom-np.sum(mom*mesh.xyz,axis=-1)[:,None]*mesh.xyz
    nxt[:,1:]=mom
    if ledger is not None:
        before=energy(nxt,z,mesh,p); ledger["horizontal_change"]+=before-energy(q,z,mesh,p)
        ledger["drag_loss"]+=float(np.sum(mesh.area*np.sum(mom*mom,axis=1)/(2*nxt[:,0]))*(-np.expm1(-2*p.drag*dt)))
    f=2*p.rotation*mesh.xyz[:,2]
    angle=f*dt; d=np.exp(-p.drag*dt)
    nxt[:,1:]=d*(np.cos(angle)[:,None]*mom-np.sin(angle)[:,None]*np.cross(mesh.xyz,mom))
    return nxt,F

def run(q,z,mesh,p,seconds,callback=None):
    q=np.asarray(q,float).copy();z=np.asarray(z,float)
    if q.shape!=(mesh.n,4) or z.shape!=(mesh.n,) or np.min(q[:,0])<=0 or not np.all(np.isfinite(q)) or not np.all(np.isfinite(z)) or seconds<0:raise ValueError("initial state")
    if np.max(np.abs(np.sum(q[:,1:]*mesh.xyz,axis=-1)))>1e-8*np.max(np.abs(q)):raise ValueError("non-tangent initial momentum")
    t=0.;steps=0;min_sigma=float(q[:,0].min());peak=0.;energy0=energy(q,z,mesh,p);ledger={"horizontal_change":0.,"drag_loss":0.}
    while t<seconds:
        dt=min(dt_bound(q,mesh,p),seconds-t)
        nxt,F=step(q,z,mesh,p,dt,ledger=ledger)
        if callback:callback(q,nxt,F*mesh.length,dt,mesh)
        q=nxt;t+=dt;steps+=1;min_sigma=min(min_sigma,float(q[:,0].min()))
        peak=max(peak,float(np.max(np.linalg.norm(q[:,1:],axis=-1)/q[:,0])))
        if steps>1_000_000:raise ValueError("runtime guard")
    E=energy(q,z,mesh,p)
    return q,dict(steps=steps,min_sigma=min_sigma,peak_speed=peak,energy0=energy0,energy1=E,**ledger,energy_residual=(E-energy0)-ledger["horizontal_change"]+ledger["drag_loss"])
