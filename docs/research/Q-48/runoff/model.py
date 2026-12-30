"""Finite-volume surface-water research. Closed crop, hydrostatic head, conditional
friction, no imposed precipitation, no IX integration. Volumes m³, lengths m."""
import numpy as np, math,time
from dataclasses import dataclass
G=3.71;RHO=1000.;R=3396190.
@dataclass(frozen=True)
class Friction:
    nu:float=1.5e-6
    n:float=.0545
    g:float=G
    def __post_init__(self):
        if not all(math.isfinite(x) and x>0 for x in (self.nu,self.n,self.g)):raise ValueError('positive friction and gravity required')

def speed(h,s,p):
    """Stable positive solution of optional additive linear viscous/Manning drag.
    g h S = 3 nu U / h + g n^2 U^2 / h^(1/3).
    Reproduces laminar and rough-flow limiting formulas, uncalibrated transition."""
    h=np.asarray(h,float);s=np.asarray(s,float)
    h0=np.maximum(h,1e-300)
    # Multiply equation by h, avoiding singular 1/h at dry/tiny cells.
    a=3*p.nu;b=p.g*h0*h0*np.maximum(s,0)
    c=p.g*p.n*p.n*h0**(2/3)
    return np.where((h>0)&(s>0),2*b/(a+np.sqrt(a*a+4*c*b)),0.)

class Grid:
    def __init__(self,z,area,dx,dy,valid=None):
        self.z=np.asarray(z,float);self.shape=self.z.shape;h,w=self.shape
        self.area=np.broadcast_to(np.asarray(area,float),self.shape).ravel().copy()
        self.valid=np.isfinite(self.z) if valid is None else np.asarray(valid,bool)&np.isfinite(self.z)
        self.z=self.z.ravel();self.dx=np.broadcast_to(np.asarray(dx,float),(h,)).copy();self.dy=float(dy)
        if not (len(self.shape)==2 and self.valid.shape==self.shape and np.any(self.valid) and np.all(np.isfinite(self.area)&(self.area>0)) and np.all(np.isfinite(self.dx)&(self.dx>0)) and math.isfinite(self.dy) and self.dy>0):raise ValueError('grid geometry')
        self.z0=float(np.min(self.z[self.valid.ravel()]));self.z=np.where(self.valid.ravel(),self.z-self.z0,0.)
        inds=np.arange(h*w).reshape(h,w);self.colors=[]
        # Disjoint horizontal/vertical face colors. No diagonal shortcut.
        for axis in (1,0):
            for parity in (0,1):
                if axis==1:
                    a=inds[:,parity:w-1:2].ravel();b=a+1;dist=self.dx[a//w];width=np.full(a.size,self.dy)
                else:
                    a=inds[parity:h-1:2,:].ravel();b=a+w;dist=np.full(a.size,self.dy);width=(self.dx[a//w]+self.dx[b//w])/2
                good=self.valid.ravel()[a]&self.valid.ravel()[b]
                self.colors.append(tuple(x[good] for x in (a,b,dist,width)))
        border=np.zeros((h,w),bool);border[[0,-1],:]=True;border[:,[0,-1]]=True
        self.edge=border.ravel()&self.valid.ravel()
    @classmethod
    def rectangular(cls,z,dx=1.,dy=1.,valid=None):
        return cls(z,dx*dy,dx,dy,valid)

def state_energy(g,v):
    """Hydrostatic PE/(rho*g), relative to grid minimum. No kinetic/phase energy."""
    return float(np.sum(g.z*v+.5*v*v/g.area))

def face_step(g,v,color,dt,p):
    a,b,d,w=color
    # Compute differences before adding head to large absolute elevations.
    za,zb=g.z[a],g.z[b];ha,hb=v[a]/g.area[a],v[b]/g.area[b]
    dh=(za-zb)+(ha-hb);forward=dh>0
    src=np.where(forward,a,b);dst=np.where(forward,b,a);D=np.abs(dh)
    hs=np.where(forward,ha,hb)
    over=hs-np.maximum(0,g.z[dst]-g.z[src])
    active=(D>0)&(over>0)&(v[src]>0)
    src,dst,D,over,d,w=(x[active] for x in (src,dst,D,over,d,w))
    if not len(src):return {'move':0.,'uphill':0.,'D':0.,'faces':0,'Re':0.,'max_slope':0.,'max_Fr':0.}
    As,Ad=g.area[src],g.area[dst]
    # paired BE: x=dt q(h_after, head_after) on [0, min(stock, equilibrium)].
    # q monotonically decreases with x: implicit root brackets physical non-reversal.
    q0=w*over*speed(over,D/d,p)
    eq=D/(1/As+1/Ad)
    hi=np.minimum(np.minimum(v[src],eq),np.minimum(over*As,q0*dt))
    lo=np.zeros_like(hi)
    for _ in range(37):
        x=(lo+hi)/2
        h=np.maximum(0,over-x/As);head=np.maximum(0,D-x*(1/As+1/Ad))
        f=x-dt*w*h*speed(h,head/d,p)
        lo=np.where(f<0,x,lo);hi=np.where(f>=0,x,hi)
    x=(lo+hi)/2
    # Use the actually representable subtraction as transfer, not un-debited tiny creation.
    old=v[src].copy();old_dst=v[dst].copy()
    # Use a common representable quantum on both endpoints. Rounding toward
    # zero is essential near lake equilibrium when eq is smaller than source ULP.
    quantum=np.maximum(np.spacing(old),np.spacing(old_dst+x))
    x=np.floor(x/quantum)*quantum
    new=old-x;new_dst=old_dst+x;debit=old-new;credit=new_dst-old_dst
    # Last-bit mismatch in destination addition is unavoidable in binary64.
    # Do NOT discard an otherwise valid flow because its reconstructed credit
    # differs at the last bit (causes timestep-dependent artificial pinning).
    # Only reduce candidate if representable debit exceeds physical bracket.
    same=(debit<=eq)&(debit<=over*As)
    debit=np.where(same,debit,0.);v[src]=old-debit;v[dst]=old_dst+debit
    # Signed discrete PE decrease for each disjoint pair; no hydrostatic overshoot.
    diss=D*debit-.5*debit*debit*(1/As+1/Ad)
    if np.min(diss,initial=0)<-1e-10*max(1.,float(np.max(D*debit,initial=0))):raise AssertionError('head-energy increase')
    if np.any(debit>eq+1e-12*np.maximum(1,eq)) or np.any(debit<0):raise AssertionError('reversal')
    uphill=g.z[dst]>g.z[src]
    # Actual transfer to higher bed only if initial surface overtops target bed.
    if np.any(uphill&(debit>0)&(over<=0)):raise AssertionError('uphill without overtopping')
    u=speed(over,D/d,p)
    return {'move':float(debit.sum()),'uphill':float(debit[uphill].sum()),'D':float(diss.sum()),'faces':int(np.count_nonzero(debit)),'Re':float(np.max(u*over/p.nu,initial=0)),'max_slope':float(np.max(D/d,initial=0)),'max_Fr':float(np.max(u/np.sqrt(p.g*over),initial=0))}

def evolve(g,initial,p=Friction(),duration_s=3600.,dt_s=60.,*,mobile=True,infiltration_area=None,infiltration_rate=0.,infiltration_capacity=None,evaporation_area=None,evaporation_rate=0.,evaporation_capacity=None,record=8,reverse=False,mask=None):
    v=np.asarray(initial,float).ravel().copy()
    if v.shape!=g.area.shape or not np.all(np.isfinite(v)&(v>=0)) or np.any(v[~g.valid.ravel()]!=0):raise ValueError('initial finite volume')
    if not math.isfinite(duration_s) or not math.isfinite(dt_s) or duration_s<0 or dt_s<=0:raise ValueError('time')
    if not all(math.isfinite(x) and x>=0 for x in (infiltration_rate,evaporation_rate)):raise ValueError('sink rate')
    def inp(a):
        if a is None:return np.zeros(v.shape)
        a=np.broadcast_to(np.asarray(a,float),g.shape).ravel().copy()
        if not np.all(np.isfinite(a)&(a>=0)) or np.any(a[~g.valid.ravel()]!=0):raise ValueError('sink')
        return a
    ia,ic=inp(infiltration_area),inp(infiltration_capacity);ea,ec=inp(evaporation_area),inp(evaporation_capacity)
    if np.any(ia>g.area) or np.any(ea>g.area):raise ValueError('contact area exceeds cell')
    I=np.zeros_like(v);E=np.zeros_like(v);start=float(v.sum());t=0;step=0;clock=time.perf_counter();Diss=0.;sinkPE=0.;gross=0.;uphill=0.;faces=0;Re=0.;Smax=0.;Frmax=0.;rows=[];mask=np.asarray(mask,bool).ravel() if mask is not None else None
    if mask is not None and mask.shape!=v.shape:raise ValueError('basin mask')
    pe0=state_energy(g,v);targets=np.linspace(0,duration_s,record+1)
    def row():
        s=float(v.sum());return dict(time_s=t,liquid_m3=s if mobile else 0.,immobile_m3=0. if mobile else s,infiltrated_m3=float(I.sum()),evaporated_m3=float(E.sum()),edge_stock_m3=float(v[g.edge].sum()),outside_initial_basin_m3=float(v[~mask].sum()) if mask is not None else None,max_depth_m=float(np.max(v/g.area,initial=0)),net_beyond_source_m3=float(v[np.asarray(initial).ravel()==0].sum()),positive_cells=int(np.count_nonzero(v)),gross_transport_m3=gross,uphill_bed_transport_m3=uphill,PE_reduction_J=p.g*RHO*Diss,removed_PE_J=p.g*RHO*sinkPE,volume_residual_m3=s+float(I.sum()+E.sum())-start,PE_residual_J=p.g*RHO*(state_energy(g,v)+Diss+sinkPE-pe0))
    rows.append(row())
    for target in targets[1:]:
        while t<target-1e-12:
            dt=min(dt_s,target-t)
            if mobile:
                # A pairwise BE sweep, mirrored order on alternate steps to expose lattice/ordering effects.
                colors=g.colors if (step%2==0)^reverse else g.colors[::-1]
                for color in colors:
                    a=face_step(g,v,color,dt,p);Diss+=a['D'];gross+=a['move'];uphill+=a['uphill'];faces+=a['faces'];Re=max(Re,a['Re']);Smax=max(Smax,a['max_slope']);Frmax=max(Frmax,a['max_Fr'])
                # Separate sink bookkeeping; declared contact area and finite capacities.
                # Prioritize infiltration then evaporation as stated split, not competition law.
                for stock,capacity,contact,rate in ((I,ic,ia,infiltration_rate),(E,ec,ea,evaporation_rate)):
                    old=v.copy();x=np.minimum(v,np.minimum(np.maximum(0,capacity-stock),contact*rate*dt));v-=x;x=old-v
                    stock+=x;sinkPE+=float(np.sum(g.z*x+(old*old-v*v)/(2*g.area)))
                if np.any(v<0):raise AssertionError('negative volume')
            t+=dt;step+=1
        rows.append(row())
    return dict(duration_s=duration_s,dt_s=dt_s,steps=step,initial_volume_m3=start,max_Re_h=Re,max_surface_gradient=Smax,max_Fr=Frmax,transfers=faces,max_abs_volume_residual_m3=max(abs(r['volume_residual_m3']) for r in rows),max_abs_PE_residual_J=max(abs(r['PE_residual_J']) for r in rows),seconds=time.perf_counter()-clock,rows=rows,final=v.reshape(g.shape),infiltration=I.reshape(g.shape),evaporation=E.reshape(g.shape))
