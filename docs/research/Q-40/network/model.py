"""Finite-volume, explicitly hypothetical pore-water network. No geographical parameters.
Energy reference: liquid water, salt, dry rock and free CO2 at 0 C; dissolved CO2
reference -20000 J/mol and sensible 29 J/mol/K (Q34/Q38 conditional convention).
Hydraulic potential is dimensionless, not pressure; mechanical work is not modelled.
"""
from dataclasses import dataclass, replace
from math import fsum
CW,CI,CS,LF,RW,RI,RS,CD,HD=4180.,2100.,850.,334000.,1000.,917.,2160.,29.,-20000.
MW=.05844277
MAX_MOLALITY=3. # Conditional Q34 support ceiling; not NaCl precipitation threshold.
@dataclass(frozen=True)
class Node:
    w:float; s:float; D:float; E:float; V:float; C:float; z:float=0.
@dataclass(frozen=True)
class Edge:
    a:int; b:int; G:float; K:float; vulnerable:float=.1

def salt_wt(t):
    x=-t
    if not 0<=x<=15: raise ValueError('liquidus outside assumed -15..0C range')
    return (1.78*x-.0442*x*x+.000557*x*x*x)/100

def phase(n,freeze=True):
    w,s,D,E,C=n.w,n.s,n.D,n.E,n.C
    if min(w,s,D,C)<-1e-12 or n.V<=0 or C<=0: raise ValueError('inventory')
    E0=E-HD*D; cap=C+CW*w+CS*s+CD*D
    t=E0/cap; i=0.
    if freeze and w>0 and t<0:
        if s<=0:
            i=min(w,-E0/LF); t=(E0+LF*i)/(cap+(CI-CW)*i)
        else:
            def ice(x):
                f=salt_wt(x)
                return max(0.,w-s*(1-f)/f) if f>0 else 0.
            def U(x):
                ix=ice(x)
                return (cap+(CI-CW)*ix)*x-LF*ix
            if t < -15 or s/(w+s)<salt_wt(t):
                lo,hi=-15.,0.
                if U(lo)>E0+1e-8: raise ValueError('cold phase outside model')
                for _ in range(44):
                    m=(lo+hi)/2
                    if U(m)<E0:lo=m
                    else:hi=m
                t=(lo+hi)/2;i=ice(t)
    if not -15.000001<=t<=20.: raise ValueError('temperature outside model')
    liquid=w-i; v=liquid/RW+i/RI+s/RS
    if v>n.V+1e-11: raise ValueError('void overfilled')
    mobile=liquid>1e-15
    molality=s/liquid/MW if mobile else None
    if mobile and molality>MAX_MOLALITY+1e-10: raise ValueError('outside conditional concentration support; no precipitation law')
    return dict(t=t,ice=i,liquid=liquid,v=v,void=n.V-v,liquid_volume=liquid/RW+s/RS if mobile else 0.,
                Echeck=(cap+(CI-CW)*i)*t-LF*i+HD*D, molality=molality,
                mobile_s=s if mobile else 0., mobile_D=D if mobile else 0.,
                immobile_s=0. if mobile else s, immobile_D=0. if mobile else D,
                residual_flag=not mobile and (s>0 or D>0))

def make(w,s,D,T,V,C,z=0.,freeze=True):
    # construct state at given T and equilibrium ice; pure water at 0 starts all liquid.
    f=salt_wt(T) if freeze and T<0 else 0.
    i=max(0.,w-s*(1-f)/f) if f else 0.
    E=(C+CW*(w-i)+CI*i+CS*s+CD*D)*T-LF*i+HD*D
    n=Node(w,s,D,E,V,C,z);phase(n,freeze);return n

def totals(nodes): return {k:fsum(getattr(n,k) for n in nodes) for k in ('w','s','D','E','V','C')}

def aperture(edge,nodes,states):
    # Conditional vulnerable throat volume at each adjoining cell, not a measured network.
    # Half of local ice is not arbitrarily transferred into throat: this is a response factor only.
    if edge.vulnerable<=0:raise ValueError('vulnerable fraction must be positive')
    def p(i):return max(0.,1-states[i]['ice']/RI/(nodes[i].V*edge.vulnerable))
    return min(p(edge.a),p(edge.b))**2

def step(nodes,edges,dt,freeze=True):
    if dt<=0:raise ValueError('dt')
    ss=[phase(n,freeze) for n in nodes]; m=len(nodes)
    head=[n.z+a['liquid_volume']/n.V for n,a in zip(nodes,ss)]
    out=[0.]*m; inv=[0.]*m; heat_degree=[0.]*m; hydraulic_degree=[0.]*m; trial=[]; af=[]
    for e in edges:
        a,b=e.a,e.b
        if a==b or min(e.G,e.K)<0:raise ValueError('edge')
        x=aperture(e,nodes,ss) if freeze else 1.;af.append(x)
        flux=dt*e.G*x*(head[a]-head[b]); src,dst=(a,b) if flux>=0 else (b,a)
        L=ss[src]['liquid']; amount=abs(flux) if L>1e-15 else 0.
        rs=nodes[src].s/L if L>1e-15 else 0.;rc=nodes[src].D/L if L>1e-15 else 0.
        # Reserve full-ice water volume even after cooling, and all salt's nominal volume.
        vkg=1/RI+rs/RS
        h=(CW+CS*rs+CD*rc)*ss[src]['t']+HD*rc
        trial.append((src,dst,amount,rs,rc,vkg,h));out[src]+=amount;inv[dst]+=amount*vkg
        heat_degree[a]+=e.K;heat_degree[b]+=e.K
        hydraulic_degree[a]+=e.G;hydraulic_degree[b]+=e.G
    dout=[min(1.,a['liquid']/x) if x else 1. for x,a in zip(out,ss)]
    din=[min(1.,max(0.,n.V-n.w/RI-n.s/RS)/x) if x else 1. for x,n in zip(inv,nodes)]
    # Explicit conductive substep stable even at minimum dry-solid heat capacity.
    if any(dt*x/n.C>.5 for x,n in zip(heat_degree,nodes)):raise ValueError('heat timestep too large')
    # For equal-composition, warm linear saturation head, dt*Gdeg*d(head)/dw<=1/2
    # puts the conservative hydraulic graph update in the nonnegative-spectrum bound
    # (Gershgorin discs of volume-scaled Laplacian: dt*lambda in [0,1]).
    # Use the maximum supported liquid specific volume and full unblocked G.
    # Changing concentration/ice is nonlinear: this guard does not prove its accuracy.
    vmax=1/RW+MAX_MOLALITY*MW/RS
    if any(dt*x*vmax/n.V>.5 for x,n in zip(hydraulic_degree,nodes)):raise ValueError('hydraulic timestep too large')
    d=[[0.,0.,0.,0.] for _ in nodes]; gross=0.; transfers=[]
    for src,dst,amt,rs,rc,vkg,h in trial:
        q=amt*min(dout[src],din[dst]); gross+=q;transfers.append(q)
        for k,val in enumerate((q,rs*q,rc*q,h*q)):d[src][k]-=val;d[dst][k]+=val
    for e in edges:
        h=dt*e.K*(ss[e.a]['t']-ss[e.b]['t']);d[e.a][3]-=h;d[e.b][3]+=h
    result=[replace(n,w=n.w+x[0],s=n.s+x[1],D=n.D+x[2],E=n.E+x[3]) for n,x in zip(nodes,d)]
    # numerical floor only for roundoff; error tracked by totals
    result=[replace(n,w=max(0.,n.w),s=max(0.,n.s),D=max(0.,n.D)) if min(n.w,n.s,n.D)>=-1e-12 else n for n in result]
    for n in result:
        if n.w/RI+n.s/RS>n.V+1e-11:raise AssertionError('reserved capacity')
        phase(n,freeze)
    return result,dict(gross_water=gross,edge_transfers=transfers,apertures=af)
