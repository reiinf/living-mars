"""Independent actual planar EC identity for derived frozen mixture (not Q43 active integration)."""
import json,numpy as np
from oracle import *
from dataclasses import dataclass
@dataclass
class P:
    cp:float=846.; R:float=188.9; cpv:float=1871.5; Rv:float=461.5;ci:float=1500.;Ls:float=2.834e6;tref:float=180.;href:float=2341234.5;g:float=3.71
    @property
    def Lv0(self):return self.Ls-(self.cpv-self.ci)*self.tref
p=P();rng=np.random.default_rng(4332)
def single():
    d=LD(10**rng.uniform(-1,3));v=LD(10**rng.uniform(-9,0));i=LD(rng.choice([0,10**rng.uniform(-4,0)]));s=d+v+i
    T=LD(rng.uniform(156,249));u=np.array(rng.normal(0,40,3),dtype=LD)
    C=p.cp*d+p.cpv*v+p.ci*i;E=C*T+p.Lv0*v+p.href*(v+i)+s*np.sum(u*u)/2
    return np.r_[s,s*u,E,v+i,v].astype(LD)
maxerr=0.;mindiss=1e20;maxcons=0.;maxgauge=0.;N=1000
for k in range(N):
    a,b=single(),single();n=np.array(rng.normal(size=3),dtype=LD);n/=np.sqrt(n@n)
    f=planar_ec(a,b,p,n);dw=gradient_area(a,p)-gradient_area(b,p) # eta right-left
    dpsi=entropy_potential(b,p,n)-entropy_potential(a,p,n)
    scale=max(LD(1),abs(dw@f),abs(dpsi),np.sum(abs(dw*f)))
    err=abs(dw@f-dpsi)/scale;maxerr=max(maxerr,float(err))
    diss=dw@(b-a)
    mindiss=min(mindiss,float(diss))
    aa=planar_ec(a,a,p,n);s,u,d,v,i,C,rd,rv,R,h,T=primitives(a,p);un=u@n
    physical=a*un;physical[1:4]+=R*T*n;physical[4]+=R*T*un
    maxcons=max(maxcons,float(np.max(abs(aa-physical)/np.maximum(1,abs(physical)))))
    p2=P(href=-1000000.);ag=a.copy();bg=b.copy();ag[4]+=(p2.href-p.href)*ag[5];bg[4]+=(p2.href-p.href)*bg[5]
    fg=planar_ec(ag,bg,p2,n);fg[4]-=(p2.href-p.href)*fg[5]
    maxgauge=max(maxgauge,float(np.max(abs(fg-f)/np.maximum(1,abs(f)))))
assert maxerr<1e-12 and maxcons<1e-11 and mindiss>=0 and maxgauge<1e-11
print(json.dumps(dict(cases=N,max_entropy_pair_relative=maxerr,min_convexity_dissipation=mindiss,max_consistent_flux_relative=maxcons,max_reference_shift_relative=maxgauge),indent=2))
