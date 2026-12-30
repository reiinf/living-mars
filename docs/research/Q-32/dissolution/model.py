"""Finite conditional isothermal Q28 piston with reversible molecular CO2 dissolution.
No charge chemistry or latent/solution heat. Vent is outward-only to finite collected
inventory against specified exterior load, not a replenishing open atmosphere.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'Q-28'))
from solver import Column
from math import sqrt,isfinite,log10
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
R=8.31446261815324
# Q24 empirical.mjs warmSeries, Harned-Davis 1943 (m, A,D,C).
rows=[[0,2385.73,14.0184,.0152642],[.2,2347.16,13.8090,.0149259],
 [.5,2309.60,13.6316,.0146492],[1,2195.84,12.9875,.0136050],
 [2,1912.43,11.2968,.0108268],[3,1622.96,9.5253,.0078770]]
def henry(T,m):
    if not (0<=T-273.15<=50 and 0<=m<=3):raise ValueError('outside warm support')
    j=next(j for j,r in enumerate(rows) if r[0]>=m)
    f=lambda r:r[1]/T-r[2]+r[3]*T
    if not j:return 10**f(rows[0])/101325
    a,b=rows[j-1],rows[j];w=(m-a[0])/(b[0]-a[0])
    return 10**((1-w)*f(a)+w*f(b))/101325

def solve(c,T,w,s,y0,t,rate,initial_aq=0.,rtol=2e-8):
    c.check()
    if not all(isfinite(x) for x in [T,w,s,y0,t,initial_aq]) or not(0<y0<=1 and w>0 and s>=0 and t>=0 and initial_aq>=0):raise ValueError('inputs')
    if rate!='equilibrium' and (not isfinite(rate) or rate<0):raise ValueError('rate')
    if abs((w+s)/c.rho-c.donor)>1e-10:raise ValueError('donor mismatch')
    H=henry(T,s/w/.05844277); N=c.p0*c.gas/(R*T)
    # fixed total C matched across initial partitions; transferring C to donor lowers p_g(0).
    C0=y0*N; I0=(1-y0)*N
    if initial_aq>C0:raise ValueError('more initial carbon than total')
    cap=min(c.cap,c.gas*(1-1e-7)); xmax=(cap/c.gas)**2
    coef=2*c.k*c.A*c.A*c.theta/(c.mu*c.gas**2)
    def state(z):
        v=c.gas*sqrt(max(0,min(z[0],xmax)));vg=c.gas-v
        mass=w*v/c.donor; donorC=initial_aq*(1-v/c.donor)
        available=C0-donorC-z[1]
        inert=I0-z[2]; kappa=H*R*T*mass/vg
        D=available*kappa/(1+kappa) if rate=='equilibrium' else initial_aq-donorC+z[3]
        cg=available-D
        return v,mass,donorC,D,cg,inert,cg*R*T/vg,inert*R*T/vg
    def rhs(_,z):
        v,m,dc,D,cg,i,pC,pI=state(z);p=pC+pI
        dx=coef*max(0.,c.drive(v)+c.p0-p) if c.connected and c.k>0 and v<cap else 0.
        # gas vent nRT flow = G*(p^2 - p0^2) for OUTWARD check-valve.
        vent=c.G*max(0.,(p-c.p0)*(p+c.p0))/(R*T)
        return [dx,vent*max(0.,pC)/p if p>0 else 0.,vent*max(0.,pI)/p if p>0 else 0.,
                0. if rate=='equilibrium' else rate*(H*max(pC,0)*m-D)]
    def end(_,z):return z[0]-xmax
    end.terminal=True;end.direction=1
    z=[0.,0.,0.,0.];elapsed=0.;reason='elapsed'
    if t and cap>0 and (c.connected and c.k>0):
        r=solve_ivp(rhs,[0,t],z,method='Radau',rtol=rtol,atol=[rtol*1e-3,rtol*1e-4*N,rtol*1e-4*N,rtol*1e-4*N],events=end)
        if not r.success:raise RuntimeError(r.message)
        z=r.y[:,-1];elapsed=float(r.t[-1]);reason='capacity' if len(r.t_events[0]) else 'elapsed'
    else:elapsed=t
    v,m,dc,D,cg,i,pC,pI=state(z);p=pC+pI
    if min(dc,D,cg,i,z[1],z[2]) < -N*1e-8:raise RuntimeError('negative inventory')
    return dict(volume_m3=v,water_kg=m,salt_kg=s*v/c.donor,donor_water_kg=w-m,donor_salt_kg=s*(1-v/c.donor),
                gasCO2_mol=cg,gasInert_mol=i,aq_pore_CO2_mol=D,aq_donor_CO2_mol=dc,ventCO2_mol=float(z[1]),ventInert_mol=float(z[2]),
                pressure_Pa=p,pCO2_Pa=pC,seconds=elapsed,reason=reason,
                residual_C_mol=float(C0-cg-D-dc-z[1]),residual_inert_mol=float(I0-i-z[2]),
                total_C_mol=C0,total_inert_mol=I0,henry_mol_kg_Pa=H)
def equilibrium_bound(c,T,w,s,y0):
    H=henry(T,s/w/.05844277);N=c.p0*c.gas/(R*T)
    cap=min(c.cap,c.gas*(1-1e-7))
    def f(v):
        V=c.gas-v;W=w*v/c.donor;C=y0*N
        P=R*T*((1-y0)*N/V+C/(V+H*R*T*W))
        return c.drive(v)+c.p0-P
    if f(cap)>=0:return cap
    return brentq(f,0,cap,xtol=1e-16)
