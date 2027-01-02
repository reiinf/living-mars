"""Finite-volume pore transport, finite Fe(II) shrinking grains, Q262 other-gas path.
All geometry and reaction parameters are conditional; no IX calibration.
Run from any directory (numpy/scipy). Use --quick for a short smoke test.
"""
import argparse, csv, dataclasses, hashlib, json, math, pathlib
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded

HERE=pathlib.Path(__file__).resolve().parent
LEDGER=HERE.parent/'Q-262/oxygen-ledger.csv'
G=3.71; MW=.0319988; R=8.314462618; DAY=86400.
DATA=list(csv.DictReader(LEDGER.open()))[:179]
AGES=np.array([float(x['day']) for x in DATA])
O2=np.array([float(x['o2KgM2']) for x in DATA]); M0=O2[0]
TARGET=float(DATA[-1]['boundO2KgM2'])
OTHER_M=np.array([float(x['pressure'])*100/G for x in DATA])-O2
OTHER_N=(O2/MW)*(1/(np.array([float(x['ppm']) for x in DATA])*1e-6)-1)
TEMP=np.array([float(x['temp'])+273.15 for x in DATA])
PO2=np.array([float(x['pO2'])*100 for x in DATA])
# Liberty Gusev Fe stoichiometric capacity (Q273 Morris et al. table 11).
FE_O=.163; F3=.28; MO=.0159994; MFE=.055845
CAP_PER_KG=FE_O*(1-F3)*(MO/2)/((1-F3)*(MFE+MO)+F3*(2*MFE+3*MO)/2)
# NIST standard enthalpies: illustrative 4 FeO(s) + O2(g) -> 2 Fe2O3(s).
# NOT the mineral-specific reaction enthalpy in the sampled mixed regolith.
HEAT_FE_PROXY=(2*825.5-4*272.04)*1e3/MW
PHI=.5; RHO_SOLID=3000.; TAU=3.
CAP_PER_VOLUME=CAP_PER_KG*RHO_SOLID*(1-PHI)
THAW_T=252.; THAW_DAY=float(np.interp(THAW_T,TEMP,AGES))
assert np.all(np.diff(TEMP)>0)
def air_props(t,m):
    om=float(np.interp(t,AGES,OTHER_M)); on=float(np.interp(t,AGES,OTHER_N))
    T=float(np.interp(t,AGES,TEMP)); P=G*(om+m); p=P*(m/MW)/(on+m/MW)
    return T,P,p,p*MW/(R*T)
assert max(abs(air_props(t,m)[2]-p) for t,m,p in zip(AGES,O2,PO2))<1e-10
def fuller(T,P,m1=31.9988,m2=44.0095,v1=16.6,v2=26.9):
    # Fuller-Schettler-Giddings correlation; m in g/mol, P in Pa.
    return 1e-7*T**1.75*math.sqrt(1/m1+1/m2)/((P/101325.)*(v1**(1/3)+v2**(1/3))**2)
def knudsen(T,r,M=MW):
    return 2*r/3*math.sqrt(8*R*T/(math.pi*M))
def dry_D(T,P,r):
    m=fuller(T,P); k=knudsen(T,r)
    return 1/(1/m+1/k)
@dataclass(frozen=True)
class Case:
    name:str
    geom:str='dry' # dry, ice, thawPlug, thawChannels, thinThawPlug
    radius_pore:float=10e-6
    radius_grain:float=100e-6
    depth:float=.03
    cap_depth:float=.002
    fraction:float=1.
    ks:float=1e-6
    Dprod:float=1e-12
    liquid_K:float=.03
    liquid_D:float=1e-9
    # Gas-equivalent intrinsic core k_s and product diffusivity include unknown
    # interface partitioning. Dprod positive; inf means no product resistance.
    obstruction:float=PHI/TAU
    external_film:float=0.
    init_shell:float=0. # fraction grain radius pre-existing INERT layer
    # no pre-existing oxidation counted in new ledger; shell removes finite cap.
    def validate(self):
        assert self.geom in ('dry','dryCap','ice','thawPlug','thawChannels','thinThawPlug','reactiveThawPlug')
        assert 0<self.cap_depth<self.depth and 0<self.radius_grain
        assert 0<=self.fraction<=1 and self.ks>=0 and self.Dprod>0
        assert 0<=self.init_shell<1 and self.radius_pore>0
        assert 0<self.liquid_K<=1 and self.liquid_D>0 and self.external_film>=0
        assert 0<=self.obstruction<=PHI

class Column:
    def __init__(self,C,n):
        C.validate(); self.C=C
        # Always split mesh at cap boundary, even in dry control. Thin cap
        # can refine independently without shifting boundary or water inventory.
        cap=C.cap_depth if C.geom!='thinThawPlug' else .0001
        nc=max(2,n//4); self.dz=np.r_[np.full(nc,cap/nc),np.full(n-nc,(C.depth-cap)/(n-nc))]
        self.n=n; self.nc=nc; self.cap_depth=cap
        self.z=np.cumsum(self.dz)-self.dz/2
        self.r=C.radius_grain; self.r0=self.r*(1-C.init_shell)
        self.grains=(C.fraction*(1-PHI)*self.dz)/(4*math.pi*self.r**3/3)
        self.cap=C.fraction*CAP_PER_VOLUME*self.dz*(self.r0/self.r)**3
        # Inert pre-oxidized cap: a finite shielding geometry, not all wet mineral
        # columns. The reactiveThawPlug contrast intentionally retains Fe(II).
        if C.geom not in ('dry','reactiveThawPlug'):
            self.grains[:nc]=0.; self.cap[:nc]=0.
        assert np.isclose(self.dz.sum(),C.depth,rtol=0,atol=1e-15)
    def phases(self,thawed):
        # Geometry family independent of IX: pre-existing cap, with specified
        # connected area. Disconnected ice has exactly zero O2 inventory.
        gas=np.ones(self.n); liq=np.zeros(self.n)
        if self.C.geom not in ('dry','dryCap'):
            if self.C.geom=='ice' or not thawed:
                gas[:self.nc]=0.
                if self.C.geom=='thawChannels':gas[:self.nc]=.2
            else:
                gas[:self.nc]=.2 if self.C.geom=='thawChannels' else 0.
                liq[:self.nc]=1-gas[:self.nc]
        return gas,liq
    def coeff(self,t,a,thawed):
        C=self.C; T,P,p,ca=air_props(t,max(a,0.))
        gas,liq=self.phases(thawed)
        # Parallel connected tube fractions, not empirical percolation law.
        diffus=C.obstruction*(gas*dry_D(T,P,C.radius_pore)+liq*C.liquid_D*C.liquid_K)
        # Concentration in gas units; liquid partitions instantly by K.
        vol=C.fraction*PHI*self.dz*(gas+liq*C.liquid_K)
        Gface=np.zeros(self.n+1)
        if diffus[0]>0:
            Gface[0]=C.fraction/(C.external_film+self.dz[0]/(2*diffus[0]))
        good=(diffus[:-1]>0)&(diffus[1:]>0)
        Gface[1:-1][good]=C.fraction/(self.dz[:-1][good]/(2*diffus[:-1][good])+self.dz[1:][good]/(2*diffus[1:][good]))
        return vol,Gface,ca,gas,liq,P,T
    def rates(self,b,gas,liq):
        C=self.C
        if C.ks==0 or C.fraction==0:return np.zeros(self.n)
        # Spherical shrinking-core resistance evaluated at current core radius.
        rem=np.maximum(0.,1-np.divide(np.maximum(0.,b),self.cap,out=np.ones_like(b),where=self.cap>0))
        core=self.r0*np.cbrt(rem)
        rate=np.zeros(self.n)
        idx=(core>0)&((gas+liq)>0)
        u=core[idx]
        resistance=1/(C.ks*u*u)
        if math.isfinite(C.Dprod):resistance+=((self.r-u)/(u*self.r))/C.Dprod
        # Wet and dry interfaces have same generous intrinsic gas-equivalent k;
        # liquid already supplies O2 through the pore resistance. For partially
        # ice-filled cells, scale exposed fraction with connected pore fraction.
        # This is conditional contact geometry, not an empirical saturation law.
        rate[idx]=4*math.pi*self.grains[idx]*(gas[idx]+liq[idx])/resistance
        return rate
    def rhs(self,thawed):
        def calc(t,y):
            n=self.n; a=y[0]; m=y[1:n+1]; b=y[n+1:]
            vol,g,ca,gas,liq,P,T=self.coeff(t,a,thawed)
            c=np.divide(m,vol,out=np.zeros_like(m),where=vol>0)
            # Signed concentration allowed for integrator trial states only.
            # Physical ledger monitored without clipping accepted output.
            flux=np.r_[g[0]*(ca-c[0]),g[1:-1]*(c[:-1]-c[1:]),0.]
            bind=self.rates(b,gas,liq)*c
            return DAY*np.r_[-flux[0],flux[:-1]-flux[1:]-bind,bind]
        return calc

    def advance_grains(self,old,c,h,gas,liq):
        """Exact constant-concentration spherical exposure integration.
        Solve cubic monotone dose in radial decrement using safeguarded Newton.
        Returns binding increment and derivative wrt final concentration.
        """
        C=self.C
        if C.ks==0 or C.fraction==0:return np.zeros(self.n),np.zeros(self.n)
        contact=gas+liq
        u0=np.cbrt(np.maximum(0.,1-np.divide(old,self.cap,out=np.ones_like(old),where=self.cap>0)))
        target=np.maximum(c,0.)*h
        coeff=np.divide(3*self.cap,4*math.pi*self.grains*contact,out=np.zeros(self.n),where=(contact>0)&(self.grains>0))
        A=1/(C.ks*self.r0**2)
        B=0. if math.isinf(C.Dprod) else 1/(self.r0*C.Dprod)
        D=0. if math.isinf(C.Dprod) else 1/(self.r*C.Dprod)
        # dose(v), v radial decrement from u0, factored polynomial for tiny v.
        def dose(v):
            return coeff*v*(A+u0*(B-D*u0)+v*(D*u0-B/2)-D*v*v/3)
        capDose=dose(u0)
        active=(contact>0)&(u0>0)&(target<capDose)&(target>0)
        v=np.where((contact>0)&(target>=capDose),u0,0.)
        den=coeff*(A+u0*(B-D*u0))
        v[active]=np.clip(target[active]/den[active],0,u0[active])
        if B:
            lo=np.zeros(self.n); hi=u0.copy()
            for it in range(24):
                err=dose(v)-target
                # only stop when residual relative to local dose is small;
                # no global dose tolerance hiding slowly reacting grains.
                done=(np.abs(err)<=1e-12*np.maximum(target,1e-300))
                active&=~done
                if not np.any(active):break
                lo=np.where(active&(err<0),v,lo)
                hi=np.where(active&(err>=0),v,hi)
                u=u0-v
                slope=coeff*(A+u*(B-D*u))
                new=v-np.divide(err,slope,out=np.zeros_like(v),where=slope>0)
                bad=(new<=lo)|(new>=hi)|~np.isfinite(new)
                new=np.where(bad,(lo+hi)/2,new)
                v=np.where(active,new,v)
            # If a very stiff case has not converged, robust bisection.
            if np.any(active):
                for it in range(48):
                    v=np.where(active,(lo+hi)/2,v)
                    err=dose(v)-target
                    lo=np.where(active&(err<0),v,lo)
                    hi=np.where(active&(err>=0),v,hi)
                assert np.all(np.abs(dose(v)[active]-target[active])<=1e-8*target[active]+1e-20)
        inc=self.cap*v*(3*u0*u0-3*u0*v+v*v)
        inc=np.minimum(np.maximum(0,self.cap-old),inc)
        deriv=h*self.rates(old+inc,gas,liq)
        return inc,deriv
    def implicit_step(self,t,h,y,thawed):
        """Conservative fully implicit pore/air concentrations, exact grain
        exposure at end concentration. P-dependent conductance evaluated at
        old atmospheric O2; other-gas/T path evaluated at end time.
        """
        n=self.n; air=y[0]; oldM=y[1:n+1]; oldB=y[n+1:]; ds=h*DAY
        V,g,ca,gas,liq,_,T=self.coeff(t+h,air,thawed)
        # Invert c_air(a) analytically: a is the positive root of a quadratic.
        om=float(np.interp(t+h,AGES,OTHER_M)); on=float(np.interp(t+h,AGES,OTHER_N))
        def air_inverse(c):
            x=max(0.,c)*R*T/G
            b=om-x/MW
            a=2*x*on/(b+math.sqrt(b*b+4*x*on))
            # derivative of a^2+(om-x/MW)a-x*on=0
            da=(on+a/MW)*R*T/G/(2*a+b)
            return a,da
        q=np.r_[ca,np.divide(oldM,V,out=np.zeros_like(V),where=V>0)]
        # For concentration zero or disconnected cells use identity equation.
        iced=(V==0)
        diag=np.r_[0.,V+ds*(g[:-1]+g[1:])]
        diag[1:][iced]=1.
        off=-ds*g[:-1]
        ab=np.zeros((3,n+1)); ab[0,1:]=off; ab[2,:-1]=off
        max_res=0.; count=0
        def residual(q,updateMatrix):
            a,da=air_inverse(q[0])
            inc,deriv=self.advance_grains(oldB,q[1:],ds,gas,liq)
            flux=ds*g[:-1]*np.diff(-q)
            res=np.r_[a-air+flux[0],V*q[1:]-oldM+inc-flux+np.r_[flux[1:],0.]]
            res[1:][iced]=q[1:][iced]
            if updateMatrix:
                ab[1]=diag; ab[1,0]=da+ds*g[0]; ab[1,1:]+=deriv
            return res,a,inc
        for it in range(35):
            f,a,inc=residual(q,True); residualNorm=float(np.max(np.abs(f))); count+=1
            if residualNorm<1e-13:
                break
            step=solve_banded((1,1),ab,-f,check_finite=False)
            weight=1.
            for ls in range(36):
                candidate=q+step*weight
                if np.min(candidate)>=-1e-20:
                    candidate=np.maximum(candidate,0)
                    nf,_,_=residual(candidate,False)
                    if np.max(np.abs(nf))<residualNorm:
                        q=candidate; break
                weight*=.5
            else:
                if residualNorm<2e-11:break
                raise RuntimeError(f'{self.C.name} Newton line search stalled at day={t:g}, residual={residualNorm:g}')
        else:raise RuntimeError(f'{self.C.name} Newton did not converge day={t:g}')
        f,a,inc=residual(q,False)
        z=np.r_[a,V*q[1:],oldB+inc]
        rawMass=float(z.sum()-y.sum())
        assert abs(rawMass)<3e-10
        # The nonlinear residual closes same shared faces. Route any tiny
        # round-off closure remainder to the atmospheric stock, not iron.
        z[0]+=M0-float(z.sum())
        assert np.min(z)>=-1e-14 and np.all(z[n+1:]>=oldB-1e-15)
        assert np.all(z[n+1:]<=self.cap+1e-14)
        return z,count,abs(rawMass),float(np.max(np.abs(f)))
    def run_implicit(self,dt=.25,end=178.):
        n=self.n; y=np.zeros(2*n+1); y[0]=M0
        # All daily outputs exact by splitting steps; include thaw boundary.
        bounds=np.unique(np.r_[np.arange(0.,end+dt/2,dt),np.arange(math.floor(end)+1),end,
                      [THAW_DAY] if self.C.geom not in ('dry','dryCap','ice') and end>THAW_DAY else []])
        bounds=bounds[(bounds>=0)&(bounds<=end)]
        times=[0.]; rows=[y.copy()]; nt=0; rawRes=0.; maxResidual=0.; mass=0.; minStock=0.; exceed=0.
        if self.C.fraction==0:
            return np.arange(179),np.tile(y,(179,1)).T,{'nfev':0,'calls':0}
        for t,t2 in zip(bounds[:-1],bounds[1:]):
            y,nit,raw,nr=self.implicit_step(t,t2-t,y,t>=THAW_DAY)
            nt+=nit; rawRes=max(rawRes,raw); maxResidual=max(maxResidual,nr)
            mass=max(mass,abs(float(y.sum())-M0)); minStock=min(minStock,float(y.min()))
            exceed=max(exceed,float(np.max(y[n+1:]-self.cap)))
            if t2==int(t2) or t2==THAW_DAY or t2==end:
                times.append(t2); rows.append(y.copy())
        return np.array(times),np.array(rows).T,dict(nfev=nt,acceptedSteps=len(bounds)-1,
            maxAcceptedMassResidual=mass,minAcceptedStock=minStock,maxAcceptedCapacityExcess=exceed,
            maxRawUnclosedMassPerStep=rawRes,maxNonlinearResidual=maxResidual)
    def run(self,method='BDF',tol=1e-8,maxstep=1.,end=178.):
        n=self.n; y=np.zeros(2*n+1); y[0]=M0
        if self.C.fraction==0:return np.arange(179),np.tile(y,(179,1)).T,{'nfev':0,'calls':0}
        # Piecewise event at linearly interpolated thaw threshold, with exactly
        # the same mass ledger on both sides. No phase/latent heat prediction.
        intervals=[(0.,end,False)] if self.C.geom in ('dry','dryCap','ice') or end<=THAW_DAY else [(0.,THAW_DAY,False),(THAW_DAY,end,True)]
        times=[]; arrays=[]; fev=0; steps=0; maxAcceptedMass=0.; minAccepted=0.; maxAcceptedCap=0.
        for aa,bb,thaw in intervals:
            sample=np.unique(np.r_[aa,np.arange(math.ceil(aa),math.floor(bb)+1),bb]); sample=sample[(sample>=aa)&(sample<=bb)]
            sol=solve_ivp(self.rhs(thaw),(aa,bb),y,method=method,rtol=tol,atol=np.r_[1e-13,np.full(n,1e-17),np.full(n,1e-13)],max_step=maxstep,dense_output=True)
            if not sol.success:raise RuntimeError(f'{self.C.name}: {sol.message}')
            # Inspect all accepted states, independently of daily output.
            maxAcceptedMass=max(maxAcceptedMass,float(np.max(np.abs(sol.y.sum(0)-M0))))
            minAccepted=min(minAccepted,float(np.min(sol.y)))
            maxAcceptedCap=max(maxAcceptedCap,float(np.max(sol.y[n+1:]-self.cap[:,None])))
            y=sol.y[:,-1]; fev+=sol.nfev; steps+=len(sol.t)-1
            if times:sample=sample[1:]
            times.append(sample); arrays.append(sol.sol(sample))
        return np.concatenate(times),np.concatenate(arrays,axis=1),{'nfev':fev,'acceptedSteps':steps,'maxAcceptedMassResidual':maxAcceptedMass,'minAcceptedStock':minAccepted,'maxAcceptedCapacityExcess':maxAcceptedCap}
def record(C,n=32,method='BDF',tol=1e-8,maxstep=1.):
    col=Column(C,n); t,y,stats=(col.run_implicit(maxstep) if method=='implicit' else col.run(method,tol,maxstep))
    a=y[0]; m=y[1:n+1]; b=y[n+1:]
    totalB=b.sum(0); totalM=m.sum(0)
    checks=0
    for i,day in enumerate(t):
        assert abs(a[i]+totalM[i]+totalB[i]-M0)<5e-10; checks+=1
        assert a[i]>=-1e-11; checks+=1
        assert np.all(m[:,i]>=-1e-11); checks+=n
        assert np.all(b[:,i]>=-1e-11); checks+=n
        assert np.all(b[:,i]<=col.cap+1e-10); checks+=n
        assert np.all(np.isfinite(y[:,i])); checks+=2*n+1
        if i:
            assert np.all(b[:,i]>=b[:,i-1]-1e-10); checks+=n
        if C.geom=='ice' or (day < THAW_DAY and C.geom in ('thawPlug','thinThawPlug','reactiveThawPlug')):
            assert np.all(m[:,i]==0) and np.all(b[:,i]==0); checks+=2*n
    assert stats.get('maxAcceptedMassResidual',0.)<5e-10
    assert stats.get('minAcceptedStock',0.)>=-1e-10
    assert stats.get('maxAcceptedCapacityExcess',0.)<1e-10
    if C.ks==0 or C.fraction==0 or C.geom=='ice' or C.obstruction==0:
        assert np.count_nonzero(b)==0
    # compare full species inventory, not merely atmospheric concentration
    cfin=air_props(178,a[-1]); T0,P0,p0,_=air_props(0,M0)
    trace=[]
    for d in [0,1,7,30,60,82,83,100,140,178]:
        i=np.where(t==d)[0][0]
        trace.append(dict(day=d,air=float(a[i]),pore=float(totalM[i]),bound=float(totalB[i])))
    out=dict(case=dataclasses.asdict(C),n=n,solver=method,stats=stats,checks=checks,
        depth=col.z.tolist(),cellThickness=col.dz.tolist(),capacity=col.cap.tolist(),
        finalB=b[:,-1].tolist(),finalPore=m[:,-1].tolist(),finalAir=float(a[-1]),
        bound=float(totalB[-1]),pore=float(totalM[-1]),pO2EndPa=cfin[2],
        heatProxy_J_m2=float(totalB[-1]*HEAT_FE_PROXY),
        heatProxyMaxCellJkg=float(np.max(b[:,-1]/(col.dz*RHO_SOLID*(1-PHI)))*HEAT_FE_PROXY),
        dryDiff0=float(C.obstruction*dry_D(T0,P0,C.radius_pore)),
        dryDiff178=float(C.obstruction*dry_D(cfin[0],cfin[1],C.radius_pore)),
        liquidDiff=C.obstruction*C.liquid_D*C.liquid_K,
        initialGasVolume=float(np.sum(C.fraction*PHI*col.dz*col.phases(False)[0])),
        thawedLiquidVolume=float(np.sum(C.fraction*PHI*col.dz*col.phases(True)[1])),
        trace=trace)
    # Strict JSON, represent no-product limit as null in case metadata.
    if math.isinf(out['case']['Dprod']):out['case']['Dprod']=None
    return out

def cases():
    from dataclasses import replace
    base=Case('base')
    L=[]
    for k in [1e-9,1e-6,1e-3]:
        for d in [1e-18,1e-14,1e-10,math.inf]:
            L.append(replace(base,name=f'dry-k{k:g}-prod{d:g}',ks=k,Dprod=d))
    fast=replace(base,ks=1e-3,Dprod=math.inf)
    for geom in ['dry','dryCap','ice','thawPlug','thawChannels','thinThawPlug','reactiveThawPlug']:
        for k,d in [(1e-6,1e-12),(1e-3,math.inf)]:
            L.append(replace(base,name=f'{geom}-k{k:g}-prod{d:g}',geom=geom,ks=k,Dprod=d))
    for pore in [1e-7,1e-6,1e-4]:
        L.append(replace(fast,name=f'fast-rp{pore:g}',radius_pore=pore))
    for rg in [25e-6,500e-6]:
        L.append(replace(base,name=f'grain{rg:g}',radius_grain=rg))
    for depth in [.004,.01,.1]:
        L.append(replace(fast,name=f'depth{depth:g}',depth=depth))
    for f in [0.,.01,.1]:
        L.append(replace(fast,name=f'exposedArea{f:g}',fraction=f))
    for s in [.01,.1]:
        L.append(replace(base,name=f'oldShell{s:g}',init_shell=s))
    for q in [.005,.05]:
        L.append(replace(fast,name=f'dissolvedK{q:g}',geom='thawPlug',liquid_K=q))
    for d in [1e-10,2e-9]:
        L.append(replace(fast,name=f'dissolvedD{d:g}',geom='thawPlug',liquid_D=d))
    L.append(replace(base,name='noReaction',ks=0.))
    L.append(replace(base,name='noTransport',obstruction=0.))
    return L

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--quick',action='store_true'); ap.add_argument('--output',default=str(HERE/'results.json')); a=ap.parse_args()
    L=cases()
    # De-duplicate case labels from dry sweep vs geometry sweep (same identical inputs)
    L=list({c.name:c for c in L}.values())
    if a.quick:L=[x for x in L if x.name in ('dry-k0.001-prodinf','thawPlug-k0.001-prodinf','base','noReaction','ice-k0.001-prodinf','dry-k1e-06-prod1e-14')]
    rows=[]
    for case in L:
        # Basic refinement includes spatial resolution and solver tolerance;
        # fine-run is retained, independently compare same mesh time integrator.
        coarse=record(case,32,method='implicit',maxstep=.5); fine=record(case,64,method='implicit',maxstep=.25)
        fine['coarseBound']=coarse['bound']; fine['spatialRefinementAbs']=abs(fine['bound']-coarse['bound'])
        fine['coarseChecks']=coarse['checks']; fine['coarseStats']=coarse['stats']
        rows.append(fine)
        print(case.name, f"bound={fine['bound']:.8g} diff={fine['spatialRefinementAbs']:.3g} FE={fine['stats']['nfev'] if 'nfev' in fine['stats'] else 0}",flush=True)
    out=dict(schema='Q279 finite pore-grain sensitivity v1',ledgerSHA256=hashlib.sha256(LEDGER.read_bytes()).hexdigest(),
        sourceCapacity=CAP_PER_KG,capPerVolume=CAP_PER_VOLUME,airInitial=M0,IXtarget=TARGET,
        thawDay=THAW_DAY,heatProxy_J_per_kg_O2=HEAT_FE_PROXY,rows=rows)
    pathlib.Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
