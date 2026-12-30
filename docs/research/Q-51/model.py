"""Conditional finite compact-ice column. No real atmospheric or hydrologic forcing inferred."""
import importlib.util
import sys
import math
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
pw=load('q48_pw',P.parent/'Q-48/planet-water/model.py')
th=pw.thermo; par=pw.PAR; tm=th.TM; rho=pw.RHO_I
TICE=np.linspace(155,tm,12001); TLIQ=np.linspace(tm,310,4001)
HICE=th.phase_enthalpy(TICE,'ice',par); HLIQ=th.phase_enthalpy(TLIQ,'liquid',par)
HI=float(HICE[-1]); HL=float(HLIQ[0]); LAT=HL-HI
assert np.all(np.diff(HICE)>0) and np.all(np.diff(HLIQ)>0) and LAT>0
def enthalpy(T):
    if not np.all(np.isfinite(T)) or np.any(np.asarray(T)<155) or np.any(np.asarray(T)>310):raise ValueError('T domain')
    return np.where(np.asarray(T)<=tm,np.interp(T,TICE,HICE),np.interp(T,TLIQ,HLIQ))
def invert(h):
    if not np.all(np.isfinite(h)) or np.any(h<HICE[0]) or np.any(h>HLIQ[-1]):raise ValueError('enthalpy outside bounded thermal column')
    T=np.where(h<HI,np.interp(h,HICE,TICE),np.interp(h,HLIQ,TLIQ))
    return T,np.clip((h-HI)/LAT,0,1)
def conduct(T,f,scale):
    # Ratcliffe 1962 fitted compact Ih k; liquid 0.6 scenario, harmonic phase mixture.
    ki=780/np.minimum(T,tm)-.615
    return scale/( (1-f)/ki + f/.6 )
def simulate(q,day=86400.,depth=20.,dz=.25,Ti=220.,scale=1.,step_limit=3000.):
    if not all(math.isfinite(x) for x in (day,depth,dz,Ti,scale,step_limit)) or min(day,depth,dz,scale,step_limit)<=0 or not 155<=Ti<tm:raise ValueError('geometry')
    n=round(depth/dz);q=np.array(q,float)
    if n<2 or abs(n*dz-depth)>1e-8 or not np.all(np.isfinite(q)):raise ValueError('mesh/forcing')
    # Conservative common-face explicit update. Stability bound from cold ice max k and min cp.
    dtmax=.4*rho*min(th.phase_cp(TICE,'ice',par).min(),th.phase_cp(TLIQ,'liquid',par).min())*dz*dz/(scale*(780/155-.615))
    steps=math.ceil(day/min(step_limit,dtmax));dt=day/steps
    h0=float(enthalpy(Ti)); h=np.full(n,h0); mass=rho*dz
    E=0.; positive=0.; negative=0.; rows=[]; max_res=0.; peak_depth=0.; peak_melt=0.
    for i,flux in enumerate(q):
        for j in range(steps):
            T,f=invert(h);k=conduct(T,f,scale)
            face=2*k[:-1]*k[1:]/(k[:-1]+k[1:])*(T[:-1]-T[1:])/dz
            d=np.empty(n);d[0]=flux-face[0];d[-1]=face[-1];d[1:-1]=face[:-1]-face[1:]
            old=np.sum(h)*mass;h+=d*dt/mass;E+=flux*dt
            max_res=max(max_res,abs(np.sum(h)*mass-old-flux*dt))
        positive+=max(0.,flux)*day;negative+=min(0.,flux)*day
        T,f=invert(h);melt=float(np.sum(f)*mass)
        # Equivalent thickness of melted initial ice; deepest partly melted cell is only a numerical bracket.
        depth_end=float((np.where(f>0)[0][-1]+1)*dz) if np.any(f>0) else 0.
        peak_depth=max(depth_end,peak_depth);peak_melt=max(melt,peak_melt)
        # Lumped whole-column baseline same energy, no hidden surplus or phase reset.
        _,lf=invert(np.array([h0+E/(rho*depth)]))
        rows.append((float(T[0]),float(T[-1]),melt,depth_end,float(lf[0]*rho*depth)))
    # Separate Q48 bound counts all positive delivered energy, neglects later heat removal.
    bound=pw.release(rho*depth,positive,pw.energies(Ti,tm)[0])
    return dict(depthM=depth,dzM=dz,scale=scale,initialTK=Ti,stepsPerDay=steps,initialWaterKgM2=rho*depth,
        peakLiquidKgM2=peak_melt,peakMeltFrontCellBottomM=peak_depth,finalLiquidKgM2=rows[-1][2],maxLumpedLiquidKgM2=max(r[4] for r in rows),
        maxSurfaceCellTK=max(r[0] for r in rows),minSurfaceCellTK=min(r[0] for r in rows),maxBottomCellTK=max(r[1] for r in rows),
        inputNetJm2=E,inputPositiveJm2=positive,inputNegativeJm2=negative,energyResidualJm2=float(np.sum(h-h0)*mass-E),maxStepResidualJm2=max_res,
        q48PositiveOnlyMeltBoundKgM2=bound['movedKg'],records=rows)
def fourier(depth=12.,dz=.1,period=2e6,cycles=8,k=2.5,cp=1800.,amp=3.):
    # Independent constant-property linear analytical forced slab control, insulated bottom.
    n=round(depth/dz);z=(np.arange(n)+.5)*dz;dtmax=.4*rho*cp*dz*dz/k
    steps=math.ceil(period/dtmax);dt=period/steps;T=np.zeros(n);omega=2*np.pi/period;lam=(1+1j)*math.sqrt(omega*rho*cp/(2*k))
    exact=amp*np.cosh(lam*(depth-z))/np.cosh(lam*depth)
    err=0.;sq=0.;ref=0.
    for j in range(cycles*steps):
        t=j*dt;q=2*k/dz*(amp*math.cos(omega*t)-T[0]);face=k*(T[:-1]-T[1:])/dz
        d=np.empty(n);d[0]=q-face[0];d[-1]=face[-1];d[1:-1]=face[:-1]-face[1:];T+=dt*d/(rho*cp*dz)
        if j>=(cycles-1)*steps:
            target=np.real(exact*np.exp(1j*omega*(t+dt)));sq+=float(np.sum((T-target)**2));ref+=float(np.sum(target**2));err=max(err,float(np.max(abs(T-target))))
    return dict(n=n,normalizedL2=math.sqrt(sq/ref),maxErrK=err,skinDepthM=1/lam.real)
