"""Finite dry MMS + separate pure ice capsule, ideal isothermal contact until
phase exhaustion. No wet MMS law, no extrapolated hot material."""
import sys,json,hashlib,math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'Q-298'))
from model import Material,geometry,SOL
from codec import encode_temperature,decode_temperature
PT=611.657;TT=273.16;L=333500. # NIST calorimetric rounded near 0 C, J/kg
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def pmelt(t):
    x=math.log(t/TT)
    return PT*(1-sum(a*math.expm1(b*x) for a,b in [(1.19539337e6,3),(8.08183159e4,25.75),(3.33826860e3,103.75)]))
def tmelt(p):
    if not PT<=p<=1000:raise ValueError('pure ice-liquid-vapour lower pressure gate / MMS upper pressure gate')
    return brentq(lambda t:pmelt(t)-p,TT-.001,TT,xtol=1e-13)
def pwater(t):
    # Murphy & Koop eq10: also supercooled-liquid reference, not stable phase assertion
    return math.exp(54.842763-6763.22/t-4.210*math.log(t)+.000367*t+math.tanh(.0415*(t-218.8))*(53.878-1331.22/t-9.44523*math.log(t)+.014025*t))
def pice(t):
    return math.exp(9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t)
def s_dry(mat,T):
    # integral C(T)/T; additive arbitrary constant cancels
    return mat.rho*((mat.cpRef-245*mat.cpSlope)*np.log(T/245)+mat.cpSlope*(T-245))
def step(mat,T0,dz,dt,tm):
    d=.5*(dz[:-1]+dz[1:]);last=.5*dz[-1];H0=mat.H(T0);T=T0.copy()
    for _ in range(50):
        phi=mat.Phi(T);f=np.r_[0,(phi[:-1]-phi[1:])/d,(phi[-1]-mat.Phi(tm))/last]
        r=dz*(mat.H(T)-H0)-dt*(f[:-1]-f[1:])
        if max(abs(r))<1e-8:break
        k=mat.k(T);di=dz*mat.C(T);di[:-1]+=dt*k[:-1]/d;di[1:]+=dt*k[1:]/d;di[-1]+=dt*k[-1]/last
        ab=np.zeros((3,len(T)));ab[1]=di;ab[0,1:]=-dt*k[1:]/d;ab[2,:-1]=-dt*k[:-1]/d
        dv=solve_banded((1,1),ab,-r)
        T=T+dv
        mat._T(T)
    else: raise ArithmeticError('Newton')
    assert min(T)>=min(min(T0),tm)-1e-9 and max(T)<=max(max(T0),tm)+1e-9
    return T,float(dt*f[-1]),float(max(abs(r)))
def run(rho,p,mass,refine,dt,kind='joint',sols=3):
    mat=Material(rho,p);tm=tmelt(p);assert p>pwater(tm)
    dz,nc,g=geometry(refine)
    T0=np.r_[np.full(nc,245.),np.full(len(dz)-nc,292.)]
    if kind=='warm':T0=T0[nc:];dz=dz[nc:]
    elif kind=='cold':T0[:]=245.
    t=0.;E=0.;T=T0.copy();rows=[[0,0,0,0]];temps=[T.copy()]
    Emax=mass*L;stop='horizon';entropy=0.;H0=mat.H(T0)
    available=float(dz@np.maximum(H0-mat.H(tm),0));signed=float(dz@(H0-mat.H(tm)))
    while t<sols*SOL-1e-8:
        h=min(dt,sols*SOL-t);U,q,err=step(mat,T,dz,h,tm)
        target=None
        if E+q>Emax:target=Emax;stop='all_melt'
        elif E+q<0:target=0.;stop='all_ice'
        if target is not None:
            if abs(target-E)<1e-8:break
            h=brentq(lambda x:E+step(mat,T,dz,x,tm)[1]-target,0,h,xtol=1e-9)
            U,q,err=step(mat,T,dz,h,tm)
        t+=h;E+=q
        ds=float(dz@(s_dry(mat,U)-s_dry(mat,T))+q/tm)
        if ds < -1e-7: raise ArithmeticError('negative entropy')
        entropy+=ds
        assert -1e-6<=E<=Emax+1e-6
        assert E<=available+1e-5
        assert abs(float(dz@(mat.H(U)-H0))+E)<1e-5
        T=U;temps.append(T.copy());rows.append([t,E,q,err])
        if target is not None:break
    arr=np.array(rows);Ts=np.array(temps);name=f'{rho}-{p}-{mass:g}-{refine}-{dt:g}-{kind}'+(f'-s{sols}' if sols!=3 else '')
    paths=[]
    for j,start in enumerate(range(0,len(Ts),1800)):
        fn=name+(f'-part{j+1}' if len(Ts)>1800 else '')+'.npz';np.savez_compressed(P/fn,rows=arr[start:start+1800],dz=dz,**encode_temperature(Ts[start:start+1800]));paths.append(dict(path=fn,sha=sha(P/fn)))
    result=dict(name=name,rho=rho,p=p,mass=mass,refine=refine,dt=dt,kind=kind,sols=sols,tm=tm,latent=L,stop=stop,steps=len(rows)-1,end=t,peakKg=float(max(arr[:,1])/L),endKg=E/L,peakTime=float(arr[np.argmax(arr[:,1]),0]),upperKg=available/L,signedEnergy=signed,entropy=entropy,material=mat.metadata(),geometry=g,files=paths)
    return result
def main():
    out=[]
    for rho in [1540,1660]:
        for p in [800,1000]:
            for mass in [.2,2,20]:out.append(run(rho,p,mass,4,300.))
    for ref,dt in [(2,300.),(8,150.),(8,75.)]:out.append(run(1540,800,20,ref,dt))
    for kind in ['warm','cold']:out.append(run(1540,800,2,4,300.,kind))
    out.append(run(1540,800,20,4,300.,sols=8))
    out.append(run(1540,800,20,4,300.,'warm',sols=8))
    # Actual archived dry profiles are read without new energy or contact assumptions.
    archive=[]
    for rho in [1540,1660]:
        for p in [800,1000]:
            f=P.parent/'Q-298'/f'mms-{rho}-{p}-r4.npz';z=np.load(f);T=decode_temperature(z);mat=Material(rho,p);tm=tmelt(p);dz=z['dz']
            e=np.maximum(mat.H(T)-mat.H(tm),0)@dz
            archive.append(dict(path=f.name,sha=sha(f),firstArchivedSeconds=float(z['t'][0]),initialMax=float(max(z['initialT'])),firstArchivedMax=float(max(T[0])),finalMax=float(max(T[-1])),initialBoundKg=float(np.maximum(mat.H(z['initialT'])-mat.H(tm),0)@dz/L),firstArchivedBoundKg=float(e[0]/L),finalBoundKg=float(e[-1]/L),minBoundKg=float(min(e)/L),seconds=float(z['t'][-1])))
    # Phase feasibility diagnostic only, never calculate saline liquid mass.
    gate=[]
    for p in [400,600,800,1000,18704.74296]:
        for t in [245,251.9,263.16,273.16,278,292]:
            s=pwater(t);aw=min(1.,p/s);gate.append(dict(P=p,T=t,psatPure=s,awForNonboilMax=aw,awEquilibriumWithIce=pice(t)/s if t<=TT else None,pureNoBoil=p>=s,pureStableCondensed=p>=PT and t>=TT and p>=s))
    (P/'results.json').write_text(json.dumps(dict(cases=out,archiveBounds=archive,gate=gate,inputPins={k:sha(P.parent/k) for k in ['Q-298/model.py','Q-298/measurements.json','Q-298/mms-1540-800-r4.json','Q-45/thermo/thermo.py'] }),indent=2))
if __name__=='__main__':main()
