#!/usr/bin/env python3
"""Independent dimensional and analytic counterexamples; no observations used to fit parameters."""
from pathlib import Path
import argparse,json,math,statistics
R=8.31446261815324;M=0.01801528;TREF=200.

def sat_ice(T):
    if not 110<T<=273.16:raise ValueError('Murphy-Koop ice domain')
    return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)

def frostpoint(p):
    if not sat_ice(110.000001)<p<sat_ice(273.16):raise ValueError('frostpoint outside source formula')
    lo=110.000001;hi=273.16
    for _ in range(90):
        mid=(lo+hi)/2
        if sat_ice(mid)<p:lo=mid
        else:hi=mid
    return (lo+hi)/2

def vmr_ppm(p,P):
    if not 0<=p<=P or P<=0:raise ValueError('partial pressure domain')
    return 1e6*p/P

def slab_mass(p,T,H):
    if min(T,H)<=0 or p<0:raise ValueError('slab domain')
    return M*p*H/(R*T)

def from_mass(m,T,H):return m*R*T/(H*M)

def qeq(p,T,A,Kref,Q):
    K=Kref*math.exp(Q/R*(1/T-1/TREF));return A*(K*p)/(1+K*p)

def passive_equilibrium(total,Tair,Tsoil,H,A,Kref,Q):
    # Monotone equilibrium m_air+q=total. Exact family at scaled H,A,total.
    lo=0.;hi=from_mass(total,Tair,H)
    for _ in range(80):
        p=(lo+hi)/2
        if slab_mass(p,Tair,H)+qeq(p,Tsoil,A,Kref,Q)>total:hi=p
        else:lo=p
    p=(lo+hi)/2;return p,slab_mass(p,Tair,H),qeq(p,Tsoil,A,Kref,Q)

def finite_exchange(m_air,m_sorb,m_ice,m_remote,Tair,Tsoil,H,A,Kref,Q,dt,tauS,tauI,tauR,Href,Tref):
    """Independent simple stress oracle: sequential bounded exchange into finite compartments.
    Not actual candidate implementation, no fitted parameters. Direct vapor–bound energy
    uses Q relative to vapor; vapor–ice uses phase heat once; atmosphere exchange separate.
    """
    p=from_mass(m_air,Tair,H);eq=qeq(p,Tsoil,A,Kref,Q)
    dS=max(-m_sorb,min(m_air,(eq-m_sorb)*(-math.expm1(-dt/tauS))))
    m_sorb+=dS;m_air-=dS
    # Frost relaxation can only condense existing vapor or return existing frost.
    p_sat=sat_ice(Tsoil);m_sat=slab_mass(p_sat,Tair,H)
    dI=max(-m_ice,min(m_air,(m_air-m_sat)*(-math.expm1(-dt/tauI))))
    m_ice+=dI;m_air-=dI
    # Ratio to actual finite remote air mass, no externally chosen vapor pressure reset.
    target=(m_air+m_remote)*(H/Tair)/(H/Tair+Href/Tref)
    dR=max(-m_remote,min(m_air,(m_air-target)*(-math.expm1(-dt/tauR))))
    m_air-=dR;m_remote+=dR
    return (m_air,m_sorb,m_ice,m_remote),(Q/M*dS,2.834e6*dI,dR)

def dynamic(scale):
    s=scale; H=2*s;Hrem=20*s;A=1.5e-4*s;Q=22e3; K=.8; t=203.;Tsoil=197.
    state=(slab_mass(.1,t,H),3e-5*s,0.,slab_mass(.2,210.,Hrem)); opening=sum(state);out=[]
    accumS=accumI=accumR=0.;maxres=0.
    for i in range(288):
        phi=2*math.pi*i/144;Tair=205+21*math.cos(phi-1.6);Tsoil=200+34*math.cos(phi-1.2)
        state,trans=finite_exchange(*state,Tair,Tsoil,H,A,K,Q,600,20000,1200,15000,Hrem,210.)
        a,b,c=trans;accumS+=a;accumI+=b;accumR+=c;maxres=max(maxres,abs(sum(state)-opening))
        out.append((from_mass(state[0],Tair,H),*state,accumS,accumI,accumR))
        assert min(state)>=0
    return out,opening,maxres

def build():
    scales=[.1,1.,10.,100.]; base=1.;out=[]
    for scale in scales:
        stats=[]
        for Tsoil in [165,180,200,220,250]:
            v=passive_equilibrium(4e-4*scale,220,Tsoil,10*scale,3e-4*scale,.8,22000)
            s=passive_equilibrium(4e-4,220,Tsoil,10,3e-4,.8,22000)
            assert abs(v[0]-s[0])<1e-12
            stats.append({'TsoilK':Tsoil,'pPa':v[0],'mAirKgM2':v[1],'mAdsKgM2':v[2]})
        out.append({'scaledBy':scale,'equilibrium':stats})
    ref,base_total,base_res=dynamic(1.);dyn=[]
    for scale in scales:
        vals,total,res=dynamic(scale)
        errs=[abs(v[0]-r[0]) for v,r in zip(vals,ref)]
        masserr=max(abs(v[j]/scale-r[j]) for v,r in zip(vals,ref) for j in range(1,5));energyerr=max(abs(v[j]/scale-r[j]) for v,r in zip(vals,ref) for j in range(5,7))
        assert max(errs)<1e-11 and masserr<1e-12 and energyerr<1e-6
        dyn.append({'scale':scale,'openingKgM2':total,'maxMassResidualKgM2':res,'maxPressureDifferencePa':max(errs),'maxBackScaledMassDifferenceKgM2':masserr,'maxBackScaledEnergyDifferenceJm2':energyerr,'endStateKgM2':list(vals[-1][1:5]),'netAdsorptionHeatJm2':vals[-1][5],'netFrostHeatJm2':vals[-1][6]})
    return {'units':'p Pa, water kg/m², T K, energy J/m²','status':'synthetic exact scale invariance under unknown H/area & inventories; prescribed T, not fitted Phoenix/Jezero or live prediction','equilibrium':out,'dynamic':dyn,'dimensionalExamples':{'onePrMicrometerKgM2':.001,'100ppmAt750Pa':.075,'slabWaterKgM2At01Pa200K':{str(H):slab_mass(.1,200,H) for H in [.1,1,10,100,1000]},'frostPressurePa':{str(t):sat_ice(t)for t in [150,170,190,210,230,260]},'sorptionHeatJkg':22000/M,'sublimationHeatJkgApprox':2.834e6}}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(build(),indent=2,sort_keys=True,allow_nan=False)+'\n')
