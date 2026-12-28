#!/usr/bin/env python3
"""Independent finite H2O sorption / frost / energy controls. Python standard library.
No observations fitted and no new water or heat in canonical world."""
from pathlib import Path
import math as m, json, statistics, itertools
HERE=Path(__file__).resolve().parent
P=json.loads((HERE/'params.json').read_text())
R=P['universalGasConstant']; M=P['molarMassH2OKg']; RV=R/M; MW=P['weakFreundlich']['monolayerMassKgPerM2']; L=P['gasToIceHeatJPerKgApprox']; SOL=88775.244
ISOS=P['weakFreundlich']
def frost(T):
    if not 110<T<=273.16:raise ValueError('ice sublimation expression outside T domain')
    return m.exp(9.550426-5723.265/T+3.53068*m.log(T)-.00728332*T)
def supercooled(T):
    if not 123.<T<332.:raise ValueError('supercooled liquid reference outside domain')
    return m.exp(54.842763-6763.22/T-4.210*m.log(T)+.000367*T+m.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*m.log(T)+.014025*T))
def Hads(iso):return R*ISOS[iso]['epsK']/M
def qeq(iso,T,p):
    if not (110<T<=273.16 and p>=0 and p<=10 and p<=frost(T)*(1+1e-12)):raise ValueError('outside guarded weak sorption branch')
    s=ISOS[iso];x=s['K0PerPa']*p*m.exp(s['epsK']/T)
    if x>1:raise ValueError('outside monolayer-scale diagnostic branch')
    return s['AsM2PerKg']*MW*x**s['nu']
def invert_iso(iso,T,q):
    s=ISOS[iso];return (q/(s['AsM2PerKg']*MW))**(1/s['nu'])/(s['K0PerPa']*m.exp(s['epsK']/T))
def lang(analog,p):
    if not 0<=p<=min(2.,frost(243.)):raise ValueError('low-P fixed 243 K diagnostic only')
    s=P['fixed243KLangmuir'][analog];x=s['alphaPerPa']*p
    return s['CkgPerM3']*x/(1+x),1/(s['kdPerS']*(1+x))
def root(fun,lo,hi):
    if fun(lo)>1e-14 or fun(hi)<-1e-14:raise ValueError(('root not bracketed',lo,hi,fun(lo),fun(hi)))
    for _ in range(75):
      mid=(lo+hi)/2
      if fun(mid)<0:lo=mid
      else:hi=mid
    return (lo+hi)/2
def massstate(G,A,F,p,Tg,Ts):
    return {'vaporKgM2':G,'adsKgM2':A,'frostKgM2':F,'pPa':p,'RHiceSoil':p/frost(Ts),'RHliquidSoilReference':p/supercooled(Ts),'RHiceAir':p/frost(Tg)}
def solve(Mtot,depth,H,Tg,Ts,iso,Aprev=0,dt=1,tau=0,frostAllowed=True):
    """Finite closed near-ground box, slab H is *effective sampled air depth*, not atmospheric scale height.
    Pressure equilibrium of gas and available frost. Kinetic update uses final p at fixed step temperature.
    Aprev finite, tau=inf locks it. Not full continuous transient when p changes."""
    if Mtot<0 or depth<0 or H<=0 or Aprev<0 or Aprev>Mtot+1e-14 or dt<=0 or tau<0:raise ValueError('invalid reservoir')
    Md=1500*depth;Cvap=H/(RV*Tg);s= -m.expm1(-dt/tau) if tau else 1.
    locked=Aprev*(1-s) if depth else Aprev
    def a(p): return locked+s*Md*qeq(iso,Ts,p) if depth else locked
    ps=frost(Ts);cap=min(ps,10. if depth else ps,max(0.,(Mtot-locked)/Cvap))
    def fun(p):return a(p)+Cvap*p-Mtot
    f=0.
    if Mtot<=locked+1e-16:p=0.
    elif fun(cap)>=-1e-14:p=root(fun,0,cap)
    else:
        if cap!=ps or not frostAllowed:raise ValueError('no bounded pure-ice/sorption equilibrium within declared low-pressure guard')
        p=ps
        f=Mtot-a(p)-Cvap*p
    a1=a(p);g=Cvap*p
    if abs(Mtot-g-a1-f)>1e-12 or min(g,a1,f)<-1e-12:raise AssertionError('stock closure')
    # No atmosphere supersaturation assumed as a hidden second reservoir; reject inconsistent colder-air ordering.
    if p>frost(Tg)*(1+1e-12):raise ValueError('air supersaturation needs separate cloud/fog phase')
    x=massstate(g,a1,max(0.,f),p,Tg,Ts);x['massResidualKgM2']=Mtot-g-a1-max(0.,f);return x
def sat_diagnostics():
    rows=[]
    for T in (180.,190.,200.,220.,243.,250.):
      pS=frost(T);pL=supercooled(T)
      rows.append(dict(TK=T,icePa=pS,liquidRefPa=pL,RHliquidAtIceSat=pS/pL,examplesAt0p1PaValidAds=(.1<=pS)))
    return rows
def isotherm_diagnostics():
    out={}
    for iso in ('J97','ZQ97'):
        s=ISOS[iso];rows=[]
        for T,p in ((190,.01),(200,.1),(220,.1),(220,.5),(243,.1),(243,.5),(243,1.)):
            q=qeq(iso,T,p);eps=1e-4;qa=qeq(iso,T,p*(1-eps));qb=qeq(iso,T,p*(1+eps))
            dd=(qb-qa)/(2*eps*p);target=s['nu']*q/p
            rows.append(dict(TK=T,pPa=p,RHice=p/frost(T),qkgPerDryKg=q,capacityFor1cmDryKgM2=15*q,dqdpNumeric=dd,dqdpExact=target))
        T1,T2=200.,220.;cov=qeq(iso,T1,.02);p2=invert_iso(iso,T2,cov);E=-R*m.log(p2/.02)/(1/T2-1/T1)
        out[iso]=dict(HadsKJmol=Hads(iso)*M/1e3,HadsMJkg=Hads(iso)/1e6,waterIceReferenceEnergyMJkg=(L-Hads(iso))/1e6,monolayerScaleKgPerKg=s['AsM2PerKg']*MW,vanTHoffRecoveredKJmol=E/1000,rows=rows)
    return out
def measured_anchors():
    # Two individually reported, primary laboratory values normalized by measured grain surface area.
    # This is not a full digitized isotherm or independent held-out validation of the fit.
    out=[]
    for label,T,p,observed in [('Page Mill basalt',209.,.34,1.6e-8),('palagonite (7 measurements mean)',210.,.47,1.052e-8)]:
      iso={k:qeq(k,T,p)/ISOS[k]['AsM2PerKg'] for k in ('J97','ZQ97')}
      out.append(dict(sample=label,TK=T,pPa=p,reportedWaterKgPerGrainM2=observed,derivedWaterKgPerGrainM2=iso,derivedRelativeToReported={k:v/observed-1 for k,v in iso.items()}))
    return dict(source='https://ntrs.nasa.gov/api/citations/19960053237/downloads/19960053237.pdf#page=58',anchors=out,meaning='Two primary laboratory anchors, not independent validation because same historical experimental contributors; geometry normalized to grain surface.')
def lab_diagnostics():
    out={}
    for a in ('JSC-Mars1','ferrihydrite'):
      d=P['fixed243KLangmuir'][a];rows=[]
      for p in (0.,.01,.1,1.,2.):
        mass,tau=lang(a,p);rows.append(dict(pPa=p,TK=243.,adsKgPerBulkM3=mass,tauSeconds=tau,adsKgM2in1mm=mass*.001))
      mass,tau=lang(a,.1)
      # Independent first-order coverage law equality at fixed observed pressure.
      thetaeq=d['alphaPerPa']*.1/(1+d['alphaPerPa']*.1);rateA=d['kdPerS']*d['alphaPerPa']*.1
      rt=1/(rateA+d['kdPerS']);q1=d['CkgPerM3']*thetaeq*(1-m.exp(-100/rt))
      out[a]=dict(lowPKdTimescaleS=1/d['kdPerS'],rows=rows,first100sStepKgM3=q1,check=(mass*(1-m.exp(-100/tau))-q1),waterEquivalentPrMicronsIn2p5mmAtPoint1Pa=mass*.0025*1000)
    return out
def diffusion():
    rows=[]
    # Distinguish D already treated as effective flux coefficient through sample area, not multiply phi again.
    for iso,T in itertools.product(('J97','ZQ97'),(200.,243.)):
      p=.1;phi=.4;dryRho=1500;gas=p/(RV*T);q=qeq(iso,T,p);jac=ISOS[iso]['nu']*q/gas;storage=phi+dryRho*jac
      dvalues=[]
      for key,D in (('packed',3.8e-5),('JSC',3.7e-4)):
         eff=D/storage;effBare=D/phi;skin=m.sqrt(eff*SOL/m.pi);dvalues.append(dict(label=key,DfluxM2s=D,DpressureDiffM2s=eff,skinDepthM=skin,skinNoSorptionM=m.sqrt(effBare*SOL/m.pi),rhoDepthQequivKgM2=skin*dryRho*q))
      rows.append(dict(iso=iso,TK=T,pPa=p,porosity=phi,dryDensityKgM3=dryRho,qkgPerDryKg=q,bufferStorageRatio=storage,conductivityCases=dvalues))
    return rows
def nearbox():
    out=[]
    for iso,H,d in itertools.product(('J97','ZQ97'),(.1,1.,10.,100.),(.001,.01,.05)):
        # True common initial implied stock from first externally supplied pressure; not proof of soil stock.
        T=220.;p=.1;Mtot=p*H/(RV*T)+1500*d*qeq(iso,T,p)
        wet=solve(Mtot,d,H,200.,200.,iso);warm=solve(Mtot,d,H,250.,250.,iso)
        lockedA=1500*d*qeq(iso,T,p);locked=solve(Mtot,0,H,200.,200.,iso,Aprev=lockedA,tau=m.inf)
        dry=solve(Mtot,0,H,250.,250.,iso)
        out.append(dict(iso=iso,Hm=H,depthM=d,totalKgM2=Mtot,openingGasKgM2=p*H/(RV*T),openingAdsKgM2=lockedA,ifOnlyOpeningGasTotalEquilibratedAt220=solve(p*H/(RV*T),d,H,T,T,iso),eqCold=wet,eqHot=warm,lockedCold=locked,dryHot=dry))
    return out
def cycle(iso,tau,n):
    # Synthetic forcing, same opening equilibrium, all temperatures known. No external H2O exchange.
    H=10.;d=.001;T0=250.;p0=.1;Mtot=p0*H/(RV*T0)+1500*d*qeq(iso,T0,p0);A0=1500*d*qeq(iso,T0,p0);state=massstate(p0*H/(RV*T0),A0,0,p0,T0,T0)
    maxres=0;positiveA=negativeA=positiveF=negativeF=0;Q=0;minp=p0;maxp=p0;maxF=0.;dt=SOL/n
    for j in range(n):
        T=225+25*m.cos(2*m.pi*(j+1)/n)
        x=solve(Mtot,d,H,T,T,iso,Aprev=state['adsKgM2'],dt=dt,tau=tau)
        deltaA=x['adsKgM2']-state['adsKgM2'];deltaF=x['frostKgM2']-state['frostKgM2'];positiveA+=max(0,deltaA);negativeA+=max(0,-deltaA);positiveF+=max(0,deltaF);negativeF+=max(0,-deltaF)
        # Phase release only; externally imposed T may require unknown sensible heat/turbulence/radiation.
        Q+=Hads(iso)*deltaA+L*deltaF
        oldE=L*state['vaporKgM2']+(L-Hads(iso))*state['adsKgM2'];newE=L*x['vaporKgM2']+(L-Hads(iso))*x['adsKgM2']
        maxres=max(maxres,abs((newE-oldE)+Hads(iso)*deltaA+L*deltaF));minp=min(minp,x['pPa']);maxp=max(maxp,x['pPa']);maxF=max(maxF,x['frostKgM2']);state=x
    return dict(iso=iso,tauS=tau,n=n,totalKgM2=Mtot,openAdsKgM2=A0,openGasKgM2=Mtot-A0,minPpa=minp,maxPpa=maxp,maxFrostKgM2=maxF,grossAdsKgM2=positiveA,grossDesorbKgM2=negativeA,grossFrostKgM2=positiveF,grossSubKgM2=negativeF,terminal=state,phaseHeatReleasedNetJm2=Q,maxPhaseLedgerResidualJm2=maxres)
def energy_controls():
    # Closed, common-temperature equilibrium toy. Use constant CP-water and approximate L phases.
    iso='J97';H=10.;d=.001;T=200.;Ct=1000.;cp=1500.;p=.015
    # Deliberate fixed synthetic inventory for phase reversal; starting partition is solved, not asserted ice.
    Mtot=p*H/(RV*T)+1500*d*qeq(iso,T,p)+.001
    def eq(T):return solve(Mtot,d,H,T,T,iso)
    def energy(x,T):return (Ct+cp*Mtot)*(T-200)+L*x['vaporKgM2']+(L-Hads(iso))*x['adsKgM2']
    e0=eq(T);E=energy(e0,T);out=dict(total=Mtot,initial=e0,Cthermal= Ct+cp*Mtot,states=[])
    for duty in (0.,-12000.,0.,12000.,0.):
        T1=root(lambda t:energy(eq(t),t)-E-duty,175.,260.)
        s=eq(T1);out['states'].append(dict(netAppliedHeatJm2=duty,finalCommonTK=T1,state=s,energyResidualJm2=energy(s,T1)-E-duty))
    # Path independence of enthalpy: pure reference 1 g vapor -> ads -> ice equals direct vapor -> ice.
    m0=.001;qa=Hads(iso)*m0;qi=(L-Hads(iso))*m0
    out['oneGramPath']=dict(gasToAdsReleasedJ=qa,adsToIceReleasedJ=qi,gasToIceReleasedJ=L*m0,sumMinusDirectJ=qa+qi-L*m0)
    # Half-power-law exact root independent quadratic in sqrt(p)
    # Mtot = A_v * p + B_a * sqrt(p), choose explicit test constants, no frost.
    V=4.e-5;S=.002;MT=.001;yy=(-S+m.sqrt(S*S+4*V*MT))/(2*V);pp=yy**2
    pr=root(lambda p:V*p+S*m.sqrt(p)-MT,0,MT/V)
    out['halfPowerRoot']=dict(analyticPpa=pp,numericPpa=pr,errorPa=abs(pp-pr))
    return out
def main():
    out=dict(semantics='Independent conditional laboratory/analytic controls, no new moisture, no humidity-data fit, no kinetic/geographic prior selection.',saturation=sat_diagnostics(),isotherms=isotherm_diagnostics(),measuredAnchors=measured_anchors(),fixedTLab=lab_diagnostics(),access=diffusion(),finiteNearBox=nearbox(),cycle=[cycle(iso,tau,n)for iso in ('J97','ZQ97')for tau in (0.,500.,2000.,10000.)for n in (48,192,768)],energy=energy_controls())
    (HERE/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
