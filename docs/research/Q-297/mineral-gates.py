"""Mineral-specific finite oxygen capacity and necessary transport gates.
Q297. Primary measured phase/oxide inputs; NO kinetic coefficient fitted.
All access/geometry/water conductance assumptions explicitly conditional.
"""
import csv, gzip, hashlib, json, math, pathlib
import numpy as np
from scipy.optimize import linprog
from scipy.integrate import quad
HERE=pathlib.Path(__file__).resolve().parent
DATA=json.loads((HERE/'inputs.json').read_text())
LEDGER=HERE.parent/'Q-262/oxygen-ledger.csv'
rows=list(csv.DictReader(LEDGER.open()))[:179]
AGES=np.array([float(x['day']) for x in rows]); AIR=np.array([float(x['o2KgM2']) for x in rows]); M0=AIR[0]
BOUND=np.array([float(x['boundO2KgM2']) for x in rows]); TARGET=BOUND[-1]
G=3.71; MW=.0319988; R=8.314462618; DAY=86400.; MO=.0159994; MFE=.055845
MFeO=MFE+MO; MFe3=MFE+1.5*MO
OM=np.array([float(x['pressure'])*100/G for x in rows])-AIR
ON=AIR/MW*(1e6/np.array([float(x['ppm']) for x in rows])-1)
T=np.array([float(x['temp'])+273.15 for x in rows])
THAW=float(np.interp(252.,T,AGES))
RHO=1500.; PHI=.5; TAU=3.; LCRUST=.001; LCOL=.03
# n_i moles Fe per kg dry soil. For magnetite no fixed Fe3O4 ratio.
VAR=['OlII','PxII','IlmII','MtII','MtIII','npOxIII','SulfateIII','HmIII']
ALL=np.ones(8); FEII=np.r_[np.ones(4),np.zeros(4)]; FEIII=ALL-FEII
GROUPS=np.array([[1,0,0,0,0,0,0,0],[0,1,0,0,0,0,0,0],[0,0,1,0,0,0,0,0],
                 [0,0,0,1,1,0,0,0],[0,0,0,0,0,1,0,0],[0,0,0,0,0,0,1,0],[0,0,0,0,0,0,0,1]],float)
OBJECTIVES={'allFeII':FEII,'silicate':np.array([1,1,0,0,0,0,0,0]),'olivine':GROUPS[0],
            'pyroxene':GROUPS[1],'nonSilicate':np.array([0,0,1,1,0,0,0,0]),'magnetiteII':np.array([0,0,0,1,0,0,0,0])}
checks=0
def check(ok,why):
    global checks
    if not ok:raise AssertionError(why)
    checks+=1
def constraints(rec,individual=False,wide=False):
    """Inequalities on absolute mol Fe/kg, no probability interpretation.
    Standard case: absent assignments zero. Wide sensitivity: unseen phases
    ≤2% and APXS individual error floor 0.3 wt%; relax aggregate Mt valence
    restriction (not silently assuming stoichiometric magnetite).
    """
    A=[]; b=[]; labels=[]
    def add(a,v,tag):
        A.append(np.array(a,float));b.append(float(v));labels.append(tag)
    def ratio(vec,lo,hi,name):
        lo=max(0.,lo);hi=min(1.,hi)
        add(vec-hi*ALL,0.,name+' <= upper');add(lo*ALL-vec,0.,name+' >= lower')
    unc=rec.get('unc',[2 if p else 0 for p in rec['phase']])
    if individual:
        unc=list(unc);unc[3]=4. if rec['phase'][3] else 0. # total Mt sum of two subspectra
    for v,p,e,name in zip(GROUPS,rec['phase'],unc,DATA['phaseOrder']):
        if p==0 and wide:e=max(e,2)
        ratio(v,(p-e)/100,(p+e)/100,name)
    ratio(FEIII,rec['f3']-rec['f3unc'],rec['f3']+rec['f3unc'],'FeIII')
    if individual:
        # Mt(2.5) spectral component: half FeII and half FeIII.
        # Mt(3) tetrahedral component is FeIII. This is the authors'
        # valence-assignment bookkeeping, not a phase-specific kinetic law.
        vec25=np.array([0,0,0,2,0,0,0,0])
        vec3=np.array([0,0,0,-1,1,0,0,0])
        for v,key in [(vec25,'mt25'),(vec3,'mt3')]:
            p=rec[key];e=2 if p or wide else 0.
            ratio(v,(p-e)/100,(p+e)/100,key)
    elif not wide:
        # The reported Fe2.5+ site cannot have more FeII than FeIII.
        # In wide aggregate envelope we deliberately do not impose this.
        add(np.array([0,0,0,1,-1,0,0,0]),0.,'reported Mt(2.5) bookkeeping')
    # Table11 provides FeO+Fe2O3 equivalents corrected for measured valence.
    # Ming APXS Table1 labels all total Fe as FeO, independent of Fe valence.
    wvec=MFeO*ALL if individual else MFeO*FEII+MFe3*FEIII
    dw=max(.3,rec['wunc']) if individual and wide else rec['wunc']
    add(wvec,(rec['w']+dw)/100,'total oxide upper')
    add(-wvec,-max(0.,(rec['w']-dw)/100),'total oxide lower')
    return np.array(A),np.array(b),labels

def opt(A,b,obj,sign):
    c=sign*obj
    ret=linprog(c,A_ub=A,b_ub=b,bounds=(0,None),method='highs')
    check(ret.success,'bounded LP feasible')
    x=ret.x;y=ret.ineqlin.marginals
    err=float(max(0.,(A@x-b).max(),-x.min()))
    dual=float(max(0.,y.max(),-(c-A.T@y).min()))
    gap=abs(float(c@x-y@b))
    check(err<1e-8,'primal feasible');check(dual<1e-8,'dual feasible');check(gap<1e-8,'strong dual gap')
    return dict(capacity=float(obj@x*MW/4),primal=x.tolist(),dual=y.tolist(),primalResidual=err,dualResidual=dual,dualityGap=gap)
def nominal(rec,individual):
    w=rec['w']/100;f3=rec['f3']
    n=w/(MFeO if individual else (1-f3)*MFeO+f3*MFe3)
    return (1-f3)*n*MW/4
def shell_needed(capacity,depth,area,radius,target=TARGET):
    total=capacity*RHO*depth*area
    if total<target:return dict(accessibleCapacity=total,neededVolumeFraction=None,neededRadialShell_m=None)
    v=target/total
    # stable near small v
    delta=-radius*math.expm1(math.log1p(-v)/3) if v<1 else radius
    return dict(accessibleCapacity=total,neededVolumeFraction=v,neededRadialShell_m=delta)
def build_inventory():
    result=[]
    for individual,key in [(False,'aggregate'),(True,'individual')]:
        for rec in DATA[key]:
            entry=dict(name=rec['name'],individual=individual,nominalTotal=nominal(rec,individual),envelopes={})
            for wide in [False,True]:
                A,b,labels=constraints(rec,individual,wide)
                e={'A':A.tolist(),'b':b.tolist(),'labels':labels,'bounds':{}}
                for name,obj in OBJECTIVES.items():
                    lo=opt(A,b,obj,1);hi=opt(A,b,obj,-1)
                    check(0<=lo['capacity']<=hi['capacity']+1e-12,'ordered capacity')
                    e['bounds'][name]={'min':lo,'max':hi}
                # all capacity from f3 and oxide endpoints; nominal should
                # lie within its broad feasible range, tolerances reflect
                # measured rounding and mutually consistent phase shares.
                n=entry['nominalTotal'];aa=e['bounds']['allFeII']
                check(aa['min']['capacity']<=n+1e-9 and aa['max']['capacity']>=n-1e-9,'nominal total covered')
                cap=lambda k:e['bounds'][k]['max']['capacity']
                check(cap('nonSilicate')<=cap('allFeII')+1e-12,'subset bound')
                e['necessaryDepth_m']={k:(TARGET/(RHO*cap(k)) if cap(k)>0 else None) for k in ['allFeII','silicate','nonSilicate','magnetiteII']}
                e['finite3cmUpperKgM2']={k:cap(k)*RHO*LCOL for k in ['allFeII','silicate','nonSilicate','magnetiteII']}
                entry['envelopes']['wide' if wide else 'reported']=e
            result.append(entry)
    return result

def airprop(t,m):
    om=float(np.interp(t,AGES,OM));on=float(np.interp(t,AGES,ON));Tt=float(np.interp(t,AGES,T))
    P=G*(om+m);p=P*(m/MW)/(on+m/MW);c=p*MW/(R*Tt)
    return Tt,P,p,c
def gd(Tt,P,rp=10e-6):
    dm=1e-7*Tt**1.75*math.sqrt(1/31.9988+1/44.0095)/((P/101325.)*(16.6**(1/3)+26.9**(1/3))**2)
    dk=2*rp/3*math.sqrt(8*R*Tt/(math.pi*MW))
    return dm*dk/(dm+dk)
def integrals(path,rp,opening):
    """Piecewise integrate actual Q262 interpolation, or mass-retained upper.
    For fixed background and T, both c_air and D_g(T,P)*c_air are monotone
    in atmospheric O2 mass, so initial-mass path bounds any no-source path.
    """
    def f(t):
        m=float(np.interp(t,AGES,AIR)) if path=='IX' else M0
        Tt,P,_,c=airprop(t,m)
        return c,gd(Tt,P,rp)*c
    cum=np.zeros((179,2))
    maxErr=0.
    for i in range(178):
        cum[i+1]=cum[i]
        a=max(float(i),opening);b=float(i+1)
        if b<=a:continue
        for j in [0,1]:
            val,err=quad(lambda t:f(t)[j]*DAY,a,b,epsabs=1e-16,epsrel=5e-13)
            cum[i+1,j]+=val;maxErr=max(maxErr,err)
    return cum,maxErr

def transport(inventory):
    # Q273/Q279 law from published source; never recompute canonical IX.
    monotone=0
    for d in np.linspace(0,178,357):
        prev=[-1.,-1.]
        for m in np.linspace(0,M0,11):
            a,p,_,c=airprop(d,m);cur=[c,gd(a,p)*c]
            for x,y in zip(cur,prev):
                check(x>=y-1e-20,'retained oxygen maximizes both doses');monotone+=1
            prev=cur
    for t,m,p in zip(AGES,AIR,[float(x['pO2'])*100 for x in rows]):
        check(abs(airprop(t,m)[2]-p)<1e-10,'pO2 canonical snapshots')
    by={};maxquad=0.
    for path in ['IX','noSinkUpper']:
      for rp in [1e-6,10e-6,100e-6]:
        for openName,op in [('all178',0.),('afterThaw',THAW)]:
            v,e=integrals(path,rp,op);by[(path,rp,openName)]=v
            maxquad=max(maxquad,e)
    for rp in [1e-6,10e-6,100e-6]:
      for op in ['all178','afterThaw']:
        check(np.all(by[('IX',rp,op)]<=by[('noSinkUpper',rp,op)]+1e-10),'no-source upper')
    eld=next(x for x in inventory if x['name']=='El Dorado Shadow')
    hang=next(x for x in inventory if x['name']=='Cliffhanger Hang2')
    gate=[];surface=[]
    # One-column endmembers. El Dorado surface is sand in MI; actual
    # depth/geometry/fraction elsewhere unknown. Conditional wide bounds.
    for rec in [eld,hang]:
      for phase in ['allFeII','silicate','nonSilicate']:
        S=RHO*rec['envelopes']['wide']['bounds'][phase]['max']['capacity']
        for f in [0.1,0.5,1.]:
            capCrust=f*S*LCRUST;capAll=f*S*LCOL;capBelow=f*S*(LCOL-LCRUST)
            for path in ['IX','noSinkUpper']:
              for rp in [1e-6,10e-6,100e-6]:
                for op in ['all178','afterThaw']:
                    v=by[(path,rp,op)];Ic,Ig=v[-1]
                    for liquidDK in [3e-11,1e-10]:
                        W=f*PHI/TAU/LCRUST;wet=W*liquidDK*Ic;dry=W*Ig
                        # Necessity only: allow entire crust to bind instantly
                        # and perfect absorbing deeper boundary; overgenerous.
                        need=max(0.,TARGET-capCrust)
                        slope=dry-wet
                        threshold=max(0.,(need-wet)/slope) if slope>0 else None
                        deepSupply=wet
                        wetBound=min(M0,capCrust+min(capBelow,deepSupply))
                        dryBound=min(M0,capCrust+min(capBelow,dry))
                        first=np.flatnonzero(BOUND>np.minimum(M0,capCrust+np.minimum(capBelow,W*liquidDK*v[:,0]))+1e-12)
                        neededDK=need/(W*Ic) if W*Ic else None
                        gate.append(dict(soil=rec['name'],phase=phase,area=f,path=path,rp=rp,opening=op,liquidDK=liquidDK,
                            capCrust=capCrust,capColumn=capAll,capBelow=capBelow,wetDeepSupply=wet,dryDeepSupply=dry,
                            wetTotalUpper=wetBound,dryTotalUpper=dryBound,
                            targetPossibleByStock=bool(capAll>=TARGET),
                            targetPossibleEvenFullGas=bool(dryBound>=TARGET),
                            minimumGasFractionBySupply=threshold,requiredLiquidDKForTarget=neededDK,
                            firstIXDayExceedsWetUpper=int(first[0]) if first.size else None))
                        check(wetBound<=capAll+1e-14 and dryBound<=capAll+1e-14,'stock gates')
                        check(wetBound<=M0 and dryBound<=M0,'finite air')
        # Physical external hemisphere sector geometry for El Dorado only.
        if rec is eld:
            for r in [100e-6,135e-6,150e-6]:
                for f in [0.1,1.]:
                    Ctot=rec['envelopes']['wide']['bounds'][phase]['max']['capacity']
                    ss=RHO*Ctot
                    capExt=f*ss*(2*r)/3
                    for e in [0.,.01,.5,1.]:
                        extArea=f*(1-PHI)*e;extCap=capExt*e
                        for path in ['IX','noSinkUpper']:
                            # physical Q288 family: after imposed thaw, saturated
                            # pores, stationary geometry, no storage initially
                            Ic=by[(path,10e-6,'afterThaw')][-1,0]
                            for delta in [0.,1e-6,10e-6,100e-6]:
                                extSupply=math.inf if delta==0 else extArea*3e-11*Ic/delta
                                Jinner=f*PHI/TAU*3e-11*Ic/r
                                # External sector removed from inner stock.
                                Cinner=f*ss*LCOL-extCap
                                bExt=min(extCap,extSupply)
                                bInner=min(Cinner,Jinner)
                                total=min(M0,bExt+bInner)
                                # More generous unknown phase allocation: all
                                # available FeII in the first physical row may
                                # concentrate in externally facing sectors,
                                # limited additionally by the mass of those
                                # sectors even if it were pure Fe (not an
                                # actual composition). Fixed equal density.
                                firstRowCap=f*ss*2*r
                                sectorMass=f*RHO*2*r*e/3
                                redistribCap=min(firstRowCap,sectorMass*MW/(4*MFE))
                                redistribExt=min(redistribCap,extSupply)
                                redistribTotal=min(M0,f*ss*LCOL,redistribExt+Jinner)
                                check(redistribTotal+1e-14>=total,'conservative phase segregation envelope')
                                surface.append(dict(phase=phase,radius=r,area=f,exposure=e,path=path,film=delta,
                                  extCapacity=extCap,extArea=extArea,extSupply=None if delta==0 else extSupply,
                                  extUpper=bExt,innerUpper=bInner,totalUpper=total,
                                  segregatedExtCapacityUpper=redistribCap,segregatedTotalUpper=redistribTotal))
                                check(total<=f*ss*LCOL+1e-13,'no double counted Fe')
    # Diagnostic required oxidation depth at a real grain scale; no kinetic
    # extrapolation, homogeneous radial-shell geometry only.
    shells=[]
    for rec in [eld,hang]:
      for kind in ['allFeII','silicate','nonSilicate']:
        C=rec['envelopes']['wide']['bounds'][kind]['max']['capacity']
        for depth in [.001,.01,.03,.1]:
          for f in [0.1,0.5,1.]:
            for r in [100e-6,135e-6,150e-6]:
                s=shell_needed(C,depth,f,r)
                shells.append(dict(soil=rec['name'],phase=kind,depth=depth,area=f,radius=r,**s,
                   geometryEvidence='El Dorado observed diameter range' if rec is eld else 'common conditional radius, not measured Hang2'))
                if s['neededRadialShell_m'] is not None:
                    rr=s['neededRadialShell_m']/r
                    recalc=s['accessibleCapacity']*(1-(1-rr)**3)
                    check(abs(recalc-TARGET)<1e-14,'sphere inverse')
    return dict(thawDay=THAW,maxQuadratureError=maxquad,monotonicChecks=monotone,
      doses=[dict(path=k[0],rp=k[1],opening=k[2],C=float(v[-1,0]),DgC=float(v[-1,1])) for k,v in by.items()],
      columnGates=gate,surfaceGates=surface,shellRequirements=shells)

def laboratory():
    """Fo90 acid-ice dissolution experiment. No assumed field kinetics:
    compute potential *electron demand* if liberated FeII is later all
    oxidized by O2. This was not observed as uptake in those experiments.
    """
    inp=DATA['labFo90']; f=inp['Fo']; FePerFormula=2*(1-f)
    # per geometric mineral m², not ground area. Source rates in mol/cm²/s.
    out=[]
    for temp,rate,unc in zip(inp['T_C'],inp['formulaRate_mol_cm2_s'],inp['rateUnc']):
        for x,label in [(rate-unc,'reported-minus'),(rate,'reported-center'),(rate+unc,'reported-plus')]:
            flux=x*1e4*FePerFormula*MW/4
            duration=inp['maxExperimentDays']*DAY
            eq=flux*duration
            # This is demand if the measured dissolution rate is maintained
            # for the stated lab duration and all released FeII oxidizes.
            # No claim that it did, or that natural brines are as acidic.
            out.append(dict(T_C=temp,rateBound=label,formulaRate=x*1e4,FePerFormula=FePerFormula,
                potentialO2DemandFlux=flux,lab9DayPotentialDemandKgPerMineralM2=eq,
                requiredEquivalentMineralSurface_m2_perGroundM2_forIXIf9d=TARGET/eq,
                requiredAreaDays_m2_day_perGroundM2_forIX=TARGET/(flux*DAY),
                conditionalAllFo90_3cm_geometricArea=3*(1-PHI)*LCOL/135e-6,
                conditionalAllFo90_3cm_9DayDemandKgM2=eq*3*(1-PHI)*LCOL/135e-6))
            check(abs(flux/(MW/4)-x*1e4*FePerFormula)<1e-20,'laboratory electron stoich')
    # Independent Hausrath-Brantley 2010 Table A8: FeII measured, not total
    # released Fe. Its eventual oxidation demand is an inventory only.
    pool=[]
    for context,c in [('-19.4 C lower-pH brine, 56d',2.51),('-19.4 C lower-pH replicate, 56d',3.33),('-19.4 C higher-pH brine, 56d',.07),('22.1 C acidic brine, 56d',2.68)]:
        # Keep the paper's concentration notation “mm” on both sides;
        # avoid silently converting brine concentration into a mass of
        # solution or pure-water denominator.
        pool.append(dict(context=context,measuredFeII_reported_mm=c,eventualO2Demand_sameConcentrationBasis=c/4))
    return dict(Fo90=out,aqueousFeIIExamples=pool)

if __name__=='__main__':
    inv=build_inventory();tr=transport(inv);lab=laboratory()
    out=dict(schema='Q297 mineral capacity and necessary supply constraints v1',inputSHA=hashlib.sha256((HERE/'inputs.json').read_bytes()).hexdigest(),
      Q262SHA=hashlib.sha256(LEDGER.read_bytes()).hexdigest(),M0=float(M0),IXtarget=float(TARGET),variables=VAR,
      objectives={k:v.tolist() for k,v in OBJECTIVES.items()},inventory=inv,transport=tr,laboratory=lab,checks=checks)
    raw=(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf-8')
    (HERE/'results.json.gz').write_bytes(gzip.compress(raw,compresslevel=9,mtime=0))
    summary=dict(meaning='Conditional capacity/necessary transport envelopes; not IX prediction',IXtarget=out['IXtarget'],M0=out['M0'],
        units={'capacity':'g O2 equivalent/kg dry material','depth':'mm with conditional 1500 kg/m3','ground':'kg O2/m2'},
        inventory=[dict(name=q['name'],nominal_g_kg=q['nominalTotal']*1000,
             wide_g_kg={k:[1000*v['min']['capacity'],1000*v['max']['capacity']] for k,v in q['envelopes']['wide']['bounds'].items()},
             minimumDepth_mm={k:None if v is None else v*1000 for k,v in q['envelopes']['wide']['necessaryDepth_m'].items()})
             for q in inv],
        selectedColumnGates=[x for x in tr['columnGates'] if x['soil']=='El Dorado Shadow' and x['rp']==10e-6 and x['liquidDK']==3e-11 and x['phase'] in ['allFeII','nonSilicate'] and x['area']==1.],
        selectedSurfaceGates=[x for x in tr['surfaceGates'] if x['phase']=='allFeII' and x['radius']==135e-6 and x['area']==1. and x['exposure']==1.],
        selectedShellRequirements=[x for x in tr['shellRequirements'] if x['soil']=='El Dorado Shadow' and x['phase']=='allFeII' and x['area']==1. and x['radius']==135e-6],
        laboratory=lab,checks=checks)
    (HERE/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    print('checks',checks,'inventory',len(inv),'column',len(tr['columnGates']),'surface',len(tr['surfaceGates']),'shell',len(tr['shellRequirements']))
