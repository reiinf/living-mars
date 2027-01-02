"""Finite FeII/O2 acid reactor, observed trace-rate contrasts, chlorate electron gates.
All quantities in lab-specific units. No Mars kinetic extrapolation.
"""
import json,csv,pathlib,math,hashlib,itertools
HERE=pathlib.Path(__file__).resolve().parent
DATA=json.loads((HERE/'inputs.json').read_text())
R=8.314; MW=.0319988; ATM=101325.; DAY=86400.
LEDGER=HERE.parent/'Q-262/oxygen-ledger.csv'
checks=0
def check(ok,why):
    global checks
    assert ok,why
    checks+=1
def kacid(t):
    assert 18<=t<=45
    return math.exp(25.336-82464/R/(t+273.15))
def exact_rxn(a,b,rate,h):
    """a and b in O2-equivalent mol per L; both decrease by the same extent."""
    m=min(a,b); d=abs(a-b)
    if m==0 or rate==0:return 0.
    if d==0: return m*(rate*m*h)/(1+rate*m*h)
    w=-math.expm1(-rate*d*h)
    return m*w*(d+m)/(d+m*w)
def transfer(l,g,H,kla,h):
    """Closed ideal-gas headspace; H=C*_liquid/G per L liquid; exact linear exchange."""
    if kla==0:return l,g
    total=l+g
    frac=H/(1+H)
    decay=math.exp(-kla*(1+H)*h)
    # Convex combination on each side avoids cancellation near empty headspace.
    l1=l*decay+total*frac*(1-decay)
    g1=g*decay+total/(1+H)*(1-decay)
    return l1,g1
def case(name,t,F,Ostar,acid,G0,L0,kla,seconds=1800):
    # Headspace is prescribed as volume ratio, at initially pure O2; H from exact
    # table O2 solubility. Zero gas capacity means a sealed liquid-only batch.
    G=G0*ATM/(R*(t+273.15))/1000.
    H=Ostar/G if G else 0.
    return dict(name=name,T_C=t,F0=F,L0=L0,G0=G,H=H,kLa=kla if G else 0.,
                acid0=acid,duration_s=seconds,K=kacid(t),Ostar=Ostar,headspaceRatio=G0)
def run(c,dt):
    u=c['F0']/4; l=c['L0'];g=c['G0']; x=0.; hleft=c['duration_s']
    maxres=0.; maxfe=0.; mine=0.
    count=0
    while hleft>1e-10:
        h=min(dt,hleft)
        l,g=transfer(l,g,c['H'],c['kLa'],h/2)
        q=exact_rxn(u,l,4*c['K'],h)
        check(0<=q<=min(u,l)*(1+1e-14),'finite dose')
        u-=q;l-=q;x+=q
        l,g=transfer(l,g,c['H'],c['kLa'],h/2)
        oerr=abs(l+g+x-c['G0']-c['L0']); ferr=abs(u+x-c['F0']/4)
        maxres=max(maxres,oerr);maxfe=max(maxfe,ferr)
        check(min(l,g,u)>=-1e-18,'nonnegative stocks')
        check(oerr<2e-13,'oxygen mass');check(ferr<2e-13,'Fe mass')
        # 0.02M HCl is experimental condition, not an acid kinetics law. Do not
        # follow more than 5% acid consumption or go beyond 1.25mM lower Fe.
        check(4*x<=.05*c['acid0']+1e-15,'acid applicability gate')
        check(4*u>=.00125-1e-15,'Fe applicability gate')
        mine=max(mine,abs((c['acid0']-4*x)+4*x-c['acid0']))
        count+=1;hleft-=h
    return dict(FinalFeII=4*u,FeIIIProduced=4*x,FinalDissolvedO2=l,FinalGasO2=g,
        O2Reacted=x,netGasLoss=c['G0']-g,aqChange=l-c['L0'],HplusRemaining=c['acid0']-4*x,
        waterProducedMol_L=2*x,oxygenClosure=maxres,ironClosureFeEq=maxfe,acidClosure=mine,
        stepCount=count,dt=dt)
def rate_audit():
    rows=[]
    for t,rpm,c,kla,obs,calc in DATA['acid_table2']:
        F=.25; o=c*1e-5;k=kacid(t)
        ratio=k*F/kla
        pred=4*k*F*o/(1+ratio)*1e7
        rows.append(dict(T_C=t,rpm=rpm,K=k,RRT=ratio,observed=obs,reportedCalculated=calc,
            independentPrediction=pred,relativeError=pred/obs-1,deltaPaperFit=pred/calc-1))
        check(ratio<.01,'slow transfer regime')
        check(abs(pred/obs-1)<.15,'initial rate reconstruction')
    batches=[]
    for t,F,O,obs,calc in DATA['acid_table1_selected']:
        pred=4*kacid(t)*F*1e-3*O*1e-5*1e10
        batches.append(dict(T_C=t,FeII_mM=F,O2_1e5=O,observed=obs,reportedCalculated=calc,
                            independentPrediction=pred,relativeError=pred/obs-1))
        check(abs(pred/obs-1)<.15,'batch rate reconstruction')
    return dict(batch=batches,transfer=rows)
def trace_audit():
    out=[]
    for table,I,t,C,pH,O,logk in DATA['trace_selected']:
        k1=10**logk/60.;kapp=k1/(O*1e-6)
        out.append(dict(table=table,NaCl=I,T_C=t,totalCarbon_mM_kg=C,pH=pH,O2_umol_kg=O,
                        pseudoFirstOrder_s=k1,apparentRate_kg_mol_s=kapp,
                        halfLife_s=math.log(2)/k1))
        check(kapp>0,'positive observed disappearance')
    return out
def chlorate_audit():
    rows=[]; precip=[]
    for salt,ratio,ph,F,C,ph0,model,meas,phmod,phend in DATA['chlorate_table1']:
        d=F-meas
        lo=6*max(0,C-.012);hi=6*C
        rows.append(dict(salt=salt,ratio=ratio,pHLabel=ph,initialFeII=F,initialChlorate=C,
            disappearance=d,chlorateElectronCapacity=[lo,hi],apparentEfficiencyRange=[d/hi,d/lo],
            maximumChlorateOxidation=min(F,hi),requiredO2IfAllDisappearanceWereO2_mM=d/4,
            measuredFinalFeII=meas,modelFinalFeII=model,modelVsMeasured=model-meas,
            pHMeasuredDrop=ph0-phend,pHModelError=phmod-phend,
            classification='not oxygen uptake; no positive O2 minimum when disappearance <= chlorate cap'))
        check(d<=hi+1e-12,'no O2 demanded by apparent loss')
    for salt,ratio,ph,F,C,ph0,f2,ft,phe in DATA['chlorate_table2_selected']:
        if not (0<=f2<=ft<=F):
            precip.append(dict(salt=salt,ratio=ratio,pHLabel=ph,Fe0=F,ClO30=C,FeII=f2,FeTotal=ft,
                               status='inconsistent exact analytical concentrations; no redox allocation'))
            continue
        ferric_aq=ft-f2; sol_total=F-ft
        # Without measuring solid FeII/III, total true oxidation can be anywhere
        # from measured dissolved ferric up to all dissolved FeII disappearance.
        # Full chlorate efficiency is optional tighter interval, not assumed.
        hi=6*C;lo=6*max(0,C-.012)
        maxOx=min(F-f2,hi)
        check(ferric_aq<=maxOx+1e-12,'chlorate-only interval feasible')
        solidFeIIlo=max(0.,F-f2-hi)
        solidFeIIhi=min(sol_total,F-f2-ferric_aq)
        check(solidFeIIlo<=solidFeIIhi+1e-12,'solid FeII interval')
        precip.append(dict(salt=salt,ratio=ratio,pHLabel=ph,Fe0=F,ClO30=C,FeII=f2,FeTotal=ft,
            status='feasible chlorate-only redox ledger',dissolvedFeIII=ferric_aq,solidFeTotal=sol_total,
            chlorateOnlyFeIIoxidation=[ferric_aq,maxOx],solidFeIIRange=[solidFeIIlo,solidFeIIhi],
            fullChlorateEfficiencyFeIIoxidationOverlap=[max(ferric_aq,lo),maxOx] if max(ferric_aq,lo)<=maxOx else None,
            minimumFeIIinSolidIfChlorateOnly=solidFeIIlo))
    return dict(kineticEndpoints=rows,precipitationEndpoints=precip)
def equilibrium_gates(trace):
    # Map only pO2 of IX to a hypothetical warm solution at exact lab T,salt,
    # Henry-linear dilute gas proxy; NO Martian-temperature solubility or rate.
    rows=list(csv.DictReader(LEDGER.open()))[:179]
    p=[float(x['pO2'])*100 for x in rows]
    target=float(rows[-1]['boundO2KgM2']);M0=float(rows[0]['o2KgM2'])
    out=[]
    for i,r in enumerate(trace):
        O=r['O2_umol_kg']*1e-6
        # conditional reference air dry pO2; lab water vapour correction not specified.
        H=O/(ATM*.2095)
        for day in [0,11,83,178]:
            kg_per_kg=H*p[day]*MW
            cap=kg_per_kg*15 # 15kg solvent, explicitly not pore volume/density inference
            out.append(dict(row=i,day=day,IX_pO2_Pa=p[day],warmProxy_O2_kg_per_kg=kg_per_kg,
                hypothetical15kgWaterInventory=cap,IXCumulativeSink=float(rows[day]['boundO2KgM2']),
                turnoversFor178daySink=target/cap,waterKgFor178daySinkAtThisP=target/kg_per_kg))
            check(0<cap<target,'stock limitation')
    return dict(M0=M0,IXtarget=target,IXpO2range=[min(p),max(p)],gates=out,
                FeII_mol_m2_forIX=4*target/MW,FeII_kg_m2_forIX=4*target/MW*.055845)
def dissolved_capacity_and_competition():
    # Separate hypothetical *solution* 15 L from trace molal solvent 15 kg.
    # No field-rate, pH or phase assumption. Q297 measured-mineral upper stock
    # supplies a separate cap; no instantaneous dissolution implied.
    summary=json.loads((HERE.parent/'Q-297/summary.json').read_text())
    shadow=next(r for r in summary['inventory'] if r['name']=='El Dorado Shadow')
    target=summary['IXtarget']; mineralCap=shadow['wide_g_kg']['allFeII'][1]*.001*45.
    neededFe=4*target/MW
    out=[]
    for FeM in [.00125,.01,.25]:
        F=15*FeM
        for C_M in [0,.001,.00167]:
            C=15*C_M
            # Initial finite oxygen supplied as illustrative 0.333mM in 15L;
            # not coexisting lab datasets, no real kinetic coupling. In other
            # scenario use total atmospheric stock to test global inventory.
            for o0 in [.000333*15,summary['M0']/MW]:
                # For feasible full maximal reaction y, determine possible xO2 & xCl.
                Fe=min(F,4*mineralCap/MW); y=min(Fe,4*o0+6*C)
                low=max(0.,(y-6*C)/4);high=min(o0,y/4)
                cmin=(y-4*high)/6;cmax=(y-4*low)/6
                check(low<=high+1e-14 and cmin>=-1e-14 and cmax<=C+1e-14,'competition stock')
                check(abs(4*low+6*cmax-y)<1e-12 and abs(4*high+6*cmin-y)<1e-12,'electron conservation')
                out.append(dict(hypotheticalInitialFe_M=FeM,hypotheticalClO3_M=C_M,
                    initialO2_mol=o0,initialFeII_mol=Fe,initialChlorate_mol=C,maxTotalFeIIoxidized_mol=y,
                    O2ConsumptionIfMaxOx_mol=[low,high],chlorateConsumptionIfMaxOx_mol=[cmin,cmax],
                    same15LSingleBatchO2Equivalent_kg=F*MW/4,
                    minimumEquivalentCompleteDissolvedFeBatchesIfO2Only=neededFe/F))
    return dict(Q297Shadow30mmUpperO2Equivalent_kg_m2=mineralCap,requiredFeII_mol_m2=neededFe,
                fractionOfUpperStockNeeded=target/mineralCap,conditional15LSolutionCases=out)
def main():
    acid=rate_audit(); trace=trace_audit();cl=chlorate_audit()
    cases=[]
    # 31C, pure O2 nominal solubility from actual table. Closed 30 min
    # headspace experiments are deterministic stress tests, not actual lab runs.
    t=31.; O=.000333;F=.25
    for vr,k in itertools.product([.0001,.01,1.],[0.,.0001,.032,.199]):
        cases.append(case(f'gas{vr}_transfer{k}',t,F,O,.02,vr,O,k))
    cases += [case('closedLiquid',t,F,O,.02,0,O,0),
              case('noInitialAq',t,F,O,.02,.01,0,.032),
              case('noInitialAqNoTransfer',t,F,O,.02,.01,0,0),
              case('noO2',t,F,O,.02,0,0,0),
              case('acidBatch22.5C',22.5,.00286,.0000653,.02,0,.0000653,0),
              case('acidBatch45C',45,.00222,.0000535,.02,0,.0000535,0)]
    outputs=[]
    for c in cases:
        runs=[run(c,h) for h in [8.,4.,2.,1.]]
        residual=abs(runs[-1]['O2Reacted']-runs[-2]['O2Reacted'])
        check(residual<1e-8,'temporal rate convergence')
        for r in runs:
            check(abs(r['netGasLoss']-r['aqChange']-r['O2Reacted'])<1e-13,'delivery not reaction')
        outputs.append(dict(case=c,runs=runs,finestChange=residual))
    out=dict(status='research-only',acidObservedRateAudit=acid,traceRates=trace,
             chlorate=cl,warmEquilibriumStockGates=equilibrium_gates(trace),
             closedAcidTransfer=outputs,competitionGates=dissolved_capacity_and_competition(),checks=checks,
             inputSHA=hashlib.sha256((HERE/'inputs.json').read_bytes()).hexdigest(),
             IXledgerSHA=hashlib.sha256(LEDGER.read_bytes()).hexdigest())
    (HERE/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('checks',checks,'runs',len(cases)*4)
if __name__=='__main__':main()
