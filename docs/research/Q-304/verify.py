"""Independent continuous reactor oracle + table arithmetic, no candidate imports."""
import csv,hashlib,json,math,pathlib
from scipy.integrate import solve_ivp
import numpy as np
HERE=pathlib.Path(__file__).resolve().parent
inputs=json.loads((HERE/'inputs.json').read_text())
out=json.loads((HERE/'results.json').read_text())
n=0
def check(ok,why):
    global n
    assert ok,why
    n+=1
def near(a,b,abs_tol=1e-12,rtol=1e-11):
    check(abs(a-b)<=abs_tol+rtol*abs(b),f'difference {a} versus {b}')
check(hashlib.sha256((HERE/'inputs.json').read_bytes()).hexdigest()==out['inputSHA'],'inputs SHA')
ledger=HERE.parent/'Q-262/oxygen-ledger.csv'
check(hashlib.sha256(ledger.read_bytes()).hexdigest()==out['IXledgerSHA'],'IX SHA')
rows=list(csv.DictReader(ledger.open()))
target=float(rows[178]['boundO2KgM2'])
# Recompute reported science contrasts using independent units and transformations.
for rec,a in zip(inputs['acid_table1_selected'],out['acidObservedRateAudit']['batch']):
    t,f,o,obs,calc=rec
    # Compute in mol/(m^3*s), then back to table scale.
    k_SI=math.exp(25.336)*math.exp(-82464/(8.314*(273.15+t)))/1000.
    expected=4*k_SI*f*o*.01*1e7
    near(a['independentPrediction'],expected)
    near(a['relativeError'],expected/obs-1)
for rec,a in zip(inputs['acid_table2'],out['acidObservedRateAudit']['transfer']):
    t,rpm,o,kl,obs,calc=rec
    k=math.exp(25.336)/math.exp(82464/(8.314*(273.15+t)))
    # Solve steady concentration algebra independently.
    dissolved=(o*1e-5*kl)/(kl+.25*k)
    pred=1e7*k*dissolved
    near(a['independentPrediction'],pred)
    near(a['relativeError'],pred/obs-1)
for rec,a in zip(inputs['trace_selected'],out['traceRates']):
    tab,I,t,C,pH,O,log=rec
    t_half=60*math.log(2)*10**(-log)
    near(a['halfLife_s'],t_half)
    near(a['apparentRate_kg_mol_s'],math.log(2)/(t_half*O*1e-6))
for a in out['warmEquilibriumStockGates']['gates']:
    rec=inputs['trace_selected'][a['row']]
    p=float(rows[a['day']]['pO2'])*100
    # back-convert 15 kg solvent and O2 mass to micromoles/kg at standard pO2.
    observed=(a['hypothetical15kgWaterInventory']/(15*.0319988))*1e6*101325*.2095/p
    near(observed,rec[5])
    near(a['turnoversFor178daySink']*a['hypothetical15kgWaterInventory'],target)
for rec,a in zip(inputs['chlorate_table1'],out['chlorate']['kineticEndpoints']):
    salt,ratio,ph,F,C,ph0,model,meas,phmod,phend=rec
    near(a['disappearance']+meas,F)
    near(a['apparentEfficiencyRange'][0]*6*C,F-meas)
    near(a['apparentEfficiencyRange'][1]*6*(C-.012),F-meas)
    near(a['requiredO2IfAllDisappearanceWereO2_mM']*4,F-meas)
    near(a['pHMeasuredDrop'],ph0-phend)
    check(F-meas<=6*C,'chlorate sufficient capacity')
for rec,a in zip(inputs['chlorate_table2_selected'],out['chlorate']['precipitationEndpoints']):
    salt,ratio,ph,F,C,ph0,f2,ft,phe=rec
    if f2>ft or ft>F:
        check(a['status'].startswith('inconsistent'),'flag contradictory measurement')
        continue
    for fsolid in a['solidFeIIRange']:
        # Assign actual solid Fe(II)/Fe(III), and calculate accepted electrons;
        # direct dissolved FeII disappearance is not the oxidation measure.
        solid3=F-ft-fsolid;aq3=ft-f2
        check(min(fsolid,solid3,aq3)>=-1e-12,'nonnegative phase stocks')
        check(0<=aq3+solid3<=6*C+1e-12,'sole-chlorate electron stock')
        near(f2+fsolid+aq3+solid3,F)
    lo,hi=a['chlorateOnlyFeIIoxidation']
    near(lo,ft-f2)
    near(hi,min(F-f2,6*C))
for a in out['competitionGates']['conditional15LSolutionCases']:
    y=a['maxTotalFeIIoxidized_mol'];O=a['initialO2_mol'];C=a['initialChlorate_mol'];F=a['initialFeII_mol']
    near(y,min(F,4*O+6*C))
    for x,z in zip(a['O2ConsumptionIfMaxOx_mol'],reversed(a['chlorateConsumptionIfMaxOx_mol'])):
        check(-1e-12<=x<=O+1e-12 and -1e-12<=z<=C+1e-12,'positive finite allocations')
        near(4*x+6*z,y)
    near(a['same15LSingleBatchO2Equivalent_kg']*a['minimumEquivalentCompleteDissolvedFeBatchesIfO2Only'],target)
# Integrate the *unsplit* physical concentrations with Radau. Scale every
# state by its typical magnitude to avoid absolute tolerance masking.
maxerr=0.;maxtemporal=0.;oracles=[]
for entry in out['closedAcidTransfer']:
    c=entry['case'];F=c['F0'];L=c['L0'];G=c['G0'];H=c['H'];kl=c['kLa'];K=c['K']
    near(c['K'],math.exp(25.336-82464/(8.314*(273.15+c['T_C']))))
    near(G,c['headspaceRatio']*.001*101325/(8.314*(273.15+c['T_C'])))
    if G: near(H*G,c['Ostar'])
    scale=np.array([max(F,1e-9),max(L,c['Ostar'],1e-9),max(G,L,c['Ostar'],1e-9),max(L+G,1e-9)])
    def rhs(t,u):
        f,l,g,x=u*scale
        q=K*f*l;j=kl*(H*g-l)
        return np.array([-4*q,j-q,-j,q])/scale
    sol=solve_ivp(rhs,[0,c['duration_s']],np.array([F,L,G,0])/scale,method='Radau',
                  rtol=2e-11,atol=2e-13)
    check(sol.success,sol.message)
    check(np.min(sol.y)>-1e-10,'oracle nonnegative')
    f,l,g,x=sol.y[:,-1]*scale
    near(f+4*x,F);near(l+g+x,L+G)
    best=entry['runs'][-1]
    err=abs(x-best['O2Reacted']);maxerr=max(maxerr,err)
    check(err<1e-9,'split vs continuous dose')
    for key,v in [('FinalFeII',f),('FinalDissolvedO2',l),('FinalGasO2',g),('O2Reacted',x)]:
        check(abs(best[key]-v)<1.5e-8,'final stock vs Radau')
    for r in entry['runs']:
        near(r['FinalFeII']+r['FeIIIProduced'],F)
        near(r['FinalDissolvedO2']+r['FinalGasO2']+r['O2Reacted'],L+G)
        near(r['FeIIIProduced'],4*r['O2Reacted'])
        near(r['HplusRemaining']+r['FeIIIProduced'],c['acid0'])
        near(r['waterProducedMol_L']*2,r['FeIIIProduced'])
        near(2*r['waterProducedMol_L'],4*r['O2Reacted'])
        near(r['netGasLoss']-r['aqChange'],r['O2Reacted'])
        check(0<=r['O2Reacted']<=min(F/4,L+G),'finite extent')
    delta=abs(entry['runs'][-1]['O2Reacted']-entry['runs'][-2]['O2Reacted'])
    near(delta,entry['finestChange'])
    maxtemporal=max(maxtemporal,delta)
    oracles.append(dict(name=c['name'],FeII=f,O2aq=l,O2gas=g,O2reacted=x,absDoseDifference=err,nfev=sol.nfev))
res=dict(status='pass',independentChecks=n,maxContinuousDoseAbsoluteError_mol_L=maxerr,maxTemporalDoseDelta_mol_L=maxtemporal,
         continuousOracles=oracles,resultsSHA=hashlib.sha256((HERE/'results.json').read_bytes()).hexdigest(),
         methodology='unsplit normalized physical states Radau rtol2e-11 atol2e-13, no candidate imports')
(HERE/'verification.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
print(n,maxerr,maxtemporal)
