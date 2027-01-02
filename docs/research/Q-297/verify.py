"""Independent Q297 audit; does not import candidate.
Alternative oxide-normalized phase LP, dual certificates, fixed-order
Gauss-Legendre on daily interpolation, mass/geometry/necessary gates.
"""
import csv, gzip, hashlib, json, math, pathlib
import numpy as np
from scipy.optimize import linprog
from numpy.polynomial.legendre import leggauss
P=pathlib.Path(__file__).resolve().parent
I=json.loads((P/'inputs.json').read_text())
D=json.loads(gzip.open(P/'results.json.gz','rt').read() if (P/'results.json.gz').exists() else (P/'results.json').read_text())
ledger=P.parent/'Q-262/oxygen-ledger.csv'
rows=list(csv.DictReader(ledger.open()))[:179]
g=3.71; MW=.0319988; R=8.314462618; day=86400.; rho=1500.;phi=.5;tau=3.
Fe=.055845; O=.0159994; FeO=Fe+O; Fe3=Fe+1.5*O
m=np.array([float(x['o2KgM2']) for x in rows]);target=float(rows[-1]['boundO2KgM2']);m0=m[0]
oth=np.array([float(x['pressure'])*100/g for x in rows])-m
noth=m/MW*(1e6/np.array([float(x['ppm']) for x in rows])-1)
T=np.array([float(x['temp'])+273.15 for x in rows]); ages=np.arange(179)
thaw=np.interp(252.,T,ages)
B=np.array([float(x['boundO2KgM2']) for x in rows])
count=0;maxLP=0.;maxDual=0.;maxDose=0.;maxGate=0.
def ck(x,msg):
    global count
    if not x:raise AssertionError(msg)
    count+=1
def near(x,y,atol=1e-12,rtol=1e-11):
    global maxGate
    x=float(x);y=float(y);maxGate=max(maxGate,abs(x-y))
    ck(abs(x-y)<=atol+rtol*abs(y),f'mismatch {x} {y}')
ck(D['inputSHA']==hashlib.sha256((P/'inputs.json').read_bytes()).hexdigest(),'input SHA')
ck(D['Q262SHA']==hashlib.sha256(ledger.read_bytes()).hexdigest(),'ledger SHA')
near(D['IXtarget'],target);near(D['M0'],m0)
# Alternate variable ordering: ferric oxide/sulfate/hematite, total Mt ferric
# and ferrous, ilmenite, Px, Ol. Normalize to ONE unit oxide equivalent
# exactly (equality). Then choose independently the oxide mass endpoint.
# This is a separate optimization from uncertain-oxide-mass LP and
# automatically uses independent extrema for each objective.
ORDER=[7,6,5,4,3,2,1,0]
red=np.array([0,0,0,0,1,1,1,1],float)
allv=np.ones(8); ferric=1-red
def objective_bounds(rec,ind,wide,obj):
    C=np.array(obj)[ORDER]
    maps={'Ol':[7],'Px':[6],'Ilm':[5],'Mt':[3,4],'npOx':[2],'Fe3Sulfate':[1],'Hm':[0]}
    A=[];bb=[]
    def ratio(vec,center,width):
        lo=max(0.,center-width);hi=min(1.,center+width)
        A.extend([lo*allv-vec,vec-hi*allv]);bb.extend([0.,0.])
    uncertainties=rec.get('unc',[2. if x else 0. for x in rec['phase']])
    if ind:
        uncertainties=list(uncertainties);uncertainties[3]=4. if rec['phase'][3] else 0.
    for name,p,u in zip(I['phaseOrder'],rec['phase'],uncertainties):
        vec=np.zeros(8);vec[maps[name]]=1.
        if wide and not p:u=max(u,2.)
        ratio(vec,p/100,u/100)
    ratio(ferric,rec['f3'],rec['f3unc'])
    if ind:
        vec=np.zeros(8);vec[4]=2.
        ratio(vec,rec['mt25']/100,.02 if rec['mt25'] or wide else 0.)
        vec=np.zeros(8);vec[3]=1.;vec[4]=-1.
        ratio(vec,rec['mt3']/100,.02 if rec['mt3'] or wide else 0.)
    elif not wide:
        vec=np.zeros(8);vec[4]=1.;vec[3]=-1.
        A.append(vec);bb.append(0.)
    oxide=FeO*allv if ind else FeO*red+Fe3*ferric
    width=max(rec['wunc'],.3) if ind and wide else rec['wunc']
    bounds=[]
    for sign,weight in [(1,max(0.,(rec['w']-width)/100)),(-1,(rec['w']+width)/100)]:
        sol=linprog(C*sign,A_ub=A,b_ub=bb,A_eq=[oxide],b_eq=[1.],bounds=(0,None),method='highs-ds')
        ck(sol.success,'alternate normalized oxide LP')
        bounds.append(float(C@sol.x*weight*MW/4))
    return bounds
lookup={x['name']:(x,False) for x in I['aggregate']}
lookup.update({x['name']:(x,True) for x in I['individual']})
capacity={}
for q in D['inventory']:
    rec,ind=lookup[q['name']]
    for name,e in q['envelopes'].items():
        wide=name=='wide';A=np.array(e['A']);rhs=np.array(e['b'])
        for key,obj in D['objectives'].items():
            ref=objective_bounds(rec,ind,wide,obj)
            for sign,side,val in [(1,'min',ref[0]),(-1,'max',ref[1])]:
                d=e['bounds'][key][side];x=np.array(d['primal']);y=np.array(d['dual']);c=sign*np.array(obj)
                res=max(0.,(A@x-rhs).max(),-x.min(),y.max(),-(c-A.T@y).min(),abs(c@x-y@rhs))
                maxDual=max(maxDual,res);ck(res<1e-8,'primal/dual certificate')
                cap=np.dot(np.array(obj),x)*MW/4
                near(cap,d['capacity']);maxLP=max(maxLP,abs(cap-val));ck(abs(cap-val)<1e-10,'normalized oxide independent optimum')
                if side=='max' and wide:capacity[(rec['name'],key)]=cap
# Independent fixed 24-node Gauss quadrature per interval.
nodes,weights=leggauss(24)
def integral(path,rp,opening):
    out=np.zeros((179,2))
    op=thaw if opening=='afterThaw' else 0.
    for i in range(178):
        out[i+1]=out[i]
        a=max(i,op);b=i+1
        if b<=a:continue
        t=(a+b)/2+(b-a)/2*nodes
        mm=np.interp(t,ages,m) if path=='IX' else m0
        tt=np.interp(t,ages,T);Pbar=g*(np.interp(t,ages,oth)+mm)
        n=mm/MW;partial=Pbar*n/(np.interp(t,ages,noth)+n)
        c=partial*MW/(R*tt)
        # use equivalent linear resistance in P, separate molecular factor
        factor=1e-7*tt**1.75*(1/31.9988+1/44.0095)**.5*101325/(16.6**(1/3)+26.9**(1/3))**2
        k=2*rp/3*(8*R*tt/(np.pi*MW))**.5
        d=1/(Pbar/factor+1/k)
        out[i+1]+=np.array([weights@c,weights@(c*d)])*(b-a)/2*day
    return out
doses={}
for q in D['transport']['doses']:
    key=(q['path'],q['rp'],q['opening']);a=integral(*key);doses[key]=a
    for x,y in [(q['C'],a[-1,0]),(q['DgC'],a[-1,1])]:
        maxDose=max(maxDose,abs(x-y)/max(abs(y),1e-30));near(x,y)
for row in D['transport']['columnGates']:
    f=row['area'];S=rho*capacity[(row['soil'],row['phase'])]
    cap1=f*S*.001;cap30=f*S*.03;capBelow=f*S*.029
    a=doses[(row['path'],row['rp'],row['opening'])]
    W=f*phi/tau/.001;wet=W*row['liquidDK']*a[-1,0];dry=W*a[-1,1]
    wetMax=min(m0,cap1+min(capBelow,wet));dryMax=min(m0,cap1+min(capBelow,dry))
    threshold=max(0.,(max(0.,target-cap1)-wet)/(dry-wet))
    for k,v in [('capCrust',cap1),('capColumn',cap30),('capBelow',capBelow),('wetDeepSupply',wet),('dryDeepSupply',dry),
                ('wetTotalUpper',wetMax),('dryTotalUpper',dryMax),('minimumGasFractionBySupply',threshold),
                ('requiredLiquidDKForTarget',max(0.,target-cap1)/(W*a[-1,0]))]:near(row[k],v)
    days=np.where(B>np.minimum(m0,cap1+np.minimum(capBelow,W*row['liquidDK']*a[:,0]))+1e-12)[0]
    ck(row['firstIXDayExceedsWetUpper']==(int(days[0]) if days.size else None),'first exceed')
    ck(row['targetPossibleByStock']==bool(cap30>=target),'stock gate');ck(row['targetPossibleEvenFullGas']==bool(dryMax>=target),'gas gate')
for row in D['transport']['surfaceGates']:
    s=rho*capacity[('El Dorado Shadow',row['phase'])];r=row['radius'];f=row['area'];e=row['exposure']
    # equivalent hemispheres computed via discrete grain count, not candidate
    # volume factor. Projected solid-area f(1-phi)e, disk pi r².
    a=f*(1-phi)*e;N=a/(math.pi*r*r)
    sectorVol=(N/2)*(4*math.pi/3)*r**3
    extMass=sectorVol*rho/(1-phi)
    extCap=sectorVol/(1-phi)*s
    Ic=doses[(row['path'],1e-5,'afterThaw')][-1,0]
    supply=math.inf if row['film']==0 else a*3e-11*Ic/row['film']
    ext=min(extCap,supply);inner=min(f*s*.03-extCap,f*phi/tau*3e-11*Ic/r)
    # allow every FeII atom in first physical row to occupy exterior,
    # subject to exposed sector's pure-Fe mass ceiling.
    segregatedCap=min(f*s*2*r,extMass*MW/(4*Fe))
    segregatedTotal=min(m0,f*s*.03,min(segregatedCap,supply)+f*phi/tau*3e-11*Ic/r)
    for k,v in [('extCapacity',extCap),('extArea',a),('extUpper',ext),('innerUpper',inner),('totalUpper',min(m0,ext+inner)),
                ('segregatedExtCapacityUpper',segregatedCap),('segregatedTotalUpper',segregatedTotal)]:near(row[k],v)
    if row['film']:near(row['extSupply'],supply)
    else:ck(row['extSupply'] is None,'no infinite JSON')
for row in D['transport']['shellRequirements']:
    cap=capacity[(row['soil'],row['phase'])]*rho*row['depth']*row['area']
    near(row['accessibleCapacity'],cap)
    if cap>=target:
        v=target/cap;d=row['radius']*(1-(1-v)**(1/3))
        near(row['neededVolumeFraction'],v);near(row['neededRadialShell_m'],d,atol=1e-15)
    else:ck(row['neededVolumeFraction'] is None and row['neededRadialShell_m'] is None,'impossible shell stock')
for q in D['laboratory']['Fo90']:
    demand=q['formulaRate']*.2*MW/4
    near(q['potentialO2DemandFlux'],demand,atol=1e-20)
    near(q['lab9DayPotentialDemandKgPerMineralM2'],demand*9*day)
    near(q['requiredAreaDays_m2_day_perGroundM2_forIX'],target/(demand*day))
    near(q['conditionalAllFo90_3cm_9DayDemandKgM2'],demand*9*day*3*(1-phi)*.03/135e-6)
for q in D['laboratory']['aqueousFeIIExamples']:
    near(q['eventualO2Demand_sameConcentrationBasis'],q['measuredFeII_reported_mm']/4)
result=dict(checks=count,maxIndependentLPAbsKgPerKg=maxLP,maxCertificateResidual=maxDual,
            maxRelativeDoseError=maxDose,maxAbsoluteDifferenceMixedUnits=maxGate,
            verifiedRows=dict(inventory=len(D['inventory']),column=len(D['transport']['columnGates']),
            surface=len(D['transport']['surfaceGates']),shell=len(D['transport']['shellRequirements'])))
(P/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
