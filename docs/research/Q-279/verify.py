"""Independent finite inventory, dose and continuous-time checks for Q279.
The continuous reference implements the transport and shrinking-core ODE in
scaled inventory variables; it does not call Column.rhs/rates/coeff/run.
"""
import csv, dataclasses, gzip, hashlib, importlib.util, json, math, pathlib, sys
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.sparse import lil_matrix
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q279',HERE/'pore-grains.py')
candidate=importlib.util.module_from_spec(spec); sys.modules[spec.name]=candidate; spec.loader.exec_module(candidate)
filename=HERE/'results.json.gz'
result=json.loads(gzip.open(filename,'rt').read() if filename.exists() else (HERE/'results.json').read_text())
ledger=HERE.parent/'Q-262/oxygen-ledger.csv'
rows=list(csv.DictReader(ledger.open()))[:179]
age=np.array([float(x['day']) for x in rows]); air=np.array([float(x['o2KgM2']) for x in rows])
M=.0319988; g=3.71; R=8.314462618; day=86400.; m0=float(air[0])
p=np.array([float(x['pO2'])*100 for x in rows])
bgM=np.array([float(x['pressure'])*100/g for x in rows])-air
bgN=(air/M)*(1e6/np.array([float(x['ppm']) for x in rows])-1)
Tarr=np.array([float(x['temp'])+273.15 for x in rows])
soilC=.163*.72*(.0159994/2)/(.72*.0718444+.28*.1596882/2)
S=soilC*1500
oldQ273=json.loads((HERE.parent/'Q-273/front-results.json').read_text())
count=0
def check(ok,why):
    global count
    if not ok:raise AssertionError(why)
    count+=1
check(result['ledgerSHA256']==hashlib.sha256(ledger.read_bytes()).hexdigest(),'ledger digest')
check(abs(S-oldQ273['S'])<1e-12,'Q273 capacity')
check(abs(S-result['capPerVolume'])<1e-12,'Q279 capacity')
check(abs(result['airInitial']-m0)<1e-15,'opening stock')
check(abs(result['IXtarget']-float(rows[-1]['boundO2KgM2']))<1e-15,'baseline target')
for i in range(len(rows)):
    n=air[i]/M
    check(abs(g*(air[i]+bgM[i])*n/(bgN[i]+n)-p[i])<1e-11,'legacy pO2')
out={'checks':None,'rows':len(result['rows']),'maxDailyClosure':0.,'maxRawStepResidual':0.,'maxSpatialDelta':0.,'maxRelativeSpatialDelta':0.,'doseTrials':0,'maxDoseRelativeError':0.,'continuousReference':[]}
records={r['case']['name']:r for r in result['rows']}
for r in result['rows']:
    C=r['case']; B=np.array(r['finalB']); pore=np.array(r['finalPore']); z=np.array(r['cellThickness'])
    cap=np.array(r['capacity']); n=r['n']; nc=max(2,n//4)
    want=S*z*C['fraction']*(1-C['init_shell'])**3
    if C['geom'] not in ('dry','reactiveThawPlug'):want[:nc]=0
    check(np.max(np.abs(want-cap))<1e-16,'capacity per cell')
    check(abs(z.sum()-C['depth'])<1e-15,'geometric depth')
    check(abs(B.sum()-r['bound'])<1e-14,'bound sum')
    check(abs(pore.sum()-r['pore'])<1e-14,'pore sum')
    for b,pp,limit in zip(B,pore,cap):
        check(0<=b<=limit+1e-13,'binding limits')
        check(pp>=0,'pore positive')
    prior=0.
    for q in r['trace']:
        a,b,pp=q['air'],q['bound'],q['pore']
        for v in [a,b,pp]:check(v>=0,'nonnegative inventories')
        check(b>=prior-1e-13,'monotone binding'); prior=b
        res=abs(a+b+pp-m0); out['maxDailyClosure']=max(out['maxDailyClosure'],res)
        check(res<3e-13,'oxygen mass closure')
    a=r['finalAir']; nO=a/M
    pp=g*(bgM[-1]+a)*nO/(bgN[-1]+nO)
    check(abs(pp-r['pO2EndPa'])<1e-12,'atmospheric pressure')
    check(abs(r['heatProxy_J_m2']-B.sum()*(2*825.5-4*272.04)*1e3/M)<1e-6,'reaction energy proxy')
    check(cap.sum()<=C['depth']*C['fraction']*1500*(1-C['init_shell'])**3*soilC+1e-14,'capacity total bounded')
    check(abs(r['bound']-r['coarseBound'])-r['spatialRefinementAbs']<1e-15,'refinement report')
    out['maxSpatialDelta']=max(out['maxSpatialDelta'],r['spatialRefinementAbs'])
    if r['bound']>0:out['maxRelativeSpatialDelta']=max(out['maxRelativeSpatialDelta'],r['spatialRefinementAbs']/r['bound'])
    raw=r['stats'].get('maxRawUnclosedMassPerStep',0.)
    out['maxRawStepResidual']=max(out['maxRawStepResidual'],raw)
    check(raw<3e-10,'raw step residual before closure adjustment')
    if C['geom']=='ice' or C['ks']==0 or C['fraction']==0 or C['obstruction']==0:
        check(r['bound']==0,'negative control')
    if C['geom'] in ('thawPlug','thinThawPlug'):
        for q in r['trace']:
            if q['day']<result['thawDay']:check(q['bound']==q['pore']==0,'oxygen-free closed ice before imposed thaw')
# monotonic controls along independently selected reaction/passivation axes
ks=[1e-9,1e-6,1e-3]
Dprod=[1e-18,1e-14,1e-10,math.inf]
for k in ks:
    values=[records[f'dry-k{k:g}-prod{D:g}']['bound'] for D in Dprod]
    check(np.all(np.diff(values)>=0),'more permeable product layer raises uptake')
for D in Dprod:
    values=[records[f'dry-k{k:g}-prod{D:g}']['bound'] for k in ks]
    check(np.all(np.diff(values)>=0),'higher reaction coefficient raises uptake')
# Independent local reaction update via quadrature over consumed core radius.
# Compare arbitrary initial shell and oxygen dose; include exact saturation.
rng=np.random.default_rng(20270102)
for j in range(120):
    C=candidate.Case('dose-audit',geom='dry',radius_grain=10**rng.uniform(-5,-3),
       ks=10**rng.uniform(-10,-2),Dprod=10**rng.uniform(-18,-9) if j%5 else math.inf,
       init_shell=float(rng.uniform(0,.15)))
    col=candidate.Column(C,8)
    gas=np.ones(8); liq=np.zeros(8)
    b0=col.cap*rng.uniform(0.,.9,size=8)
    remaining=np.cbrt(1-b0/col.cap)*C.radius_grain*(1-C.init_shell)
    fullDose=[]
    for i,ro in enumerate(remaining):
        # dB/dr = -4 pi N * S_solid * r^2, S_solid=capacity per
        # unit sphere volume of pure solid. Divide by 4pi N/R.
        # Integrate directly in radius, independent of implemented cubic.
        def integrand(r):
            term=1/C.ks
            if math.isfinite(C.Dprod):term+=(r-r*r/C.radius_grain)/C.Dprod
            return soilC*3000*term
        fullDose.append(quad(integrand,0,ro,epsabs=1e-15,epsrel=2e-13)[0])
    fullDose=np.array(fullDose)
    h=float(10**rng.uniform(1,8)); factors=rng.uniform(.01,1.3,size=8); c=fullDose*factors/h
    bnew,derivative=col.advance_grains(b0,c,h,gas,liq)
    newradius=np.cbrt(np.maximum(0.,1-(b0+bnew)/col.cap))*C.radius_grain*(1-C.init_shell)
    for i,(r0,r1) in enumerate(zip(remaining,newradius)):
        wanted=min(fullDose[i],c[i]*h)
        if factors[i]>=1:
            # Inverse cube root amplifies one-ulp mass rounding near radius=0.
            # Verify saturated mass exactly within roundoff; then use boundary r=0.
            check(abs(b0[i]+bnew[i]-col.cap[i])<2e-15*col.cap[i],'saturated mass ulp')
            r1=0.
        got=quad(integrand,r1,r0,epsabs=1e-15,epsrel=2e-13)[0]
        rel=abs(got-wanted)/wanted
        out['doseTrials']+=1; out['maxDoseRelativeError']=max(out['maxDoseRelativeError'],rel)
        check(rel<1e-9,f'independent radius quadrature {j=} {i=} {rel=} {got=} {wanted=} {r0=} {r1=} {factors[i]=} {bnew[i]=} {col.cap[i]=}')
        check(derivative[i]>=0,'positive derivative')
        if factors[i]>1:check(abs(b0[i]+bnew[i]-col.cap[i])<1e-13,'saturation')

# Independent Fickian/Knudsen H2O-vapor sanity comparison to Hudson 2007
# (not an O2 pore measurement and no fit to IX).
wet_ref=[]
for T in [200.,260.]:
  for rad in [1e-7,1e-6,1e-5,1e-4]:
    Dm=1e-7*T**1.75*math.sqrt(1/18.01528+1/44.0095)/((600/101325.)*(12.7**(1/3)+26.9**(1/3))**2)
    Dk=2*rad/3*math.sqrt(8*R*T/(math.pi*.01801528))
    d=1e4/6/(1/Dm+1/Dk)
    wet_ref.append(dict(T=T,radius=rad,D_cm2_s=d))
check(2.8<wet_ref[-1]['D_cm2_s']<5.4,'open pores magnitude at 260K')
check(.38-.26<wet_ref[-3]['D_cm2_s']<.38+.26,'packed dust magnitude')
out['HudsonH2OControl']=wet_ref

def continuous(C,n=12,max_step=.5):
    """Separate reference implementation, equations assembled face by face.
    State y[0]=air/m0, y[i+1]=pore mass/(V_i*cs), y[n+i+1]=bound/cap_i.
    Scaled state avoids unduly loose absolute tolerance in small O2 inventories.
    """
    capD=.0001 if C.geom=='thinThawPlug' else C.cap_depth
    nc=max(2,n//4); dz=np.r_[np.full(nc,capD/nc),np.full(n-nc,(C.depth-capD)/(n-nc))]
    N=(1-.5)*C.fraction*dz/(4*np.pi*C.radius_grain**3/3)
    cap=S*dz*C.fraction*(1-C.init_shell)**3
    if C.geom not in ('dry','reactiveThawPlug'):N[:nc]=cap[:nc]=0.
    sclB=np.where(cap>0,cap,1.)
    cs=1e-5
    def phase(thaw):
        gas=np.ones(n); liq=np.zeros(n)
        if C.geom not in ('dry','dryCap'):
            gas[:nc]=.2 if C.geom=='thawChannels' else 0.
            if thaw and C.geom!='ice':liq[:nc]=1-gas[:nc]
        v=.5*dz*C.fraction*(gas+liq*C.liquid_K)
        return gas,liq,v
    split=float(np.interp(252.,Tarr,age))
    intervals=[(0.,178.,False)]
    if C.geom not in ('ice','dry','dryCap'):intervals=[(0.,split,False),(split,178.,True)]
    mass=np.zeros(n); bound=np.zeros(n); a=m0; maxClosure=0; accepted=0
    for ta,tb,thaw in intervals:
        gas,liq,V=phase(thaw); denom=np.where(V>0,V*cs,1.)
        initial=np.r_[a/m0,mass/denom,bound/sclB]
        def fun(t,y):
            T=float(np.interp(t,age,Tarr)); A=y[0]*m0; oth=float(np.interp(t,age,bgM))
            P=g*(oth+A); nO=A/M; pt=P*nO/(float(np.interp(t,age,bgN))+nO)
            cAir=pt*M/(R*T)
            dm=1e-7*T**1.75*math.sqrt(1/31.9988+1/44.0095)/((P/101325.)*(16.6**(1/3)+26.9**(1/3))**2)
            dk=(2/3)*C.radius_pore*math.sqrt(8*R*T/(math.pi*M))
            coeff=C.obstruction*(gas*(dm*dk/(dm+dk))+liq*C.liquid_K*C.liquid_D)
            pore=np.where(V>0,y[1:n+1]*cs,0.)
            f=np.zeros(n+1)
            if coeff[0]>0:f[0]=C.fraction*(cAir-pore[0])/(C.external_film+dz[0]/(2*coeff[0]))
            for i in range(1,n):
                if coeff[i-1]>0 and coeff[i]>0:
                    f[i]=C.fraction*(pore[i-1]-pore[i])/(dz[i-1]/(2*coeff[i-1])+dz[i]/(2*coeff[i]))
            b=np.zeros(n)
            for i in range(n):
                if C.ks>0 and N[i]>0 and gas[i]+liq[i]>0 and y[n+1+i]<1:
                    core=C.radius_grain*(1-C.init_shell)*max(0.,1-max(0.,y[n+1+i]))**(1/3)
                    resist=1/(C.ks*core**2)
                    if math.isfinite(C.Dprod):resist+=(C.radius_grain-core)/(core*C.radius_grain*C.Dprod)
                    b[i]=4*np.pi*N[i]*(gas[i]+liq[i])*pore[i]/resist
            return day*np.r_[-f[0]/m0,(f[:-1]-f[1:]-b)/denom,b/sclB]
        J=lil_matrix((2*n+1,2*n+1),dtype=bool)
        J[0,0]=J[0,1]=True
        for i in range(n):
            J[1+i,0]=J[1+i,n+1+i]=True
            J[1+i,max(1,i):min(n+1,i+3)]=True
            J[n+1+i,1+i]=J[n+1+i,n+1+i]=True
        sol=solve_ivp(fun,(ta,tb),initial,method='BDF',jac_sparsity=J.tocsr(),rtol=2e-8,atol=2e-11,max_step=max_step)
        if not sol.success:raise RuntimeError(C.name+' '+sol.message)
        A=sol.y[0]*m0
        MM=sol.y[1:n+1]*denom[:,None]
        BB=sol.y[n+1:]*sclB[:,None]
        residual=float(np.max(np.abs(A+MM.sum(0)+BB.sum(0)-m0)))
        maxClosure=max(maxClosure,residual)
        check(residual<2e-10,'reference conserved')
        check(np.min(MM)>-1e-11 and np.min(BB)>-1e-11 and np.max(BB-cap[:,None])<1e-9,'reference positivity')
        a=A[-1]; mass=MM[:,-1]; bound=BB[:,-1]; accepted+=len(sol.t)-1
    return dict(bound=float(bound.sum()),pore=float(mass.sum()),air=float(a),maxClosure=maxClosure,steps=accepted)
for name in ['dry-k1e-06-prod1e-14','dry-k1e-06-prod1e-12','thawPlug-k0.001-prodinf','thawChannels-k1e-06-prod1e-12']:
    Cargs=dict(records[name]['case'])
    if Cargs['Dprod'] is None:Cargs['Dprod']=math.inf
    C=candidate.Case(**Cargs)
    ref=continuous(C,12)
    model=candidate.record(C,12,method='implicit',maxstep=.125)
    delta=abs(ref['bound']-model['bound'])
    # time discretization error, same geometry and resolution. A sub-day
    # backward Euler step has first-order exposure error; no bitwise claim.
    check(delta<max(2e-10,4e-4*ref['bound']),'independent continuous trajectory')
    out['continuousReference'].append(dict(name=name,n=12,reference=ref,implicitBound=model['bound'],absDelta=delta,relativeDelta=delta/max(ref['bound'],1e-30)))
    print(name,ref,delta,flush=True)
out['checks']=count
(HERE/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps(out,indent=2,allow_nan=False))
