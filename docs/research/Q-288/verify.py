"""Independent checks for Q288 physical geometry, upper bounds and kinetics.
Continuous reference assembles inventories and face fluxes separately from
candidate implicit time update. Local radial dose quadrature independent.
"""
import csv, dataclasses, gzip, hashlib, importlib.util, json, math, pathlib, sys
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.sparse import lil_matrix
HERE=pathlib.Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('q288',HERE/'surface-grains.py'); model=importlib.util.module_from_spec(sp);sys.modules[sp.name]=model;sp.loader.exec_module(model)
p=HERE/'results.json.gz'
data=json.loads(gzip.open(p,'rt').read() if p.exists() else (HERE/'results.json').read_text())
ledger=list(csv.DictReader((HERE.parent/'Q-262/oxygen-ledger.csv').open()))[:179]
age=np.array([float(x['day']) for x in ledger]); oxygen=np.array([float(x['o2KgM2']) for x in ledger])
MW=.0319988; R=8.314462618; g=3.71; day=86400.; m0=float(oxygen[0]); phi=.5;tau=3.
Mbg=np.array([float(x['pressure'])*100/g for x in ledger])-oxygen
Nbg=oxygen/MW*(1e6/np.array([float(x['ppm']) for x in ledger])-1.)
Tbg=np.array([float(x['temp'])+273.15 for x in ledger])
S=.163*.72*(.0159994/2)/(.72*.0718444+.28*.1596882/2)*1500
thaw=float(np.interp(252.,Tbg,age))
checks=0
def check(ok,why):
    global checks
    if not ok: raise AssertionError(why)
    checks+=1
def air(t,a):
    T=float(np.interp(t,age,Tbg));P=g*(float(np.interp(t,age,Mbg))+a); n=a/MW
    p=P*n/(float(np.interp(t,age,Nbg))+n)
    return T,P,p,p*MW/(R*T)
def config(C):
    a=dict(C)
    if a['Dprod'] is None:a['Dprod']=math.inf
    return model.Case(**a)
def independent_geometry(c,sub,bulk,film):
    nr=round(c.capDepth/(2*c.rg)); dz=2*c.rg/sub; nb=nr*sub
    nf=film if c.exteriorContact else 0; ai=nf; pi=ai+1
    diffs=np.r_[np.full(nb,dz),np.full(bulk,(c.depth-c.capDepth)/bulk)]
    n=pi+len(diffs);N=np.zeros(n); solid=c.area*(1-phi)
    Vg=4*math.pi*c.rg**3/3
    # compute hemispheres from projected count, not candidate sector fraction
    faces=solid*c.exteriorContact; nrow=solid*2*c.rg/Vg
    eCount=faces/(math.pi*c.rg**2); rowIndices=pi+np.arange(nr)*sub+sub//2
    if c.capReactive:N[rowIndices]=nrow
    N[rowIndices[0]]-=eCount/2
    if nf:N[0]=eCount/2
    N[pi+nb:]=solid*diffs[nb:]/Vg
    cap=N*Vg*(1-c.shellFrac)**3*S/(1-phi)
    # radial liquid shell series resistor and explicit residual half-film
    rfilm=np.zeros(n)
    for i in rowIndices:
        if N[i]>0:rfilm[i]=c.radialFilmFrac/(1+c.radialFilmFrac)/(4*math.pi*N[i]*c.rg*c.liquidD*c.liquidK)
    if nf:rfilm[0]=c.exteriorFilm/nf/2/(faces*c.liquidD*c.liquidK)
    return dict(nr=nr,nb=nb,nf=nf,ai=ai,pi=pi,n=n,faces=faces,idx=rowIndices,
                dz=diffs,counts=N,cap=cap,rfilm=rfilm,exteriorN=eCount)
check(abs(data['capacityPerVolume']-S)<1e-12,'source Fe capacity')
check(abs(data['thawDay']-thaw)<1e-12,'pinned thaw threshold')
check(abs(data['airInitial']-m0)<1e-15,'opening stock')
out={'checks':None,'rows':len(data['rows']),'maxMassResidual':0.,'maxRawResidual':0.,'maxDoseRelativeError':0.,
     'quadratureTrials':0,'continuous':[],'mesh':{},'fluxBounds':[]}
for row in data['rows']:
    c=config(row['case']); sub=row['sub'];bulk=row['bulk'];film=row['filmNodes']; geo=independent_geometry(c,sub,bulk,film)
    cap=geo['cap']; M=np.array(row['finalM']);B=np.array(row['finalB'])
    check(geo['n']==row['n'],'node count')
    check(np.max(np.abs(cap-np.array(row['capacity'])))<3e-15,'capacity per site')
    check(abs(cap.sum()-row['totalCapacity'])<2e-15,'no Fe double count')
    check(abs(geo['faces']-row['externalArea'])<1e-15,'projected area')
    check(abs(geo['faces']*c.exteriorFilm-row['externalLiquidVolume'])<1e-15,'film volume')
    check(abs(geo['exteriorN']-row['exteriorGrains'])<1e-6,'distinct surface count')
    check(abs(c.rg/(c.area*phi/tau*c.liquidD*c.liquidK)-row['fixedPathResistance'])<1e-5,'fixed path')
    check(np.all(np.array(row['radialShellVolume'])<=c.area*phi*2*c.rg+1e-15),'radial water geometry')
    for el,b,bmax in zip(M,B,cap):
        check(el>=0,'positive oxygen'); check(0<=b<=bmax+1e-13,'finite capacity')
    check(abs(B.sum()-row['bound'])<2e-15,'bound total')
    check(abs(M[geo['ai']]-row['trace'][-1]['air'])<2e-15,'air total')
    check(abs(air(178.,M[geo['ai']])[2]-row['pO2EndPa'])<1e-12,'partial pressure')
    prev=[0.,0.,0.]
    for state in row['trace']:
        bind=[state['externalBound'],state['capBound'],state['belowBound']]
        for x,y in zip(bind,prev):check(x>=y-1e-13,'monotone binding')
        vals=bind+[state['air'],state['pore'],state['film']]
        check(all(x>=0 for x in vals),'nonnegative pools')
        err=abs(sum(vals)-m0);out['maxMassResidual']=max(out['maxMassResidual'],err);check(err<2e-12,'mass')
        if not c.thaw or state['day']<=thaw:
            check(sum(bind)+state['pore']+state['film']==0,'no uptake before opening')
        prev=bind
    out['maxRawResidual']=max(out['maxRawResidual'],row['maxRawMassResidual'])
    check(row['maxRawMassResidual']<3e-10,'pre-correction mass')
    # Independent discrete time upper bounds. Integrating across diffusive
    # edges with nonnegative downstream inventories and surface concentration
    # gives bound <= sum(c_air, max air stock)*dt / full path resistance.
    # This includes the half film-cell to actual external reaction boundary.
    dt=row['dt'];times=np.unique(np.r_[np.arange(0.,178+dt/2,dt),np.arange(179),178.,thaw])
    exposure=sum((b-a)*day*air(b,m0)[3] for a,b in zip(times[:-1],times[1:]) if a>=thaw) if c.thaw else 0.
    interiorFinal=B[geo['pi']:].sum()
    Rcap=(c.rg if c.capReactive else c.capDepth)/(c.area*phi/tau*c.liquidD*c.liquidK)
    insideLimit=exposure/Rcap
    outsideLimit=exposure*geo['faces']*c.liquidD*c.liquidK/c.exteriorFilm
    outsideFinal=B[0] if geo['nf'] else 0.
    check(interiorFinal<=insideLimit+2e-10,'first physical grain center supply bound')
    check(outsideFinal<=outsideLimit+2e-10,'exterior full film supply bound')
    out['fluxBounds'].append(dict(name=c.name,sub=sub,dt=dt,filmNodes=film,
                          inner=interiorFinal,innerUpper=insideLimit,outer=outsideFinal,outerUpper=outsideLimit))
    if c.ks==0 or not c.thaw:check(row['bound']==0,'zero controls')
for name in ['buried-only','full-eligible','thin-film','passivating']:
    rows=[r for r in data['rows'] if r['case']['name']==name and r['sub'] in [1,3,5] and r['bulk'] in [16,32,64]]
    standard=[next(r for r in rows if r['sub']==s and r['dt']==dt and r['filmNodes']==(0 if name=='buried-only' else f)) for s,dt,f in [(1,.5,1),(3,.25,2),(5,.125,4)]]
    x,y,z=[r['bound'] for r in standard]
    check(abs(z-y)<5e-3*max(z,1e-30),'convergence all families')
    check(all(r['centerDepth']==standard[0]['centerDepth'] for r in standard),'unchanged physical locations')
    out['mesh'][name]=dict(coarse=x,medium=y,fine=z,relativeMedFine=abs(z-y)/z)
# refined time at same physical mesh, then subdivide; no changed geometry.
full=[r for r in data['rows'] if r['case']['name']=='full-eligible']
def get(sub,film,dt):return next(r['bound'] for r in full if r['sub']==sub and r['filmNodes']==film and r['dt']==dt)
out['separateMesh']=dict(timeChange=abs(get(3,2,.25)-get(3,2,.125)),
    spaceChange=abs(get(3,2,.125)-get(5,4,.125)),filmOnlyChange=abs(get(5,4,.125)-get(5,8,.125)))
check(out['separateMesh']['spaceChange']<2e-7,'same-time mesh convergence')
check(out['separateMesh']['filmOnlyChange']<2e-8,'film-only convergence')
# independently audit integrated exposure over actual radial coordinate,
# with the explicit series radial/film resistance, upper saturation.
rng=np.random.default_rng(20270102)
for j in range(90):
    c=model.Case('audit',exteriorContact=rng.uniform(.05,1.),exteriorFilm=10**rng.uniform(-7,-3),
             radialFilmFrac=rng.uniform(0.,.25),ks=10**rng.uniform(-9,-2),
             Dprod=10**rng.uniform(-18,-10) if j%5 else math.inf,shellFrac=rng.uniform(0,.15))
    col=model.Model(c,3,3,2)
    geo=independent_geometry(c,3,3,2);cap=geo['cap'];N=geo['counts']; ok=N>0
    b0=cap*rng.uniform(0.,.9,size=len(cap))
    r0=c.rg*(1-c.shellFrac)
    radii=r0*np.cbrt(np.maximum(0.,1-np.divide(b0,cap,out=np.ones_like(b0),where=cap>0)))
    # Integrate R(B) dB using core physical radius in meters.
    def f(i,r):
        solidS=S/(1-phi)
        term=1/c.ks
        if math.isfinite(c.Dprod):term+=(r-r*r/c.rg)/c.Dprod
        return solidS*(term+4*math.pi*N[i]*geo['rfilm'][i]*r*r)
    full=np.zeros(len(cap))
    for i in np.flatnonzero(ok):full[i]=quad(lambda r:f(i,r),0,radii[i],epsabs=1e-15,epsrel=2e-13)[0]
    h=10**rng.uniform(1,8); factors=rng.uniform(.01,1.3,size=len(cap)); cvec=full*factors/h
    delta,der=col.dose(b0,cvec,h,ok)
    fin=r0*np.cbrt(np.maximum(0.,1-np.divide(b0+delta,cap,out=np.ones_like(b0),where=cap>0)))
    for i in np.flatnonzero(ok):
        if factors[i]>=1:
            check(abs(b0[i]+delta[i]-cap[i])<2e-15*cap[i],'exact saturation ulp')
            fin[i]=0.
        wanted=min(full[i],full[i]*factors[i]);got=quad(lambda r:f(i,r),fin[i],radii[i],epsabs=1e-15,epsrel=2e-13)[0]
        rel=abs(got-wanted)/wanted
        out['maxDoseRelativeError']=max(out['maxDoseRelativeError'],rel);out['quadratureTrials']+=1
        check(rel<1e-9,'dose quadrature');check(der[i]>=0,'positive dose derivative')
def continuous(c,sub=1,bulk=8,film=2):
    # Before imposed thaw everything receiving oxygen is disconnected,
    # zero state. Then constant volume in every pore/film node, variable P/T.
    geo=independent_geometry(c,sub,bulk,film)
    N=geo['counts'];cap=geo['cap'];rr=geo['rfilm'];n=geo['n'];ai=geo['ai'];pi=geo['pi'];nf=geo['nf'];nb=geo['nb']
    dz=geo['dz']; V=np.zeros(n); cs=1e-5; Mscale=np.ones(n); Mscale[ai]=m0
    if nf:V[:nf]=geo['faces']*c.exteriorFilm/nf*c.liquidK
    V[pi:pi+nb]=c.area*phi*dz[:nb]*c.liquidK; V[pi+nb:]=c.area*phi*dz[nb:]
    Mscale[V>0]=V[V>0]*cs; Bscale=np.where(cap>0,cap,1.)
    def fun(t,y):
        a=y[ai]*m0; T,P,p,ca=air(t,a)
        F=np.zeros(n-1); conc=y[:n]*cs;conc[ai]=ca
        if nf:
            k=geo['faces']*c.liquidD*c.liquidK/(c.exteriorFilm/nf)
            for i in range(nf-1):F[i]=k*(conc[i]-conc[i+1])
            F[nf-1]=2*k*(conc[nf-1]-ca)
        dm=1e-7*T**1.75*math.sqrt(1/31.9988+1/44.0095)/((P/101325.)*(16.6**(1/3)+26.9**(1/3))**2)
        dk=2*c.rp/3*math.sqrt(8*R*T/(math.pi*MW)); dry=phi/tau*dm*dk/(dm+dk); liquid=phi/tau*c.liquidD*c.liquidK
        vals=np.r_[np.full(nb,liquid),np.full(bulk,dry)]
        F[ai]=c.area*2*liquid/dz[0]*(ca-conc[pi])
        for i in range(len(dz)-1):
            F[pi+i]=c.area*(conc[pi+i]-conc[pi+i+1])/(dz[i]/(2*vals[i])+dz[i+1]/(2*vals[i+1]))
        rate=np.zeros(n)
        if c.ks:
            for i in np.flatnonzero(N>0):
                if y[n+i]>=1:continue
                core=c.rg*(1-c.shellFrac)*max(0.,1-max(0.,y[n+i]))**(1/3)
                rad=1/(c.ks*core*core)
                if math.isfinite(c.Dprod):rad+=(c.rg-core)/(core*c.rg*c.Dprod)
                rate[i]=conc[i]/(rr[i]+rad/(4*math.pi*N[i]))
        dmvec=np.r_[0.,F]-np.r_[F,0.]-rate
        return day*np.r_[dmvec/Mscale,rate/Bscale]
    J=lil_matrix((2*n,2*n),dtype=bool)
    for i in range(n):
        J[i,max(i-1,0):min(i+2,n)]=True;J[i,ai]=True;J[i,n+i]=True
        J[n+i,i]=True;J[n+i,n+i]=True
    initial=np.zeros(2*n);initial[ai]=1.
    sol=solve_ivp(lambda t,y:fun(t+thaw,y),(0.,178.-thaw),initial,method='BDF',jac_sparsity=J.tocsr(),rtol=2e-8,atol=2e-11,max_step=.5)
    assert sol.success,sol.message
    M=sol.y[:n]*Mscale[:,None];B=sol.y[n:]*Bscale[:,None]
    err=float(np.max(np.abs(M.sum(0)+B.sum(0)-m0)))
    check(err<2e-10,'continuous reference mass')
    check(np.min(M)>-1e-10 and np.min(B)>-1e-10 and np.max(B-cap[:,None])<1e-9,'continuous positivity')
    return dict(bound=float(B[:,-1].sum()),outer=float(B[0,-1]) if nf else 0.,massError=err,steps=len(sol.t)-1)
for name in ['full-eligible','passivating','thin-film','buried-only']:
    c=config(next(r['case'] for r in data['rows'] if r['case']['name']==name))
    ref=continuous(c)
    test=model.Model(c,1,8,2).run(.125)
    e=abs(ref['bound']-test['bound'])
    check(e<max(2e-10,ref['bound']*.002),'same-space independent continuous reference')
    out['continuous'].append(dict(name=name,reference=ref,implicitBound=test['bound'],absoluteDelta=e,relativeDelta=e/ref['bound']))
    print(name,ref,test['bound'],e,flush=True)
out['checks']=checks
(HERE/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='fluxBounds'},indent=2))
