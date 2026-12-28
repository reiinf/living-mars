#!/usr/bin/env python3
"""Independent multilayer admittance; synthetic identifiability experiments, no mass score input."""
from pathlib import Path
import math as m, cmath as cm, itertools as it, json, statistics, hashlib, sys, os
HERE=Path(__file__).resolve().parent
P=88775.244; Y=687*86400.; SIG=5.670374419e-8
FREQ={'sol':2*m.pi/P,'halfSol':4*m.pi/P,'year':2*m.pi/Y}
FLUX={'sol':80.,'halfSol':12.,'year':20.}
B=lambda T,eps=.96,H=.10:H+4*eps*SIG*T**3
B0=B(180)
# p=[I1,Cv1,d,I2]; halfspace I2. No depth inferred from a pole temperature.
def down(p,w,architecture='two'):
    I,C,d,I2=p; v=cm.sqrt(1j*w); z=I2*v
    layers=[(I,C,d)]
    if architecture=='q17' and d<.12:layers.append((100.,1e6,.12-d))
    for inertia,cv,depth in reversed(layers):
        y=inertia*v;a=cm.tanh(v*depth*cv/inertia)
        z=y*(z+y*a)/(y+z*a)
    return z
def skin(p,f,Bv=B0,architecture='two',source=None):return (FLUX[f] if source is None else source)/(Bv+down(p,FREQ[f],architecture))
def apparent(p,Bv=B0,architecture='two'):
    """Equivalent homogeneous *amplitude* under pure harmonic and known boundary.
    Not a TES night/day retrieval; different phase remains."""
    den=abs(Bv+down(p,FREQ['sol'],architecture));x=(-Bv+m.sqrt(max(0.,2*den**2-Bv**2)))/2
    i=x/m.sqrt(FREQ['sol']/2)
    h=skin(p,'sol',Bv,architecture);hh=FLUX['sol']/(Bv+i*cm.sqrt(1j*FREQ['sol']))
    return i,m.degrees(cm.phase(h/hh))
def at_depth(p,f,z):
    """Transfer function T(z)/Tsurface within finite top layer or lower halfspace.
    This physically placed temperature sensor provides an independent depth ruler."""
    I,C,d,I2=p;w=FREQ[f];v=cm.sqrt(1j*w);g=v*C/I;zt=down(p,w)
    if z<=d:return cm.cosh(g*z)-zt/(I*v)*cm.sinh(g*z)
    y1=cm.cosh(g*d)-zt/(I*v)*cm.sinh(g*d)
    return y1*cm.exp(-v*(z-d)*1.55e6/I2)
def finite_column_adm(layers,deepCv,deepI,omega,dt,spaceStepFraction=.025):
    """Finite FV on conservative thermal resistance, massless true boundary face.
    Lower depth 10 skins. All control interfaces align. Exact BE complex frequency discrete response."""
    deeper=deepI/deepCv*m.sqrt((2*m.pi/omega)/m.pi);lay=layers+[(deepI,deepCv,10*deeper)]
    ds=[];cs=[];ks=[]
    for I,C,D in lay:
      delta=I/C*m.sqrt((2*m.pi/omega)/m.pi)
      n=max(1,m.ceil(D/(spaceStepFraction*delta)))
      ds.extend([D/n]*n);cs.extend([C*D/n]*n);ks.extend([I*I/C]*n)
    s=(1-cm.exp(-1j*omega*dt))/dt;g=cs[-1]*s
    for j in reversed(range(len(ds)-1)):
      k=1/(ds[j]/(2*ks[j])+ds[j+1]/(2*ks[j+1]));g=cs[j]*s+k*g/(k+g)
    k=2*ks[0]/ds[0];return k*g/(k+g)
def verification():
    ref=[250.,1e6,.12,800.]
    out=[]
    for f,w in FREQ.items():
      for architecture in ['two','q17']:
        p=ref if architecture=='two' else [250.,1e6,.03,800.]
        layers=[(p[0],p[1],p[2])]+([(100.,1e6,.12-p[2])] if architecture=='q17' else [])
        a=down(p,w,architecture)
        for tsteps,dx in [(192,.1),(384,.025)]:
          z=finite_column_adm(layers,1.55e6,p[3],w,2*m.pi/w/tsteps,dx)
          err=abs(z-a)/abs(a)
          out.append(dict(f=f,architecture=architecture,n=tsteps,skinFraction=dx,complexRelativeError=err))
    return out
def phi(h):return m.degrees(cm.phase(h))
def vector(p,Bv=B0,architecture='two',freqs=('sol','year')):
    return [skin(p,f,Bv,architecture) for f in freqs]
def equal_family(ref):
    out=[]
    for cv in (.55e6,.75e6,1e6,1.25e6,1.55e6):
        x=[ref[0],cv,ref[1]*ref[2]/cv,ref[3]]
        responses=vector(x,freqs=tuple(FREQ))
        pT=at_depth(x,'sol',.05)*skin(x,'sol')
        yT=at_depth(x,'year',.05)*skin(x,'year')
        out.append(dict(I=x[0],Cv=x[1],dM=x[2],I2=x[3],k=x[0]**2/cv,surfaceMaxAbsDeltaK=max(abs(a-b) for a,b in zip(responses,vector(ref,freqs=tuple(FREQ)))),capacityJperM2K=cv*x[2],resistanceM2KperW=x[2]/(x[0]**2/cv),probeAt5cmSol=dict(ampK=abs(pT),phaseDeg=phi(pT)),probeAt5cmYear=dict(ampK=abs(yT),phaseDeg=phi(yT))))
    return out
def profilebank():
    # Keep architecture fixed in broad inverse demonstration, then independent Q17-style control.
    for I,C,d,I2 in it.product(range(100,501,25),(.55e6,.75e6,1e6,1.25e6,1.55e6),(.01,.03,.06,.12,.24,.48),(150,250,350,800,1600)):
        yield(I,C,d,I2)
def compress(rows,metric='maxComplexTemperatureErrorK'):
    if not rows:return {'count':0}
    out=dict(count=len(rows))
    for j,key in enumerate(['I1','Cv','dM','I2']):
        vs=sorted(set(r[0][j] for r in rows));out[key]=vs
    out['dMRange']=[min(out['dM']),max(out['dM'])]
    out['dExamples']=[]
    for d in out['dM']:
        r=min([r for r in rows if r[0][2]==d],key=lambda t:(t[1],t[0]))
        out['dExamples'].append(dict(p=list(r[0]),**{metric:r[1]},sampleFrequencyErrorsK=r[2],missingBoundaryMagnitudeWm2=r[3],equivalentAmplitudeI=r[4]))
    return out
def scan(ref,Buse=B0,brief=False):
    truth={f:skin(ref,f,Buse) for f in FREQ}
    combos={'solOnly':('sol',),'yearOnly':('year',),'solAndYear':('sol','year'),'allThree':tuple(FREQ)}
    rows=[]
    for p in profilebank():
        hs={f:skin(p,f,Buse) for f in FREQ};errors={f:abs(hs[f]-truth[f]) for f in FREQ}
        missing={f:abs((Buse+down(p,FREQ[f]))*truth[f]-FLUX[f]) for f in FREQ}
        ai,_=apparent(p,Buse);rows.append((p,errors,missing,ai))
    out=dict(n=len(rows),reference=dict(p=ref,responses={f:{'ampK':abs(h),'phaseDeg':phi(h)}for f,h in truth.items()},equivalentAmplitudeI=apparent(ref,Buse)[0]))
    out['acceptance']={}
    for tol in (.3,2.,5.):
      by={}
      for key,fs in combos.items():
        by[key]=compress([(p,max(e[f]for f in fs),{f:e[f]for f in fs},{f:u[f]for f in fs},a) for p,e,u,a in rows if max(e[f] for f in fs)<=tol])
      out['acceptance'][str(tol)]=by
    # True flux is fixed only for synthetic clean control. Alternate ±.05 real boundary slope and unknown forcing
    # harmonic ≤5 W/m² per frequency are not implemented physical sources; exact matching may be possible.
    allowed=[];allowedB=[]
    for p,e,u,a in rows:
        crit=max(u.values())
        if crit<=5:allowed.append((p,crit,e,u,a))
        best=min((max(abs((bb+down(p,FREQ[f]))*truth[f]-FLUX[f]) for f in FREQ),bb) for bb in (Buse-.05,Buse,Buse+.05))
        if best[0]<=5:allowedB.append((p,best[0],e,u,a))
    out['possibleExactMatchWithDifferentUnknownBoundary']={'max5WAllHarmonics':compress(allowed,metric="worstComplexFluxNeededWm2"),'plusSlopeStress':compress(allowedB,metric="worstComplexFluxNeededWm2AtBestSlope")}
    if brief:return {tol:{k:{'count':v['count'],'dMRange':v.get('dMRange')} for k,v in c.items()} for tol,c in out['acceptance'].items()}
    return out
def jacob(ref):
    """Tiny independent symmetric Gram Jacobi eigenvalues; no numpy.
    A known analytic null is also checked via central derivatives and exact family."""
    def vals(p,keys):
        # For a complex thermal harmonic any two times 12h apart are independent data only in real mean,
        # not in harmonic phase. Both values are explicitly retained for rank illustration.
        T=[skin(p,f) for f in keys if f in FREQ]
        if keys==('T02','T14'):
            h=skin(p,'sol');return [(h*cm.exp(2j*m.pi*(a-12)/24)).real for a in (2,14)]
        if keys==('ampSol','ampYear'):return [abs(skin(p,f)) for f in ('sol','year')]
        return [v for h in T for v in (h.real,h.imag)]
    def eig(A):
        A=[r[:] for r in A];n=len(A)
        for _ in range(1000):
            p,q=max(((i,j)for i in range(n)for j in range(i+1,n)),key=lambda t:abs(A[t[0]][t[1]]))
            if abs(A[p][q])<1e-14:break
            theta=.5*m.atan2(2*A[p][q], A[q][q]-A[p][p]);c,s=m.cos(theta),m.sin(theta)
            app,aqq,apq=A[p][p],A[q][q],A[p][q]
            A[p][p]=c*c*app+s*s*aqq-2*c*s*apq;A[q][q]=s*s*app+c*c*aqq+2*c*s*apq;A[p][q]=A[q][p]=0
            for j in range(n):
                if j in (p,q):continue
                a,b=A[j][p],A[j][q];A[j][p]=A[p][j]=c*a-s*b;A[j][q]=A[q][j]=s*a+c*b
        return sorted([A[i][i]for i in range(n)],reverse=True)
    out={}
    for label,keys in [('twoOppositeLocalTimes',('T02','T14')),('twoAmplitudeOnly',('ampSol','ampYear')),('complexSol',('sol',)),('complexSolAndYear',('sol','year')),('threeComplex',tuple(FREQ))]:
        eps=1e-5;cols=[]
        for i in range(4):
            diff=[x[:] for x in (ref,ref)];diff[0][i]*=m.exp(-eps);diff[1][i]*=m.exp(eps)
            cols.append([(b-a)/(2*eps) for a,b in zip(vals(diff[0],keys),vals(diff[1],keys))])
        area=len(cols[0]);frob=m.sqrt(sum(x*x for col in cols for x in col))
        # columns ln Cv and ln d are algebraically identical, not merely numerically close.
        nullAbs=max(abs(a-b)for a,b in zip(cols[1],cols[2]))
        # Quotient by known exact null: Jacobian acts on orthonormal log coordinates [I,(Cv+d)/sqrt(2),I2].
        cs=[cols[0],[(a+b)/m.sqrt(2) for a,b in zip(cols[1],cols[2])],cols[3]]
        # Stable rank uses matrix small and Gram eig; cap analytic rank for simple projected observations.
        sv=[m.sqrt(max(0,v)) for v in eig([[sum(a*b for a,b in zip(c,d)) for d in cs]for c in cs])]
        maxRank=1 if label=='twoOppositeLocalTimes' else min(area,3)
        survivors=[x for j,x in enumerate(sv) if j<maxRank and x>sv[0]*1e-8]
        out[label]=dict(nObservations=area,jacobianRows=[list(v)for v in zip(*cols)],exactNullDirectionLog=[0,1,-1,0],maxNumericalNullAbsK=nullAbs,quotientSingulars=sv,rank=len(survivors),conditionOnIdentifiedSubspace=survivors[0]/survivors[-1])
    return out
def map_bridge():
    # A numerical illustrative translation from the homogeneous-amplitude proxy, not a local TES inversion.
    table=[]
    for I in (100,179,250,343,436):
      for d in (.01,.03,.06,.12,.24,.48):
        for C in (.55e6,1e6,1.55e6):
          p=[I,C,d,800.];q=apparent(p,architecture='q17');annual=skin(p,'year',architecture='q17')
          table.append(dict(Iintrinsic=I,Cv=C,dM=d,IapparentAmplitude=q[0],phaseMismatchDeg=q[1],annualAmpK=abs(annual),annualPhaseDeg=phi(annual)))
    return table
def radiance():
    out=[]
    for Ts in (145,180,220):
      for eps in (.87,.90,.96,1.):
        # No atmosphere; blackbody ratio. Reflected/downward neglected deliberately.
        Tb=Ts*eps**.25;out.append(dict(Ts=Ts,emissivity=eps,brightnessK=Tb,TbiasK=Tb-Ts))
    # Uniform arithmetic temperature and 4th-power average of an unresolved footprint.
    out.append(dict(equalAreaExamples=[dict(T1=a,T2=b,arithmeticK=(a+b)/2,bolometricK=((a**4+b**4)/2)**.25)for a,b in[(150,210),(145,240),(180,200)]]))
    return out
def boundary_examples(ref):
    base={}
    for f in FREQ:
        h=skin(ref,f)
        base[f]=dict(refAmpK=abs(h),refLagDeg=-phi(h),perturbedSlopePeakDifferenceK=max(abs(skin(ref,f,Bv=b)-h) for b in (B0-.05,B0+.05)),deltaF1WTempAmpK=abs(skin(ref,f,source=1.)))
    p=[250.,1e6,.06,800.]
    b={}
    for f in FREQ:
        target=skin(ref,f);a=(B0+down(p,FREQ[f]))*target-FLUX[f]
        b[f]={'neededFComplex':[a.real,a.imag],'neededFAbsWm2':abs(a),'temperatureErrorKIfNoCorrection':abs(skin(p,f)-target)}
    return dict(boundaryReference=base,otherDepthForTwoLayer=p,correctionThatWouldMimicReference=b,latentUpperEquivalentKgM2per1W100EarthDays=100*86400/590000)
def main():
    ref=[250.,1e6,.12,800.]
    o=dict(method='Conditional synthetic identifiability, no observed cap or temperature inversion; same Q17 dry properties and periods.',reference=dict(p=ref,periodsS=dict(sol=P,year=Y,halfSol=P/2),fluxWm2=FLUX,linearT=180,epsilon=.96,H=.1,robin=B0),checks=verification(),exactFamily=equal_family(ref),profileScreen=scan(ref),temperatureSensitivity={str(T):scan(ref,B(T),True) for T in (145,220)},jacobian=jacob(ref),q17ThreeLayerBridge=map_bridge(),radiance=radiance(),boundary=boundary_examples(ref))
    (HERE/'results.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
