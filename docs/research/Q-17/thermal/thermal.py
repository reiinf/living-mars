#!/usr/bin/env python3
"""Independent Q-17 thermal/CO2 controls. Python standard library only. Run from any directory."""
from pathlib import Path
import math as m, cmath as cm, json, statistics, sys
HERE=Path(__file__).resolve().parent
P=88775.244; D=86400.; W=2*m.pi/P; SIG=5.670374419e-8; CP=735.; L=590000.; TR=150.; G=3.71
TH=(.06,.06,.12,.24,.48,.96,1.92,2.88,3.84,5.76)
def p_mbar(t):
    x=1-t/216.592
    return 5179.5*m.exp(216.592/t*(-14.740846*x+2.4327015*x**1.9-5.3061778*x**2.9))
def bisect(fn,lo,hi):
    if fn(lo)>0 or fn(hi)<0:raise ValueError(('not bracketed',lo,hi,fn(lo),fn(hi)))
    for i in range(64):
        mid=(lo+hi)/2
        if fn(mid)<0:lo=mid
        else:hi=mid
    return (lo+hi)/2
def frost(p):return bisect(lambda t:p_mbar(t)-p,85.,216.58)
def mesh(I,grid=1,deep=800):
    ds=[];ks=[];Cs=[];owners=[]
    ns=(1,)*10 if grid==0 else (32*grid,8*grid,4*grid,2*grid,1,1,1,1,1,1)
    for j,w in enumerate(TH):
        cv=1.e6 if j<2 else 1.55e6;k=(I if j<2 else deep)**2/cv
        for _ in range(ns[j]):ds.append(w/ns[j]);ks.append(k);Cs.append(cv*w/ns[j]);owners.append(j)
    gs=[1./(.5*ds[j]/ks[j]+.5*ds[j+1]/ks[j+1]) for j in range(len(ds)-1)]
    return ds,Cs,gs,2*ks[0]/ds[0],owners
def adm(I,deep=800):
    # Analytic two-layer impedance. Physical heat capacity values cancel from semi-infinite admittances;
    # propagation argument uses the top diffusivity. Sign convention e^(iwt).
    y1=I*cm.sqrt(1j*W); y2=deep*cm.sqrt(1j*W)
    v=cm.tanh(.12*cm.sqrt(1j*W)*1e6/I)
    return y1*(y2+y1*v)/(y1+y2*v)
def discrete(I,n,grid,face,deep=800):
    ds,c,k,ks,_=mesh(I,grid,deep);dt=P/n
    s=(1-cm.exp(-1j*W*dt))/dt
    y=c[-1]*s
    for j in reversed(range(len(k))):y=c[j]*s+k[j]*y/(k[j]+y)
    return ks*y/(ks+y) if face else y
def transfer_report():
    out=[]
    for T in (145,180,220):
     for I in (100,179,250,343,436):
        B=.10+4*.96*SIG*T**3
        true=1/(B+adm(I));assert abs(adm(I,I)-I*cm.sqrt(1j*W))<1e-12
        gs=[(0,48,False),(1,48,False),(1,96,False),(2,48,False),(2,96,False),(4,192,False),(4,192,True),(4,384,True),(8,768,True)]
        errors=[]
        for g,n,face in gs:
            approx=1/(B+discrete(I,n,g,face));errors.append(dict(grid=g,n=n,surfaceFace=face,amplitudeErrorPct=100*(abs(approx)/abs(true)-1),phaseErrorDeg=m.degrees(cm.phase(approx/true))))
        out.append(dict(linearTemperatureK=T,sensibleH=.10,inertia=I,skinDepthM=I/1.e6*m.sqrt(P/m.pi),analyticAmplitudeKPerW=abs(true),analyticLagDeg=-m.degrees(cm.phase(true)),errors=errors))
    return out
def local_force(a,b,x):
    # primitive of max(0,a+b cos(h)); starts at reference local midnight h=-pi.
    h=m.acos(min(1.,max(-1.,-a/b))); k=m.floor((x+m.pi)/(2*m.pi));u=max(-h,min(h,x-k*2*m.pi))
    sc=m.sin(h); return k*2*(a*h+b*sc)+a*(u+h)+b*(m.sin(u)+sc)
def latitude_ab(lo,hi,ls):
    dec=m.asin(m.sin(m.radians(25.2))*m.sin(m.radians(ls)))
    u0,u1=m.sin(m.radians(lo)),m.sin(m.radians(hi))
    return [(u*m.sin(dec),m.sqrt(1-u*u)*m.cos(dec)) for u in [u0+(j+.5)/5*(u1-u0) for j in range(5)]]
def mean_insol(ab,x0,x1):
    return sum((local_force(a,b,x1)-local_force(a,b,x0))/(x1-x0) for a,b in ab)/len(ab)
def geographic_report(lslist):
    err=[]; perlon=[]; fractions=[]
    for day,ls in enumerate(lslist):
        for lo,hi in [(-60,-55),(-55,-50)]:
            ab=latitude_ab(lo,hi,ls); zonal=mean_insol(ab,-m.pi,m.pi);lenh=2*m.pi*D/P
            rs=[]
            for j in range(12):
                h=-m.pi+2*m.pi*(((day*D/P)%1)+(j+.5)/12)
                rs.append(mean_insol(ab,h,h+lenh)/zonal)
            mu=statistics.mean(rs); err.append(abs(mu-1));perlon.extend(1/r for r in rs);fractions.extend(r/mu for r in rs)
    return dict(modelDays=len(lslist),modelDayFractionSol=D/P,physicalSols=len(lslist)*D/P,rotating12CentroidAdjustmentMaxAbsPct=100*max(err),independentLonToOneDayReferenceRequiredScaleRange=[min(perlon),max(perlon)],conservedLongitudeIlluminationRangeOverDay=[min(fractions),max(fractions)],dayMidnightPhaseMarchMeanMinutesPerEarthDay=24*60*(1-D/P))
class O:
    """Independent forward Thomas solves with explicit skin at node or surface face.
    Construct numerical Jacobian action through unit-top Dirichlet response, not principal backward recursion."""
    def __init__(self,I,grid,n,opening,m0,face=False,duration=P):
        ds,C,K,Ks,idx=mesh(I,grid);self.ds=ds;self.C=C;self.K=K;self.dt=duration/n;self.m=m0;self.t=[opening[i] for i in idx];self.skin=self.t[0];self.face=face
        # Flat Dirichlet temperature applied to the surface or the finite top soil node. Unknowns below it.
        self.start=0 if face else 1;j0=self.start;Kleft=Ks if face else K[0];self.kl=Kleft
        self.l=[];self.u=[];self.di=[]
        for j in range(j0,len(C)):
            left=Ks if j==0 else K[j-1];right=K[j] if j<len(K) else 0
            self.l.append(-left if j>j0 else 0);self.u.append(-right);self.di.append(C[j]/self.dt+left+right)
        for i in range(1,len(self.l)):
            self.l[i]/=self.di[i-1];self.di[i]-=self.l[i]*self.u[i-1]
        z=[0.]*len(self.di);z[0]=Kleft;self.v=self.solve(z)
    def solve(self,r):
        for j in range(1,len(r)):r[j]-=self.l[j]*r[j-1]
        for j in reversed(range(len(r))):r[j]=(r[j]-(self.u[j]*r[j+1] if j+1<len(r) else 0))/self.di[j]
        return r
    def advance(self,sw,down,H,air,Tf,eps,gas=10000):
        dt,mo,to=self.dt,self.m,self.skin;j0=self.start;a=self.solve([self.C[j]/dt*self.t[j] for j in range(j0,len(self.C))])
        ct=(0 if self.face else self.C[0])+CP*mo
        def demand(t):return ct*(t-to)/dt+self.kl*(t*(1-self.v[0])-a[0])-(sw+eps*(down-SIG*t**4)+H*(air-t))
        dm0=demand(Tf)*dt/L
        if dm0>gas+1e-10:raise ValueError('finite external gas exhausted; cannot preserve prescribed pressure')
        if dm0< -mo:
            dm=-mo;ts=bisect(lambda t:demand(t)-L*dm/dt,75.,360.)
        else:dm=dm0;ts=Tf
        t1=([ts] if not self.face else [])+[x+y*ts for x,y in zip(a,self.v)]
        mn=mo+dm;ds=sum((t-n0)*c for t,n0,c in zip(t1,self.t,self.C))
        ice=CP*(mn*(ts-TR)-mo*(to-TR)); upstream=CP*dm*(ts-TR)
        lw=eps*(down-SIG*ts**4);sH=H*(air-ts)
        closure=ds+ice-L*dm-(sw+lw+sH)*dt-upstream
        self.m=mn;self.skin=ts;self.t=t1;return ts,dm,closure
def run_case(q,grid,n,shape,face=False,I=100):
    col=O(I,grid,n,q['openingSoil'],q['m0'],face=face);ab=latitude_ab(*q['latBounds'],q['Ls']);z=mean_insol(ab,-m.pi,m.pi)
    # From the Q15 frozen discrete ray with old mass emissivity and end temperature. Fixed incident solar shape
    # here deliberately removes material feedback; this isolates operator error and not main optical calculation.
    e=(.96+.87*q['m0'])/(1+q['m0']);down=q['netLWsurface']/e+SIG*q['closingSoil'][0]**4
    tf=frost(q['pcClosing']);tmp=[];depo=sub=er=0;ss=0.
    for j in range(n):
        k=mean_insol(ab,-m.pi+2*m.pi*j/n,-m.pi+2*m.pi*(j+1)/n)/z if shape else 1
        sw=q['solarAbsorbed']*k;ss+=sw/n
        t,dm,rs=col.advance(sw,down,q['H'],q['lowerK'],tf,e);tmp.append(t);depo+=max(0,dm);sub+=max(0,-dm);er=max(er,abs(rs))
    return dict(I=I,n=n,grid=grid,face=face,diurnal=shape,TsMinK=min(tmp),TsMaxK=max(tmp),terminalTsK=col.skin,netKgM2=col.m-q['m0'],depositKgM2=depo,sublimateKgM2=sub,maxAbsResidualJm2=er,absSolarMeanErrorWm2=abs(ss-q['solarAbsorbed']))
def case_report():
    vals=json.loads((HERE/'cases.json').read_text())['cases'];out=[]
    for x in vals:
        results=[run_case(x,g,n,d,f,I) for g,n,d,f,I in [(0,1,False,False,100),(1,1,False,False,100),(1,48,True,False,100),(1,96,True,False,100),(2,48,True,False,100),(2,96,True,False,100),(4,192,True,False,100),(4,192,True,True,100),(2,96,True,True,250),(2,96,True,True,436)]]
        out.append(dict(lat=x['lat'],Ls=x['Ls'],day=x['day'],m0=x['m0'],sourceClosingK=x['closingSoil'][0],sourceCO2mbar=x['pcClosing'],daily=results))
    return out
def phase_report():
    T=frost(6.);C=60000.;M=600/G
    # Energy per m2, both phases share measured-model effective cp; U_l includes gas's reference +L.
    def state(t):gas=min(M,100*p_mbar(t)/G);return (C+M*CP)*(t-TR)+L*gas, M-gas
    U=state(T)[0];out={'Tf6mbar':T,'finiteColumnMassKgM2':M,'closedDose':[]}
    for Q in (0,-2e6,-60e6,0,2e6):
        nq=bisect(lambda tt:state(tt)[0]-U-Q,85.,210.);end,ice=state(nq)
        out['closedDose'].append(dict(netHeatJm2=Q,finalK=nq,finiteIceKgM2=ice,atmosphericMbar=(M-ice)*G/100,enthalpyResidualJm2=end-U-Q))
    e=.95;down=SIG*T**4-20/e;o=O(100,1,48,[T]*10,0);mass=depo=sub=0;err=0
    for j in range(48):
        _,dm,r=o.advance(0 if j<24 else 40,down,0,T,T,e,gas=3-o.m)
        if j==23:mass=o.m
        depo+=max(0,dm);sub+=max(0,-dm);err=max(err,abs(r))
    out['reversible']={'expectedEachWayKgM2':20*P/2/L,'nightKgM2':mass,'grossDepKgM2':depo,'grossSubKgM2':sub,'endKgM2':o.m,'maxAbsResidualJm2':err}
    try:O(100,1,2,[T]*10,0).advance(0,down,0,T,T,e,gas=.01)
    except ValueError:out['inconsistentPressureWithExhaustedGasRejected']=True
    a=O(100,1,2,[T]*10,.01);ts,dm,r=a.advance(40,down,0,T,T,e);out['exhaustedIce']={'remainingKgM2':a.m,'dm':dm,'TsK':ts,'aboveFrostK':ts-T,'closure':r}
    return out
def seasons():
    # Q11 modern solar longitude, same Kepler orbit/day midpoint convention. No redundant raster/year file.
    ecc=.0934;phi=m.radians(25.2);lp=m.radians(251.);nu=m.asin(m.sin(m.radians(12.))/m.sin(phi))-lp
    E0=2*m.atan2(m.sqrt(1-ecc)*m.sin(nu/2),m.sqrt(1+ecc)*m.cos(nu/2));origin=E0-ecc*m.sin(E0)
    out=[]
    for d in range(687):
        M=origin+2*m.pi*(d+.5)/687;E=M
        for _ in range(7):E-=(E-ecc*m.sin(E)-M)/(1-ecc*m.cos(E))
        n=2*m.atan2(m.sqrt(1+ecc)*m.sin(E/2),m.sqrt(1-ecc)*m.cos(E/2));out.append(m.degrees(n+lp)%360)
    return out
def generate():
    data=seasons()
    out=dict(semantics='Isolated numerical controls, no new heat or prognostic atmosphere. Area checks over actual Q15 year; isolated one-sol cases use same input power, not 86400-s day sums.',harmonic=transfer_report(),finitePhase=phase_report(),rotatingBudget=geographic_report(data),cases=case_report())
    dest=HERE/'results.json';dest.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');return out
def operator_fixtures():
    vals=json.loads((HERE/'cases.json').read_text())['cases']; out=[]
    for q in vals:
      for g,n,diurnal,I,duration in ((0,1,False,100,D),(1,48,True,100,P),(2,96,True,436,P)):
        init=q['openingSoil'];c=O(I,g,n,init,q['m0'],duration=duration);ab=latitude_ab(*q['latBounds'],q['Ls']);z=mean_insol(ab,-m.pi,m.pi)
        e=(.96+.87*q['m0'])/(1+q['m0']);down=q['netLWsurface']/e+SIG*q['closingSoil'][0]**4
        tf=frost(q['pcClosing']); tas=q['lowerK'];h=q['H']; ss=[]
        for j in range(n):
            angle=lambda x:-m.pi+2*m.pi*x/n
            sw=q['solarAbsorbed']*(mean_insol(ab,angle(j),angle(j+1))/z if diurnal else 1);ts,dm,rr=c.advance(sw,down,h,tas,tf,e)
            ss.append([sw,ts,dm,c.m,rr])
        out.append(dict(id=f"{q['lat']}/{q['LsTarget']}/{n}",grid=g,n=n,I=I,m=q['m0'],init=init,dt=duration/n,eps=e,down=down,air=tas,H=h,Tf=tf,pCO2=q['pcClosing'],fromQ15=(n==1),q15EndM=q['m1'],q15EndT=q['closingSoil'][0],ss=ss))
    return out
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='for-js':print(json.dumps(operator_fixtures(),separators=(',',':'),allow_nan=False))
    else:generate()

