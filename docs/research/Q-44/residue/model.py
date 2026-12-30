"""Finite conditional warm drying/refill and dilute cold freeze. No IX changes."""
from pathlib import Path
import math,sys,importlib.util
from dataclasses import dataclass, replace
from scipy.optimize import brentq
BASE=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('q44_q42',BASE/'Q-42/coupled/model.py')
q42=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q42;spec.loader.exec_module(q42)
R,T0,RV,CV,CVW,UV0,HSOL=q42.R,q42.T0,q42.RV,q42.CV,q42.CVW,q42.UV0,q42.HSOL
MW=q42.q34.MW

def saturation_ratio(t):
    if not .2<=t<=10:raise ValueError('warm halite proxy domain')
    x=(26.218+.0072*t+.000106*t*t)/100 # Potter/Babcock/Brown low-T extrapolation
    return x/(1-x)

@dataclass(frozen=True)
class Box:
    V:float;cap:float;W:float;S:float;N:float;I:float
    # positive Hs means dissolution endothermic relative to chosen Q34 dissolved reference.
    Hs:float=0.; dense_henry_factor:float=1.;cold_factor:float=1.
    gaugeW:float=0.;gaugeS:float=0.;gaugeC:float=0.
    def check(self):
        if not all(math.isfinite(x) for x in vars(self).values()) or min(self.W,self.S,self.N,self.I)<0 or min(self.V,self.cap)<=0 or not -70000<=self.Hs<=70000 or not 0<=self.dense_henry_factor<=2 or not 0<=self.cold_factor<=2:raise ValueError('invalid stock or parameters')
    def phase(self,t,w):
        self.check()
        if not math.isfinite(t) or not -15<=t<=10 or not 0<=w<=self.W:raise ValueError('T or condensed water')
        if t>=.2:
            ice=0.;liq=w;sd=min(self.S,w*saturation_ratio(t));ss=self.S-sd
        elif t<=0:
            # Q34 cold ice lever rule; no solid salt/hydrate/ice eutectic extension.
            if self.S and w==0: raise ValueError('cold dry salt/hydrohalite not supported')
            if w and not self.S:ice=w if t<0 else 0.;liq=w-ice
            else:
                ice,_=q42.q34.mix(w,self.S,t,True);liq=w-ice
            sd=self.S;ss=0.
            if sd and (liq<=0 or sd/liq/MW>3+1e-10):raise ValueError('cold concentrated/hydrate branch unsupported')
        else:raise ValueError('0 to 0.2C solid identity transition not represented')
        vg=self.V-(liq/1000+ice/917+(sd+ss)/2160)
        if vg<.01*self.V:raise ValueError('no gas volume')
        T=t+T0;pv=(self.W-w)*RV*T/vg
        m=sd/liq/MW if liq else 0.
        if liq and self.N:
            H=q42.q34.diss.henry(max(T,T0),min(3.,m))
            # continuous, explicitly unverified concentrated continuation
            if m>3:H*=1+(self.dense_henry_factor-1)*min(1.,(m-3)/3)
            if t<0:H*=self.cold_factor
            k=H*R*T*liq/vg
            D=self.N*k/(1+k)
        else:D=0.
        gas=self.N-D
        # Q34 phase enthalpy + actual Q40 gas U. Solid salt remains a separate energy store.
        E=q42.q34.phase.enthalpy(w,self.S,ice,t,self.cap)+D*(CV*t+HSOL)-self.Hs*ss+(CV*(gas+self.I)+CVW*(self.W-w))*t+UV0*(self.W-w)
        E+=self.gaugeW*self.W+self.gaugeS*self.S+self.gaugeC*self.N
        return dict(t=t,w=w,ice=ice,liquid=liq,sd=sd,ss=ss,v=self.W-w,D=D,c=gas,i=self.I,Vg=vg,pv=pv,pc=gas*R*T/vg,pi=self.I*R*T/vg,E=E,m=m)
    def warm_eq(self,t):
        """Conditional fast equilibrated phase state at controlled temperature;
        exact mass finite; empirical endpoints, linear aw interpolation not validated."""
        ratio=saturation_ratio(t)
        def drive(w):
            a=self.phase(t,w)
            aw=1.-.243*min(1.,a['sd']/a['liquid']/ratio) if a['liquid'] else (.757 if self.S else 1.)
            return a['pv']-aw*q42.q40.ads.supercooled(t+T0)
        if self.W==0 or drive(0)<=0:w=0.
        elif drive(self.W)>=0:w=self.W
        else:w=brentq(drive,0,self.W,xtol=1e-15)
        a=self.phase(t,w);a['drive']=drive(w);return a
    def closed_warm(self,E):
        t=brentq(lambda t:self.warm_eq(t)['E']-E,.2,10.,xtol=1e-12)
        return self.warm_eq(t)

@dataclass(frozen=True)
class ThermalBank:
    E:float;maxE:float
def controlled(b,initial,bank,target,condensed=None):
    """Finite bounded heat actuator; not a passive conductive reservoir; signed Q."""
    if not all(math.isfinite(x) for x in (bank.E,bank.maxE)) or not 0<=bank.E<=bank.maxE:raise ValueError('invalid thermal bank')
    end=b.warm_eq(target) if condensed is None else b.phase(target,condensed)
    q=end['E']-initial['E']; new=bank.E-q
    if not 0<=new<=bank.maxE:raise ValueError('thermal bank exhausted')
    return end,replace(bank,E=new),q
