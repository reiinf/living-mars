"""Finite conditional NaCl-water ice/hydrohalite phase ledger, research only.
Masses kg; shared T in Celsius; enthalpy-reference approximation at fixed pressure.
"""
from pathlib import Path
import math,sys,importlib.util
from dataclasses import dataclass,replace
from scipy.optimize import brentq
BASE=Path(__file__).resolve().parents[2]
sp=importlib.util.spec_from_file_location('q46_residue', BASE/'Q-44/residue/model.py')
old=importlib.util.module_from_spec(sp);sys.modules[sp.name]=old;sp.loader.exec_module(old)
CW,CI,CS,LF=old.q42.CW,old.q42.CI,old.q42.CS,old.q42.LF
MW=old.MW; Mwater=.01801528; hydrate_water=2*Mwater/MW
XH=1/(1+hydrate_water)
TE=-21.2; XE=.232
# Oakes et al Table 2, NaCl binary. Ambiguous OCR 5.42 row omitted. 
# Last 21.48/23.34 row after binary equilibrium eutectic excluded.
TRAIN=((0.,0.),(2.03,3.40),(6.98,10.48),(10.27,14.25),(12.86,16.78),(16.91,20.18),(20.64,22.80),(-TE,XE*100))
HOLDOUT=((1.84,3.08),(9.22,13.11),(12.49,16.46),(14.91,18.57),(19.17,21.80))
# Hydrohalite solubility: linear endpoint proxy anchored to Oakes eutectic and
# measured/reference binary peritectic +0.1C, .263; independently compare Sterner Eq.3
def ice_x(t):
    if not TE<=t<=0:raise ValueError('ice liquidus domain')
    x=-t
    for (a,y),(b,z) in zip(TRAIN,TRAIN[1:]):
        if a<=x<=b:return (y+(z-y)*(x-a)/(b-a))/100
    raise AssertionError(t)
def hh_x(t):
    if not TE<=t<=0.:raise ValueError('HH liquidus domain')
    return XE+(.263-XE)*(t-TE)/(.1-TE)

@dataclass(frozen=True)
class Phases:
    liquid_water:float;dissolved_salt:float;ice:float;hh_salt:float;hh_water:float;halite:float
    def totals(self):
        return math.fsum((self.liquid_water,self.ice,self.hh_water)),math.fsum((self.dissolved_salt,self.hh_salt,self.halite))
    def blend(self,b,f):
        if not 0<=f<=1:raise ValueError('phase interpolation')
        return Phases(*(a+(z-a)*f for a,z in zip(vars(self).values(),vars(b).values())))

@dataclass(frozen=True)
class Stand:
    W:float;S:float;C:float
    Hs:float=0. # solid salt relative to Q34 dissolved reference: -Hs
    Hh:float=-1800. # J/mol salt, hydrate from ice plus anhydrous salt
    Cph:float=130. # J/mol/K, sensitivity not measured Cph above 250K
    gaugeW:float=0.;gaugeS:float=0.
    def check(self):
        if not all(math.isfinite(x) for x in vars(self).values()) or min(self.W,self.S)<0 or not self.C>0 or not -70000<=self.Hs<=70000 or not -1800<=self.Hh<=-660 or not 109<=self.Cph<=137:raise ValueError('conditional parameters')
    def solid(self):
        self.check()
        hh=min(self.S,self.W/hydrate_water)
        return Phases(0,0,max(0.,self.W-hh*hydrate_water),hh,hh*hydrate_water,max(0.,self.S-hh))
    def high(self,t):
        self.check()
        if not TE<=t<=0:raise ValueError('high branch')
        if self.W+self.S==0:return self.solid()
        X=self.S/(self.W+self.S)
        xi,xh=ice_x(t),hh_x(t)
        if self.W==0 or X>=XH:return self.solid()
        if X<xi:
            # all salt in ice-liquid brine, no hydrate above eutectic for dilute bulk.
            w=self.S*(1-xi)/xi
            return Phases(w,self.S,self.W-w,0,0,0)
        if X<=xh:return Phases(self.W,self.S,0,0,0,0)
        # lever rule between hydrate and saturated solution. xh < X < XH.
        mass=self.W+self.S
        L=mass*(XH-X)/(XH-xh)
        sd=L*xh;w=L*(1-xh);hh=self.S-sd
        return Phases(w,sd,0.,hh,hh*hydrate_water,0.)
    def phase(self,t):
        if not -35<=t<=0:raise ValueError('conditional temperature')
        return self.solid() if t<TE else self.high(t)
    def energy(self,t,p):
        # Liquid water and dissolved NaCl references at 0C inherited from Q34.
        # Solid salt sensible approximated same heat capacity as Q34 salt.
        # Hydrate offset from ICE + halite, not from liquid water.
        nh=p.hh_salt/MW
        cap=self.C+CW*p.liquid_water+CI*p.ice+CS*(p.dissolved_salt+p.halite)+self.Cph*nh
        return cap*t-LF*(p.ice+p.hh_water)-self.Hs*(p.halite+p.hh_salt)+self.Hh*nh+self.gaugeW*self.W+self.gaugeS*self.S
    def point(self,t,p=None):
        p=self.phase(t) if p is None else p
        w,s=p.totals()
        if abs(w-self.W)>1e-12*max(1.,self.W) or abs(s-self.S)>1e-12*max(1.,self.S) or min(vars(p).values()) < -1e-12:raise ValueError('invalid phase mass')
        l=p.liquid_water+p.dissolved_salt
        return dict(t=t,**vars(p),liquid_wt=100*p.dissolved_salt/l if l else None, E=self.energy(t,p))
    def solve(self,E):
        self.check()
        if not math.isfinite(E):raise ValueError('energy')
        lo=self.solid();hi=self.high(TE);e0=self.energy(TE,lo);e1=self.energy(TE,hi)
        if e1<e0-1e-9:raise ValueError('nonpositive latent gap')
        if e0<=E<=e1 and e1>e0:
            return self.point(TE,lo.blend(hi,(E-e0)/(e1-e0)))
        if E<e0:
            if E<self.energy(-35.,lo)-1e-8:raise ValueError('cold energy bound')
            t=brentq(lambda t:self.energy(t,lo)-E,-35,TE,xtol=1e-12)
            return self.point(t,lo)
        # pure water at t=0 has ice/liquid isothermal plateau, unlike eutectic.
        upper=self.high(0)
        if self.S==0 and E>=self.energy(0,self.solid()):
            f=(E-self.energy(0,self.solid()))/max(1e-300,LF*self.W)
            if self.W==0:
                if E>self.energy(0,upper):raise ValueError('warm energy bound')
                return self.point(0,upper)
            if not 0<=f<=1:raise ValueError('warm energy bound')
            return self.point(0,self.solid().blend(upper,f))
        if E>self.energy(0,upper):raise ValueError('warm energy bound')
        # pure-water high branch below 0 stays ice; solve using lower endpoint there
        if self.S==0:
            return self.point(brentq(lambda t:self.energy(t,lo)-E,TE,0.,xtol=1e-12),lo)
        # monotonicity check at all phase-boundary breakpoints in research domain
        points=[TE,0.,*[-a for a,y in TRAIN if 0<a<-TE]]
        # exact liquidus switches for bulk composition
        xb=self.S/(self.W+self.S) if self.W+self.S else 0.
        for f in (ice_x,hh_x):
            a,c=f(TE)-xb,f(0)-xb
            if a*c<0:points.append(brentq(lambda t:f(t)-xb,TE,0.))
        es=[self.energy(t,self.high(t)) for t in sorted(set(points))]
        if any(b<=a for a,b in zip(es,es[1:])):raise ValueError('nonmonotone energy bracket')
        return self.point(brentq(lambda t:self.energy(t,self.high(t))-E,TE,0.,xtol=1e-12))
