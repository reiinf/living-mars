"""Research-only Q28 piston with explicitly switching gas path; no phase/thermal coupling."""
from dataclasses import dataclass
from math import sqrt,isfinite
from scipy.integrate import solve_ivp
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'Q-28'))
from solver import Column,simulate

@dataclass(frozen=True)
class Gate:
    breaking:float # Pa gauge, when no pond pressure at barrier
    closing:float # Pa gauge ditto
    backpressure:float=0. # Hydrostatic/inlet load on barrier, Pa
    def check(self):
        if not all(isfinite(x) for x in vars(self).values()) or not 0 <= self.closing < self.breaking or self.backpressure<0:
            raise ValueError('gate: finite 0<=closing<breaking and positive backpressure')
    def limit(self,opened):
        return self.backpressure+(self.closing if opened else self.breaking)

def gated(c,t,gate,rtol=2e-8):
    c.check();gate.check()
    if not isfinite(t) or t<0: raise ValueError('invalid time')
    cap=min(c.cap,c.gas*(1-1e-7)); xcap=(cap/c.gas)**2
    if not c.connected or c.k==0 or cap==0 or t==0 or c.drive(0)<=0:
        return dict(volume=0.,gas_fraction=1.,vented_fraction=0.,pressure=c.p0,time=t,events=[],reason='no movement')
    coeff=2*c.k*c.A*c.A*c.theta/(c.mu*c.gas**2)
    opened=False;s=[0.,1.];time=0.;events=[];reason='elapsed'
    def state(s):
        v=c.gas*sqrt(max(0,min(s[0],xcap)))
        return v,c.p0*s[1]/(1-v/c.gas)
    while time<t:
        def rhs(_,s):
            v,pg=state(s); delta=c.drive(v)+c.p0-pg
            dn=-c.G*max(0.,(pg-c.p0)*(pg+c.p0))/(c.p0*c.gas) if opened else 0.
            return coeff*max(0.,delta),dn
        def switch(_,s):
            return state(s)[1]-c.p0-gate.limit(opened)
        switch.direction=-1 if opened else 1;switch.terminal=True
        def end(_,s):return s[0]-xcap
        end.direction=1;end.terminal=True
        r=solve_ivp(rhs,[time,t],s,method='Radau',atol=[rtol*1e-3,rtol*1e-3],rtol=rtol,events=[end,switch])
        if not r.success: raise RuntimeError(r.message)
        old_time=time;old_s=s;time=float(r.t[-1]);s=r.y[:,-1];v,pg=state(s)
        if time <= old_time or s[1]>old_s[1]+1e-10 or s[1]<-1e-9 or pg<c.p0*(1-1e-5): raise RuntimeError('invalid or stalled integral')
        if len(r.t_events[0]):reason='capacity';break
        if not len(r.t_events[1]): break
        opened=not opened
        events.append(dict(time=time,opened=opened,volume=v,gas_fraction=float(s[1]),gauge=pg-c.p0))
        if len(events)>10000:raise RuntimeError('event limit; no result')
    v,pg=state(s)
    return dict(volume=v,gas_fraction=float(s[1]),pressure=pg,vented_fraction=float(1-s[1]),time=time,events=events,reason=reason)
