"""Finite local moist column+ground. Q39 moist EOS/phase, Q39 vertical radiative
operator. No horizontal momentum, no actual vertical cloud geometry or hydrology."""
import json,sys,importlib.util,subprocess
from math import expm1,isfinite
from pathlib import Path
from dataclasses import dataclass,replace
import numpy as np
HERE=Path(__file__).resolve().parent
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
moist=load('q41col_moist',HERE.parents[1]/'Q-39'/'moist'/'moist.py')
p_default=moist.Parameters()
SOL=88775.244
class MeshStub:n=1

@dataclass(frozen=True)
class Surface:
    w:float; E:float; C:float; D:float=0.; Cd:float=0.
    def temperatures(self,p):
        if not all(map(isfinite,(self.w,self.E,self.C,self.D,self.Cd))) or self.C<=0 or self.Cd<0 or self.w<0:raise ValueError('surface inventory')
        T=(self.E-p.href*self.w)/(self.C+p.ci*self.w)
        if not 110<=T<=273.16:raise ValueError('ice-only surface temperature outside supported domain')
        if self.Cd and not 110<=self.D/self.Cd<=273.16:raise ValueError('deep temperature out of domain')
        if not self.Cd and self.D!=0:raise ValueError('deep energy without capacity')
        return [T]+([self.D/self.Cd] if self.Cd else [])

def initial(d,T,w,v,Ts,W,p=p_default,Cs=40000.,Cd=200000.,Td=200.):
    q=moist.state(d+w,T,w,v,MeshStub(),p)
    q=moist.phase(q,p)
    s=Surface(W,(Cs+p.ci*W)*Ts+p.href*W,Cs,Cd*Td,Cd)
    s.temperatures(p)
    return q,s
def state(q,p):
    return moist.quantities(q,p)

def ledger(q,s):
    if np.shape(q)!=(1,7):raise ValueError('single-column state shape must be (1,7)')
    return dict(dry=float(q[0,0]-q[0,5]),water=float(q[0,5]+s.w),energy=float(q[0,4]+s.E+s.D))

class Radiation:
    def __init__(self,config):
        self.proc=subprocess.Popen(['node',str(HERE/'radiation.mjs')],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
        self.call({'init':config})
    def call(self,x):
        self.proc.stdin.write(json.dumps(x)+'\n');self.proc.stdin.flush()
        line=self.proc.stdout.readline()
        if not line:raise RuntimeError('radiation bridge closed')
        r=json.loads(line)
        if not r['ok']:raise ValueError(r['error'])
        return r
    def close(self):
        self.proc.stdin.close();self.proc.stdout.close()
        if self.proc.wait()!=0:raise RuntimeError('radiation process failed')
    def __enter__(self):return self
    def __exit__(self,*args):self.close()

def validate(q,s,p):
    if np.shape(q)!=(1,7):raise ValueError('single-column state shape must be (1,7)')
    a=state(q,p);T=s.temperatures(p)
    if np.max(abs(a[1]))>0:raise ValueError('local bridge only supports zero momentum')
    # Fixed optical dry background; water ignored optically; explicit small water mass guard.
    if q[0,5]>.01*a[6][0]:raise ValueError('water-loading sensitivity outside bounded trace regime')
    return T,float(a[2][0]),float(a[7][0])

def transfer(q,s,p,dt,k,settle):
    """Signed surface vapor deposition (positive means atmosphere->ground),
    and independent exponential removal of suspended ice. No imposed flux.
    Advected total energy is same EOS ice/vapor enthalpy reference in both stores.
    """
    if not all(map(isfinite,(dt,k,settle))) or dt<0 or k<0 or settle<0:raise ValueError('invalid exchange controls')
    q=q.copy();st,ta,ice=validate(q,s,p);ts=st[0]
    f=ice*(-expm1(-settle*dt));Hi=p.ci*ta+p.href
    q[0,0]-=f;q[0,5]-=f;q[0,4]-=f*Hi
    s=replace(s,w=s.w+f,E=s.E+f*Hi)
    # remove suspended ice only; moisture/temperature may re-equilibrate at next projection
    q=moist.phase(q,p)
    st,ta,ice=validate(q,s,p);ts=st[0]
    vp=float(moist.partial_pressure(q,p)[0]);sat=float(moist.psat(ts))
    # Positive deposition from available atmospheric vapor; negative sublimation from finite surface.
    # This explicit kinetic step may overshoot at high rate; no unlimited pressure-clamping law.
    want=dt*k*(vp-sat)
    x=min(want,float(q[0,6])) if want>=0 else max(want,-s.w)
    h=p.cpv*(ta if x>=0 else ts)+p.Lv0+p.href
    q[0,0]-=x;q[0,5]-=x;q[0,6]-=x;q[0,4]-=x*h
    s=replace(s,w=s.w+x,E=s.E+x*h)
    q=moist.phase(q,p)
    st_new,_,_=validate(q,s,p)
    new_drive=float(moist.partial_pressure(q,p)[0]-moist.psat(st_new[0]))
    # No externally imposed change within this kinetic substep. A sign reversal
    # after transfer is a stiffness/overshoot flag, not a phase equilibrium.
    if x!=0 and (vp-sat)*new_drive<0 and abs(new_drive)>1e-10:
        raise ValueError('surface exchange overshoot; reduce timestep')
    return q,s,dict(settled=f,deposited=max(0.,x),sublimed=max(0.,-x),ice_energy=f*Hi,vapor_energy=x*h,request=want,grant=x,opening_vp=vp,opening_surface_sat=sat)

def run(q,s,p,seconds,dt,*,cfg=None,k=0.,settle=0.,lat=45.,lon=180.,ls=90.):
    if not all(map(isfinite,(seconds,dt,k,settle))) or seconds<0 or dt<=0 or min(k,settle)<0:raise ValueError('time or kinetics')
    q=q.copy();T,ta,_=validate(q,s,p);start=ledger(q,s);d=start['dry']
    # Q39 vertical receives dry optical reference only; all thermal capacities are updated here.
    options={**dict(p=d*p.g,cp=p.cp,gravity=p.g,weights=[1],surfaceCapacity=s.C,deepCapacity=s.Cd,deepConductance=.5 if s.Cd else 0.,convection=False),**(cfg or {})}
    if options['weights']!=[1] or options['p']!=d*p.g or options['surfaceCapacity']!=s.C or options['deepCapacity']!=s.Cd or options['cp']!=p.cp:raise ValueError('mismatched radiation interfaces')
    hist=[];t=0.;L={x:0. for x in ('incident','reflected','OLR','settled','deposited','sublimed','ice_energy','vapor_energy')}
    maxres={x:0. for x in ('dry','water','energy','flux')};steps=0;clamps=0;horizon=0.;cur=[float(q[0,6]),float(q[0,5]-q[0,6]),s.w];extremes=[[x,x] for x in [*T[:1],ta,*T[1:],*cur]]
    with Radiation(options) as rad:
        while t<seconds:
            h=min(seconds-t,dt)
            T,ta,_=validate(q,s,p)
            r=rad.call(dict(t=t+h/2,lat=lat,lon=lon,ls=ls,T=[T[0],ta,*T[1:]]));f=r['flux'];v=f['v']
            # No separate c_p temperature update. Q39 v is already net W/m².
            q[0,4]+=h*v[1];s=replace(s,E=s.E+h*v[0],D=s.D+(h*v[2] if s.Cd else 0.))
            q=moist.phase(q,p)
            q,s,x=transfer(q,s,p,h,k,settle)
            for name in ('settled','deposited','sublimed','ice_energy','vapor_energy'):L[name]+=x[name]
            L['incident']+=h*f['inc'];L['reflected']+=h*f['reflected'];L['OLR']+=h*f['olr']
            clamps+=int(f['domain']['pClamped'] or f['domain']['temperatureClamped'])
            if 0<r['mu']<.05:horizon+=h*f['inc']
            now=ledger(q,s)
            for name in ('dry','water'):maxres[name]=max(maxres[name],abs(now[name]-start[name]))
            maxres['energy']=max(maxres['energy'],abs(now['energy']-start['energy']-L['incident']+L['reflected']+L['OLR']))
            maxres['flux']=max(maxres['flux'],abs(f['residual']))
            t+=h;steps+=1
            T,ta,_=validate(q,s,p);cur=[*T[:1],ta,*T[1:],float(q[0,6]),float(q[0,5]-q[0,6]),s.w]
            for i,y in enumerate(cur):extremes[i]=[min(extremes[i][0],y),max(extremes[i][1],y)]
            if steps%100==0 or t==seconds:hist.append(dict(t=t,surface=T[0],atmosphere=ta,vapor=float(q[0,6]),ice=float(q[0,5]-q[0,6]),surface_ice=s.w,pv=float(moist.partial_pressure(q,p)[0]),surface_sat=float(moist.psat(T[0]))))
    return dict(q=q.tolist(),surface=s.__dict__,start=start,final=ledger(q,s),maxres=maxres,ledger=L,steps=steps,clamped=clamps,horizon_energy=horizon,extremes=extremes,history=hist,options=options)
