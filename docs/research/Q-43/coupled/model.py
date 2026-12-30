"""Finite moving moist sphere + ice-only ground. Q41 horizontal and column source.
One atmosphere layer per cell; trace water, dry optical background, no actual precipitation geometry.
"""
from pathlib import Path
from dataclasses import replace
import json,sys,subprocess,importlib.util
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
horiz=load('q43_coupled_horizontal',ROOT/'Q-41/moist-core/coupled.py')
column=load('q43_coupled_column',ROOT/'Q-41/column/model.py')
Parameters,Mesh,state,quantities,phase,partial_pressure,psat=horiz.Parameters,horiz.Mesh,horiz.state,horiz.quantities,horiz.phase,horiz.partial_pressure,horiz.psat
SOL=column.SOL
class Radiation(column.Radiation):
 def __init__(self,config):
    self.proc=subprocess.Popen(['node',str(HERE/'radiation.mjs')],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
    self.call({'init':config})

# surface [water F, E_s, deep E_d, accumulated relative axial impulse].
# Rigid supported surface: zero resolved kinetic energy; stress transfers its
# impulse to solid anchor; dissipated donor relative KE is deposited as heat.
def initial_surface(F,Ts,Td,m,p,Cs,Cd):
 F,Ts,Td=(np.broadcast_to(z,(m.n,)) for z in (F,Ts,Td))
 return np.column_stack((F,(Cs+p.ci*F)*Ts+p.href*F,Cd*Td,np.zeros(m.n)))

def temperatures(s,p,Cs,Cd):
 if s.ndim!=2 or s.shape[1]!=4 or not np.all(np.isfinite(s)) or not np.isfinite(Cs+Cd) or Cs<=0 or Cd<0 or np.min(s[:,0])<0:raise ValueError('surface stocks')
 Ts=(s[:,1]-p.href*s[:,0])/(Cs+p.ci*s[:,0]);Td=s[:,2]/Cd if Cd else np.zeros(len(Ts))
 if np.any((Ts<110)|(Ts>273.16)) or (Cd and np.any((Td<110)|(Td>273.16))) or (not Cd and np.any(s[:,2]!=0)):raise ValueError('ice/deep domain')
 return Ts,Td

def check(q,s,m,p,Cs,Cd):
 if q.shape!=(m.n,7) or s.shape!=(m.n,4):raise ValueError('shape')
 z=quantities(q,p);T=temperatures(s,p,Cs,Cd)
 if np.any(q[:,5]>.01*z[6]):raise ValueError('trace water domain')
 if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
 return z,T

def jrel(m,mom):return m.radius*(m.xyz[:,0]*mom[:,1]-m.xyz[:,1]*mom[:,0])
def jbase(m,p):return p.rotation*m.radius**2*(m.xyz[:,0]**2+m.xyz[:,1]**2)

def exchange(q,s,m,p,dt,Cs,Cd,k,settle):
 if not all(np.isfinite((dt,k,settle))) or min(dt,k,settle)<0:raise ValueError('exchange controls')
 q=q.copy();s=s.copy();z,(Ts,Td)=check(q,s,m,p,Cs,Cd);u,Ta,ice=z[1],z[2],z[7]
 f=ice*(-np.expm1(-settle*dt));Hi=p.ci*Ta+p.href+.5*np.sum(u*u,axis=1)
 mom=f[:,None]*u
 # suspended ice carried at mixture speed. Momentum lost to solid, relative KE thermalized.
 q[:,0]-=f;q[:,5]-=f;q[:,1:4]-=mom;q[:,4]-=f*Hi
 s[:,0]+=f;s[:,1]+=f*Hi;s[:,3]+=jrel(m,mom)
 q=phase(q,p);z,(Ts,Td)=check(q,s,m,p,Cs,Cd);u,Ta=z[1],z[2]
 vp=partial_pressure(q,p);sat=psat(Ts);want=dt*k*(vp-sat)
 x=np.where(want>=0,np.minimum(want,q[:,6]),np.maximum(want,-s[:,0]))
 # depositing vapour carries mixture velocity; sublimating vapour starts at rest.
 pos=np.maximum(x,0);mom=pos[:,None]*u
 h=p.cpv*np.where(x>=0,Ta,Ts)+p.Lv0+p.href
 adv=x*h+.5*pos*np.sum(u*u,axis=1)
 q[:,0]-=x;q[:,5]-=x;q[:,6]-=x;q[:,1:4]-=mom;q[:,4]-=adv
 s[:,0]+=x;s[:,1]+=adv;s[:,3]+=jrel(m,mom)
 q=phase(q,p);_,(Tnew,_)=check(q,s,m,p,Cs,Cd)
 drive=partial_pressure(q,p)-psat(Tnew)
 if np.any((x!=0)&((vp-sat)*drive<0)&(abs(drive)>1e-10)):raise ValueError('surface exchange overshoot; reduce timestep')
 return q,s,dict(settled=f,deposited=pos,sublimed=np.maximum(-x,0),ice_energy=f*Hi,vapor_energy=adv,request=want,grant=x)

def inventory(q,s,m,p):
 a=m.area/m.area.sum()
 return np.array([a@(q[:,0]-q[:,5]),a@(q[:,5]+s[:,0]),a@(q[:,4]+s[:,1]+s[:,2]),a@(horiz.j_density(q,m,p)+jbase(m,p)*s[:,0]+s[:,3])])

def run(q,s,m,p,seconds,dt,*,Cs=4e4,Cd=2e5,k=3e-7,settle=1e-5,cfg=None,ls=90,lat=None,lon=None,transport=True,radiate=True,horizontal=horiz.run):
 if not np.all(np.isfinite((seconds,dt,Cs,Cd,k,settle,ls))) or dt<=0 or min(seconds,k,settle,Cd)<0 or p.drag!=0:raise ValueError('controls: no drag without external ledger')
 if not transport and np.max(abs(q[:,1:4]))>0:raise ValueError('no transport control only at zero opening momentum')
 q=phase(q,p);s=s.copy();check(q,s,m,p,Cs,Cd);start=inventory(q,s,m,p);A=m.area/m.area.sum()
 # Surface/deep capacities enter Q39 operator only as interface controls. Dry mass
 # evolves independently, each batch uses current local dry pressure. No opacity lag.
 opts=dict(cp=p.cp,gravity=p.g,weights=[1],surfaceCapacity=Cs,deepCapacity=Cd,deepConductance=.5 if Cd else 0.,convection=False)
 cfg=cfg or {};allowed={'albedo','epsSurface','sensible','greyAbs','greySW','pcFraction','vis','sw','lw','solar','deepConductance'}
 if not set(cfg)<=allowed or cfg.get('lw','spectral') not in ('spectral','grey') or cfg.get('sw','equivalent') not in ('equivalent','q15'):raise ValueError('radiation cfg mismatch')
 opts.update(cfg)
 lat=np.broadcast_to(np.degrees(np.arcsin(m.xyz[:,2])) if lat is None else lat,(m.n,));lon=np.broadcast_to(np.degrees(np.arctan2(m.xyz[:,1],m.xyz[:,0])) if lon is None else lon,(m.n,))
 jscale=max(1.,float(A@abs(horiz.j_density(q,m,p))),float(A@abs(jbase(m,p)*s[:,0]+s[:,3])));t=0.;steps=0;hsteps=0;res=np.zeros(4);maxflux=0.;ext=np.zeros(3);trans=np.zeros(3);maxclamp=0;hist=[]
 with Radiation(opts) as rad:
    while t<seconds:
      h=min(dt,seconds-t)
      if transport:
        q,info=horizontal(q,m,p,h/2);hsteps+=info['steps']
      z,(Ts,Td)=check(q,s,m,p,Cs,Cd)
      if radiate:
        cells=[dict(dryPressure=float(z[6][i]*p.g),lat=float(lat[i]),lon=float(lon[i]),T=[float(Ts[i]),float(z[2][i])]+([float(Td[i])] if Cd else [])) for i in range(m.n)]
        data=rad.call(dict(t=t+h/2,ls=ls,cells=cells))['flux'];
        if any(f['domain']['pClamped'] or f['domain']['temperatureClamped'] for f in data):raise ValueError('radiation outside tabulated domain')
        v=np.array([f['v'] for f in data]);q[:,4]+=h*v[:,1];s[:,1]+=h*v[:,0]
        if Cd:s[:,2]+=h*v[:,2]
        ext+=h*np.array([A@np.array([f[x] for f in data]) for x in ('inc','reflected','olr')]);maxflux=max(maxflux,max(abs(f['residual']) for f in data));maxclamp+=sum(f['domain']['pClamped'] or f['domain']['temperatureClamped'] for f in data)
      q=phase(q,p);q,s,flux=exchange(q,s,m,p,h,Cs,Cd,k,settle)
      trans+=np.array([A@flux[x] for x in ('settled','deposited','sublimed')])
      if transport:
        q,info=horizontal(q,m,p,h/2);hsteps+=info['steps']
      z,(Ts,Td)=check(q,s,m,p,Cs,Cd);t+=h;steps+=1
      jscale=max(jscale,float(A@abs(horiz.j_density(q,m,p))),float(A@abs(jbase(m,p)*s[:,0]+s[:,3])));d=inventory(q,s,m,p)-start;d[2]-=ext[0]-ext[1]-ext[2];res=np.maximum(res,abs(d))
      if steps%20==0 or t==seconds:
        r=lambda a:[float(a.min()),float(a.max())]
        hist.append(dict(t=t,Tair=r(z[2]),Tground=r(Ts),Tdeep=r(Td),surfaceWater=r(s[:,0]),airWater=r(q[:,5]),cloud=r(z[7]),vapour=r(z[5]),dryPressure=r(z[6]*p.g),winds=r(np.linalg.norm(z[1],axis=1)),meanWater=float(A@q[:,5]),meanCloud=float(A@z[7]),meanSurface=float(A@s[:,0]),surfaceRelativeJ=float(A@s[:,3])))
 return q,s,dict(steps=steps,hsteps=hsteps,start=start.tolist(),final=inventory(q,s,m,p).tolist(),maxres=res.tolist(),J_characteristic=jscale,J_relative=float(res[3]/jscale),maxflux=float(maxflux),clamps=int(maxclamp),boundary_flux=ext.tolist(),exchange=trans.tolist(),history=hist)
