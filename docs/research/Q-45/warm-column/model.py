"""Q45 local finite water/energy column, stable liquid/ice + vapour, ice-liquid lever.
Flat integrated column thermodynamic closure, not height-resolved meteorology.
"""
from pathlib import Path
import sys,importlib.util, numpy as np
from scipy.optimize import brentq
from dataclasses import dataclass,replace
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
cold=load('q45_cold_column',ROOT/'Q-43/coupled/model.py')
Tm=273.16;Tlo=155.;Thi=310.
# q=(sigma, mxyz, E, W, V, L), I=W-V-L; surface=(F,E_s,E_d,relative solid j)
# The warm column's stored energy is a co-rotating integrated enthalpy book, retaining Q43 convention.
# Exact caloric branch is imported from Q45 thermo, with stable phase and triple lever below.
THERMO=ROOT/'Q-45/thermo/thermo.py'
thermo=None

def backend():
 global thermo
 if thermo is None:thermo=load('q45_warm_thermo',THERMO)
 return thermo

def require_parameters(p):
 if p.Tmin!=Tlo or p.Tmax!=Thi:raise ValueError('warm column requires Parameters(Tmin=155,Tmax=310)')

def hv(T,p):return backend().phase_enthalpy(T,'vapour',p)
def hi(T,p):return backend().phase_enthalpy(T,'ice',p)
def hl(T,p):return backend().phase_enthalpy(T,'liquid',p)
def sat(T,kind):return backend().psat(T,kind)
def hs(T,kind,p):return hi(T,p) if kind=='ice' else hl(T,p)
def psat(T):return sat(T,'ice' if T<=Tm else 'liquid')
def payload(q):
 q=np.asarray(q,float)
 if q.ndim!=2 or q.shape[1]!=8 or not np.all(np.isfinite(q)):raise ValueError('column shape/nonfinite')
 S,W,V,L=q[:,0],q[:,5],q[:,6],q[:,7];D=S-W;I=W-V-L
 tol=8*np.finfo(float).eps*np.maximum(W,V+L)
 if np.min(D)<=0 or min(np.min(V),np.min(L))<0 or np.any(I < -tol):raise ValueError('invalid phase masses')
 # Roundoff only in dependent residual W−V−L; never modify any conserved stock.
 I=np.maximum(I,0.)
 U=q[:,1:4]/S[:,None];KE=.5*S*np.sum(U*U,axis=1)
 return S,U,KE,D,W,V,L,I

# Avoid evaluating absent phase outside its supported temperature interval.
def ent(T,d,v,l,i,p):return p.cp*d*T+(v*hv(T,p) if v else 0.)+(l*hl(T,p) if l else 0.)+(i*hi(T,p) if i else 0.)

def state(s,T,w,v,l,m,p,u=None):
 require_parameters(p)
 s,T,w,v,l=[np.broadcast_to(z,(m.n,)) for z in (s,T,w,v,l)];u=np.zeros((m.n,3)) if u is None else np.asarray(u,float)
 E=np.array([ent(t,d,va,liq,ice,p) for t,d,va,liq,ice in zip(T,s-w,v,l,w-v-l)])+.5*s*np.sum(u*u,axis=1)
 q=np.column_stack((s,s[:,None]*u,E,w,v,l));payload(q);return q

def sat_v(T,s,w,p,kind):
 es=sat(T,kind);den=p.g*s-es
 return min(w,p.R/p.Rv*(s-w)*es/den) if den>0 else w

def equilibrium(s,w,H,p):
 require_parameters(p)
 if not np.all(np.isfinite((s,w,H))) or not 0<=w<s:raise ValueError('invalid equilibrium mass/energy')
 d=s-w
 # Exact affine all-vapour branch; avoids unnecessary bracket for small finite stocks.
 Tv=(H-w*(hv(Tm,p)-p.cpv*Tm))/(p.cp*d+p.cpv*w)
 if Tlo<=Tv<=Thi and w<=sat_v(Tv,s,w,p,'ice' if Tv<=Tm else 'liquid'):return Tv,w,0.
 def point(T,kind):
  V=sat_v(T,s,w,p,kind);c=w-V;return ent(T,d,V,c if kind=='liquid' else 0.,c if kind=='ice' else 0.,p),V,c
 Hm,V,C=point(Tm,'ice');Hp,Vp,Cp=point(Tm,'liquid')
 # The saturation curves share a single triple-pressure anchor. Reject inconsistency.
 if abs(V-Vp)>1e-10*max(1.,w):raise ValueError('triple saturation mismatch')
 if H<Hm:
  low=point(Tlo,'ice')[0]
  if H<low:raise ValueError('cold equilibrium outside supported temperature')
  T=brentq(lambda T:point(T,'ice')[0]-H,Tlo,Tm,xtol=1e-11);_,V,_=point(T,'ice');return T,V,0.
 if H>Hp:
  high=point(Thi,'liquid')[0]
  if H>high:raise ValueError('warm equilibrium outside supported temperature')
  T=brentq(lambda T:point(T,'liquid')[0]-H,Tm,Thi,xtol=1e-11);_,V,C=point(T,'liquid');return T,V,C
 # For an exactly dry/all-vapour triple point, Hm=Hp and no condensed lever.
 return Tm,V,C*(H-Hm)/(Hp-Hm) if Hp>Hm else 0.

def phase(q,p):
 s,u,ke,d,w,v,l,i=payload(q);r=q.copy();T=np.empty(len(s))
 for n in range(len(s)):
  T[n],r[n,6],r[n,7]=equilibrium(s[n],w[n],q[n,4]-ke[n],p)
 payload(r);return r,T

def temperatures(q,p):
 # q must already be projected; check no phase mismatch with equilibrium.
 r,T=phase(q,p)
 if np.max(abs(r[:,6:]-q[:,6:]))>1e-8:raise ValueError('atmosphere not at stable phase equilibrium')
 return T

def surface_state(F,T,Td,m,p,Cs,Cd,liquid_fraction=None):
 require_parameters(p)
 F,T,Td=[np.broadcast_to(x,(m.n,)) for x in (F,T,Td)];ener=[]
 for f,t in zip(F,T):
  frac=(1. if t>Tm else 0.) if liquid_fraction is None else liquid_fraction
  if not 0<=frac<=1 or (t<Tm and frac!=0) or (t>Tm and frac!=1):raise ValueError('invalid stable surface phase')
  h=0.
  if f:h=(1-frac)*hi(t,p) if frac!=1 else 0.;h+=frac*hl(t,p) if frac else 0.
  ener.append(Cs*t+f*h)
 return np.column_stack((F,ener,Cd*Td,np.zeros(m.n)))

def surface_decode(s,p,Cs,Cd):
 require_parameters(p)
 if s.ndim!=2 or s.shape[1]!=4 or not np.all(np.isfinite(s)) or not np.isfinite(Cs+Cd) or Cs<=0 or Cd<0 or np.min(s[:,0])<0:raise ValueError('surface stocks')
 T=[];L=[]
 for f,E in s[:,:2]:
  def pt(t,kind):return Cs*t+(f*hs(t,kind,p) if f else 0.)
  Em,Ep=pt(Tm,'ice'),pt(Tm,'liquid')
  if E<Em:
   if E<pt(Tlo,'ice'):raise ValueError('surface temperature too cold')
   t=brentq(lambda t:pt(t,'ice')-E,Tlo,Tm,xtol=1e-11);l=0.
  elif E>Ep:
   if E>pt(Thi,'liquid'):raise ValueError('surface temperature too warm')
   t=brentq(lambda t:pt(t,'liquid')-E,Tm,Thi,xtol=1e-11);l=f
  else:t=Tm;l=f*(E-Em)/(Ep-Em) if Ep>Em else 0.
  T.append(t);L.append(l)
 Td=s[:,2]/Cd if Cd else np.zeros(len(T))
 if (Cd and np.any((Td<Tlo)|(Td>Thi))) or (not Cd and np.any(s[:,2]!=0)):raise ValueError('deep temperature')
 return np.array(T),Td,np.array(L)

def vapour_pressure(q,p):
 S,_,_,D,_,V,_,_=payload(q);return p.g*S*p.Rv*V/(p.R*D+p.Rv*V)

def check(q,s,m,p,Cs,Cd):
 if q.shape!=(m.n,8) or s.shape!=(m.n,4):raise ValueError('shape')
 if np.max(abs(np.sum(q[:,1:4]*m.xyz,axis=1)))>1e-10*max(1,np.max(abs(q[:,1:4]))):raise ValueError('non-tangent momentum')
 T=temperatures(q,p);Ts,Td,L=surface_decode(s,p,Cs,Cd)
 # This equilibrium treats pure surface water; reject boiling not describe it as evaporation.
 if np.any((s[:,0]>0)&(np.array([psat(t) for t in Ts])>=p.g*q[:,0])):raise ValueError('surface boiling outside closure')
 return T,Ts,Td,L

def inventory(q,s,m,p):
 A=m.area/m.area.sum();return np.array([A@(q[:,0]-q[:,5]),A@(q[:,5]+s[:,0]),A@(q[:,4]+s[:,1]+s[:,2]),A@(cold.horiz.j_density(q[:,:7],m,p)+cold.jbase(m,p)*s[:,0]+s[:,3])])

def exchange(q,s,m,p,dt,Cs,Cd,k,settle):
 if not all(np.isfinite((dt,k,settle))) or min(dt,k,settle)<0:raise ValueError('exchange controls')
 q=q.copy();s=s.copy();T,Ts,Td,Lf=check(q,s,m,p,Cs,Cd);_,u,ke,d,w,v,l,i=payload(q)
 frac=-np.expm1(-settle*dt);fi=i*frac;fl=l*frac;f=fi+fl
 hcond=np.array([(ii*hi(t,p) if ii else 0.)+(ll*hl(t,p) if ll else 0.) for ii,ll,t in zip(fi,fl,T)])+.5*f*np.sum(u*u,axis=1);mom=f[:,None]*u
 # Recompute phase masses from residuals rather than subtracting tiny equal floats.
 I=i-fi;L=l-fl;q[:,5]=v+I+L;q[:,7]=L;q[:,0]=d+q[:,5];q[:,4]-=hcond;q[:,1:4]-=mom
 s[:,0]+=f;s[:,1]+=hcond;s[:,3]+=cold.jrel(m,mom)
 q,T=phase(q,p);Ts,Td,Lf=surface_decode(s,p,Cs,Cd);_,u,_,d,w,v,l,i=payload(q)
 vp=vapour_pressure(q,p);drive=vp-np.array([psat(t) for t in Ts]);want=dt*k*drive;x=np.where(want>=0,np.minimum(want,v),np.maximum(want,-s[:,0]));pos=np.maximum(x,0.)
 mom=pos[:,None]*u;adv=x*hv(np.where(x>=0,T,Ts),p)+.5*pos*np.sum(u*u,axis=1)
 V=v-x;q[:,5]=V+l+i;q[:,6]=V;q[:,0]=d+q[:,5];q[:,4]-=adv;q[:,1:4]-=mom;s[:,0]+=x;s[:,1]+=adv;s[:,3]+=cold.jrel(m,mom)
 q,T=phase(q,p);T,Ts,Td,Lf=check(q,s,m,p,Cs,Cd);after=vapour_pressure(q,p)-np.array([psat(t) for t in Ts])
 if np.any((x!=0)&(drive*after<0)&(abs(after)>1e-8)):raise ValueError('surface exchange overshoot; reduce timestep')
 return q,s,dict(ice_settled=fi,liquid_settled=fl,deposited=pos,evaporated=np.maximum(-x,0),condensate_energy=hcond,vapour_energy=adv,grant=x)

def horizontal_overlap(q,m,p,seconds):
 """Cold all-vapour, zero-condensate overlap only: use actual Q43 high-order.
 Its frozen all-vapour cp and R match this EOS; shift common water gauge to
 equal h_v without converting physical energy. Any intermediate phase transition
 invalidates this exact overlap and rejects the call.
 """
 T=temperatures(q,p)
 if np.any((T<155)|(T>250)) or np.any(q[:,7]!=0) or np.any(q[:,6]!=q[:,5]):raise ValueError('Q43 overlap only all-vapour cold range')
 active=load('q45_warm_overlap_active',ROOT/'Q-43/active/core.py')
 P0=active.Parameters(R=p.R,cp=p.cp,g=p.g,rotation=p.rotation,drag=0.,cfl=p.cfl,Rv=p.Rv,cpv=p.cpv,href=p.href)
 P0=replace(P0,href=P0.href+float(hv(Tm,p))-(P0.cpv*Tm+P0.Lv0+P0.href))
 def audit(**r):
  for name in ('previous','old','stage1_raw','stage1','stage2_raw','final_raw','final'):
   a=r[name]
   if np.any(abs(a[:,5]-a[:,6])>1e-12):raise ValueError('Q43 overlap phase change')
 r,log=active.run(q[:,:7].copy(),m,P0,seconds,on_flux=audit)
 out=np.column_stack((r,np.zeros(m.n)));qeq,T=phase(out,p)
 if np.any(abs(qeq[:,5]-qeq[:,6])>1e-12) or np.any(qeq[:,7]!=0):raise ValueError('Q43 overlap incompatible phase')
 # Canonicalize exact all-vapour partition only after independent phase check.
 return qeq,log

def run(q,s,m,p,seconds,dt,*,Cs=4e4,Cd=2e5,k=3e-7,settle=1e-5,cfg=None,ls=90,lat=None,lon=None,radiate=True,horizontal=None):
 if not np.all(np.isfinite((seconds,dt,Cs,Cd,k,settle,ls))) or dt<=0 or min(seconds,k,settle,Cd)<0 or p.drag!=0:raise ValueError('controls: no unaccounted drag')
 q,T=phase(q,p);s=s.copy();check(q,s,m,p,Cs,Cd);start=inventory(q,s,m,p);A=m.area/m.area.sum()
 if horizontal is None and np.max(abs(q[:,1:4]))>0:raise ValueError('local control starts at zero horizontal momentum')
 opts=dict(cp=p.cp,gravity=p.g,weights=[1],surfaceCapacity=Cs,deepCapacity=Cd,deepConductance=.5 if Cd else 0.,convection=False)
 cfg=cfg or {};allowed={'albedo','epsSurface','sensible','greyAbs','greySW','pcFraction','vis','sw','lw','solar','deepConductance'}
 if not set(cfg)<=allowed or cfg.get('lw','spectral')!='spectral' or cfg.get('sw','equivalent')!='equivalent':raise ValueError('radiation cfg mismatch: spectral/equivalent only')
 opts.update(cfg);lat=np.broadcast_to(np.degrees(np.arcsin(m.xyz[:,2])) if lat is None else lat,(m.n,));lon=np.broadcast_to(np.degrees(np.arctan2(m.xyz[:,1],m.xyz[:,0])) if lon is None else lon,(m.n,))
 t=0.;steps=0;hsteps=0;res=np.zeros(4);ext=np.zeros(3);trans=np.zeros(4);maxflux=0.;hist=[];jscale=1.
 with cold.Radiation(opts) as rad:
  while t<seconds:
   h=min(dt,seconds-t)
   if horizontal is not None:q,info=horizontal(q,m,p,h/2);hsteps+=info['steps']
   T,Ts,Td,Lf=check(q,s,m,p,Cs,Cd);D=q[:,0]-q[:,5]
   if radiate:
    # Water/condensate opacity absent in inherited Q39; source guard rejects large loading.
    if np.any(q[:,5]>.01*D):raise ValueError('radiation dry-background trace loading exceeded')
    cells=[dict(dryPressure=float(D[i]*p.g),lat=float(lat[i]),lon=float(lon[i]),T=[float(Ts[i]),float(T[i])]+([float(Td[i])] if Cd else [])) for i in range(m.n)]
    data=rad.call(dict(t=t+h/2,ls=ls,cells=cells))['flux']
    if any(f['domain']['pClamped'] or f['domain']['temperatureClamped'] for f in data):raise ValueError('radiation outside tabulated domain')
    v=np.array([f['v'] for f in data]);q[:,4]+=h*v[:,1];s[:,1]+=h*v[:,0];
    if Cd:s[:,2]+=h*v[:,2]
    ext+=h*np.array([A@np.array([f[x] for f in data]) for x in ('inc','reflected','olr')]);maxflux=max(maxflux,max(abs(f['residual']) for f in data))
   q,T=phase(q,p);q,s,flux=exchange(q,s,m,p,h,Cs,Cd,k,settle)
   trans+=np.array([A@flux[x] for x in ('ice_settled','liquid_settled','deposited','evaporated')])
   if horizontal is not None:q,info=horizontal(q,m,p,h/2);hsteps+=info['steps']
   T,Ts,Td,Lf=check(q,s,m,p,Cs,Cd);t+=h;steps+=1
   jscale=max(jscale,float(A@abs(cold.horiz.j_density(q[:,:7],m,p))),float(A@abs(cold.jbase(m,p)*s[:,0]+s[:,3])));d=inventory(q,s,m,p)-start;d[2]-=ext[0]-ext[1]-ext[2];res=np.maximum(res,abs(d))
   if steps%20==0 or t==seconds:
    r=lambda a:[float(a.min()),float(a.max())]
    hist.append(dict(t=t,Tair=r(T),Tground=r(Ts),Tdeep=r(Td),surfaceWater=float(A@s[:,0]),surfaceLiquid=float(A@Lf),surfaceIce=float(A@(s[:,0]-Lf)),airWater=float(A@q[:,5]),airVapour=float(A@q[:,6]),airLiquid=float(A@q[:,7]),airIce=float(A@(q[:,5]-q[:,6]-q[:,7])),vapourPressure=r(vapour_pressure(q,p)),dryPressure=r((q[:,0]-q[:,5])*p.g),winds=r(np.linalg.norm(q[:,1:4]/q[:,0,None],axis=1))))
 return q,s,dict(steps=steps,hsteps=hsteps,start=start.tolist(),final=inventory(q,s,m,p).tolist(),maxres=res.tolist(),J_characteristic=jscale,J_relative=float(res[3]/jscale),maxflux=float(maxflux),boundary_flux=ext.tolist(),exchange=trans.tolist(),history=hist)
