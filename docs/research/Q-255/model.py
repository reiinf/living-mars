"""Conditional ice interface + stagnant binary film in series.
No measured crack geometry or film coefficient. Q231 transport guards intact.
"""
from pathlib import Path
import sys,importlib.util,math
from dataclasses import dataclass,replace
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
spec=importlib.util.spec_from_file_location('q255_q249',D/'Q-249/model.py');j=importlib.util.module_from_spec(spec);sys.modules[spec.name]=j;spec.loader.exec_module(j)
f=j.f;m=j.m;q=j.q;old=j.old;RI=j.RI;TM=j.TM;CP=j.CP;RV=j.RV;EPS=j.EPS
@dataclass(frozen=True)
class Policy:
 sleeve:f.Sleeve
 geometry:str='axial';alphaCapture:float=1.;alphaRelease:float=1.;kn:bool=True;binary:str='wallace'
 def __post_init__(self):
  if self.geometry not in ('nofilm','radial','axial')or not 0<=self.alphaCapture<=1 or not 0<=self.alphaRelease<=1 or self.binary not in ('wallace','boynton'):raise ValueError('conditional film policy')
 @property
 def capacity(self):return self.sleeve.capacity

def d12(T,P0,binary):
 # Hudson & Aharonson (2008) Eq. 1 quoting Wallace/Sagan (1979);
 # alternative Boynton/Brattain as reported by Chevrier et al. (2020)
 if binary=='wallace':return 1.654e-5*(T/273.15)**1.5*101300/P0
 return 1.387e-5*(T/273.15)**1.5*100000/P0

def paths(e,ice):
 t=e.sleeve.tube;r,af,_,_=e.sleeve.geometry(ice);L=t.L*e.sleeve.fraction;N=t.count;r0=t.r
 # Bare lateral wall is available to nucleated limiting capture even
 # at zero frost. End face exists only with actual coating.
 side=2*math.pi*r*L*N;face=math.pi*r0*r0*(1-af)*N;cross=math.pi*r*r*N
 if e.geometry=='nofilm':return [(side+face,side+face,0.,r0)] if side+face else []
 out=[]
 if side>0:
  if e.geometry=='radial':out.append((side,side,r0,r0))
  else:out.append((side,cross,L,r))
 if face>0:out.append((face,face,r0,r0))
 return out

def series(e,ice,sb,xbulk,deposit):
 """One-sided series rate. Film-side xs between equilibrium and bulk.
 Stagnant carrier Stefan logarithm with optional dilute Bosanquet drag
 in the water equation, not a full dusty-gas pressure-flow solution.
 """
 if sb['T']>=TM-.02:raise ValueError('ice film temperature domain')
 T,P0=sb['T'],sb['P'];xeq=m.q225.p_eq(T,P0,0.)/P0;alpha=e.alphaCapture if deposit else e.alphaRelease;sgn=1 if deposit else -1;gap=max(0.,sgn*(xbulk-xeq)-EPS*max(xbulk,xeq))
 if not 0<=min(xbulk,xeq)<=max(xbulk,xeq)<.25:raise ValueError('film nondilute domain x<.25')
 out=[];total=0.
 # alpha=0 or exact equilibrium: physically zero with no rate root.
 if not gap or not alpha:return 0.,out
 xeff=xeq+sgn*gap;D=d12(T,P0,e.binary)
 for Ai,Ag,L,r in paths(e,ice):
  if Ai<=0 or Ag<=0 or r<=0:continue
  K=alpha*Ai*P0/math.sqrt(2*math.pi*RV*T);Dk=(2/3)*r*math.sqrt(8*RV*T/math.pi);beta=D/Dk if e.kn else 0.
  if L==0:eta=1.;rate=K*gap;G=0.;fg=rate
  else:
   # In a stagnant dry-gas isobaric film, water resistance per mole
   # fraction is [(1-x)/D12 + 1/D_K]. Its integral reduces to Stefan
   # log for beta=0 and dilute Bosanquet for x->0. Optional beta only
   # sensitivity within Q231 continuum domain.
   G=Ag/L*D*P0/(m.RU*T)*m.MW
   def normalized(eta):
    high=xeff if deposit else xeq-eta*gap
    return G*math.log1p((1-eta)*gap/(1-high+beta))/gap
   eta=brentq(lambda u:K*u-normalized(u),0.,1.,xtol=1e-14,rtol=9e-16);rate=K*eta*gap;fg=normalized(eta)*gap
   if abs(rate-fg)>max(1e-18,2e-8*rate):raise ValueError('film/interface residual')
  # Linearized equal-resistance accommodation, a diagnostic not chosen
  # as a measured value. With no film the ratio is infinite, stored null.
  alphaEq=(G/(1-xeq+beta))/(Ai*P0/math.sqrt(2*math.pi*RV*T))if L else None
  out.append(dict(Ai=Ai,Ag=Ag,L=L,r=r,D12=D,Dk=Dk,beta=beta,eta=eta,K=K,G=G,xeq=xeq,xbulk=xbulk,xeff=xeff,gap=gap,rate=rate,filmRate=fg,alphaEqual=alphaEq));total+=rate
 return total,out

def caprate(a,b,sa,sb,e):
 if sb['T']>=TM-.02 or sa['xv']<=j.xe(sb) or b.frost>=e.capacity:return 0.,[]
 return series(e,b.frost,sb,sa['xv'],True)

def raw(a,b,sa,sb,dd,dw,e,kind,filmBudget):
 da=sa if dd>=0 else sb;wa=sa if dw>=0 else sb
 if abs(dd)>.05*da['d']+1e-20 or abs(dw)>.05*max(wa['v'],1e-300)+1e-20:raise ValueError('finite debit guard')
 lim=j.capture_limit(sa,sb,e.sleeve,kind,dd,dw);caught=min(max(0.,e.capacity-b.frost),e.sleeve.trap*lim,filmBudget)
 H=dd*CP*da['T']+dw*old.hv(wa['T']);a1=replace(a,d=a.d-dd,w=a.w-dw,U=a.U-H);b1=replace(b,d=b.d+dd,w=b.w+dw-caught,U=b.U+H,frost=b.frost+caught)
 aa,bb=m.phase(a1),f.ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 return a1,b1,aa,bb,dict(dd=dd,dw=dw,H=float(H),cap=lim,captured=caught,released=0.,dS=float(ds))

def pressure(a,b,sa,sb,e,dt,z,budget):
 grad=sa['P']-sb['P'];k=z['kadv'];src=sa if grad>=0 else sb;sign=1 if grad>=0 else -1
 def trial(n):
  dn=sign*n;return raw(a,b,sa,sb,dn*(1-src['xv'])*m.MD,dn*src['xv']*m.MW,e,'adv',budget)
 if k==0 or grad==0:return (*trial(0.),0.,0.)
 if j.roundoff_equilibrium(sa,sb):return (*trial(0.),0.,-dt*k*grad)
 def fun(n):
  x=trial(n);return n-dt*k*sign*(x[2]['P']-x[3]['P'])
 hi=min(dt*k*abs(grad),.049*m.ng(src))
 if hi<=1e-22:return (*trial(0.),0.,-dt*k*grad)
 if fun(hi)<0:raise ValueError('implicit pressure finite debit; refine')
 n=brentq(fun,0.,hi,xtol=1e-20,rtol=9e-16,maxiter=70);out=trial(n);err=sign*fun(n)
 if abs(err)>max(1e-17,2e-8*abs(n)):raise ValueError('implicit pressure residual')
 if grad*(out[2]['P']-out[3]['P'])<0 and abs(out[2]['P']-out[3]['P'])>1e-6:raise ValueError('pressure overshoot')
 return (*out,sign*n,err)

def release(b,e,dt):
 s=f.ph(b);ice=b.frost;df0=j.deficit(s)if ice else 0.;startRate,startPaths=series(e,ice,s,s['xv'],False) if ice else (0.,[])
 if ice==0 or startRate==0:return b,dict(released=0.,deficit0=df0,deficit1=df0,rate=0.,rootResidual=0.,dS=0.,paths=[],startRate=startRate)
 def trial(z):
  x=replace(b,w=b.w+z,frost=ice-z);sx=f.ph(x);return x,sx
 def rate(sx):return series(e,ice,sx,sx['xv'],False)
 def fun(z):return z-dt*rate(trial(z)[1])[0]
 if fun(ice)<=0:z=ice
 else:z=brentq(fun,0.,ice,xtol=1e-20,rtol=9e-16,maxiter=80)
 b1,s1=trial(z);rr,pp=rate(s1);res=z-min(ice,dt*rr)
 if abs(res)>max(1e-17,2e-8*z):raise ValueError('wall series root residual')
 ds=s1['S']-s['S'];df1=j.deficit(s1)
 if ds<-2e-8 or df1>df0+2e-8:raise ValueError('wall sublimation entropy/affinity guard')
 return b1,dict(released=z,deficit0=df0,deficit1=df1,rate=rr,rootResidual=res,dS=float(ds),paths=pp,startRate=startRate)

def step(a,b,e,dt,K):
 sa,sb=m.phase(a),f.ph(b);rec=[]
 z,g=f.coeff(sa,sb,e.sleeve,b.frost);cr,pp=caprate(a,b,sa,sb,e);budget=dt*cr;a,b,aa,bb,r,dn,res=pressure(a,b,sa,sb,e,dt,z,budget);c0=r['captured']
 if r['dS']<-2e-8:raise ValueError('implicit entropy guard')
 r.update(kind='adv',dt=dt,dn=dn,k=z['kadv'],rootResidual=res,A=aa,B=bb,frost=b.frost,geom=g,kn=z['kn'],rate=cr,budget=budget,paths=pp);rec.append(r);sa,sb=aa,bb
 z,g=f.coeff(sa,sb,e.sleeve,b.frost);cr,pp=caprate(a,b,sa,sb,e);budget=max(0.,dt*cr-c0);dn=z['kdiff']*(sa['xv']-sb['xv'])*dt;a,b,aa,bb,r=raw(a,b,sa,sb,-dn*m.MD,dn*m.MW,e,'diff',budget)
 if r['dS']<-2e-8 or (sa['xv']-sb['xv'])*(aa['xv']-bb['xv'])<0 and abs(aa['xv']-bb['xv'])>1e-12:raise ValueError('diffusion guard')
 r.update(kind='diff',dt=dt,dn=dn,k=z['kdiff'],rootResidual=0.,A=aa,B=bb,frost=b.frost,geom=g,kn=z['kn'],rate=cr,budget=budget,paths=pp);rec.append(r);sa,sb=aa,bb
 H=K*dt*(sa['T']-sb['T']);a1=replace(a,U=a.U-H);b1=replace(b,U=b.U+H);aa,bb=m.phase(a1),f.ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 if ds<-2e-8 or (sa['T']-sb['T'])*(aa['T']-bb['T'])<-1e-8:raise ValueError('thermal guard')
 rec.append(dict(kind='heat',dt=dt,dd=0.,dw=0.,H=float(H),cap=0.,captured=0.,released=0.,dS=float(ds),dn=0.,k=0.,rootResidual=0.,A=aa,B=bb,frost=b1.frost,geom=[0.]*4,kn=0.,rate=0.,budget=0.,paths=[]))
 b2,r=release(b1,e,dt);bb2=f.ph(b2);r.update(kind='wall',dt=dt,dd=0.,dw=0.,H=0.,cap=0.,captured=0.,dn=0.,k=0.,A=aa,B=bb2,frost=b2.frost,geom=[0.]*4,kn=0.,budget=0.);rec.append(r)
 return a1,b2,rec
