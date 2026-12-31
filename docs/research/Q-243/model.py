"""Q237 closed stocks with a frozen-conductance, backward pressure solve.
No external flux, new heat or assumed wall geometry. Diffusion and thermal
contact remain finite explicit transactions; refine their interval as needed.
"""
from pathlib import Path
import sys, importlib.util, math
from dataclasses import replace
from scipy.optimize import brentq
P=Path(__file__).resolve().parent; D=P.parent
spec=importlib.util.spec_from_file_location('q243_q237',D/'Q-237/model.py');f=importlib.util.module_from_spec(spec);sys.modules[spec.name]=f;spec.loader.exec_module(f)
m=f.m;q=f.q;old=f.old;RI=f.RI;TM=f.TM;CP=f.CP

def raw(a,b,sa,sb,dd,dw,e,kind):
 # Same ledger as Q237, without entropy check of trial states (root only).
 da=sa if dd>=0 else sb;wa=sa if dw>=0 else sb
 if abs(dd)>.05*da['d']+1e-20 or abs(dw)>.05*max(wa['v'],1e-300)+1e-20:raise ValueError('finite debit guard')
 cap=f.capture_limit(sa,sb,e,kind,dd,dw);caught=min(max(0.,e.capacity-b.frost),e.trap*cap)
 H=dd*CP*da['T']+dw*old.hv(wa['T']);a1=replace(a,d=a.d-dd,w=a.w-dw,U=a.U-H);b1=replace(b,d=b.d+dd,w=b.w+dw-caught,U=b.U+H,frost=b.frost+caught)
 lost=0.
 if e.fast:b1,lost=f.fast_release(b1)
 aa,bb=m.phase(a1),f.ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 return a1,b1,aa,bb,dict(dd=dd,dw=dw,H=float(H),cap=cap,captured=caught,released=lost,dS=float(ds))

def pressure(a,b,sa,sb,e,dt,z):
 grad=sa['P']-sb['P'];k=z['kadv'];src=sa if grad>=0 else sb;sign=1 if grad>=0 else -1
 if k==0 or grad==0:
  x=raw(a,b,sa,sb,0.,0.,e,'adv');return (*x,0.,0.)
 # Frozen conductance implicit pressure end-point. The donor composition
 # is fixed over this step, exactly as Q237's finite mass debit; no stock
 # is borrowed. Trial root can overshoot but is never committed.
 def trial(n):
  dn=sign*n;return raw(a,b,sa,sb,dn*(1-src['xv'])*m.MD,dn*src['xv']*m.MW,e,'adv')
 def fun(n):
  x=trial(n);return n-dt*k*sign*(x[2]['P']-x[3]['P'])
 hi=min(dt*k*abs(grad),.049*m.ng(src));
 if hi<=1e-22:return (*trial(0.),0.,-dt*k*grad)
 # The 4.9% molar cap is intentionally below Q237's 5%-per-species cap.
 if fun(hi)<0:raise ValueError('implicit pressure finite debit; refine')
 n=brentq(fun,0.,hi,xtol=1e-20,rtol=9e-16,maxiter=70);out=trial(n);err=sign*fun(n)
 if abs(err)>max(1e-17,2e-8*abs(n)):raise ValueError('implicit pressure residual')
 if grad*(out[2]['P']-out[3]['P'])<0 and abs(out[2]['P']-out[3]['P'])>1e-6:raise ValueError('pressure overshoot')
 return (*out,sign*n,err)

def step(a,b,e,dt,K):
 sa,sb=m.phase(a),f.ph(b);records=[]
 z,g=f.coeff(sa,sb,e,b.frost);a,b,aa,bb,r,dn,err=pressure(a,b,sa,sb,e,dt,z)
 if r['dS']<-2e-8:raise ValueError('implicit entropy guard')
 r.update(kind='adv',dt=dt,dn=dn,k=z['kadv'],rootResidual=err,A=aa,B=bb,frost=b.frost,geom=g,kn=z['kn']);records.append(r);sa,sb=aa,bb
 z,g=f.coeff(sa,sb,e,b.frost);dn=z['kdiff']*(sa['xv']-sb['xv'])*dt;a,b,aa,bb,r=raw(a,b,sa,sb,-dn*m.MD,dn*m.MW,e,'diff')
 if r['dS']<-2e-8 or (sa['xv']-sb['xv'])*(aa['xv']-bb['xv'])<0 and abs(aa['xv']-bb['xv'])>1e-12:raise ValueError('diffusion guard')
 r.update(kind='diff',dt=dt,dn=dn,k=z['kdiff'],rootResidual=0.,A=aa,B=bb,frost=b.frost,geom=g,kn=z['kn']);records.append(r);sa,sb=aa,bb
 H=K*dt*(sa['T']-sb['T']);a1=replace(a,U=a.U-H);b1=replace(b,U=b.U+H);lost=0.
 if e.fast:b1,lost=f.fast_release(b1)
 aa,bb=m.phase(a1),f.ph(b1);ds=aa['S']+bb['S']-sa['S']-sb['S']
 if ds<-2e-8 or (sa['T']-sb['T'])*(aa['T']-bb['T'])<-1e-8:raise ValueError('thermal guard')
 records.append(dict(kind='heat',dt=dt,dd=0.,dw=0.,H=float(H),cap=0.,captured=0.,released=lost,dS=float(ds),dn=0.,k=0.,rootResidual=0.,A=aa,B=bb,frost=b1.frost,geom=[0.]*4,kn=0.))
 return a1,b1,records
