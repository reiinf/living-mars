"""Smooth frozen all-vapour balanced contact-wave fidelity, actual Q54/Q49/Q43.
Known exact continuum longitude rotation at constant mixture pressure on each
latitude; no imposed passive tracer, active species truly part of energy EOS.
"""
import numpy as np,json,hashlib,time
from dataclasses import replace
from limiter import *
f=ROOT/'Q-54'/'sphere'/'core.py';source=hashlib.sha256(f.read_bytes()).hexdigest();sp=module('q54_fidelity_actual',f)
q43=module('q54_q43_fidelity_control',ROOT/'Q-43'/'active'/'core.py')
p=sp.Parameters(Tmin=155.,Tmax=310.);U=12.;T0=225.;f0=.0002;ampl=.00012;rows=[]
for lev,sec in [(1,88775.),(2,88775.),(3,88775./4)]:
 m=sp.Mesh(lev);x,y,z=m.xyz.T;c2=1-z*z;re=p.R*(1-f0)+p.Rv*f0
 A=(.5*U*U+p.rotation*m.radius*U)/(re*T0)
 s=170*np.exp(A*c2);P=s*re*T0;u=U*np.cross([0.,0.,1.],m.xyz)
 fstart=f0+ampl*x;w=s*fstart;T=P/(p.R*(s-w)+p.Rv*w)
 q=sp.state(s,T,w,w,0.,m,p,u)
 angle=U*sec/m.radius;exact=f0+ampl*(x*np.cos(angle)+y*np.sin(angle))
 def average(v):return float(m.area@v/m.area.sum())
 def variance(q):
    frac=q[:,5]/q[:,0];M=m.area*q[:,0];return float(M@((frac-M@frac/M.sum())**2)/M.sum())
 def score(q,pmod,mod):
    frac=q[:,5]/q[:,0];ss,uu,TT,PI,*_=mod.quantities(q,pmod)
    return dict(variance_ratio=variance(q)/variance(q0),exact_L1=average(abs(frac-exact)),
      rms_velocity_error=average(np.sum((uu-u)**2,axis=1))**.5,pressure_L1_relative=average(abs(PI-P))/average(P),
      density_L1_relative=average(abs(ss-s))/average(s),temperature_L1_K=average(abs(TT-P/(p.R*(s-s*exact)+p.Rv*s*exact))))
 q0=q.copy()
 for method in ('Q49','Q54_low','Q54_high','Q43_high'):
    start=time.perf_counter()
    try:
        if method=='Q49':r,ledger=q49.run(q,m,p,sec,active=False);pmod=p;mod=q49
        elif method.startswith('Q54'):r,ledger=sp.run(q,m,p,sec,high=method=='Q54_high',active=False);pmod=p;mod=sp
        else:
            pp=q43.Parameters(href=float(p.vapour_offset+p.href-q43.Parameters().Lv0))
            q7=q[:,:7].copy();r,ledger=q43.run(q7,m,pp,sec,high=True,active=False);pmod=pp;mod=q43
        out=dict(cells=m.n,seconds=sec,method=method,status='pass',cpu=time.perf_counter()-start,**score(r,pmod,mod),ledger=ledger)
        if method=='Q49':reference=r.copy()
        if method=='Q54_low':out['bitwise_Q49']=bool(np.array_equal(reference,r))
    except (ValueError,RuntimeError) as e:out=dict(cells=m.n,seconds=sec,method=method,status='fail closed',reason=str(e),cpu=time.perf_counter()-start)
    rows.append(out);print(json.dumps(out),flush=True)
assert source==hashlib.sha256(f.read_bytes()).hexdigest()
print(json.dumps(dict(kind='source_identity',core_sha=source)),flush=True)
