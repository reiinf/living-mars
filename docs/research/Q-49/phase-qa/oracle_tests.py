"""Independent finite equilibrium oracle validation."""
import json,numpy as np
from dataclasses import replace
from oracle import *
p=th.Parameters(Tmin=155.,Tmax=310.);rng=np.random.default_rng(4901);N=1000
s=10**rng.uniform(1,4.3,N);w=s*rng.uniform(0.,.75,N)
w[::13]=0.;w[1::19]=1e-20
T=rng.uniform(155,310,N);T[::5]=th.TM;T[2::23]=155.;T[3::23]=310.
v=np.empty(N);i=np.zeros(N);l=np.zeros(N)
for kind,m in [('ice',T<=th.TM),('liquid',T>th.TM)]:
 v[m]=th.sat_v(T[m],s[m],w[m],p,kind)
 if kind=='ice':i[m]=w[m]-v[m]
 else:l[m]=w[m]-v[m]
m=T==th.TM; frac=rng.uniform(0.,1.,N);frac[::7]=0.;frac[::11]=1.;l[m]=(w[m]-v[m])*frac[m];i[m]=(w[m]-v[m])-l[m]
H=hmix(T,s,w,v,i,l,p);TT,V,I,L=equilibrium(s,w,H,p);HH=hmix(TT,s,w,V,I,L,p)
out=dict(constructed=N,exact_dry=int((w==0).sum()),triple_mixed=int(((T==th.TM)&(i>0)&(l>0)).sum()),
  max_T_K=float(np.max(abs(TT-T))),max_phase_kg_m2=float(np.max(abs(np.column_stack((V-v,I-i,L-l))))),
  max_relative_phase=float(np.max(abs(np.column_stack((V-v,I-i,L-l)))/np.maximum(1,w[:,None]))),
  max_relative_energy=float(np.max(abs(HH-H)/np.maximum(1,abs(H)))),
  max_water_residual_kg_m2=float(np.max(abs(V+I+L-w))),
  min_species=float(np.min(np.column_stack((V,I,L)))))
# Scalar comparison is independent of our vector branch classification.
keep=np.flatnonzero((T>155)&(T<310))[::9]
errs=[];rejected=[]
for j in keep:
 try:r=th.warm_equilibrium(float(s[j]),float(w[j]),float(H[j]),p)
 except ValueError as e:rejected.append([int(j),str(e)]);continue
 errs.append(abs(np.asarray(r,LD)-np.array([TT[j],V[j],I[j],L[j]])))
out['scalar_compare']=dict(cases=len(keep),accepted=len(errs),max_component_abs=list(map(float,np.max(errs,axis=0))),rejected=rejected)
# Gauge exact preservation at finite initial state.
pg=replace(p,href=2312345.67);TG,VG,IG,LG=equilibrium(s,w,H+pg.href*w,pg)
out['gauge_max_component_abs']=list(map(float,np.max(abs(np.column_stack((TG-TT,VG-V,IG-I,LG-L))),axis=0)))
# Physically defined non-equilibrium starting states on stable branch, include
# cross-triple final states and track bounded reject if endpoint H unavailable.
rows=[];reject=0;bad=0;mins=1e99;cross=0;area_neg=0.
for kind in ('ice','liquid'):
 for k in range(120):
    ss=float(10**rng.uniform(2,4.2));ww=float(ss*rng.uniform(0.,.2));tt=float(rng.uniform(156.,th.TM-.01) if kind=='ice' else rng.uniform(th.TM+.01,309.))
    if k%11==0:ww=0.
    vv=float(ww*rng.uniform(0,1.));vv=0. if k%7==0 else (ww if k%5==0 else vv)
    ii=ww-vv if kind=='ice' else 0.;ll=ww-vv if kind=='liquid' else 0.
    h=hmix(np.array([tt]),ss,ww,vv,ii,ll,p)
    try:ttt,vc,ic,lc=equilibrium(np.array([ss]),ww,h,p)
    except ValueError as e:
       reject+=1;rows.append(dict(kind=kind,status='outside supported finite enthalpy range'));continue
    ep=pressure_entropy(np.array([tt]),ss,ww,vv,ii,ll,p);ep1=pressure_entropy(ttt,ss,ww,vc,ic,lc,p)
    ea=area_entropy(np.array([tt]),ss,ww,vv,ii,ll,p);ea1=area_entropy(ttt,ss,ww,vc,ic,lc,p)
    delta=float((ep1-ep)[0]/ss);da=float((ea1-ea)[0]/ss);mins=min(mins,delta);bad+=int(delta<-1e-9);area_neg+=int(da<0)
    changed=(kind=='ice' and lc[0]>0) or (kind=='liquid' and ic[0]>0);cross+=int(changed)
    rows.append(dict(kind=kind,status='pass',T_initial=tt,T_final=float(ttt[0]),pressure_delta_J_kgK=delta,area_delta_J_kgK=da,cross_family=bool(changed)))
out['phase_controls']=dict(cases=len(rows),pass_count=len(rows)-reject,reject=reject,min_pressure_entropy_delta_J_kgK=mins,negative_pressure_beyond_tolerance=bad,area_negative_count=area_neg,cross_family=cross,records=rows)
# Strict out-of-domain and dry all-vapour invariance.
guards=[]
for name,op in [('zero dry',lambda:equilibrium([1.],[1.],[1e5],p)),('negative water',lambda:equilibrium([1.],[-1.],[1e5],p)),
 ('invalid finite enthalpy',lambda:equilibrium([1.],[0.],[p.cp*154.99],p)),('above upper',lambda:equilibrium([1.],[0.],[p.cp*310.01],p)),('nan',lambda:equilibrium([1.],[0.],[np.nan],p))]:
 try:op();guards.append([name,False])
 except ValueError:guards.append([name,True])
out['guard']=guards
assert out['max_T_K']<1e-10 and out['max_relative_phase']<1e-11 and out['max_relative_energy']<1e-13 and out['min_species']>=-1e-10 and bad==0 and all(z[1] for z in guards)
print(json.dumps(out,indent=2))
