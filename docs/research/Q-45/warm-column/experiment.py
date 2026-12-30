from model import *
import hashlib,time,json
p=backend().Parameters(Tmax=310);m=cold.Mesh(0);d=16000/p.g;Cs=4e4;Cd=2e5

def controls():
 # Independent stable phase oracle from actual Q45 backend over all three branches,
 # including triple plateau and an arbitrary common energy zero.
 rnd=np.random.default_rng(4519);maxT=maxV=maxL=0.;n=0
 for j in range(90):
  pp=replace(p,href=0 if j%2==0 else 8e5);S=d+rnd.uniform(.001,400);W=S-d
  T=Tm if j%3==0 else rnd.uniform(165,305);kind='ice' if T<=Tm else 'liquid';V=sat_v(T,S,W,pp,kind);C=W-V;L=(rnd.uniform()*C if T==Tm else C if kind=='liquid' else 0.)
  H=ent(T,d,V,L,C-L,pp);Ta,Va,La=equilibrium(S,W,H,pp);Tb,Vb,Ib,Lb=backend().warm_equilibrium(S,W,H,pp)
  maxT=max(maxT,abs(Ta-Tb),abs(Ta-T));maxV=max(maxV,abs(Va-Vb));maxL=max(maxL,abs(La-Lb));n+=1
 assert maxT<1e-8 and maxV<1e-8 and maxL<1e-8
 # Surface latent plateau from known energy fraction, no fluid generated externally.
 s=surface_state(.4,Tm,285,m,p,Cs,Cd,liquid_fraction=.35);Ts,_,Ls=surface_decode(s,p,Cs,Cd);assert max(abs(Ts-Tm))<1e-11 and max(abs(Ls-.14))<1e-10
 # Warm liquid-bearing saturated atmosphere with no radiative claim (nontrace).
 W=300.;T=285.;V=sat_v(T,d+W,W,p,'liquid');q=state(d+W,T,W,V,W-V,m,p);q,T=phase(q,p);s=surface_state(1.,284,282,m,p,Cs,Cd)
 assert np.all(q[:,7]>0) and max(abs(vapour_pressure(q,p)-sat(285,'liquid')))<1e-7
 # Thermalization and finite condensed enthalpy: settlement only, source both phases included.
 a,b,l=exchange(q,s,m,p,120,Cs,Cd,0,1e-5);r=abs(inventory(a,b,m,p)-inventory(q,s,m,p));assert max(r/np.maximum(abs(inventory(q,s,m,p)),1))<5e-14
 f=q[:,7]*(-np.expm1(-.0012));assert max(abs(l['liquid_settled']-f))<1e-12
 ee=max(abs((b[:,1]-s[:,1])-f*hl(285,p)));assert ee<1e-7
 # Condense on colder warm surface from finite vapour, no enforced saturation of air
 # at ground temperature. Use weak rate to avoid explicit sign overshoot.
 aa,bb,ll=exchange(q,s,m,p,30,Cs,Cd,3e-7,0);assert np.all(ll['deposited']>0) and np.all(ll['evaporated']==0)
 coldq=state(d+.05,190,.05,.05,0,m,p);coldq,T=phase(coldq,p);colds=surface_state(.03,190,195,m,p,Cs,Cd);a0,b0,l0=exchange(coldq,colds,m,p,120,Cs,Cd,0,1e-5);assert np.all(l0['ice_settled']>0)
 # Dry surface cannot evaporate absent finite condensed material.
 qdry=state(d,285,0,0,0,m,p);sdry=surface_state(0,285,282,m,p,Cs,Cd);a,b,l=exchange(qdry,sdry,m,p,120,Cs,Cd,3e-7,0);assert np.all(l['evaporated']==0) and np.array_equal(a,qdry) and np.array_equal(b,sdry)
 # Warm 285 K, tiny liquid store exhausts exactly rather than supplies infinite vapour.
 q=state(d+.05,285,.05,.05,0,m,p);s=surface_state(.03,285,282,m,p,Cs,Cd);a,b,l=exchange(q,s,m,p,120,Cs,Cd,3e-7,0);assert np.all(b[:,0]==0) and max(abs(a[:,5]-.08))<1e-14
 # Guards: warm old horizontal rejects, boiling, optical water not trace,
 # actual out-of-table dry pressure, unknown radiation config, and drag.
 guards={}
 def reject(label,fn,expected):
  try:fn()
  except ValueError as ex:assert expected in str(ex);guards[label]=str(ex)
  else:raise AssertionError(label+' accepted')
 reject('warm horizontal unsupported',lambda:horizontal_overlap(q,m,p,1),'Q43 overlap')
 qlow=state(636/p.g,300,0,0,0,m,p);slow=surface_state(.03,300,282,m,p,Cs,Cd);reject('boiling',lambda:exchange(qlow,slow,m,p,1,Cs,Cd,3e-7,0),'boiling')
 qtrace=state(d+100,285,100,100,0,m,p);reject('trace',lambda:run(qtrace,s,m,p,1,1),'trace loading')
 qhigh=state(100000/p.g,285,0,0,0,m,p);reject('optical p',lambda:run(qhigh,s,m,p,1,1),'outside tabulated domain')
 reject('LW typo',lambda:run(q,s,m,p,1,1,cfg={'lw':'typo'}),'cfg mismatch')
 reject('drag',lambda:run(q,s,m,replace(p,drag=.001),1,1),'unaccounted drag')
 reject('wrong warm domain',lambda:run(q,s,m,replace(p,Tmax=300),1,1),'warm column requires')
 qstiff=state(d+W,285,W,V,W-V,m,p);qstiff,T=phase(qstiff,p);sstiff=surface_state(1.,284,282,m,p,Cs,Cd);oldq=qstiff.copy();olds=sstiff.copy();reject('stiff transfer',lambda:exchange(qstiff,sstiff,m,p,120,Cs,Cd,2e-6,0),'overshoot');assert np.array_equal(oldq,qstiff) and np.array_equal(olds,sstiff)
 return dict(equilibrium_cases=n,reference_max_T=maxT,reference_max_v=maxV,reference_max_liquid=maxL,triple_surface_liquid=float(Ls[0]),settlement_oracle_energy=float(ee),saturated_warm_vapour=float(V),saturated_warm_liquid=float(W-V),condensation=float(ll['deposited'][0]),cold_ice_settlement=float(l0['ice_settled'][0]),finite_evaporation=float(l['evaporated'][0]),guards=guards)

def warm(dt,pp=p,seconds=3600,k=3e-7,dry_pressure=16000):
 q=state(dry_pressure/pp.g+.05,285,.05,.05,0,m,pp);s=surface_state(2.,285,282,m,pp,Cs,Cd)
 a,b,r=run(q,s,m,pp,seconds,dt,lat=0,lon=0,k=k);assert max(np.array(r['maxres'][:3])/np.maximum(1,np.abs(r['start'][:3])))<1e-11 and r['J_relative']<1e-11
 return a,b,r

def overlap():
 m=cold.Mesh(1);x,y,z=m.xyz.T;pp=replace(p,rotation=0);d=16000/pp.g;W=.05+.01*x
 q=state(d+W,240+1*y,W,W,0,m,pp);s=surface_state(.03,285+1*x,282,m,pp,Cs,Cd)
 a,b,r=run(q,s,m,pp,1200,120,horizontal=horizontal_overlap)
 aa,bb,rr=run(q,s,m,pp,1200,120)
 assert max(np.array(r['maxres'][:3])/np.maximum(1,np.abs(r['start'][:3])))<1e-11 and r['J_relative']<1e-11
 return dict(joined=r,local_only=rr,delta_airWater=float(np.max(abs(a[:,5]-aa[:,5]))),delta_groundTemp=float(np.max(abs(surface_decode(b,pp,Cs,Cd)[0]-surface_decode(bb,pp,Cs,Cd)[0]))))
if __name__=='__main__':
 out={'controls':controls()};print(out['controls'],flush=True)
 for dt in (120,60,30):
  a,b,r=warm(dt);out[str(dt)]=r;print(dt,r['history'][-1],r['maxres'],flush=True)
  if dt!=120:out[str(dt)]['refinement_abs_max']=[float(np.max(abs(temperatures(a,p)-temperatures(prev,p)))),float(np.max(abs(surface_decode(b,p,Cs,Cd)[0]-surface_decode(ps,p,Cs,Cd)[0]))),float(np.max(abs(a[:,5]-prev[:,5])))]
  prev,ps=a,b
 a,b,out['gauge_base']=warm(60,seconds=600);pp=replace(p,href=8e5);aa,bb,out['gauge_shift']=warm(60,pp,seconds=600)
 out['gauge_difference']=[float(np.max(abs(a[:,[0,1,2,3,5,6,7]]-aa[:,[0,1,2,3,5,6,7]]))),float(np.max(abs(temperatures(a,p)-temperatures(aa,pp)))),float(np.max(abs(surface_decode(b,p,Cs,Cd)[0]-surface_decode(bb,pp,Cs,Cd)[0])))]
 assert max(out['gauge_difference'])<1e-8
 # Cold dry overlap source and radiation comparison, exact Q43 reference.
 pp=replace(p,rotation=0);qq=state(d,220,0,0,0,m,pp);ss=surface_state(0,230,225,m,pp,Cs,Cd);a,b,r=run(qq,ss,m,pp,600,120,lat=45,lon=180)
 cp=cold.Parameters(rotation=0);aa,bb,rr=cold.run(qq[:,:7],ss,m,cp,600,120,lat=45,lon=180,transport=False,k=0,settle=0)
 out['Q43_dry_overlap']=[float(np.max(abs(a[:,:7]-aa))),float(np.max(abs(b-bb)))];assert max(out['Q43_dry_overlap'])<1e-6
 _,_,out['no_evaporation']=warm(60,k=0)
 _,_,out['pressure15000']=warm(60,dry_pressure=15000,seconds=600)
 _,_,out['pressure18000']=warm(60,dry_pressure=18000,seconds=600)
 (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
 out['actual_horizontal_overlap']=overlap();out['backend_sha256']=hashlib.sha256(THERMO.read_bytes()).hexdigest();out['Q43_active_sha256']=hashlib.sha256((ROOT/'Q-43/active/core.py').read_bytes()).hexdigest();print('horizontal overlap',out['actual_horizontal_overlap']['delta_airWater'],flush=True)
 (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
