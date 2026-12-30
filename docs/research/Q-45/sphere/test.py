"""Reproducible Q45 frozen-sphere and active-phase conditional checks."""
from core import *
import json,time
oracle=load('q45_sphere_oracle',root/'Q-43'/'entropy'/'oracle.py')

def test_run(q,m,p,sec,high=True,active=True,dtmax=np.inf):
 stats=dict(stages=0,identity=0.,source=0.,zonal=0.,margin=0.,ecerr=0.,correction=0.,lowfallback=0,alpha_sum=0.,scatter=0.,min_stage_delta=1e30)
 def audit(e1,e2,dt):
  for e in e1,e2:
   stats['stages']+=1
   for k,v in [('identity','entropy_identity_relative'),('source','source_relative'),('zonal','zonal_relative'),('ecerr','ec_error'),('correction','max_ec_correction_relative')]:stats[k]=max(stats[k],abs(e[v]))
   stats['margin']=min(stats['margin'],e['min_margin']);stats['lowfallback']+=e['low_fallback_count'];stats['alpha_sum']+=e['mean_alpha']
 def ledger(**x):
  for i,q0,q1 in [(1,x['old'],x['stage1_raw']),(2,x['stage1'],x['stage2_raw'])]:
   f=x['flux'+str(i)];v=np.zeros((m.n,7));np.add.at(v,m.l,-f);np.add.at(v,m.r,f);v*=x['dt']/m.area[:,None]
   def col(a):return np.column_stack((a[:,0],a[:,4],a[:,5],a[:,6],j_density(a,m,p),a[:,0]-a[:,5],a[:,5]-a[:,6]))
   a,b=col(q0),col(q1);err=np.max(abs(b-a-v)/np.maximum(1,np.maximum(abs(a),abs(b))))
   stats['scatter']=max(stats['scatter'],float(err));stats['min_stage_delta']=min(stats['min_stage_delta'],oracle.weighted_delta(q0,q1,m,p))
 t=time.perf_counter();r,info=run(q,m,p,sec,high=high,active=active,dtmax=dtmax,on_entropy=audit,on_flux=ledger);cpu=time.perf_counter()-t
 stats['mean_alpha']=stats.pop('alpha_sum')/max(1,stats['stages'])
 assert max(stats['identity'],stats['source'],stats['zonal'],abs(stats['margin']),stats['ecerr'],stats['scatter'])<1e-10
 return r,dict(cells=m.n,seconds=sec,active=active,high=high,dtmax=dtmax if np.isfinite(dtmax) else None,cpu=cpu,stats=stats,ledger=info,entropy_delta=oracle.weighted_delta(q,r,m,p))
def equilibrium(m,p,U,T,fw=0,fv=0):
 rr=p.R*(1-fw)+p.Rv*fv;cc=p.cp*(1-fw)+p.cpv*fv+p.ci*(fw-fv)
 pp=dry.Parameters(R=rr,cp=cc,g=p.g,rotation=p.rotation,drag=p.drag,cfl=p.cfl)
 d=dry.equilibrium(m,pp,U,T);s,u,TT,_=dry.vars(d,pp)
 return state(s,TT,s*fw,s*fv,m,p,u),d,pp
def record(x):print(json.dumps(x,allow_nan=False),flush=True)
if __name__=='__main__':
 p=Parameters()
 for fw,fv in [(0,0),(.0002,.0002),(.0003,.0001)]:
  for high in (False,True):
   m=Mesh(1);q,d,pp=equilibrium(m,p,12,210,fw,fv);r,res=test_run(q,m,p,3600,high,False)
   ref,_=dry.run(d,np.zeros(m.n),m,pp,3600,high_order=high);rphys=r[:,:5].copy();rphys[:,4]-=p.Lv0*r[:,6]+p.href*r[:,5]
   res.update(kind='equilibrium',fw=fw,fv=fv,dry_effective_relative=float(np.max(abs(rphys-ref)/np.maximum(1,abs(ref)))),rms_wind_change=float(np.sqrt(np.mean((quantities(r,p)[1]-quantities(q,p)[1])**2))),partition_error=float(np.max(abs(r[:,5]/r[:,0]-fw)+abs(r[:,6]/r[:,0]-fv))))
   record(res)
 # Previous Q41/Q43 all-vapour entropy negative counter.
 m=Mesh(3);q,_,_=equilibrium(m,p,20,210,.0002,.0002);s,u,T,*_=quantities(q,p);s=s*(1+.01*m.xyz[:,0]);q=state(s,T,s*.0002,s*.0002,m,p,u)
 for cap in (np.inf,30.):
   r,res=test_run(q,m,p,3600,True,True,cap);res.update(kind='old_counter');record(res)
 # positive front: active cloudy and frozen, compare Q43 high.
 for level,kind,sec in [(1,'cloud',7200),(1,'smooth',88775),(2,'smooth',88775)]:
   m=Mesh(level);x,y,z=m.xyz.T;u=12*np.cross([0,0,1.],m.xyz)
   T=np.full(m.n,188. if kind=='cloud' else 210.);wc=(.005+.004*x)/170 if kind=='cloud' else 2e-6*(1+.85*x)
   A=(.5*12**2+p.rotation*m.radius*12)/((p.R*(1-wc)+p.Rv*wc)*T);s=170*np.exp(A*(1-z*z));q=state(s,T,s*wc,s*wc,m,p,u)
   def var(q):
    f=q[:,5]/q[:,0];M=m.area*q[:,0];return float(M@((f-M@f/M.sum())**2)/M.sum())
   for high in (False,True):
     r,res=test_run(q,m,p,sec,high,True);res.update(kind=kind,variance_ratio=var(r)/var(q));record(res)
   t=time.perf_counter();r,info=base.run(q,m,p,sec);record(dict(kind=kind,method='Q43',cells=m.n,seconds=sec,cpu=time.perf_counter()-t,variance_ratio=var(r)/var(q),ledger=info))
 # exact-zero mixed vapour boundary explicitly disallowed, never clipped.
 m=Mesh(1);w=.001*(m.xyz[:,0]>0);q=state(170,200,w,w,m,p)
 try:Reconstruction(m).calc(q,p)
 except RuntimeError as e:record(dict(kind='zero_vapour_boundary',rejection=str(e)))
 else:raise AssertionError('zero vapour should reject')
