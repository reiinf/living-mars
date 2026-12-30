"""Independent Q60 final finite guard audit; no modification to Q60 solver."""
from pathlib import Path
import sys,importlib.util,hashlib,json
from dataclasses import replace
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;LD=np.longdouble

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
f=D/'Q-60/sphere/core.py';sha=hashlib.sha256(f.read_bytes()).hexdigest();sp=load('q61_q60_review',f);ora=load('q61_q60_independent_phase',D/'Q-49/phase-qa/oracle.py');th=ora.th
p=sp.Parameters(Tmin=155.,Tmax=310.)

def cols(q,m,p):
 q=np.asarray(q,LD);s=q[:,0];w=q[:,5];v=q[:,6];l=q[:,7];i=(w-v)-l;d=s-w
 c=np.sqrt(1-np.asarray(m.xyz[:,2],LD)**2);east=np.asarray(np.cross([0.,0.,1.],m.xyz),LD)/c[:,None];north=np.cross(np.asarray(m.xyz,LD),east)
 j=LD(m.radius)*c*(np.sum(q[:,1:4]*east,axis=1)+LD(p.rotation)*m.radius*c*s)
 return np.column_stack((s,q[:,4]-LD(p.href)*w,w,v,j,d,i,l))

def gas_entropy(q,p):
 q=np.asarray(q,LD);s=q[:,0];w=q[:,5];d=s-w;v=q[:,6];u=q[:,1:4]/s[:,None];H=q[:,4]-s*np.sum(u*u,axis=1)/2-LD(p.href)*w
 assert np.max(abs(v-w))<1e-12 and np.all(q[:,7]==0)
 T=(H-v*LD(p.vapour_offset))/(LD(p.cp)*d+LD(p.cpv)*v)
 return ora.area_entropy(T,s,w,v,np.zeros_like(v),np.zeros_like(v),p)

def gas_counter(m,p):
 fw=.0002;U=20.;T=210.;re=p.R*(1-fw)+p.Rv*fw;A=(.5*U*U+p.rotation*m.radius*U)/(re*T)
 x,y,z=m.xyz.T;s=170*np.exp(A*(1-z*z))*(1+.01*x);u=U*np.cross([0,0,1.],m.xyz)
 return sp.state(s,T,s*fw,s*fw,0,m,p,u)

def audit(q,m,p,sec,active,guard=True,cap=np.inf,hi=True,gas=True):
 A=np.asarray(m.area,LD);M=np.sum(A*np.asarray(q[:,0],LD));stats=dict(steps=0,max_blend=0.,max_scatter=0.,max_low_scatter=0.,min_delta=None,min_anchor=None,negative_beyond_tol=0,max_report_diff=0.,local_repairs=0,all_zero=0,max_T_oracle=0.,max_species_oracle=0.,max_phase_conserved=0.,min_zero_donor=0.)
 def div(F):
  out=np.zeros((m.n,F.shape[1]),LD);np.add.at(out,m.l,-F);np.add.at(out,m.r,F);return out/A[:,None]
 def canon(F):
  a=np.asarray(F,LD).copy();a[:,1]-=LD(p.href)*a[:,2];return a
 def gain(a,b):return float(np.sum(A*(gas_entropy(b,p)-gas_entropy(a,p)))/M)
 def cb(**r):
  stats['steps']+=1;old=r['old'];raw=r['raw'];new=r['final'];dt=LD(r['dt']);a=cols(old,m,p);F=canon(r['flux']);L=canon(r['low_flux']);H=canon(r['high_flux']);theta=np.asarray(r['alpha'],LD)
  b=L+theta[:,None]*(H-L);stats['max_blend']=max(stats['max_blend'],float(np.max(abs(F-b)/np.maximum(1,np.maximum(abs(F),abs(b))))))
  for key,flux,st in [('raw',F,'max_scatter'),('low_raw',L,'max_low_scatter')]:
   z=cols(r[key],m,p);delta=dt*div(flux);delta[:,1]+=dt*np.asarray(r['heat'],LD);err=float(np.max(abs(z-a-delta)/np.maximum(1,np.maximum(abs(a),abs(z)))));stats[st]=max(stats[st],err)
  stats['max_phase_conserved']=max(stats['max_phase_conserved'],float(np.max(abs(raw[:,:6]-new[:,:6]))),float(np.max(abs(r['low_raw'][:,:6]-r['low_final'][:,:6]))))
  stats['local_repairs']+=int(r['correction_stats']['entropy_shrink_rounds']>0 and np.any(theta==1) and np.any(theta<1));stats['all_zero']+=int(np.all(theta==0))
  if gas and (not active or r['correction_stats']['entropy_gain'] is not None):
   ds=gain(old,raw);lo=gain(old,r['low_final']);stats['min_delta']=ds if stats['min_delta'] is None else min(stats['min_delta'],ds);stats['min_anchor']=lo if stats['min_anchor'] is None else min(stats['min_anchor'],lo);stats['negative_beyond_tol']+=int(ds<-2e-12)
   if guard:stats['max_report_diff']=max(stats['max_report_diff'],abs(ds-r['correction_stats']['entropy_gain']))
  if active and (stats['steps']<=3 or stats['steps']%20==0):
   for vv in (new,r['low_final']):
    T,V,I,L=ora.phase_from_q(vv,p);tt=sp.quantities(vv,p)[2];cc=cols(vv,m,p);act=cc[:,[3,6,7]];expected=np.column_stack((V,I,L));stats['max_T_oracle']=max(stats['max_T_oracle'],float(np.max(abs(T-tt))));stats['max_species_oracle']=max(stats['max_species_oracle'],float(np.max(abs(act-expected)/np.maximum(1,vv[:,5,None]))))
 out,info=sp.run(q,m,p,sec,active=active,entropy_guard=guard,high=hi,dtmax=cap,on_flux=cb,audit_phase=active)
 if gas:stats['total_independent_delta']=gain(q,out)
 return out,stats,info

def directional():
 m=sp.Mesh(2);q=gas_counter(m,p);r=sp.Reconstruction(m);delta,K,_=r.correction(q,p,False);dt=30.;a=np.ones(len(m.l));score=sp.entropy_edge_score(q,m,p,r,delta,K,a,dt)
 c=np.sqrt(1-np.asarray(m.xyz[:,2],LD)**2);e=np.asarray(np.cross([0.,0.,1.],m.xyz),LD)/c[:,None];n=np.cross(np.asarray(m.xyz,LD),e);Cc=cols(q,m,p);q=np.asarray(q,LD)
 k=np.sum(q[:,1:4]*n,axis=1);z=np.column_stack((Cc[:,0],Cc[:,1],Cc[:,2],Cc[:,3],Cc[:,4],k));df=np.column_stack((delta[:,:5],K)).astype(LD);AA=np.asarray(m.area,LD)
 def reconstruct(zz,ids):
  s,E,w,v,J,k=zz.T;me=J/(LD(m.radius)*c[ids])-LD(p.rotation)*m.radius*c[ids]*s;mom=me[:,None]*e[ids]+k[:,None]*n[ids];return np.column_stack((s,mom,E,w,v,np.zeros_like(w)))
 # Central finite variation of independent long-double S_A in individual face directions.
 ids=np.argsort(abs(score))[-64:];errs=[];signs=[]
 for edge in ids:
  cells=np.array([m.l[edge],m.r[edge]]);b=z[cells];d=np.array([-1.,1.],LD)[:,None]*LD(dt)*df[edge]/AA[cells,None];tau=LD(.001)
  q1=reconstruct(b+tau*d,cells);q0=reconstruct(b-tau*d,cells)
  exact=np.sum(AA[cells]*(gas_entropy(q1,p)-gas_entropy(q0,p)))/(2*tau)
  errs.append(float(abs(exact-LD(score[edge]))/max(1.,abs(exact))));signs.append(bool(exact*score[edge]>0))
 return dict(edges=len(ids),max_relative=max(errs),sign_matches=sum(signs))

def synthetic():
 # Injection only replaces the high candidate, actual guard/low transport untouched.
 m=sp.Mesh(1);x,y,z=m.xyz.T;original=sp.Reconstruction;rows=[]
 for ampT in (10.,.0001):
  T=210.+ampT*x;s=170.*210./T;q=sp.state(s,T,0.,0.,0.,m,p)
  class Inject(original):
   def correction(self,q,p,active=True):
    d,K,info=super().correction(q,p,active);d[:]=0;K[:]=0
    ts=sp.quantities(q,p)[2];d[:,1]=1e8*self.m.length*np.sign(ts[self.m.r]-ts[self.m.l]);return d,K,info
  sp.Reconstruction=Inject
  try:
   rr,sf,if_=audit(q,m,p,1.,False,True,1.,True)
  finally:sp.Reconstruction=original
  low,_,_=audit(q,m,p,1.,False,True,1.,False)
  row=dict(case='synthetic-antientropic-energy-edge-injection',ampT=ampT,ind=sf,ledger=if_,bitwise_low=bool(np.array_equal(rr,low)));rows.append(row)
  assert sf['min_delta']>=-2e-12
  if ampT==.0001:assert if_['entropy_fallback_steps']==1 and row['bitwise_low'] and sf['all_zero']==1
  print('injected',ampT,sf['min_delta'],if_['entropy_fallback_steps'],row['bitwise_low'],flush=True)
 return rows

def main():
 rows=[];m=sp.Mesh(3);q=gas_counter(m,p)
 for hi,guard,cap in [(True,True,30.),(True,True,np.inf),(True,False,30.),(False,True,30.)]:
  _,s,i=audit(q,m,p,3600.,False,guard,cap,hi);rows.append(dict(case='counter',high=hi,guard=guard,cap=cap if np.isfinite(cap) else None,ind=s,ledger=i));print(rows[-1]['case'],hi,guard,cap,s['total_independent_delta'],s['min_delta'],flush=True)
 # Actual active all-vapour guard: verify old→raw, not projected phase entropy.
 _,s0,i0=audit(q,m,p,3600.,True,True,30.,True);rows.append(dict(case='active-all-vapour-counter',ind=s0,ledger=i0));print('active-counter',s0['total_independent_delta'],s0['min_delta'],i0['entropy_checked_steps'],flush=True)
 # Actual warm-cold mixed run, including patch of zero water; phase independent oracle.
 m=sp.Mesh(1);x,y,z=m.xyz.T;s=2000*(1+.005*x);T=np.where(x<0,265.,285.)+.1*y;w=s*.12;w[y<-.5]=0;v=np.empty_like(s);l=np.zeros_like(s)
 for kind,idx in [('ice',T<=th.TM),('liquid',T>th.TM)]:
  v[idx]=th.sat_v(T[idx],s[idx],w[idx],p,kind)
  if kind=='liquid':l[idx]=w[idx]-v[idx]
 u=12*np.cross([0.,0.,1.],m.xyz);q=sp.state(s,T,w,v,l,m,p,u);r,stats,info=audit(q,m,p,600.,True,gas=False);gauge=[]
 for href in [-7e6,7e6,1e8,-1e8]:
  pg=replace(p,href=href);qg=q.copy();qg[:,4]+=href*qg[:,5];rr,ii=sp.run(qg,m,pg,600.,active=True);rr[:,4]-=href*rr[:,5]
  gauge.append(dict(href=href,max_wind=float(np.max(np.linalg.norm(rr[:,1:4]/rr[:,0,None]-r[:,1:4]/r[:,0,None],axis=1))),max_water=float(np.max(abs(rr[:,5]-r[:,5]))),max_component_relative=float(np.max(abs(rr-r)/np.maximum(1,abs(r)))),steps=[info['steps'],ii['steps']]))
 rows.append(dict(case='mixed-active-zero-water',ind=stats,ledger=info,gauge=gauge));print('mixed',stats,flush=True)
 rows.extend(synthetic())
 assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
 direction=directional();print('direction',direction,flush=True)
 (P/'q60-review.json').write_text(json.dumps(dict(core_sha=sha,records=rows,directional=direction),indent=2,allow_nan=False))
if __name__=='__main__':main()
