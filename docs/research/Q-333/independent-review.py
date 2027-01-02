#!/usr/bin/env python3
"""Independent Q333 QA: analytic heat images and exact semidiscrete eigenmodes.
Run python -B independent-review.py (NumPy needed only for this QA).
No fit, no Mars integration and no new geometry.
"""
import sys,math,hashlib
from pathlib import Path
import numpy as np
Q=Path(__file__).resolve().parent
sys.path.insert(0,str(Q));import response as S
assert hashlib.sha256((Q/'PROTOCOL.md').read_bytes()).hexdigest()=='95b23381418d281bdc3c091ea27a6101179704bb4660246ed405923a99eb5e24'
print('response.py sha256',hashlib.sha256((Q/'response.py').read_bytes()).hexdigest())
p=S.Slab();C=p.capacity_j_k;L=p.thickness_m;A=p.area_m2;k=p.conductivity_w_m_k;E0=C*p.delta_k;D=p.diffusion_s
def close(x,y,a=1e-8,r=1e-10):assert math.isclose(x,y,abs_tol=a,rel_tol=r),(x,y)
def throws(f):
 try:f()
 except (ValueError,TypeError):return
 raise AssertionError('expected fail-closed')
def pair(T1,T2,C1,C2,G,t):
 Ceq=C1*C2/(C1+C2);q=Ceq*(T1-T2)*(-math.expm1(-G*t/Ceq));return T1-q/C1,T2+q/C2,q
for cfg in [(260,250,2000,2000,10,100),(250,260,700,4000,10,100),(270,200,3000,500,0,100),(270,250,2000,1000,10,0),(270,250,2000,1000,10,1e9)]:
 t1,t2,q=S.pair_exact(*cfg);x1,x2,v=pair(*cfg)
 close(t1,x1);close(t2,x2);close(q,v);close(t1*cfg[2]+t2*cfg[3],cfg[0]*cfg[2]+cfg[1]*cfg[3],a=1e-7)
a,b,q=S.pair_exact(260,250,2000,2000,10,100);x,y,Q=S.pair_exact(260,250,2000,2000,10,37);x,y,Q2=S.pair_exact(x,y,2000,2000,10,63);close(x,a);close(y,b);close(Q+Q2,q)
print('pair exact / BE',q,S.pair_be(260,250,2000,2000,10,100)[2])
def analytic_dir(Fo):
 es=[math.exp(-math.pi**2*n*n*Fo)/(n*n)for n in range(1,100)]
 left=Fo+1/3-2/math.pi**2*math.fsum(es)
 stored=.5-4/math.pi**2*math.fsum(es[::2])
 # independent image expansion for the small cold-face cumulative, no subtracting two O(1) terms
 if Fo<=.1:
  vals=[]
  for j in range(-10,10):
   u=abs(j+.5);v=u/math.sqrt(Fo)
   vals.append(2*math.sqrt(Fo/math.pi)*math.exp(-v*v)-2*u*math.erfc(v))
  right=math.fsum(vals)
 else:right=Fo-1/6-2/math.pi**2*math.fsum((-1)**n*x for n,x in enumerate(es,1))
 close(left-right,stored,a=2e-15)
 return left,right,stored
Fo=[.01,.03,.1,.25,.5,1,2]
for n,ref in [(40,False),(80,True)]:
 d=S.dirichlet_slab(p,n,Fo,refine=ref);errs=[]
 assert d['max_balance_residual_J']/E0<1e-9
 for row in d['rows']:
  fo=row['Fo'];l,r,u=analytic_dir(fo)
  err=abs(row['right_J']/E0-r);errs.append(err)
  if fo in (.1,.25,1):assert max(err,abs(row['stored_J']/E0-u))<=.01
  if ref:print('Dirichlet Fo',fo,'right_fraction analytic / computed',r,row['right_J']/E0,'storage exact',u,'steady=',fo)
 print('Dirichlet',n,'max right fraction err',max(errs),'closure J',d['max_balance_residual_J'])
# Independent semigroup of same spatial network: exact autonomous solution via symmetric generalized eigenmodes.
def eigen(n,h):
 caps=np.r_[C,np.full(n,C/n),C];length=L/n;gg=k*A/length
 gs=[1/(1/(h*A)+length/(2*k*A))]+[gg]*(n-1)+[1/(1/(h*A)+length/(2*k*A))]
 W=np.zeros((n+2,n+2))
 for j,g in enumerate(gs):
  W[j,j]+=g;W[j+1,j+1]+=g;W[j,j+1]-=g;W[j+1,j]-=g
 root=np.sqrt(caps);M=-W/root[:,None]/root[None,:]
 ev,V=np.linalg.eigh(M);assert ev[-1]<1e-12
 ev[-1]=0.
 start=np.r_[p.delta_k,np.zeros(n+1)]
 coeff=V.T@(root*start)
 def T(fo):return p.cold_k+(V@(np.exp(ev*fo*D)*coeff))/root
 # Evaluate max principle and entropy for finite isolated system independently.
 return caps,T
check=sorted(set(Fo+[.75,1.5,3,5,7.5,10,15,20,30,50]))
def triple(h,fo):
 G=A/(1/h+L/(2*k));s=G*fo*D/C;e1=math.exp(-s);e3=math.exp(-3*s)
 return tuple(p.cold_k+p.delta_k*z for z in (1/3+.5*e1+e3/6,1/3-e3/3,1/3-.5*e1+e3/6))
def two(h,fo):
 G=A/(2/h+L/k);return pair(p.hot_k,p.cold_k,C,C,G,fo*D)[1]
def threshold(fn,f):
 lo,hi=0.,100;target=p.cold_k+p.delta_k*f/3
 assert fn(hi)>=target
 for j in range(70):
  x=(lo+hi)/2
  if fn(x)<target:lo=x
  else:hi=x
 return (hi+lo)/2
for h in (1,100):
 caps,T=eigen(80,h)
 case=S.finite_slab(p,80,check,h,refine=True);coarse=S.finite_slab(p,40,check,h,refine=False)
 err_exact=[];err_coarse=[];err_three=[];err_two=[];last_entropy=None
 for row,cr in zip(case['rows'],coarse['rows']):
  f=row['Fo'];e=T(f);close(math.fsum(caps*(e-p.cold_k)),E0,a=.001)
  assert e.min()>=p.cold_k-1e-8 and e.max()<=p.hot_k+1e-8
  ent=math.fsum(caps*np.log(e/p.cold_k))
  if last_entropy is not None:assert ent>=last_entropy-1e-6
  last_entropy=ent
  err_exact.append(abs(e[-1]-row['receiver_K']));err_coarse.append(abs(cr['receiver_K']-row['receiver_K']))
  err_three.append(abs(e[-1]-triple(h,f)[-1]));err_two.append(abs(e[-1]-two(h,f)))
  close(row['cumulative_right_J'],C*(row['receiver_K']-p.cold_k),a=.001)
 print('finite h',h,'max own exact semi-discrete vs BE receiver K',max(err_exact),'coarse/fine',max(err_coarse),'true 3-lump exact network error',max(err_three),'2cap error',max(err_two))
 print('time thresholds Fo eigen exact / 3 lump / 2 cap',[tuple(threshold(fn,f) for fn in (lambda x:T(x)[-1],lambda x:triple(h,x)[-1],lambda x:two(h,x))) for f in (.1,.5)])
 for f in (.01,.1,1,5,50):
  row=case['rows'][check.index(f)];print('  Fo',f,'receiverK',row['receiver_K'],'exact',T(f)[-1],'triple',triple(h,f)[-1],'two',two(h,f),'facegradientK',row['path_face_range_K'])
 assert max(err_coarse)<.1 and max(err_exact)<.1
 print('closed residuals J',case['max_balance_residual_J'],case['max_step_endpoint_flux_residual_J'],'entropy decrement',case['max_step_entropy_decrease_J_K'])
for f in (
 lambda:S.pair_exact(260,250,0,1000,10,100),
 lambda:S.pair_be(260,250,2000,1000,-10,100),
 lambda:S.pair_exact(260,250,2000,1000,1,-1),
 lambda:S.Slab(thickness_m=0),lambda:S.Slab(cold_k=290,hot_k=250),
 lambda:S.finite_slab(p,20,[.1],0),
 lambda:S.dirichlet_slab(p,0,[.1]),
 lambda:S.dirichlet_slab(p,20,[.2,.1]),
 lambda:S.dirichlet_slab(p,20,[math.nan]),
):throws(f)
print('independent QA passed')
