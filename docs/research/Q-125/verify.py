"""Independent direct-source Green function quadrature, slab and archived energy checks."""
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator
import model as m
P=Path(__file__).parent;D=P.parent;N=0;worst={}
def check(a,msg):
 global N;N+=1
 if not a:raise AssertionError(msg)
def err(a,b,label,tol):
 d=float(np.max(abs(np.asarray(a)-np.asarray(b))));worst[label]=max(d,worst.get(label,0.));check(d<tol,label+': '+str(d));return d
def scalar_delta(t,w,g):
 # Primary similarity invariants: same absorption, same transport optical depth.
 return t*(1-w*g*g),w*(1-g*g)/(1-w*g*g),g/(1+g)
def scalar_rt(t,w,g,f):
 # independent expression via semi-infinite reflectance and attenuation
 A=(2-w*(1+g))*f/2;B=w*(1-g)*f/2;k=math.sqrt(max(0,(A+B)*(A-B)))
 if t==0:return 0.,1.
 if k<1e-15:return B*t/(1+A*t),1/(1+A*t)
 r=B/(A+k);v=math.exp(-k*t);den=1-r*r*v*v
 return r*(1-v*v)/den,(1-r*r)*v/den
def oracle_slab(t0,w0,g0,mu):
 t,w,g=scalar_delta(t0,w0,g0)
 r,tr=scalar_rt(t,w,g,math.sqrt(3));bup=(1-math.sqrt(3)*g*mu)/2;bdn=1-bup
 # Interior direct first-scatter. Inject unit directional packets at each
 # x and add all reflected paths between two exact diffuse subslabs.
 def src(l,up):
  x=mu*l;ru,tu=scalar_rt(x,w,g,math.sqrt(3));rl,tl=scalar_rt(max(0,t-x),w,g,math.sqrt(3));den=1-ru*rl
  Dm=(bdn+ru*bup)/den;Um=(bup+rl*bdn)/den
  return w*math.exp(-l)*(tu*Um if up else tl*Dm)
 lim=min(80.,t/mu);su,sd=[quad(lambda x:src(x,u),0,lim,epsabs=2e-13,epsrel=2e-12,limit=250)[0] if lim else 0 for u in (True,False)]
 return np.array([r,tr,su,sd,math.exp(-t/mu)])
def network(R,T,su,sd,groundE,alb):
 # Standalone simultaneous equations in the original 6 interface unknowns,
 # not the eliminating solver. Explicit D2=0 and emitting/reflected ground.
 M=np.zeros((6,6));b=np.zeros(6);M[0,2]=1;M[1,0]=1;M[1,1]=-T[0];M[1,3]=-R[0];b[1]=sd[0];M[2,1]=1;M[2,2]=-T[1];M[2,4]=-R[1];b[2]=sd[1];M[3,3]=1;M[3,0]=-alb;b[3]=groundE;M[4,4]=1;M[4,3]=-T[0];M[4,1]=-R[0];b[4]=su[0];M[5,5]=1;M[5,4]=-T[1];M[5,2]=-R[1];b[5]=su[1];x=np.linalg.solve(M,b);return x[3:],x[:3]
def gas_ice(q,T,I):
 Q=m.Q;g=Q.p.g;D0=q[:,0]-q[:,5];V=q[:,6];Px=g*q[:,0].sum();Pi=g*q[1,0];mid=np.array([(Px+Pi)/2,Pi/2])/100.;x=Q.XC*Q.p.R*D0/(Q.p.R*D0+Q.p.Rv*V);pr=mid*(.75+.25*x)/(.95+.05*.75)
 k=10**RegularGridInterpolator((m.q119.q89.TT,np.log(m.q119.q89.PP)),m.q119.q89.K)(np.column_stack((T,np.log(pr))));gt=np.column_stack(((Q.XC*D0*6.02214076e23/Q.MM/10000)[:,None]*k,np.zeros((2,len(m.q119.OUT)+1))))
 def opt(b):
  a,b0=b['lo'],b['hi'];cuts=sorted({a,b0,*(v for v in (100.,500.,10000/11.6,2000.) if a<v<b0)});v=np.zeros(3)
  for lo,hi in zip(cuts[:-1],cuts[1:]):
   lam=10000/(.5*(lo+hi)) if lo+hi>0 else math.inf
   for l,h,e,w,ga in ((5.,11.6,1.313,.484,.809),(11.6,20.,1.691,.516,.619),(20.,100.,.372,.437,.337)):
    if l<=lam<h:v+=(hi-lo)*np.array([e,e*w,e*w*ga])
  return v/(b0-a)
 v=np.array([np.zeros(3) if j==-1 else opt(m.q119.q89.bands[j]) for j in m.q119.GROUP]);ce=3/(4*917*4e-6)*I[:,None]*v[:,0];cs=3/(4*917*4e-6)*I[:,None]*v[:,1];ga=np.divide(v[:,2],v[:,1],out=np.zeros(len(v)),where=v[:,1]>0)
 return gt,ce,cs,ga
def book(q,s,z):
 LD=np.longdouble;d=np.sum(q[:,0]-q[:,5],dtype=LD);w=np.sum(q[:,5],dtype=LD)+s[0,0];E=np.sum(q[:,4],dtype=LD)+s[0,1]+s[0,2]+LD('3.71')*LD(z)*(d+w)
 return np.array([d,w,E],dtype=LD)
def main():
 results=json.loads((P/'results.json').read_text())
 for p,h in results['sourceSha'].items():check(hashlib.sha256((D/p).read_bytes()).hexdigest()==h,'source hash '+p)
 check(hashlib.sha256((P/'model.py').read_bytes()).hexdigest()==results['modelSha'],'model hash')
 # Positive passivity, two independent diffuse representations, direct source
 # Green quadrature. Test thin, highly opaque, conservative and low angle.
 rng=np.random.default_rng(125)
 optical=[]
 for t in (0.,1e-10,.15,1.,20.,55.,2223.,1e5):
  for w,g,mu in ((.98,.8,.41),(0.,.8,.12),(1.,.8,.73),(.72,.1,.019),(.999,.96,.93)):
   a=m.sw_slab(t,w,g,mu);b=oracle_slab(t,w,g,mu);err(a,b,'slab Green quadrature',5e-10)
   check(np.min(a)>-1e-10 and a[2]+a[3]+a[4]<=1+1e-10 and a[0]+a[1]<=1+1e-10,'passive inputs')
   tp,wp,gp=m.delta(t,w,g);err(tp*(1-wp),t*(1-w),'delta absorption',1e-9);err(tp*(1-wp*gp),t*(1-w*g),'delta transport',1e-9)
   if w==0:err(a,[0.,math.exp(-math.sqrt(3)*t),0.,0.,math.exp(-t/mu)],'pure absorption',1e-10)
   if w==1:err([a[0]+a[1],sum(a[2:])],[1.,1.],'pure conservative slab',1e-10)
   optical.append(dict(tau=t,omega=w,g=g,mu=mu,coeff=a.tolist()))
 for i in range(90):
  t=float(10**rng.uniform(-7,4));w=float(rng.uniform(0,1));g=float(rng.uniform(0,.96));mu=float(rng.uniform(.02,1));a=m.sw_slab(t,w,g,mu);b=oracle_slab(t,w,g,mu);err(a,b,'random Green quadrature',5e-10)
  # splitting a homogeneous slab in two identical parts cannot change external boundaries
  alb=float(rng.uniform(0,1));g1,h1,r1,_=m.sw(320,mu,alb,[0.,t],True,w,g);g2,h2,r2,_=m.sw(320,mu,alb,[t/2,t/2],True,w,g)
  err([g1,h1.sum(),r1],[g2,h2.sum(),r2],'adding split invariance',5e-8)
 # Formal thermodynamic isothermal balance with radiation equal to Planck in
 # both incoming hemispheres: no net heating of a finite LTE absorbing slab.
 for t in (0.,.03,20.,2223.):
  for w in (0.,.5,.999,1.):
   R,T,E=m.rt(np.array([t,t*.37]),w,.8,1/1.66);B=243.;U,Dn=m.stack(R,T,E*B,E*B,B,0.,sky=B);err(U,B,'isothermal LTE up',1e-9);err(Dn,B,'isothermal LTE down',1e-9)
 for row in results['rows']:
  with np.load(D/row['path']) as f:q=f[row['key']][row['index']]
  I=np.maximum(0.,q[:,5]-q[:,6]-q[:,7]);tau=3*2.5*I/(4*917*4e-6);err(tau,row['tau'],'all archive ice/tau',1e-10)
  if row['S']>0:
   a=np.array([oracle_slab(t,.98,.8,row['mu']) for t in tau]);R,T,su,sd,d=a.T;J=np.array([row['S']*d[0]*d[1],row['S']*d[1],row['S']]);U,Dn=network(R,T,su*J[1:],sd*J[1:],row['alb']*J[0],row['alb']);H=U[:2]+Dn[1:]+J[1:]-U[1:]-Dn[:2]-J[:2];err(np.r_[(1-row['alb'])*(Dn[0]+J[0]),H,U[2]],row['SW'],'actual all archive SW',5e-8)
  else:err(row['SW'],0.,'no sun',1e-12)
 for case in results['cases']:
  p=P/case['archive']['name'];check(p.stat().st_size==case['archive']['size'] and hashlib.sha256(p.read_bytes()).hexdigest()==case['archive']['sha256'],'archive identity')
  with np.load(p) as f:
   q=f['q'];s=f['s'];z=case['z'];I=np.maximum(0.,q[:,5]-q[:,6]-q[:,7]);T=np.array(case['temperature']);gt,ce,cs,ga=gas_ice(q,T,I)
   src=D/case['path']
   with np.load(src) as source:
    i=case['index'];check(np.array_equal(q,source[case['key']] if i==-1 else source[case['key']][i]),'exact source q');check(np.array_equal(s,source[case['sk']] if i==-1 else source[case['sk']][i:i+1]),'exact source surface')
   for cfg,active,scatter in [('clear',False,True),('sw_only',False,True),('lw_abs',True,False),('both',True,True)]:
    pr=cfg+'_';et=gt+(ce if scatter else ce-cs)*active;st=cs*(active and scatter);w=np.divide(st,et,out=np.zeros_like(et),where=et>0);B=f[pr+'lwB'];U=[];Dn=[]
    err(gt,f[pr+'lwgt'],'independent Q89 opacity absolute',1e-6)
    for k in range(et.shape[1]):
     a=[scalar_rt(*scalar_delta(et[j,k],w[j,k],ga[k]),1.66) for j in range(2)];R,Tr=np.asarray(a).T;em=1-R-Tr;u,d=network(R,Tr,em*B[1:,k],em*B[1:,k],.96*B[0,k],.04);U.append(u);Dn.append(d)
    U=np.array(U).T;Dn=np.array(Dn).T;err(U,f[pr+'lwU'],'independent LW U',1e-9);err(Dn,f[pr+'lwD'],'independent LW D',1e-9)
    q1=f[pr+'q'];s1=f[pr+'s'];v=book(q1,s1,z)-book(q,s,z);v[2]-=30*(f[pr+'ASR']-f[pr+'OLR']);err(v[:2],0.,'independent finite mass',1e-8);err(v[2],0.,'independent finite energy',1e-3);check(np.array_equal(q1[:,1:4],q[:,1:4]),'no radiative momentum injection')
    check(np.array_equal(q1[:,0],q[:,0]) and np.array_equal(q1[:,5],q[:,5]),'no radiative water injection')
 # Real dry source parity on complete Q114 dry-heat archive; no cloud optical
 # switch may alter the zero-water Q95/Q114 actual entrypoint.
 with np.load(D/'Q-114/dry_heat-cumulative.npz') as f:
  q0=f['initial_q'];s0=f['initial_s'];z0=f['z'];mesh,*_=m.Q.inputs();rec=m.q119.forcing_at(173.,29.);S=m.Q.q83.sun(mesh,rec);la=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(la)>=50,np.where(la>0,.20,.30),.23)
  qr,sr,led,flow=m.q114.heat(q0,s0,z0,mesh,rec,m.q114.OMEGA,True)
  for j in (0,25,55,85,120,190,242,284,319):
   r,ss,F,_=m.heat(q0[j],s0[j:j+1],float(z0[j]),float(S[j]),float(S[j]/rec[3]),float(alb[j]),rec[0],sw_active=True,lw_active=True)
   err(r,qr[j],'Q114 actual dry phase parity',5e-6);err(ss[0],sr[j],'Q114 actual dry surface parity',5e-6)
   err(F['ASR']*rec[0],flow['ASR'][j],'Q114 actual dry SW parity',1e-8);err(F['OLR']*rec[0],flow['OLR'][j],'Q114 actual dry spectral LW parity',1e-8)
 # Independent heldout actual moving state from Q114 cold-surface case, not fitted.
 with np.load(D/'Q-114/cold_surface-cumulative.npz') as f:
  candidates=np.flatnonzero(np.sum(f['final_species'][:,:,2],axis=1)>0);j=int(candidates[0]);q=f['final_q'][j];s=f['final_s'][j:j+1];z=float(f['z'][j])
  r,ss,F,_=m.heat(q,s,z,200.,.48,.37,17.,sw_active=True,lw_active=True);dd=book(r,ss,z)-book(q,s,z);dd[2]-=17*(F['ASR']-F['OLR']);err(dd[:2],0.,'heldout finite mass',1e-8);err(dd[2],0.,'heldout finite energy',1e-3)
  heldout=dict(id=j,tau=F['tau'].tolist(),pressure=float(m.g*q[:,0].sum()),flux=m.scalar_dict(F),ledger=np.asarray(dd,float).tolist())
 out=dict(checks=N,worstAbsolute=worst,analyticCases=optical,heldout=heldout,sourceSha={q:hashlib.sha256((D/q).read_bytes()).hexdigest() for q in ('Q-114/dry_heat-cumulative.npz','Q-114/cold_surface-cumulative.npz')},verifySha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(N,worst,heldout['id'],flush=True)
if __name__=='__main__':main()
