"""Local finite inherited particle cohorts, size-dependent fall and narrow-band optical diagnostic."""
from pathlib import Path
import sys,importlib.util,math,json,hashlib
import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn as jn,spherical_yn as yn
P=Path(__file__).resolve().parent;D=P.parent
def load(name,f):
 s=importlib.util.spec_from_file_location(name,f);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
micro=load('q143_micro',D/'Q-137/model.py');q114=load('q143_q114',D/'Q-114/model.py');opt=load('q143_q125',D/'Q-125/model.py');obs=load('q143_obs',D/'Q-131/observations.py');p=micro.p;g=p.g;RHO=micro.RHO;r0=.8e-6
O=np.load(D/'Q-131/measurements.npz');J=O['opticalBrackets'];TN=J[:,0];lo=J[:,1:6];hi=J[:,6:];ri=lo+(843-lo[:,0,None])/(hi[:,0,None]-lo[:,0,None])*(hi-lo)
# scalar direct Mie coefficients including asymmetry; verified separately against Q131 extinction/absorption.
def mie(T,r):
 if not 140<=T<=210 or not 1e-6<=r<=4e-6:raise ValueError('Q131 optical diagnostic T140–210K, r1–4um only')
 n,k=[np.interp(T,TN,ri[:,j]) for j in (1,3)];x=2*math.pi*r*1e6/obs.LAM;m=complex(n,k);v=np.arange(1,math.ceil(x+4*x**(1/3)+2)+1)
 def f(z):return z*jn(v,z),jn(v,z)+z*jn(v,z,True)
 a0,a1=f(x);b0,b1=f(m*x);c=x*(jn(v,x)+1j*yn(v,x));cd=jn(v,x)+1j*yn(v,x)+x*(jn(v,x,True)+1j*yn(v,x,True));a=(m*b0*a1-a0*b1)/(m*b0*cd-c*b1);b=(b0*a1-m*a0*b1)/(b0*cd-m*c*b1)
 E=2*np.sum((2*v+1)*(a+b).real)/x**2;S=2*np.sum((2*v+1)*(abs(a)**2+abs(b)**2))/x**2;A=E-S
 G=4/(x*x*S)*(np.sum(v[:-1]*(v[:-1]+2)/(v[:-1]+1)*(a[:-1]*a[1:].conj()+b[:-1]*b[1:].conj()).real)+np.sum((2*v+1)/(v*(v+1))*(a*b.conj()).real))
 if not (E>0 and 0<=S<=E and 0<=G<1):raise ValueError('passive Q125 supported scattering only')
 return E,A,S,G

def geometry(q):
 s=q[:,0];d=s-q[:,5];v=q[:,6];I=q[:,5]-v-q[:,7];u=q[:,1:4]/s[:,None];H=q[:,4]-.5*s*np.sum(u*u,axis=1);Pb=g*s.sum();Pi=g*s[1];PP=np.array([Pb,Pi]);T=np.array([micro.temp(H[j],d[j],q[j,5],max(0.,I[j])) for j in range(2)])
 if min(I)<-1e-12 or max(q[:,7])>1e-12 or max(q[:,5]/d)>.02:raise ValueError('ice trace only')
 A=(p.R*d+p.Rv*v)*T;scale=A/(g*s);h=scale[0]*math.log(Pb/Pi);fac=PP/(g*scale*s)
 return dict(s=s,d=d,v=v,I=np.maximum(I,0),u=u,H=H,P=PP,T=T,scale=scale,h=h,fac=fac)
def classify(T,r,N,I):
 if I<=0:return [0.,0.,0.,0.,1.,0.,0.,0.] # clear exact: no optical particle material
 if N<=0:return [-1.]*8
 if not 140<=T<=210 or not 1e-6<=r<=4e-6:return [-1.]*8
 E,A,S,G=mie(T,r);tau=N*math.pi*r*r*E;tt,ww,gg=map(float,opt.delta(tau,S/E,G));R,Tr,Em=map(float,opt.rt(tt,ww,gg,opt.MU_LW))
 return [tau,A/E,S/E,G,Tr,R,Em,(r0/r)**3]
def book(q,s,z,xyz,rad):
 m=geometry(q);u=m['u'];J=rad*np.cross(xyz,q[:,1:4])[:,2].sum()+q114.OMEGA*rad**2*np.sum(xyz[:2]**2)*(q[:,0].sum()+s[0])+s[3]
 return np.array([m['d'].sum(),q[:,5].sum()+s[0],q[:,4].sum()+s[1]+s[2]+g*z*(q[:,0].sum()+s[0]),J])
def radii(m,N):
 if np.any((m['I']>1e-12)&(N<=0)):raise ValueError('missing inherited nucleus number')
 return np.array([micro.radius(m['I'][j],N[j],r0) if N[j]>0 else 0. for j in range(2)])
def phase(q,N,U,dt,alpha):
 """Existing cohort only; no extra activation. Recompute H and base P from current column."""
 m=geometry(q);out=q.copy();N=N.copy();U=U.copy();dI=np.zeros(2)
 for j in range(2):
  if N[j]<=0:continue
  d,w,H,I,Pa=m['d'][j],q[j,5],m['H'][j],m['I'][j],m['P'][j]
  def rate(x):return micro.flux(micro.temp(H,d,w,x),Pa,d,w,x,N[j],r0,alpha)
  f=rate(I);F=lambda x:x-I-dt*rate(x)
  if f>0 and I<w:
   eq,_=micro.q108.project_layer(q[j:j+1],np.array([Pa/g]));b=max(I,w-eq[0,6]);x=brentq(F,I,b,xtol=1e-16) if b-I>1e-16 else I
  elif f<0 and I>0:x=0. if F(0)>=0 else brentq(F,0,I,xtol=1e-16)
  else:x=I
  if x<=1e-16 and f<0:x=0.;U[j]+=N[j];N[j]=0.
  out[j,6]=w-x;dI[j]=x-I
 return out,N,U,dI

def packet(f,m,j):
 h=f*(float(micro.hi(m['T'][j]))+.5*np.dot(m['u'][j],m['u'][j]));v=np.zeros(8);v[0]=v[5]=f;v[1:4]=f*m['u'][j];v[4]=h;return v

def settle(q,s,N,U,Ng,xyz,rad,dt,enabled=True):
 q=q.copy();s=s.copy();N=N.copy();m=geometry(q);r=radii(m,N);Nold=N.copy();led=np.zeros((2,6))
 # Simultaneous layer outflow from old populations (one crossing per substep).
 for j in [1,0]:
  I=m['I'][j]
  if I<=0 or N[j]<=0 or not enabled:continue
  # Hard reject before any mutation; callers keep accepted prefix if any layer outside Q107.
  drag=q114.q107.drag(float(m['T'][j]),float(m['P'][j]),float(r[j]));rate=m['fac'][j]*drag['v'];frac=-math.expm1(-rate*dt);f=I*frac;nc=Nold[j]*frac;v=packet(f,m,j);q[j]-=v;N[j]-=nc
  if j==1:q[0]+=v;N[0]+=nc
  else:s[0]+=f;s[1]+=v[4];s[3]+=rad*np.cross(xyz,v[1:4])[2];Ng+=nc
  led[j]=[f,nc,drag['v'],rate,drag['Re'],r[j]]
 return q,s,N,U,Ng,led

def exchange(q,s,xyz,rad,dt,k):
 q=q.copy();s=s.copy();m=geometry(q);Ts=float(q114.ground.surface_decode(s[None],p,q114.CS,q114.CD)[0][0]);V=m['v'][0];d=m['d'][0];T=m['T'][0];Pa=m['P'][0];ps=float(q114.ground.psat(Ts));pv=micro.pv(Pa,d,V)
 if ps>=Pa and s[0]>0:raise ValueError('ground boiling guard')
 x=np.clip(dt*k*(pv-ps),-s[0],V);pos=max(x,0.);mom=pos*m['u'][0];eh=x*micro.hv(T if x>=0 else Ts)+.5*pos*np.dot(m['u'][0],m['u'][0]);q[0,0]-=x;q[0,5]-=x;q[0,6]-=x;q[0,1:4]-=mom;q[0,4]-=eh;s[0]+=x;s[1]+=eh;s[3]+=rad*np.cross(xyz,mom)[2]
 n=geometry(q);Tg=float(q114.ground.surface_decode(s[None],p,q114.CS,q114.CD)[0][0]);after=micro.pv(n['P'][0],n['d'][0],n['v'][0])-float(q114.ground.psat(Tg))
 if x!=0 and (pv-ps)*after<0 and abs(after)>1e-8:raise ValueError('ground exchange overshoot')
 return q,s,np.array([x,eh])

def local(q,s,N,U,z,xyz,rad,alpha,seconds,dt,*,fall=True,k=3e-7):
 q=q.copy();s=s.copy();N=N.copy();U=U.copy();Ng=0.;B0=book(q,s,z,xyz,rad);t=0.;hist=[];Qs=[];Ss=[];Ns=[];Us=[];ops=[];flow=[];res=[];reason=None;initial=sum(N)+sum(U)
 def snap():
  m=geometry(q);r=radii(m,N);O=[classify(m['T'][j],r[j],N[j],m['I'][j]) for j in range(2)];hist.append([t,*m['T'],*m['P'],*r,*m['I'],*N,*U,Ng]);Qs.append(q.copy());Ss.append(s.copy());Ns.append(N.copy());Us.append(U.copy());ops.append(O);res.append([*(book(q,s,z,xyz,rad)-B0),sum(N)+sum(U)+Ng-initial])
 snap()
 while t<seconds-1e-10:
  ds=min(dt,seconds-t);m=geometry(q);r=radii(m,N)
  # Strict fail-closed domain for positive-ice drag, regardless of optional fall control.
  try:
   for j in range(2):
    if N[j]>0 and m['I'][j]>0:q114.q107.drag(float(m['T'][j]),float(m['P'][j]),float(r[j]))
   # Work on copies. First existing-phase kinetics, then matched finite fall/ground, then existing kinetic response.
   a,n,u,di=phase(q,N,U,ds/2,alpha);a,b,n,u,ng,F=settle(a,s,n,u,Ng,xyz,rad,ds,fall);a,b,ex=exchange(a,b,xyz,rad,ds,k);a,n,u,dj=phase(a,n,u,ds/2,alpha)
   mm=geometry(a);rr=radii(mm,n)
   for j in range(2):
    if n[j]>0 and mm['I'][j]>0:q114.q107.drag(float(mm['T'][j]),float(mm['P'][j]),float(rr[j]))
  except (ValueError,ArithmeticError) as e:reason=str(e);break
  q,s,N,U,Ng=a,b,n,u,ng;t+=ds;flow.append([ds,*di,*dj,*F.ravel(),*ex]);snap()
 return dict(q=np.array(Qs),s=np.array(Ss),N=np.array(Ns),U=np.array(Us),hist=np.array(hist),optics=np.array(ops),flow=np.array(flow).reshape(-1,19),res=np.array(res)),reason
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def main():
 Z=np.load(D/'Q-137/states.npz');R=json.load(open(D/'Q-137/results.json'));opn=Z['openings'];names=Z['names'];mesh,zs,*_=q114.q101.inputs();records=[];arrs={};diagn=[]
 # Scan all Q137 rows without extrapolating optical or fall laws. Keep exact archive-based source refs.
 for c in R['cases']:
  a=Z[c['key']];idx=c['index'];pa=opn[idx,3]
  for i,row in enumerate(a):
   t,H,T,I,V,N,U,sp,r,S,*_=row
   if I<=0:continue
   optical=classify(T,r,N,I);drag=-1.;status='supported'
   try:drag=q114.q107.drag(T,pa,r)['v']
   except ValueError as e:status=str(e)
   diagn.append([R['cases'].index(c),i,t,T,I,N,r,pa,drag,*optical])
 # Q132 actual birth has no number state, so explicitly withhold drag/opacity; only required count interval.
 natural=[]
 for name in ['held-stage1','pericold-stage1','held-stage6','pericold-stage6']:
  f=D/'Q-132'/f'{name}.npz';a=np.load(f);q=a['post_q'];I=q[:,:,5]-q[:,:,6]-q[:,:,7];Pbase=g*np.column_stack((q[:,:,0].sum(axis=1),q[:,1,0]));T=a['post_T']
  for j,l in zip(*np.where(I>1e-12)):
   req=lambda r:I[j,l]/(4*math.pi/3*RHO*(r**3-r0**3))
   natural.append([['held-stage1','pericold-stage1','held-stage6','pericold-stage6'].index(name),j,l,I[j,l],T[j,l],Pbase[j,l],req(4e-6),req(1e-6),req(35e-6)])
 arrs['diagnosis']=np.array(diagn);arrs['natural']=np.array(natural)
 # Actual precisely archived microphysical rows, select supported early, intermediate and rejected large endpoints.
 choices=[('q126_sol_cooled_n1_slow',30,1200,20),('q126_sol_cooled_n1_slow',49,1200,20),('q126_seed_vap_cooled_n1_slow',58,3600,20),('q126_seed_vap_cooled_n1_slow',127,3600,20),('q126_seed_vap_cooled_n1_slow',-1,3600,20),('q126_seed_vap_cooled_n1',-1,3600,20),('q126_sol_cooled_n1',-1,3600,20),('q126_seed_ice_actual_seed_n1',-1,3600,20)]
 for k,(key,i,sec,dt) in enumerate(choices):
  c=next(x for x in R['cases'] if x['key']==key);row=Z[key][i];source=opn[c['index']];f,j,l=map(int,source[:3]);a=np.load(D/str(names[f]));q=a['post_q'][j].copy();s=a['post_s'][j].copy();base=q[l].copy();q[l,4]=row[1]+.5*np.dot(base[1:4],base[1:4])/base[0];q[l,6]=row[4];N=np.zeros(2);U=N.copy();N[l]=row[5];U[l]=row[6]
  assert abs(q[l,5]-row[3]-row[4])<1e-12 and np.all(q[:,5]>=q[:,6]);assert np.count_nonzero(q[:,5]-q[:,6])==1
  for label,fall,h in [('dynamic',True,dt),('nofall',False,dt),('halfdt',True,dt/2)] if k in (0,2,4,5) else [('dynamic',True,dt)]:
   name=f'case{k}_{label}';ar,reason=local(q,s,N,U,zs[j],mesh.xyz[j],mesh.radius,c['kwargs']['alpha'],sec,h,fall=fall);hist=ar['hist'];F=ar['flow'];O=ar['optics'];rr=ar['res'];records.append(dict(name=name,key=key,sourceRow=i,sourcePath=str(names[f]),cell=j,layer=l,seconds=sec,dt=h,alpha=c['kwargs']['alpha'],fall=fall,accepted=float(hist[-1,0]),reason=reason,initialRadius=hist[0,5:7].tolist(),finalRadius=hist[-1,5:7].tolist(),initialT=hist[0,1:3].tolist(),finalT=hist[-1,1:3].tolist(),initialIce=hist[0,7:9].tolist(),finalIce=hist[-1,7:9].tolist(),fallIce=float(F[:,11].sum()),groundIce=float(F[:,5].sum()),groundN=float(hist[-1,-1]),surfaceVaporNet=float(F[:,-2].sum()),opticalPositive=int(np.count_nonzero(O[:,:,0]>0)),opticalRejected=int(np.count_nonzero(O[:,:,0]<0)),maxResidual=np.max(abs(rr),axis=0).tolist()))
   for field,v in ar.items():arrs[name+'_'+field]=v
   print(name,records[-1],flush=True)
 np.savez_compressed(P/'states.npz',**arrs)
 out=dict(scope='conditional local finite inherited Q137 particles; Q132 unknown N no prediction',sourceSHA={str(f.relative_to(D)):sha(f) for f in [D/'Q-137/states.npz',D/'Q-137/results.json',D/'Q-131/measurements.npz',D/'Q-125/model.py',D/'Q-107/model.py',P/'model.py',*[D/'Q-132'/f'{name}.npz' for name in ['held-stage1','pericold-stage1','held-stage6','pericold-stage6']]]},diagnosticColumns=['case','row','time','T','I','N','r','P','vFall','tau843','omegaAbs','omegaSca','g','Tr','R','Em','coreVolFraction'],historyColumns=['time','Tl','Tu','Pl','Pu','rl','ru','Il','Iu','Nl','Nu','Ul','Uu','Ng'],naturalColumns=['source','cell','layer','I','T','P','Nreq4um','Nreq1um','Nreq35um'],flowColumns=['dt','dIcePhase1lower','dIcePhase1upper','dIcePhase2lower','dIcePhase2upper','settleIce','settleN','settleV','settleRate','settleRe','settleR','fallIce','fallN','fallV','fallRate','fallRe','fallR','groundVaporNet','groundVaporH'],cases=records)
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
