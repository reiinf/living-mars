"""Independent scalar frozen EOS, flux/nuclei and kinetic root residual audit."""
from pathlib import Path
import numpy as np,json,hashlib,math
P=Path(__file__).resolve().parent;D=P.parent;R=json.loads((P/'results.json').read_text());count=0;worst=0
def ck(x):
 global count
 a=np.asarray(x);count+=a.size;assert np.all(a)
def close(a,b,tol=2e-12,scale=1):
 global worst
 a,b=np.asarray(a),np.asarray(b);r=np.abs(a-b)/np.maximum(scale,np.maximum(abs(a),abs(b)));worst=max(worst,float(r.max(initial=0)));ck(r<=tol)
# Obtain exact public upstream parameter reference, no calling model inverse.
from bridge import p,B,micro,initn,geom,checkn,Q
from scipy.optimize import brentq
G=B.G;Rv=p.Rv;cpv=p.cpv;ref=p.vapour_offset+p.href;rd=0.8e-6
def ice(q):return np.maximum(q[:,:,5]-q[:,:,6]-q[:,:,7],0)
def lat(T):return Rv*(5723.265+3.53068*T-.00728332*T*T)
def ht(T,cp,w,i):return cp*T+w*(ref+cpv*T)-i*lat(T)
def sat(T):return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
def inv(q,C,Rs,Cps):
 cp=C@Cps;R=C@Rs;H=q[:,:,4]-.5*np.sum(q[:,:,1:4]**2,axis=2)/q[:,:,0];I=ice(q);T=np.zeros_like(H)
 for j,k in np.ndindex(H.shape):
  w=q[j,k,5];i=I[j,k];cap=cp[j,k];target=H[j,k]
  T[j,k]=(target-ref*w)/(cap+cpv*w) if i==0 else brentq(lambda t:ht(t,cap,w,i)-target,p.Tmin,p.Tmax,xtol=1e-12)
  close(ht(T[j,k],cap,w,i),target,tol=1e-12)
 P=np.column_stack((q[:,:,0].sum(1),q[:,1,0]))*G
 PI=(R+Rv*q[:,:,6])*T;h=PI[:,0]/(G*q[:,0,0])*np.log(P[:,0]/P[:,1])
 return T,R,cp,H,P,h
for c in R['cases']:
 ck('failure' not in c);prev=None;toa=0;terrain=0;B0=None;N0=None
 for fr in c['files']:
  f=P/fr['name'];ck(hashlib.sha256(f.read_bytes()).hexdigest()==fr['sha256']);ck(f.stat().st_size==fr['bytes']<=800000);x=np.load(f);q0,C0,s0,N,Ng=[x[k].copy() for k in ('q0','C0','s0','N0','Ng0')];q,C,s=x['q'],x['C'],x['s'];Rs,Cps=x['Rs'],x['Cps'];A=x['area'];z=x['z'];dt=x['record'][0];qs=x['qs'];F=x['F'];FX=x['FX'];edges=x['edges'].astype(int);W=A.astype(np.longdouble)
  if prev is not None:
   for a,b in zip((q0,C0,s0,N,Ng),prev):ck(a==b)
  ck(q0==qs[0]);ck(q[:,:,:6]==x['frozen'][:,:,:6]);ck(q[:,:,7]==0);ck(C>=0);ck(x['N']>=0);ck(x['Ng']>=0)
  close(C.sum(-1),q[:,:,0]-q[:,:,5]);V=q0[:,:,6];I=ice(q0);frac=x['mix'][:,None]/q0[:,:,0]
  # Frozen operator identities: mixing phase constituent packet, falling
  # transfers ice only, radiation changes no phase, ground V net separate.
  for fld in (5,6,7):
   d=qs[0,:,0,fld]*frac[:,0]-qs[0,:,1,fld]*frac[:,1];expected=qs[0,:,:,fld].copy();expected[:,0]-=d;expected[:,1]+=d;close(qs[1,:,:,fld],expected,scale=1e-9)
  close(qs[2,:,:,6],qs[1,:,:,6]);close(qs[2,:,0,5]-qs[1,:,0,5],x['fall'],scale=1e-5);close(qs[1,:,1,5]-qs[2,:,1,5],x['fall'],scale=1e-5);ck(qs[2,:,:,5:]==qs[3,:,:,5:])
  close(ice(qs[3])[:,0]-ice(qs[4])[:,0],x['settle'],scale=1e-5);close(ice(qs[3])[:,1],ice(qs[4])[:,1]);close(qs[4,:,1,6],qs[3,:,1,6])
  # Every face transports separately represented dry species & V/I/L.
  for k in range(3):
   source=(qs[4,:,:,6] if k==0 else ice(qs[4]) if k==1 else qs[4,:,:,7]);after=(x['frozen'][:,:,6] if k==0 else ice(x['frozen']) if k==1 else x['frozen'][:,:,7]);net=np.zeros_like(source)
   for e,(l,r) in enumerate(edges):
    for j in range(2):
     donor=l if F[e,j]>=0 else r;expected=F[e,j]*source[donor,j]/qs[4,donor,j,0];close(FX[e,j,k+6],expected,scale=1e-3);net[l,j]-=FX[e,j,k+6];net[r,j]+=FX[e,j,k+6]
   close(after,source+dt*net/A[:,None],scale=1e-5)
  # Number ledger: eligible / ineligible / active; explicit transfer only.
  dp=N[:,0]*frac[:,0,None]-N[:,1]*frac[:,1,None];close(dp,x['mixN'],scale=1e8);N[:,0]-=dp;N[:,1]+=dp
  for a,key,lay in [(1,'fall',1),(3,'settle',0)]:
   I=ice(qs[a])[:,lay];ratio=np.divide(x[key],I,out=np.zeros_like(I),where=I>0);move=N[:,lay,2]*ratio;close(move,x[key+'N'],scale=1e8);N[:,lay,2]-=move
   if lay==1:N[:,0,2]+=move
   else:Ng+=move
  close(N,x['localN'],scale=1e8)
  net=np.zeros_like(N)
  for e,(l,r) in enumerate(edges):
   for j in range(2):
    donor=l if F[e,j]>=0 else r
    v=F[e,j]*N[donor,j]/qs[4,donor,j,0];close(v,x['numberFace'][e,j],scale=1e12);net[l,j]-=v;net[r,j]+=v
  N+=dt*net/A[:,None,None];close(Ng,x['Ng'],scale=1e8)
  T,Rr,cp,H,Pb,h=inv(x['frozen'],C,Rs,Cps);T1,_,_,_,_,h1=inv(q,C,Rs,Cps)
  close(Pb[:,1]*(h1-h),x['phaseWork'],scale=1,tol=1e-6);close(x['phasePhi'],0)
  events=x['events'];seen=set()
  for row in events:
   j,k=map(int,row[:2]);seen.add((j,k));t=T[j,k];w=q[j,k,5];i=ice(x['frozen'])[j,k];end=ice(q)[j,k];S=Pb[j,k]*Rv*(w-i)/(Rr[j,k]+Rv*(w-i))/sat(t);crit=1.1+(215-t)*.8/26 if 189<=t<=215 else -1
   close(row[2],t);close(row[3],S);close(row[4],crit);close(row[5],i,scale=1e-5);close(row[6],end,scale=1e-5)
   if N[j,k,2]==0:
    ck(crit>0 and S>=crit);close(row[7],N[j,k,0],scale=1e8);N[j,k,2]=N[j,k,0];N[j,k,0]=0
   active=row[7];r=(rd**3+end/(4*math.pi/3*917*active))**(1/3);close(row[8],r,scale=1e-5,tol=1e-9)
   tf=T1[j,k];v=w-end;eq=sat(tf)*math.exp(2*.109/(917*Rv*tf*r));diffus=1.654e-5*(tf/273.15)**1.5*101325/Pb[j,k]
   alpha=c['alpha'];rhs=active*(Pb[j,k]*Rv*v/(Rr[j,k]+Rv*v)-eq)/(math.sqrt(2*math.pi*Rv*tf)/(4*math.pi*r*r*alpha)+Rv*tf/(4*math.pi*r*diffus))
   if end>0:close(end-i,dt*rhs,tol=5e-8,scale=1e-5)
   elif end==0 and row[9]<0:N[j,k,0]+=active;N[j,k,2]=0
  # Some no-growth zero-ice particles may be deactivated; verify that no
  # eligible mass is created, and no active gain without event.
  close(N.sum(-1),x['N'].sum(-1),scale=1e8);close(N[:,:,1],x['N'][:,:,1],scale=1e8)
  for j,k in np.ndindex(T.shape):
   if (j,k) not in seen:close(q[j,k,6],x['frozen'][j,k,6]);ck(x['N'][j,k,2]<=N[j,k,2]+1e-8)
  close(W@(x['N'].sum((1,2))+x['Ng']),W@(x['N0'].sum((1,2))+x['Ng0']),tol=2e-15)
  # independent physical stock plus exact geometric energy: absolute
  # angular momentum computed using archived omega for all cases.
  om=(json.loads((D/'Q-133/results.json').read_text())['cases'][8]['omega'] if c['name']=='held' else B.OMEGA)
  from bridge import A as qq
  def books(Q,C,s):
   T,R,cp,H,Pb,h=inv(Q,C,Rs,Cps);mass=Q[:,:,0];E=Q[:,:,4].sum(1)+G*z*mass.sum(1)+s[:,1]+s[:,2]+G*z*s[:,0]
   # opposing interface terms cancel exactly in column energy
   m=B.q109.m;J=m.radius*np.cross(m.xyz[:,None,:],Q[:,:,1:4])[:,:,2].sum(1)+om*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(mass.sum(1)+s[:,0])+s[:,3]
   return W@np.column_stack((C.sum(1),Q[:,:,5].sum(1)+s[:,0],E,J)).astype(np.longdouble)
  bo=books(q0,C0,s0);bf=books(q,C,s);close(bo[:7],bf[:7],tol=2e-14)
  if prev is None and c['name']!='legacy':
   src=np.load(D/c['source']);ck(C0==src['initial_C'])
   if c['seedS']:
    qdry=np.zeros_like(q0);d=C0.sum(-1);u=src['initial_q'][:,:,1:4]/src['initial_q'][:,:,0,None];qdry[:,:,0]=d;qdry[:,:,1:4]=d[:,:,None]*u;qdry[:,:,4]=(C0@Cps)*src['initial_T']+.5*d*np.sum(u*u,axis=2)
    sdry=np.load(D/'Q-133/case-3.npz')['initial_s'];ck(sdry[:,0]==src['bank']);close(s0[:,0]+q0[:,:,5].sum(1),src['bank']);close(bo,books(qdry,C0,sdry),tol=2e-14)
   else:ck(q0==src['initial_q']);ck(s0==src['initial_s'])
  close(bf[-2]-bo[-2],W@(x['ASR']-x['OLR']),tol=1e-10,scale=1e18)
  close(bf[-1]-bo[-1],np.sum(dt*x['St'],dtype=np.longdouble),tol=1e-8,scale=1e23)
  prev=q,C,s,x['N'],x['Ng']
 if c['n']==0 or c['name']=='below':ck(ice(q)==0)
 if c['name']=='above':ck(ice(q).max()>0)
 if c['name']=='legacy':
  refa=np.load(D/'Q-138/peri0-step0.npz');close(q,refa['q'],tol=2e-10,scale=1);close(s,refa['s'],tol=2e-10,scale=1);ck(x['N']==refa['N'])
for rel,expected in json.loads((P/'sources.json').read_text()).items():ck(hashlib.sha256((D/rel).read_bytes()).hexdigest()==expected)
# Explicit counterfactual: using actual stable Q49 on frozen below-crit state
# would create ice without a kinetic threshold. The live frozen stage did not.
x=np.load(P/'below-0.npz');q=x['frozen'];C=x['C'];z=x['z'];Rs=x['Rs'];cp=x['Cps'];eq,_=B.geometry(q,C,z,Rs,cp);eqice=float(np.max(ice(eq)));ck(eqice>0);ck(ice(x['q']).max()==0)
neg=[]
def reject(f,phrase):
 try:f()
 except ValueError as e:ck(phrase in str(e));neg.append(str(e))
 else:raise AssertionError(phrase)
n=x['N'].copy();g=x['Ng'];n[0,0,0]=1e20;reject(lambda:checkn(q,n,g),'1 ppm')
reject(lambda:micro(q,C,z,x['N'],100,Rs,cp,alpha=2),'kinetic controls')
bad=q.copy();bad[0,0,7]=1e-5;bad[0,0,5]=1e-5;bad[0,0,0]+=1e-5;reject(lambda:geom(bad,C,z,Rs,cp),'liquid')
out=dict(assertions=count,maxScaledDifference=worst,stableBypassIceMaxKgM2=eqice,rejections=neg);(P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
