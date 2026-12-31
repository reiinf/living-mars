"""Finite vertically source-resolved local continuation of exact Q207 banks.
No external forcing within macro. Every half-fall is one age packet, never pooled
with resident lower mantle; same shared variable-EOS water, H and pressure.
"""
from pathlib import Path
import sys,math,time,json,types,inspect,hashlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent;sys.path.insert(0,str(D/'Q-207'))
import run as q
old=q.old;X=old.X;K=old.K;v=q.v;S=old.S;M=K.M;p=old.p;RD=old.RD;G=old.G
KEYS=('q','C','s','N','Ng','V','vl','I','Sl');CO=4*math.pi/3*917.;CAP=2048

def init(macro,cell):
 f=D/'Q-207'/f'local-macro{macro}-opening.npz';x=np.load(f);j=list(x['cells']).index(cell)
 a=tuple(x[k][j:j+1].copy() for k in KEYS); z=x['z'][j:j+1]; w=x['area'][j]
 opts=dict(old.q133['cases'][5],Rs=x['Rs'].copy(),Cps=x['Cps'].copy(),alpha=1.)
 m=types.SimpleNamespace(n=1,xyz=old.m.xyz[cell:cell+1],radius=old.m.radius,area=np.array([w]))
 assert opts['fall'] and opts['settle'];return a,z,m,opts,f

def sums(P):return math.fsum(P[:,1]),math.fsum(P[:,2])
def set_lower(a,P):
 qq,C,s,N,Ng,V,vl,I,Sl=a;I=I.copy();N=N.copy(); I[0,0],N[0,0,2]=sums(P)
 return qq,C,s,N,Ng,V,vl,I,Sl

def rates(q,C,V,vl,I,z,g,layer,rr,opts):
 if len(rr)==0:return rr,0.
 T=float(g['T'][0,layer]);Pa=float(g['Pb'][0] if layer==0 else g['Pi'][0]);gas=float(g['d'][0,layer]+q[0,layer,6]);R=float((g['r'][0,layer]+p.Rv*q[0,layer,6])/gas);cp=float((g['cp'][0,layer]+p.cpv*q[0,layer,6])/gas)
 md=C[0,layer]/old.A.M;xd=md/md.sum();Vm=q[0,layer,6]/old.A.Mwater();xw=float(Vm/(md.sum()+Vm));_,fac,_,_=old.B.q114.geometry_factors(g)
 # Identical Q157 constitutive relation, vectorized root. One scalar sample
 # per stage independently verifies exact legacy law and mixture gates.
 sample=S.terminal(T,Pa,float(rr[0]),R,cp,xd,xw);mu=sample['mu'];rho=sample['rho'];lam=sample['lambdaM'];gamma=sample['gamma'];Kn=lam/(2*rr);sl=1+Kn*(2.514+.8*np.exp(-.55/Kn));vs=2*G*(917-rho)*rr*rr/(9*mu);a=rho*2*rr/mu;b=a*vs*sl;y=np.ones_like(b)
 for _ in range(10):
  d=.15*(b*y)**.687;y-=(y*(1+d)-1)/(1+1.687*d)
 vv=vs*sl*y;re=a*vv;ma=vv/np.sqrt(gamma*R*T);err=y*(1+.15*re**.687)-1
 assert abs(vv[0]-sample['v'])<2e-13*abs(sample['v']);assert np.all((rr>=.1e-6)&(Kn<=1)&(re<=10)&(ma<=.01)&(abs(err)<2e-13)),('drag domain',rr.min(),re.max(),ma.max(),Kn.max())
 return fac[0,layer]*vv,float(np.max(abs(err)))

def settle(a,pack,z,m,dt,opts,newid):
 qq,C,s,N,Ng,V,vl,I,Sl=a;Rs,cp=opts['Rs'],opts['Cps'];qq,g=X.geom(qq,C,z,Rs,cp,V,vl,I);N=N.copy();Ng=Ng.copy();I=I.copy();pack=pack.copy()
 r=np.array([M.radius(I[0,1],N[0,1,2],RD)]);ru,e1=rates(qq,C,V,vl,I,z,g,1,r,opts);f=float(I[0,1]*(-np.expm1(-dt*ru[0])));nf=float(N[0,1,2]*f/I[0,1]);assert f>0 and nf>0
 packet=np.zeros(8);packet[0]=packet[5]=f;packet[1:4]=f*g['u'][0,1];packet[4]=f*(X.th.phase_enthalpy(g['T'][0,1],'ice',p)+.5*np.sum(g['u'][0,1]**2))
 qf=qq.copy();qf[0,0]+=packet;qf[0,1]-=packet;I[0,1]-=f;N[0,1,2]-=nf
 pack=np.vstack((pack,[newid,f,nf]));assert len(pack)<=CAP
 I[0,0],N[0,0,2]=sums(pack);qf,g2=X.geom(qf,C,z,Rs,cp,V,vl,I);old.A.account(qq,g,qf,g2,z);X.check(qf,C,V,vl,I,N)
 mid=(qf,C,s,N,Ng,V,vl,I,Sl);rr=(RD**3+pack[:,1]/(CO*pack[:,2]))**(1/3);rl,e2=rates(qf,C,V,vl,I,z,g2,0,rr,opts);frac=-np.expm1(-dt*rl);flow=pack[:,1]*frac;num=pack[:,2]*frac;fground=math.fsum(flow)
 effective=np.zeros((1,2));effective[0,0]=-np.log1p(-fground/I[0,0])/dt
 qq,s,V,vl,In,Sl,gd=X.ground(qf,C,s,V,vl,I,N,z,m,dt,opts['k'],Rs,cp,effective,Sl)
 assert abs(gd['ice_settled'][0]-fground)<=1e-13*fground
 # Preserve exactly proportional count in each packet, and independently
 # track all arrivals. The aggregate projection may round by a few ulps.
 before=pack.copy();pack[:,1]-=flow;pack[:,2]-=num;assert np.all(pack[:,1:]>0)
 N=N.copy();Ng=Ng.copy();Ng[0]+=math.fsum(num);N[0,0,2]=math.fsum(pack[:,2]);Ip=In.copy();Ip[0,0]=math.fsum(pack[:,1]);assert abs(Ip[0,0]-In[0,0])<=1e-13*In[0,0]
 qq=X.view(qq,V,vl,Ip);X.check(qq,C,V,vl,Ip,N)
 out=(qq,C,s,N,Ng,V,vl,Ip,Sl);v.local(a,mid,z,opts);v.local(mid,out,z,opts)
 # Per-packet proportional mobility and exact conservation vs actual finite ground book.
 v.close(before[:,1],pack[:,1]+flow,scale=1e-30,tol=2e-15);v.close(before[:,2],pack[:,2]+num,scale=1e-30,tol=2e-15)
 v.close(math.fsum(flow),gd['ice_settled'][0],scale=1e-30,tol=2e-13)
 return out,pack,dict(fall=f,fallN=nf,arrival=fground,settledN=math.fsum(num),residentArrival=float(flow[before[:,0]==0].sum()),residentSettledN=float(num[before[:,0]==0].sum()),evap=float(gd['evaporated'][0]),deposit=float(gd['deposited'][0]),force=max(e1,e2),maxP=len(pack),flows=np.column_stack((pack[:,0],flow,num)))

def phase(a,pack,z,opts,dt,method,rtol=2e-8):
 qq,C,s,N,Ng,V,vl,I,Sl=a;Rs,cp=opts['Rs'],opts['Cps'];qq,g=X.geom(qq,C,z,Rs,cp,V,vl,I);N=N.copy();V=V.copy();vl=vl.copy();I=I.copy();pack=pack.copy();original=pack.copy();v0,l0,i0=V[0,0],vl[0,0],I[0,0];H=g['H'][0,0];R=g['r'][0,0];cap=g['cp'][0,0];Pa=g['Pb'][0]
 # Strictly undersaturated lower branch even with all mantle returned.
 # Thus no lower activation at any intermediate trial. Actual H, total water,
 # dry species and hydrostatic P fixed ONLY within this phase suboperator.
 vh,ll,_=X.exact_add(v0,l0,i0);tall=float(X.htemp(H,cap,vh,ll,0.));Smax=K.saturation(tall,Pa,R,vh+ll);assert Smax<1.
 elapsed=np.longdouble(0.);release=[];calls=0
 while elapsed<dt and len(pack):
  initial=pack[:,1].copy();ne=pack[:,2].copy();b=CO*ne*RD**3;ln=np.log1p(initial/b);assert np.all(ln>0)
  def amounts(y):return np.where(y>=1.,initial,b*np.expm1(ln*np.clip(y,0.,1.)))
  def rhs(t,y):
   x=amounts(y);ii=math.fsum(x);vh,ll,_=X.exact_add(v0,l0,i0-ii);T=float(X.htemp(H,cap,vh,ll,ii));rr=(RD**3+x/(CO*ne))**(1/3);vv=float(np.longdouble(vh)+ll);delta=Pa*p.Rv*vv/(R+p.Rv*vv)-np.exp(math.log(M.psat(T))+2*M.SIGMA/(917*p.Rv*T*rr));Dm=M.D0*(T/273.15)**1.5*M.PREF/Pa
   flux=ne*delta/(np.sqrt(2*np.pi*p.Rv*T)/(4*np.pi*rr*rr)+p.Rv*T/(4*np.pi*rr*Dm));assert np.all(flux<0)
   return flux/(ln*(b+x))
  def event(t,y):return np.min(y)
  event.terminal=True;event.direction=-1
  # Restart origin/scale at each actual event to resolve arbitrarily
  # short lifetimes without floating-point cancellation in absolute time.
  ts=1/float(np.max(abs(rhs(0.,np.ones(len(pack))))));assert ts>0 and np.isfinite(ts)
  ns=min(float((np.longdouble(dt)-elapsed)/ts),4.);assert ns>0
  sol=solve_ivp(lambda t,y:ts*rhs(t,y),(0.,ns),np.ones(len(pack)),events=event,method=method,rtol=rtol,atol=rtol/100,dense_output=True);assert sol.success,sol.message
  nexttime=elapsed+np.longdouble(ts)*np.longdouble(sol.t[-1]);
  if ns==float((np.longdouble(dt)-elapsed)/ts) and not len(sol.t_events[0]):nexttime=np.longdouble(dt)
  endpoint=sol.y[:,-1];calls+=sol.nfev;new=amounts(endpoint);hit=np.zeros(len(pack),bool)
  if len(sol.t_events[0]):
   # Root is numerical, not a population cutoff. Only exact first root(s)
   # by event ordering; all other positive results are retained.
   hit=endpoint<=0;hit[np.argmin(endpoint)]=True
   assert np.max(abs(endpoint[hit]))<1e-7,('root residual',endpoint[hit]);assert len(sol.t)>=2 and np.all(sol.y[hit,-2]>0)
   for j in np.flatnonzero(hit):
    # Any additional nonpositive endpoint must have its own sign-changing
    # dense-output bracket; no positive packet is deleted as co-located.
    rtime=sol.t[-1]
    if endpoint[j]<0:
     rtime=brentq(lambda t:float(sol.sol(t)[j]),sol.t[-2],sol.t[-1],xtol=5e-324)
    release.append([int(pack[j,0]),float(pack[j,2]),float(elapsed+np.longdouble(ts)*np.longdouble(rtime))])
  assert np.all(endpoint[~hit]>0),('unresolved coincident root',endpoint.min());assert np.all(new[~hit]>0)
  pack=pack[~hit];pack[:,1]=new[~hit];elapsed=nexttime
 ii,nn=sums(pack);V[0,0],vl[0,0],_=X.exact_add(v0,l0,i0-ii);I[0,0]=ii;N[0,0,2]=nn
 # All liberated nuclei go into the actual eligible + nonnegative low component.
 for _,released,_ in release:N[0,0,0],N[0,0,3],_=X.exact_add(N[0,0,0],N[0,0,3],released)
 # Upper phase is still the exact Q193 upper growth operator; compute on
 # unmodified opening bank to avoid unintended change of lower-pressure book.
 uQ,uV,uL,uI,uN,rows=old.E.micro_event(a[0],C,a[5],a[6],a[7],a[3],z,dt,Rs,cp,1.)
 assert np.all(rows[rows[:,1]==1,10:12]==0);V[0,1]=uV[0,1];vl[0,1]=uL[0,1];I[0,1]=uI[0,1];N[0,1]=uN[0,1]
 qq=X.view(qq,V,vl,I);X.check(qq,C,V,vl,I,N);out=(qq,C,s,N,Ng,V,vl,I,Sl);v.local(a,out,z,opts)
 v.close(math.fsum(original[:,2]),math.fsum(pack[:,2])+math.fsum(x[1] for x in release),scale=1e-30,tol=2e-15)
 return out,pack,dict(released=release,Smax=float(Smax),nfev=calls)

def run(macro,cell,h,method='DOP853',rtol=2e-8):
 a,z,m,opts,f=init(macro,cell);a0=tuple(x.copy() for x in a);pack=np.array([[0,a[7][0,0],a[3][0,0,2]]]);ids=[];trace=[];seeds=[[0,float(a[7][0,0]),float(a[3][0,0,2])]];ledger={};gcounts={};gmass={};released={};start=time.process_time();n0=v.count;maxP=0;worst=0.;calls=0;sp=0.
 for i in range(round(100/h)):
  a,pack,L=settle(a,pack,z,m,h/2,opts,2*i+1);a,pack,E=phase(a,pack,z,opts,h,method,rtol);a,pack,R=settle(a,pack,z,m,h/2,opts,2*i+2)
  seeds.extend([[2*i+1,L['fall'],L['fallN']],[2*i+2,R['fall'],R['fallN']]])
  for x in (L,R):
   for k in ('fall','fallN','arrival','settledN','residentArrival','residentSettledN','evap','deposit'):ledger[k]=ledger.get(k,0.)+x[k]
   maxP=max(maxP,x['maxP']);worst=max(worst,x['force'])
   for id,ff,nn in x['flows']:
    id=int(id);gcounts[id]=gcounts.get(id,0.)+float(nn);gmass[id]=gmass.get(id,0.)+float(ff)
  for id,nn,t in E['released']:
   assert id not in released;released[id]=nn;ids.append([id,nn,i*h+t])
  calls+=E['nfev'];sp=max(sp,E['Smax']);trace.append([float((i+1)*h),len(pack),ledger['arrival'],ledger['settledN'],sum(released.values()),a[7][0,0],a[7][0,1],a[3][0,0,2],a[3][0,1,2],L['fallN']+R['fallN']])
 v.local(a0,a,z,opts);initialN=float(a0[3][0,0,2]);nIncoming=ledger['fallN'];left=math.fsum(pack[:,2]);rr=math.fsum(released.values());ter=math.fsum(gcounts.values());v.close(initialN+nIncoming,left+rr+ter,scale=1.,tol=2e-14)
 # Keep all endpoint packet ids and each released event; no trace packet deletion.
 cpu=time.process_time()-start;report=dict(macro=macro,cell=cell,h=h,method=method,rtol=rtol,cpu=cpu,checks=v.count-n0,source=f.name,sourceSHA=hashlib.sha256(f.read_bytes()).hexdigest(),arrivalKg=ledger['arrival']*m.area[0],releasedPerM2=rr,residentReleasedPerM2=released.get(0,0.),residentRoot=next((x[2] for x in ids if x[0]==0),None),settledN=ter,initialLowerN=initialN,incomingN=nIncoming,remainingN=left,maxPackets=maxP,forceResidual=worst,Smax=sp,nfev=calls,ledger=ledger)
 path=P/f'm{macro}-c{cell}-h{h:g}-{method}.json';path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 np.savez_compressed(path.with_suffix('.npz'),**dict(zip(KEYS,a)),pack=pack,seeds=np.array(seeds),release=np.array(ids).reshape(-1,3),trace=np.array(trace),ground=np.array([[k,gmass[k],gcounts[k]] for k in sorted(gcounts)]));print(report,flush=True)
 return report
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4] if len(sys.argv)>4 else 'DOP853')
